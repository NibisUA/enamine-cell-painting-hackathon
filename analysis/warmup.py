"""Audited Enamine warm-up and separate descriptive bonus profiles.

Run from the repository root: python -m analysis.warmup.
No source workbook or CSV is modified. SD uses ddof=1 throughout.
"""

import argparse
import hashlib
import itertools
import json
import re
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import openpyxl
import pandas as pd
import seaborn as sns


ROOT = Path(__file__).resolve().parents[1]
META = ["Row", "Column", "WELL LABEL", "Z", "T", "Plate ID"]
COUNT = "Nuclei Nuclei Count wv1"
SD_DDOF = 1
CV_LIMIT = 0.001  # 0.1%, expressed as a fraction.
CORRELATION_LIMIT = 0.95
SIGNAL_LIMIT = 0.8
MAIN_COMPOUNDS = ["Piperine", "Cmpd 1", "Cmpd 2", "Cmpd 3"]
MAIN_DOSES = ["EC20", "EC50", "EC90"]
MAIN_CONDITIONS = [("DMSO", "vehicle")] + [(compound, dose) for compound in MAIN_COMPOUNDS for dose in MAIN_DOSES]
MAIN_CSV = "main-task/CP_4T1summary_by_well_raw_data_main_task.csv"
MAIN_MAP = "main-task/CP_4T1_main_task_plate_map.xlsx"
BONUS_CSV = "bonus-task/CP_MDA_MB_231_summary_by_well_bonus_task.csv"
BONUS_MAP = "bonus-task/CP-MDA-MB_231_plate_map.xlsx"


def require(condition, message):
    if not condition:
        raise ValueError(message)


def save_csv(frame, path, index=True):
    path.parent.mkdir(parents=True, exist_ok=True)
    frame.to_csv(path, index=index, encoding="utf-8-sig", float_format="%.12g")


def read_measurements(path):
    frame = pd.read_csv(path)
    require(not frame.columns.duplicated().any(), f"Duplicate columns: {path}")
    require(set(META).issubset(frame.columns), f"Missing metadata columns: {path}")
    require(frame[META].notna().all().all(), f"Missing identifiers: {path}")
    require(frame["Row"].str.fullmatch("[A-P]").all(), "Invalid plate row")
    require(frame["Column"].between(1, 24).all(), "Invalid plate column")
    require((frame["Column"] % 1 == 0).all(), "Non-integer plate column")
    require(frame[["Z", "T"]].eq(1).all().all(), "Unexpected Z/T strata")
    wells = frame["Row"] + frame["Column"].astype(int).astype(str)
    labels = frame["WELL LABEL"].str.replace(r"[\s-]", "", regex=True)
    require(labels.equals(wells), "WELL LABEL does not agree with Row/Column")
    require(not wells.duplicated().any(), "Duplicate wells")
    frame.index = pd.Index(wells, name="well")
    features = [column for column in frame if column not in META]
    require(all(re.search(r" wv[1-5]$", column) for column in features), "Unexpected feature column")
    frame[features] = frame[features].apply(pd.to_numeric, errors="raise")
    require(COUNT in features, "Cell-count feature is absent")
    return frame, features


def fill_key(cell):
    color = cell.fill.fgColor
    return cell.fill.patternType, color.type, color.value, color.tint


def decode_plate(frame, path, kind):
    """Decode the provided color legends, retaining cell-level provenance."""
    workbook = openpyxl.load_workbook(path, data_only=True)
    sheet = workbook.active
    legend_rows = list(range(21, 48, 2)) if kind == "main" else [22, 24, 26, 28, 30]
    color_column, text_column = (3, 4) if kind == "main" else (4, 5)
    legend = {}
    for row in legend_rows:
        marker = sheet.cell(row, color_column)
        label_cell = sheet.cell(row, text_column)
        label = str(label_cell.value).strip()
        if "ignore" in label.lower():
            treatment = ("", "", "ignore")
        elif "DMSO" in label:
            treatment = ("DMSO", "vehicle", "control")
        else:
            match = re.fullmatch(r"(Piperine|Cmpd [123]|Compound X) (EC\d+)", label)
            require(match is not None, f"Unknown legend: {label}")
            compound, dose = match.groups()
            treatment = ("X" if compound == "Compound X" else compound, dose, "treatment")
        key = fill_key(marker)
        require(key not in legend, "Ambiguous legend colors")
        legend[key] = (*treatment, label_cell.coordinate, label)

    records = []
    for well, row in frame.iterrows():
        r = ord(row["Row"]) - ord("A") + (3 if kind == "main" else 5)
        c = int(row["Column"]) + (1 if kind == "main" else 2)
        cell = sheet.cell(r, c)
        require(fill_key(cell) in legend, f"Unknown map color at {well}")
        compound, dose, role, legend_cell, label = legend[fill_key(cell)]
        records.append({"well": well, "compound": compound, "dose": dose, "role": role,
                        "map_cell": cell.coordinate, "legend_cell": legend_cell, "source_label": label})
    workbook.close()
    return pd.DataFrame(records).set_index("well")


def select_features(values, control_mask):
    """Apply the three mandatory filters once, in input-column order."""
    require(np.isfinite(values.to_numpy()).all(), "Non-finite in-scope measurements; no imputation allowed")
    controls = values.loc[control_mask]
    require(len(controls) >= 2, "At least two controls required")
    stats = pd.DataFrame({
        "input_position": np.arange(1, len(values.columns) + 1),
        "variance_all": values.var(ddof=SD_DDOF),
        "control_mean": controls.mean(),
        "control_sd": controls.std(ddof=SD_DDOF),
    })
    stats.index.name = "feature"
    stats["control_cv_fraction"] = stats.control_sd / stats.control_mean.abs()
    stats["status"] = "kept"
    stats["correlated_with"] = ""
    stats["correlation"] = np.nan
    stats.loc[stats.variance_all.eq(0), "status"] = "zero_variance"
    eligible = stats.status.eq("kept")
    # A zero SD is a mandatory exclusion, including a zero/zero CV.
    low_cv = stats.control_sd.eq(0) | stats.control_cv_fraction.lt(CV_LIMIT)
    stats.loc[eligible & low_cv, "status"] = "low_control_cv"
    eligible = stats.status.eq("kept")
    require(not (eligible & stats.control_mean.eq(0)).any(), "Undefined CV with zero control mean; protocol clarification required")
    candidates = stats.index[eligible].tolist()
    corr = values[candidates].corr()
    kept = []
    for feature in candidates:
        partners = [other for other in kept if abs(corr.loc[feature, other]) > CORRELATION_LIMIT]
        if partners:
            partner = partners[0]
            stats.loc[feature, ["status", "correlated_with", "correlation"]] = (
                "correlated", partner, corr.loc[feature, partner]
            )
        else:
            kept.append(feature)
    require(len(kept) >= 2, "Not enough retained features for profiles")
    return kept, stats


def normalize(values, control_mask):
    controls = values.loc[control_mask]
    sd = controls.std(ddof=SD_DDOF)
    require(sd.gt(0).all(), "Cannot normalize a feature with zero control SD")
    return (values - controls.mean()) / sd


def profile_statistics(vectors):
    values = np.asarray(vectors, dtype=float)
    require(values.ndim == 2 and values.shape[0] >= 2, "Expected replicate rows")
    profile = np.median(values, axis=0)
    effect = float(np.sqrt(np.mean(profile ** 2)))
    # Undefined correlations remain NaN; never manufacture a zero or a passing call.
    with np.errstate(invalid="ignore", divide="ignore"):
        corr = np.corrcoef(values)
    pairs = [(i, j, float(corr[i, j])) for i, j in itertools.combinations(range(len(values)), 2)]
    rs = np.array([item[2] for item in pairs])
    reproducibility = float(np.median(rs)) if np.isfinite(rs).all() else float("nan")
    return profile, effect, reproducibility, pairs


def summarize_main(frame, metadata, z):
    control_count = frame.loc[metadata.role.eq("control"), COUNT].mean()
    summaries, profiles, pairs = [], [], []
    groups = metadata.groupby(["compound", "dose"], sort=False)
    require(set(groups.groups) == set(MAIN_CONDITIONS), "Unexpected main conditions")
    for compound, dose in MAIN_CONDITIONS:
        group = groups.get_group((compound, dose))
        wells = group.index
        require(len(wells) == 4, "Main conditions need four replicates")
        counts = frame.loc[wells, COUNT]
        profile, effect, reproducibility, correlations = profile_statistics(z.loc[wells])
        condition = f"{compound} | {dose}"
        summaries.append({
            "condition": condition, "compound": compound, "dose": dose, "n_wells": len(wells),
            "mean_cell_count": counts.mean(), "sd_cell_count": counts.std(ddof=SD_DDOF),
            "cell_count_cv_pct": 100 * counts.std(ddof=SD_DDOF) / abs(counts.mean()),
            "cell_count_pct_dmso": 100 * counts.mean() / control_count,
            "effect_rms_z": effect, "median_pearson_r": reproducibility,
            "reproducible_signal": bool(reproducibility >= SIGNAL_LIMIT),
            "correlation_defined": bool(np.isfinite(reproducibility)),
        })
        profiles.append(pd.Series(profile, index=z.columns, name=condition))
        for i, j, r in correlations:
            pairs.append({"condition": condition, "well_1": wells[i], "well_2": wells[j], "pearson_r": r})
    summary = pd.DataFrame(summaries)
    profiles = pd.DataFrame(profiles)
    profiles.index.name = "condition"
    return summary, profiles, pd.DataFrame(pairs)


def save_figure(fig, path):
    path.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(path, dpi=180, bbox_inches="tight")
    plt.close(fig)


def main_figures(frame, metadata, z, summary, profiles, folder):
    compounds = MAIN_COMPOUNDS
    doses = MAIN_DOSES
    colors = ["#087F8C", "#4263BA", "#C47520", "#8353A4"]
    control_mean = summary.loc[summary.compound.eq("DMSO"), "mean_cell_count"].iloc[0]
    for metric, filename, ylabel in [
        ("cell_count_pct_dmso", "cell_counts.png", "Кількість клітин, % DMSO"),
        ("effect_rms_z", "effect_size.png", "Сила ефекту: RMS z"),
    ]:
        fig, axes = plt.subplots(2, 2, figsize=(11, 7), sharey=True, constrained_layout=True)
        for ax, compound, color in zip(axes.flat, compounds, colors):
            group = summary[summary.compound.eq(compound)].set_index("dose").loc[doses]
            ax.plot(range(3), group[metric], "o-", color=color, linewidth=2)
            if metric == "cell_count_pct_dmso":
                for x, dose in enumerate(doses):
                    wells = metadata.index[metadata.compound.eq(compound) & metadata.dose.eq(dose)]
                    ax.scatter(x + np.linspace(-.08, .08, len(wells)),
                               100 * frame.loc[wells, COUNT] / control_mean, color=color, alpha=.55, s=24)
                ax.axhline(100, color="#888888", linewidth=1, linestyle="--")
            else:
                for x, (_, row) in enumerate(group.iterrows()):
                    if not row.reproducible_signal:
                        ax.annotate("r < 0.8", (x, row[metric]), xytext=(0, 8), textcoords="offset points", ha="center", fontsize=8)
            ax.set(xticks=range(3), xticklabels=doses, title=compound, ylabel=ylabel, xlabel="EC-рівень (не спільна мкМ-доза)")
            ax.grid(alpha=.18)
        axes.flat[0].set_ylim(bottom=0)
        fig.suptitle("4T1: чотири технічні повтори на умову", fontsize=14)
        save_figure(fig, folder / filename)

    fig, ax = plt.subplots(figsize=(11, 5), constrained_layout=True)
    palette = ["#087F8C" if value else "#CB842E" for value in summary.reproducible_signal]
    ax.barh(summary.condition, summary.median_pearson_r, color=palette)
    ax.axvline(.8, color="#9F3333", linestyle="--", label="Поріг ТЗ: r = 0.8")
    ax.invert_yaxis()
    ax.set(xlim=(-1, 1.05), xlabel="Медіана шести попарних Pearson r", title="Warm-up: узгодженість повторів")
    ax.legend(loc="lower right")
    save_figure(fig, folder / "reproducibility.png")

    # Display selection does not change any computed profile or retained feature.
    treatments = profiles.loc[~profiles.index.str.startswith("DMSO")]
    top = treatments.abs().median().nlargest(30).index
    shown = profiles[top].T
    fig, ax = plt.subplots(figsize=(13, 12), constrained_layout=True)
    sns.heatmap(shown, cmap="vlag", center=0, robust=True, ax=ax,
                cbar_kws={"label": "z відносно DMSO; шкала 2-98 перцентилі"})
    ax.set(title=f"30 ознак із найбільшим медіанним |z| серед обробок\nУсі {profiles.shape[1]} відібраних ознак доступні в profiles.csv",
           xlabel="Умова", ylabel="Ознака")
    ax.tick_params(axis="y", labelsize=8)
    ax.tick_params(axis="x", labelsize=9, rotation=65)
    save_figure(fig, folder / "top_features_heatmap.png")


def bonus_outputs(frame, metadata, features, folder):
    scope = metadata.role.ne("ignore")
    selected = frame.loc[scope]
    meta = metadata.loc[scope]
    values = selected[features]
    require(np.isfinite(values.to_numpy()).all(), "Missing/non-finite values inside bonus scope")
    controls = meta.role.eq("control")
    z = normalize(values, controls)
    records, profiles = [], []
    for (compound, dose), group in meta.groupby(["compound", "dose"], sort=False):
        raw = values.loc[group.index]
        normalized = z.loc[group.index]
        condition = f"{compound} | {dose}"
        profile = normalized.median()
        profile.name = condition
        profiles.append(profile)
        for feature in features:
            records.append({"condition": condition, "compound": compound, "dose": dose,
                            "feature": feature, "n_wells": len(raw), "raw_mean": raw[feature].mean(),
                            "raw_median": raw[feature].median(), "raw_sd": raw[feature].std(ddof=SD_DDOF),
                            "median_z": profile[feature]})
    summary = pd.DataFrame(records)
    profiles = pd.DataFrame(profiles)
    profiles.index.name = "condition"
    save_csv(summary, folder / "feature_summary.csv", index=False)
    save_csv(profiles, folder / "profiles.csv")
    save_csv(meta.join(z), folder / "normalized_wells.csv")

    order = [("DMSO", "vehicle"), ("X", "EC20"), ("X", "EC50"), ("X", "EC80")]
    fig, axes = plt.subplots(5, 4, figsize=(15, 18), constrained_layout=True)
    for ax, feature in zip(axes.flat, features):
        medians = []
        for x, (compound, dose) in enumerate(order):
            wells = meta.index[meta.compound.eq(compound) & meta.dose.eq(dose)]
            readings = z.loc[wells, feature]
            ax.scatter(x + np.linspace(-.12, .12, len(wells)), readings, color="#087F8C", s=18, alpha=.7)
            medians.append(readings.median())
        ax.plot(range(4), medians, color="#405566", linewidth=1)
        ax.axhline(0, color="#AAAAAA", linewidth=.7)
        ax.set(xticks=range(4), xticklabels=["DMSO", "EC20", "EC50", "EC80"], ylabel="z відносно DMSO")
        import textwrap
        ax.set_title(textwrap.fill(feature, 35), fontsize=9)
        ax.tick_params(labelsize=8)
    for ax in axes.flat[len(features):]:
        ax.set_visible(False)
    fig.suptitle("Бонус X: окремі ознаки; 11 контролів і 3 повтори на дозу\nПоріг кореляції warm-up до цього набору не застосовується", fontsize=14)
    save_figure(fig, folder / "feature_profiles.png")
    return summary


def verify_originals(root):
    manifest = json.loads((root / "data/metadata/source_manifest.json").read_text(encoding="utf-8"))
    for record in manifest["files"]:
        actual = hashlib.sha256((root / record["path"]).read_bytes()).hexdigest()
        require(actual == record["sha256"], f"Original input changed: {record['path']}")


def run(root, output):
    verify_originals(root)
    raw = root / "data/raw"
    main, features = read_measurements(raw / MAIN_CSV)
    bonus, bonus_features = read_measurements(raw / BONUS_CSV)
    require(len(main) == 52 and len(features) == 238, "Main data shape differs from supplied task")
    require(len(bonus_features) == 19, "Bonus must have 19 features")
    main_meta = decode_plate(main, raw / MAIN_MAP, "main")
    bonus_meta = decode_plate(bonus, raw / BONUS_MAP, "bonus")
    require(not main_meta.role.eq("ignore").any(), "Unexpected ignored well in main data")
    protocol = pd.read_csv(root / "data/metadata/plate_map.csv").set_index("well")
    require(set(protocol.index) == set(main.index), "Main wells differ from protocol")
    require(main_meta[["compound", "dose", "role"]].equals(protocol.loc[main.index, ["compound", "dose", "role"]]), "Supplied map differs from protocol")
    expected_bonus = {f"{r}{c}" for r in "HIJKL" for c in range(14, 18)}
    require(set(bonus_meta.index[bonus_meta.role.ne("ignore")]) == expected_bonus, "Bonus map differs from task scope")
    require(bonus_meta.role.eq("control").sum() == 11, "Expected 11 bonus controls")
    for dose, column in [("EC80", 15), ("EC50", 16), ("EC20", 17)]:
        require(set(bonus_meta.index[bonus_meta.dose.eq(dose)]) == {f"{r}{column}" for r in "IJK"}, "Bonus dose orientation mismatch")

    controls = main_meta.role.eq("control")
    kept, selection = select_features(main[features], controls)
    z = normalize(main[kept], controls)
    summary, profiles, pairs = summarize_main(main, main_meta, z)
    require(len(summary) == 13 and len(pairs) == 78, "Unexpected output dimensions")
    save_csv(selection, output / "warmup/feature_selection.csv")
    save_csv(summary, output / "warmup/summary.csv", index=False)
    save_csv(profiles, output / "warmup/profiles.csv")
    top_changes = []
    for condition, profile in profiles.iterrows():
        if condition.startswith("DMSO"):
            continue
        for feature in profile.abs().nlargest(10).index:
            top_changes.append({"condition": condition, "feature": feature,
                                "median_z": profile[feature], "abs_median_z": abs(profile[feature])})
    save_csv(pd.DataFrame(top_changes), output / "warmup/top_changes.csv", index=False)
    save_csv(pairs, output / "warmup/replicate_correlations.csv", index=False)
    save_csv(main_meta.join(z), output / "warmup/normalized_wells.csv")
    save_csv(main_meta, output / "metadata/main_plate_map_verified.csv")
    save_csv(bonus_meta, output / "metadata/bonus_plate_map_verified.csv")
    main_figures(main, main_meta, z, summary, profiles, output / "warmup/figures")
    bonus_outputs(bonus, bonus_meta, bonus_features, output / "bonus")
    outside = bonus_meta.role.eq("ignore")
    audit = {
        "main": {"rows": len(main), "features": len(features), "missing": int(main[features].isna().sum().sum()),
                 "retained_features": len(kept), "selection_counts": selection.status.value_counts().to_dict(),
                 "treatment_conditions_with_r_ge_0_8": int(summary.loc[summary.compound.ne("DMSO"), "reproducible_signal"].sum())},
        "bonus": {"raw_rows": len(bonus), "in_scope_rows": int((~outside).sum()), "out_of_scope_rows": int(outside.sum()),
                  "features": len(bonus_features), "missing_in_scope": int(bonus.loc[~outside, bonus_features].isna().sum().sum()),
                  "missing_out_of_scope": int(bonus.loc[outside, bonus_features].isna().sum().sum()),
                  "scope_rule": "Provided XLSX color legend; matches H14-L17 in task PDF. No outcome-based exclusions."},
        "methods": {"sd_ddof": SD_DDOF, "control_cv_fraction_limit": CV_LIMIT,
                    "feature_correlation_limit": CORRELATION_LIMIT, "signal_pearson_limit": SIGNAL_LIMIT,
                    "feature_selection": "Greedy in original CSV order; first retained correlated partner; all 52 wells",
                    "cv_denominator": "abs(control_mean); all actual control means are positive",
                    "imputation": "none", "main_wells_removed": 0, "bonus_warmup_signal_threshold_applied": False},
    }
    (output / "input_audit.json").write_text(json.dumps(audit, ensure_ascii=False, indent=2) + "\n", encoding="utf-8")
    verify_originals(root)
    print(json.dumps(audit, ensure_ascii=False, indent=2))
    print(summary[["condition", "mean_cell_count", "cell_count_pct_dmso", "effect_rms_z", "median_pearson_r", "reproducible_signal"]].to_string(index=False))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path, default=ROOT / "results")
    args = parser.parse_args()
    sns.set_theme(style="whitegrid", font="DejaVu Sans", font_scale=.95)
    run(ROOT, args.output.resolve())


if __name__ == "__main__":
    main()
