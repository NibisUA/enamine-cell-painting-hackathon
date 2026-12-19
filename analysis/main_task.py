"""Main-task comparison of the four compounds, built on the audited warm-up.

Run from the repository root: python -m analysis.main_task.
Reuses analysis.warmup for loading, feature selection and normalization,
so the numbers rest on exactly one implementation of the mandatory steps.

Every measure here is a team choice, not an extra requirement from the task PDF.
Each one states which question it answers and what it cannot show.
"""

import argparse
import itertools
import json
import re
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import seaborn as sns

from analysis import primary_figure
from analysis.warmup import (COUNT, MAIN_COMPOUNDS, MAIN_CONDITIONS, MAIN_CSV, MAIN_DOSES, MAIN_MAP,
                             ROOT, SD_DDOF, decode_plate, normalize, read_measurements, require,
                             save_csv, save_figure, select_features, verify_originals)

ABS_Z_STRONG = 2.0  # |z| above which a single feature is called clearly shifted
# Палітра Okabe-Ito: за перевіркою exploration/task5/cvd_check.py найгірша пара тут
# 14.1 dE (дейтеранопія) проти 8.8 dE (протанопія) у попередньої палітри.
COMPOUND_COLORS = {"DMSO": "#6B6B6B", "Piperine": "#009E73", "Cmpd 1": "#0072B2",
                   "Cmpd 2": "#E69F00", "Cmpd 3": "#CC79A7"}
DOSE_MARKERS = {"vehicle": "s", "EC20": "^", "EC50": "o", "EC90": "D"}


def condition_name(compound, dose):
    return f"{compound} | {dose}"


ORDERED_CONDITIONS = [condition_name(c, d) for c, d in MAIN_CONDITIONS]
TREATMENTS = [name for name in ORDERED_CONDITIONS if not name.startswith("DMSO")]


def feature_groups(features):
    """Split a feature name into its segmented object and its imaging channel."""
    rows = []
    for feature in features:
        channel = re.search(r"(wv[1-5])$", feature)
        require(channel is not None, f"Feature without a channel: {feature}")
        rows.append({"feature": feature, "object": feature.split()[0], "channel": channel.group(1)})
    return pd.DataFrame(rows).set_index("feature")


def condition_wells(metadata):
    wells = {}
    for compound, dose in MAIN_CONDITIONS:
        index = metadata.index[metadata.compound.eq(compound) & metadata.dose.eq(dose)]
        require(len(index) == 4, f"Expected four replicates for {compound} {dose}")
        wells[condition_name(compound, dose)] = list(index)
    return wells


def profiles_from(z, wells):
    """Condition profile = median z across its replicates, exactly as in the warm-up."""
    return pd.DataFrame({name: z.loc[group].median() for name, group in wells.items()}).T.loc[ORDERED_CONDITIONS]


def effect_measures(z, wells, profiles, counts):
    """Q: how far is each condition from the control, and is the shift broad or narrow?

    RMS z is the warm-up measure. It is the Euclidean length of the profile divided
    by sqrt(number of features), so it is a per-feature distance from the DMSO origin.
    The extra columns separate 'many features moved a little' from 'a few moved a lot',
    which a single RMS cannot distinguish.
    """
    rows = []
    for name in profiles.index:
        profile = profiles.loc[name]
        values = profile.to_numpy(float)
        group = wells[name]
        rows.append({
            "condition": name,
            "compound": name.split(" | ")[0], "dose": name.split(" | ")[1],
            "n_features": len(values),
            "effect_rms_z": float(np.sqrt(np.mean(values ** 2))),
            "euclidean_norm_z": float(np.linalg.norm(values)),
            "median_abs_z": float(np.median(np.abs(values))),
            "share_abs_z_above_2": float(np.mean(np.abs(values) > ABS_Z_STRONG)),
            "max_abs_z": float(np.max(np.abs(values))),
            "strongest_feature": profile.abs().idxmax(),
            "strongest_feature_z": float(profile[profile.abs().idxmax()]),
            "mean_cell_count": float(counts.loc[group].mean()),
        })
    frame = pd.DataFrame(rows)
    # RMS is the Euclidean norm rescaled; keep the identity visible rather than implied.
    check = frame.euclidean_norm_z / np.sqrt(frame.n_features)
    require(np.allclose(check, frame.effect_rms_z), "RMS must equal the norm over sqrt(p)")
    return frame


def within_condition_spread(z, wells):
    """Q: how much do four technical replicates of one condition scatter?

    Mean pairwise Euclidean distance between replicate z-vectors. Same units as the
    distance between conditions, so the two can be compared directly.
    """
    rows = []
    for name, group in wells.items():
        vectors = z.loc[group].to_numpy(float)
        distances = [float(np.linalg.norm(vectors[i] - vectors[j]))
                     for i, j in itertools.combinations(range(len(group)), 2)]
        rows.append({"condition": name, "n_pairs": len(distances),
                     "mean_within_distance": float(np.mean(distances)),
                     "max_within_distance": float(np.max(distances)),
                     "sd_within_distance": float(np.std(distances, ddof=SD_DDOF))})
    return pd.DataFrame(rows)


def separation(profiles, spread):
    """Q: are two conditions further apart than their own replicates scatter?

    ratio = distance(A, B) / mean(spread A, spread B). Above 1 the conditions are
    separated beyond technical scatter. Limit: four technical replicates are not
    independent biological experiments, so this bounds technical confidence only.
    """
    within = spread.set_index("condition")["mean_within_distance"]
    rows = []
    for first, second in itertools.combinations(list(profiles.index), 2):
        distance = float(np.linalg.norm(profiles.loc[first] - profiles.loc[second]))
        reference = float((within[first] + within[second]) / 2)
        rows.append({"condition_1": first, "condition_2": second,
                     "between_distance": distance, "mean_within_distance": reference,
                     "separation_ratio": distance / reference,
                     "same_dose": first.split(" | ")[1] == second.split(" | ")[1],
                     "same_compound": first.split(" | ")[0] == second.split(" | ")[0]})
    return pd.DataFrame(rows)


def dose_response(effects):
    """Q: does the effect grow with concentration, and is it monotonic?"""
    rows = []
    for compound in MAIN_COMPOUNDS:
        series = effects[effects.compound.eq(compound)].set_index("dose")
        rms = [float(series.loc[dose, "effect_rms_z"]) for dose in MAIN_DOSES]
        counts = [float(series.loc[dose, "mean_cell_count"]) for dose in MAIN_DOSES]
        rows.append({
            "compound": compound,
            **{f"rms_{dose}": value for dose, value in zip(MAIN_DOSES, rms)},
            **{f"cells_{dose}": value for dose, value in zip(MAIN_DOSES, counts)},
            "monotonic_increasing": bool(rms[0] < rms[1] < rms[2]),
            "rms_ec90_over_ec50": rms[2] / rms[1],
            "cells_monotonic_decreasing": bool(counts[0] > counts[1] > counts[2]),
        })
    return pd.DataFrame(rows)


def structure_summary(profiles, groups):
    """Q: which segmented objects and channels carry the change?

    Mean |z| per group, never a sum: the groups hold between 6 and 23 features,
    so a sum would simply rank the larger groups first. n_features is reported
    next to every value so the reader can see the base.
    """
    rows = []
    for name in profiles.index:
        profile = profiles.loc[name]
        for (obj, channel), block in groups.groupby(["object", "channel"]):
            values = profile[block.index].to_numpy(float)
            rows.append({"condition": name, "object": obj, "channel": channel,
                         "n_features": len(values),
                         "mean_abs_z": float(np.mean(np.abs(values))),
                         "median_signed_z": float(np.median(values)),
                         "share_abs_z_above_2": float(np.mean(np.abs(values) > ABS_Z_STRONG))})
    return pd.DataFrame(rows)


def replicate_dropout(z, wells, profiles):
    """Q: would the comparison survive losing one technical replicate?

    Drop one well, rebuild that condition's profile from the remaining three and
    re-ask which other condition is nearest. A stable nearest neighbour means the
    grouping does not hang on a single well.
    """
    names = list(profiles.index)
    others = {name: profiles.loc[name].to_numpy(float) for name in names}
    rows = []
    for name, group in wells.items():
        full_nearest = min((other for other in names if other != name),
                           key=lambda other: np.linalg.norm(others[name] - others[other]))
        for dropped in group:
            kept = [well for well in group if well != dropped]
            reduced = z.loc[kept].median().to_numpy(float)
            nearest = min((other for other in names if other != name),
                          key=lambda other: np.linalg.norm(reduced - others[other]))
            rows.append({"condition": name, "dropped_well": dropped,
                         "rms_with_three": float(np.sqrt(np.mean(reduced ** 2))),
                         "rms_with_four": float(np.sqrt(np.mean(others[name] ** 2))),
                         "nearest_full": full_nearest, "nearest_without_well": nearest,
                         "nearest_unchanged": bool(nearest == full_nearest)})
    frame = pd.DataFrame(rows)
    frame["rms_change_pct"] = 100 * (frame.rms_with_three - frame.rms_with_four).abs() / frame.rms_with_four
    return frame


def well_diagnostics(z, wells, counts):
    """Q: is a condition's number carried by all four wells or by one of them?

    Per-well RMS next to the per-well cell count. The warm-up's median Pearson r
    tells us whether replicates point the same way; it is scale-free, so it cannot
    show that one well moved much further than the rest. This table can.
    """
    rows = []
    for name, group in wells.items():
        values = z.loc[group].to_numpy(float)
        per_well = np.sqrt(np.mean(values ** 2, axis=1))
        median_rms = float(np.median(per_well))
        for well, rms in zip(group, per_well):
            rows.append({"condition": name, "well": well, "well_rms_z": float(rms),
                         "condition_median_well_rms": median_rms,
                         "ratio_to_condition_median": float(rms) / median_rms,
                         "cell_count": int(counts[well])})
    frame = pd.DataFrame(rows)
    spread = frame.groupby("condition").well_rms_z.agg(["min", "max"])
    frame["condition_rms_range_ratio"] = frame.condition.map(spread["max"] / spread["min"])
    return frame


def run_pca(z, metadata):
    """Q: can 108 features be shown on one readable picture, and at what cost?

    Plain PCA by NumPy SVD on the 52 well profiles, mean-centred over the wells.
    Because of that extra centring the origin is the plate average, not DMSO.
    """
    matrix = z.to_numpy(float)
    centre = matrix.mean(axis=0)
    u, s, vt = np.linalg.svd(matrix - centre, full_matrices=False)
    explained = s ** 2 / np.sum(s ** 2)
    scores = u * s
    coords = pd.DataFrame(scores[:, :4], index=z.index,
                          columns=[f"PC{i + 1}" for i in range(4)])
    coords = metadata[["compound", "dose"]].join(coords)
    loadings = pd.DataFrame(vt[:4].T, index=z.columns,
                            columns=[f"PC{i + 1}" for i in range(4)])
    return coords, explained, loadings


def figures(effects, spread, pairs, structures, coords, explained, profiles, folder):
    # 1. Effect against the replicate scatter it must beat.
    fig, ax = plt.subplots(figsize=(9, 6), constrained_layout=True)
    merged = effects.merge(spread, on="condition")
    for compound, block in merged.groupby("compound"):
        ax.scatter(block.mean_within_distance, block.euclidean_norm_z, s=120,
                   color=COMPOUND_COLORS[compound], label=compound, alpha=.85, edgecolor="white")
        for _, row in block.iterrows():
            ax.annotate(row.dose.replace("vehicle", "DMSO"), (row.mean_within_distance, row.euclidean_norm_z),
                        xytext=(6, 4), textcoords="offset points", fontsize=8)
    top = float(max(merged.mean_within_distance.max(), merged.euclidean_norm_z.max())) * 1.05
    ax.plot([0, top], [0, top], color="#9F3333", linestyle="--", linewidth=1,
            label="відстань = розкид повторів")
    ax.set(xlabel="Розкид повторів усередині умови (середня євклідова відстань)",
           ylabel="Відстань профілю від DMSO (євклідова норма z)",
           title="Сигнал проти технічного шуму\nНад пунктиром ефект більший за розкид повторів")
    ax.legend(frameon=True)
    ax.grid(alpha=.18)
    save_figure(fig, folder / "signal_vs_noise.png")

    # 2. PCA of all 52 wells.
    fig, ax = plt.subplots(figsize=(10, 7.5), constrained_layout=True)
    for (compound, dose), block in coords.groupby(["compound", "dose"]):
        ax.scatter(block.PC1, block.PC2, s=95, color=COMPOUND_COLORS[compound],
                   marker=DOSE_MARKERS[dose], alpha=.9, edgecolor="white",
                   label=f"{compound} {dose}".replace(" vehicle", ""))
    ax.set(xlabel=f"PC1: {100 * explained[0]:.1f}% дисперсії",
           ylabel=f"PC2: {100 * explained[1]:.1f}% дисперсії",
           title="PCA 52 лунок за 108 відібраними ознаками\n"
                 f"PC1+PC2 передають {100 * explained[:2].sum():.1f}% дисперсії; решта не показана")
    ax.legend(fontsize=8, ncol=2, frameon=True)
    ax.grid(alpha=.18)
    save_figure(fig, folder / "pca_wells.png")

    # 3. Which structures move.
    pivot = structures.assign(group=structures.object + " " + structures.channel)
    table = pivot.pivot(index="group", columns="condition", values="mean_abs_z")[ORDERED_CONDITIONS]
    sizes = pivot.drop_duplicates("group").set_index("group").n_features
    table.index = [f"{group} (n={sizes[group]})" for group in table.index]
    fig, ax = plt.subplots(figsize=(12, 5.5), constrained_layout=True)
    sns.heatmap(table, cmap="rocket_r", ax=ax, annot=True, fmt=".1f", annot_kws={"size": 7},
                cbar_kws={"label": "середнє |z| у групі"})
    ax.set(title="Де саме змінюється морфологія: середнє |z| за об'єктом і каналом\n"
                 "Групи різного розміру, тому середнє, а не сума; n вказано в підписі",
           xlabel="Умова", ylabel="Об'єкт і канал")
    ax.tick_params(axis="x", rotation=55, labelsize=8)
    ax.tick_params(axis="y", labelsize=8)
    save_figure(fig, folder / "structure_heatmap.png")

    # 4. Distances between the condition profiles.
    order = ORDERED_CONDITIONS
    matrix = pd.DataFrame(0.0, index=order, columns=order)
    for _, row in pairs.iterrows():
        matrix.loc[row.condition_1, row.condition_2] = row.between_distance
        matrix.loc[row.condition_2, row.condition_1] = row.between_distance
    fig, ax = plt.subplots(figsize=(9.5, 8), constrained_layout=True)
    sns.heatmap(matrix, cmap="mako_r", ax=ax, square=True,
                cbar_kws={"label": "євклідова відстань між профілями"})
    ax.set(title="Відстані між 13 профілями умов", xlabel="", ylabel="")
    ax.tick_params(axis="x", rotation=60, labelsize=8)
    ax.tick_params(axis="y", labelsize=8)
    save_figure(fig, folder / "condition_distances.png")

    # 5. Dose response with the cell count beside it.
    fig, axes = plt.subplots(1, 2, figsize=(12, 4.8), constrained_layout=True)
    for compound in MAIN_COMPOUNDS:
        block = effects[effects.compound.eq(compound)].set_index("dose").loc[MAIN_DOSES]
        axes[0].plot(range(3), block.effect_rms_z, "o-", color=COMPOUND_COLORS[compound],
                     linewidth=2, label=compound)
        axes[1].plot(range(3), block.mean_cell_count, "o-", color=COMPOUND_COLORS[compound],
                     linewidth=2, label=compound)
    axes[0].set(xticks=range(3), xticklabels=MAIN_DOSES, ylabel="Сила ефекту: RMS z",
                title="Залежність від EC-рівня", xlabel="EC-рівень (не спільна мкМ-доза)")
    axes[1].set(xticks=range(3), xticklabels=MAIN_DOSES, ylabel="Середня кількість клітин",
                title="Кількість клітин на тих самих рівнях", xlabel="EC-рівень (не спільна мкМ-доза)")
    for ax in axes:
        ax.grid(alpha=.18)
        ax.legend(fontsize=9)
    fig.suptitle("Cmpd 3 немонотонна: RMS на EC50 вищий, ніж на EC90", fontsize=12)
    save_figure(fig, folder / "dose_response.png")


def run(root, output):
    verify_originals(root)
    raw = root / "data/raw"
    main, features = read_measurements(raw / MAIN_CSV)
    metadata = decode_plate(main, raw / MAIN_MAP, "main")
    controls = metadata.role.eq("control")
    kept, _ = select_features(main[features], controls)
    z = normalize(main[kept], controls)
    wells = condition_wells(metadata)
    groups = feature_groups(kept)
    profiles = profiles_from(z, wells)

    effects = effect_measures(z, wells, profiles, main[COUNT])
    spread = within_condition_spread(z, wells)
    pairs = separation(profiles, spread)
    doses = dose_response(effects)
    structures = structure_summary(profiles, groups)
    dropout = replicate_dropout(z, wells, profiles)
    diagnostics = well_diagnostics(z, wells, main[COUNT])
    coords, explained, loadings = run_pca(z, metadata)

    folder = output / "main"
    save_csv(effects, folder / "effect_measures.csv", index=False)
    save_csv(spread, folder / "replicate_spread.csv", index=False)
    save_csv(pairs, folder / "condition_separation.csv", index=False)
    save_csv(doses, folder / "dose_response.csv", index=False)
    save_csv(structures, folder / "structure_summary.csv", index=False)
    save_csv(dropout, folder / "replicate_dropout.csv", index=False)
    save_csv(diagnostics, folder / "well_diagnostics.csv", index=False)
    save_csv(coords, folder / "pca_coordinates.csv")
    save_csv(loadings, folder / "pca_loadings.csv")
    sns.set_theme(style="whitegrid", font="DejaVu Sans", font_scale=.95)
    figures(effects, spread, pairs, structures, coords, explained, profiles, folder / "figures")
    # Головний малюнок: читає вже записані профілі, z по лунках і well_diagnostics.csv.
    primary_figure.run(output, output)

    treatment_pairs = pairs[~pairs.condition_1.str.startswith("DMSO") & ~pairs.condition_2.str.startswith("DMSO")]
    same_dose = treatment_pairs[treatment_pairs.same_dose & ~treatment_pairs.same_compound]
    summary = {
        "features_used": len(kept),
        "conditions": len(ORDERED_CONDITIONS),
        "effect_vs_noise": {
            "conditions_above_replicate_spread": sorted(
                effects.loc[effects.euclidean_norm_z >
                            spread.set_index("condition").loc[effects.condition, "mean_within_distance"].to_numpy(),
                            "condition"]),
        },
        "separation": {
            "treatment_pairs": len(treatment_pairs),
            "separated_above_1": int((treatment_pairs.separation_ratio > 1).sum()),
            "different_compounds_same_dose_pairs": len(same_dose),
            "different_compounds_same_dose_separated": int((same_dose.separation_ratio > 1).sum()),
            "weakest_same_dose_pair": same_dose.loc[same_dose.separation_ratio.idxmin(),
                                                    ["condition_1", "condition_2", "separation_ratio"]].to_dict(),
        },
        "dose_response": {row.compound: {"monotonic": bool(row.monotonic_increasing),
                                         "rms": [float(getattr(row, f"rms_{dose}")) for dose in MAIN_DOSES]}
                          for row in doses.itertuples()},
        "replicate_dropout": {
            "nearest_unchanged": int(dropout.nearest_unchanged.sum()),
            "checks": len(dropout),
            # DMSO is reported apart: its profile sits at the origin, so any shift is a
            # huge relative change while staying tiny in absolute terms.
            "max_rms_change_pct_treatments": float(
                dropout.loc[~dropout.condition.str.startswith("DMSO"), "rms_change_pct"].max()),
            "max_rms_change_pct_dmso": float(
                dropout.loc[dropout.condition.str.startswith("DMSO"), "rms_change_pct"].max()),
            "unstable_conditions": sorted(dropout.loc[~dropout.nearest_unchanged, "condition"].unique()),
        },
        "well_heterogeneity": {
            "largest_within_condition_rms_range": diagnostics.loc[
                diagnostics.condition_rms_range_ratio.idxmax(),
                ["condition", "condition_rms_range_ratio"]].to_dict(),
            "wells_above_1_5x_condition_median": diagnostics.loc[
                diagnostics.ratio_to_condition_median > 1.5,
                ["condition", "well", "well_rms_z", "cell_count"]].to_dict("records"),
        },
        "pca_explained_variance": [float(value) for value in explained[:5]],
        "structures": {
            "groups": int(structures.groupby(["object", "channel"]).ngroups),
            "largest_mean_abs_z": structures.loc[structures.mean_abs_z.idxmax(),
                                                 ["condition", "object", "channel", "mean_abs_z"]].to_dict(),
        },
        "limits": [
            "Four wells per condition are technical replicates, not independent biological experiments.",
            "RMS and every distance here depend on the 108 retained features; a different tie-break "
            "inside the correlation filter moves RMS by up to about 20%.",
            "EC levels come from a separate viability assay and are not a shared micromolar dose.",
            "Density-dependent features move with cell loss, so a large distance is not by itself "
            "evidence of a specific mechanism.",
        ],
    }
    (folder / "main_summary.json").write_text(json.dumps(summary, ensure_ascii=False, indent=2), encoding="utf-8")
    verify_originals(root)
    print(json.dumps(summary, ensure_ascii=False, indent=2))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path, default=ROOT / "results")
    args = parser.parse_args()
    run(ROOT, args.output.resolve())


if __name__ == "__main__":
    main()
