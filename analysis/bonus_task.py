"""Бонус (слайд 19): технічний шар для вибору класу механізму, без самого вибору.

MDA-MB-231, 19 ознак, сполука X на EC80/EC50/EC20 по 3 повтори, 11 лунок DMSO.
Критерій warm-up (кроки 5-6, r >= 0.8) сюди **не застосовується**: так прямо сказано
в офіційному PDF, с. 6. Ознак лише 19, і ефект може сидіти в кількох із них, тому
відбір за кореляцією тут відкинув би саме те, що треба побачити.

Читає лише закомічені результати (`results/bonus/`), сирих даних не торкається.

Що рахує:
  * склад панелі - які канали є, які ознаки дублюють одна одну;
  * зчепленість кожної ознаки з кількістю клітин (ТЗ вимагає її врахувати);
  * узгодженість напрямку між 3 повторами - статистики на трьох повторах немає,
    є тільки відтворюваність знаку;
  * дозову залежність кожної ознаки окремо;
  * зведену таблицю фенотипу й порожній каркас для відхилення класів A-E.

Вибір класу й біологічне тлумачення цей модуль не робить і робити не повинен.
"""
from __future__ import annotations

import argparse
import re
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

from analysis.warmup import save_csv, save_figure

META = {"well", "compound", "dose", "role", "map_cell", "legend_cell", "source_label"}
DOSES = ["EC20", "EC50", "EC80"]
COMPOUND = "X"
COUNT_FEATURE = "Nuclei Nuclei Count wv1"
CLASSES = ["A", "B", "C", "D", "E"]

# Пороги нижче - рішення команди, а не вимога ТЗ; вони названі тут, щоб їх було видно.
DUPLICATE_R = 0.95   # вище цього ознака переказує кількість клітин іншими словами
COUPLED_R = 0.70     # між порогами - зчеплена, нижче - рухається незалежно
NOTABLE_Z = 2.0      # помітний зсув, той самий поріг, що в основному завданні


def load(results: Path) -> dict[str, object]:
    """Лунки, профілі та список ознак бонуса із закомічених результатів."""
    folder = results / "bonus"
    wells = pd.read_csv(folder / "normalized_wells.csv")
    profiles = pd.read_csv(folder / "profiles.csv").set_index("condition")
    features = [c for c in wells.columns if c not in META]
    if len(features) != 19:
        raise ValueError(f"бонус має містити 19 ознак, а не {len(features)}")
    missing = [f for f in features if f not in profiles.columns]
    if missing:
        raise ValueError(f"ознаки є в лунках, але не в профілях: {missing}")
    for dose in DOSES:
        n = int(wells.dose.eq(dose).sum())
        if n != 3:
            raise ValueError(f"{dose}: очікувалося 3 повтори, а не {n}")
    return {"wells": wells, "profiles": profiles, "features": features}


def parse_feature(feature: str) -> tuple[str, str, str]:
    """Об'єкт, міра і канал. Назви об'єктів тут свої, не такі, як в основному завданні."""
    channel = feature.rsplit(" ", 1)[1]
    if not re.fullmatch(r"wv[1-5]", channel):
        raise ValueError(f"немає каналу wvN у назві ознаки: {feature}")
    body = feature[: -len(channel) - 1]
    match = re.match(r"^(Nuclei|Cells|Organelles(?: \d)?)\s+(.*)$", body)
    if not match:
        raise ValueError(f"не розпізнано об'єкт у назві ознаки: {feature}")
    return match.group(1), match.group(2), channel


def panel_inventory(data: dict[str, object]) -> pd.DataFrame:
    """Склад панелі: об'єкт, канал, міра і те, чи ознака дублює іншу колонку."""
    wells, features = data["wells"], data["features"]
    rows = []
    for i, feature in enumerate(features):
        obj, measure, channel = parse_feature(feature)
        same = next((other for other in features[:i]
                     if np.allclose(wells[feature], wells[other])), "")
        rows.append({"feature": feature, "object": obj, "measure": measure,
                     "channel": channel, "duplicate_of": same})
    return pd.DataFrame(rows)


def count_coupling(data: dict[str, object]) -> pd.DataFrame:
    """Наскільки кожна ознака є переказом кількості клітин.

    ТЗ вимагає врахувати кількість клітин. Класифікуємо за кореляцією **лише по
    11 лунках DMSO**, а не по всіх 20. Причина: у лунках з препаратом і кількість
    клітин, і сама ознака реагують на дозу, тому кореляція по всіх лунках міряє
    спільну реакцію на дозу, а не технічну зчепленість із густиною. На реальних
    даних ці дві міри розходяться аж до зміни знака (`Nuclei Area wv1`: -0.47 по
    всіх лунках проти +0.71 по самих DMSO), тож вибір міри тут не косметичний.

    Кореляцію по всіх лунках теж зберігаємо: їхня розбіжність сама по собі показова.
    Важливо: 11 точок дають дуже широку невизначеність r, тому пороги нижче -
    грубе сортування, а не висновок.
    """
    wells, features = data["wells"], data["features"]
    control = wells[wells.role.eq("control")] if "role" in wells.columns \
        else wells[wells.compound.eq("DMSO")]
    if len(control) < 3:
        raise ValueError(f"замало контрольних лунок для кореляції: {len(control)}")
    count_all = wells[COUNT_FEATURE].to_numpy(dtype=float)
    count_ctrl = control[COUNT_FEATURE].to_numpy(dtype=float)
    rows = []
    for feature in features:
        if feature == COUNT_FEATURE:
            r_all = r_ctrl = 1.0
        else:
            r_all = float(np.corrcoef(wells[feature].to_numpy(dtype=float), count_all)[0, 1])
            r_ctrl = float(np.corrcoef(control[feature].to_numpy(dtype=float), count_ctrl)[0, 1])
        magnitude = abs(r_ctrl)
        if magnitude >= DUPLICATE_R:
            kind = "лічильник або його проксі"
        elif magnitude >= COUPLED_R:
            kind = "зчеплена з густиною клітин"
        else:
            kind = "рухається незалежно"
        rows.append({"feature": feature, "r_in_dmso": r_ctrl, "r_all_wells": r_all,
                     "abs_r": magnitude, "coupling": kind,
                     # Розбіжність міри означає, що ознака й лічильник разом реагують
                     # на дозу, хоч у спокої не зчеплені (або навпаки).
                     "measures_disagree": bool(np.sign(r_ctrl) != np.sign(r_all)
                                               or abs(abs(r_ctrl) - abs(r_all)) > 0.3)})
    return pd.DataFrame(rows)


def replicate_reliability(data: dict[str, object]) -> pd.DataFrame:
    """Чи повторюється напрямок зсуву між трьома лунками однієї дози.

    На трьох повторах статистики не буває, тому тут не p-значення, а відтворюваність:
    скільки з трьох лунок зсунулися в той самий бік, що й медіана умови.
    """
    wells, profiles, features = data["wells"], data["profiles"], data["features"]
    rows = []
    for dose in DOSES:
        block = wells[wells.dose.eq(dose)]
        condition = f"{COMPOUND} | {dose}"
        for feature in features:
            values = block[feature].to_numpy(dtype=float)
            median = float(profiles.loc[condition, feature])
            same = int((np.sign(values) == np.sign(median)).sum()) if median else 0
            rows.append({"feature": feature, "dose": dose, "median_z": median,
                         "wells": " ".join(f"{v:.2f}" for v in values),
                         "n_same_sign": same, "spread_z": float(values.max() - values.min()),
                         "direction_reproduced": same == len(values)})
    return pd.DataFrame(rows)


def dose_profile(data: dict[str, object]) -> pd.DataFrame:
    """Ряд EC20 -> EC50 -> EC80 для кожної ознаки окремо, з прапорцем монотонності."""
    profiles, features = data["profiles"], data["features"]
    rows = []
    for feature in features:
        series = [float(profiles.loc[f"{COMPOUND} | {dose}", feature]) for dose in DOSES]
        top = series[-1]
        rows.append({
            "feature": feature,
            **{f"z_{dose}": value for dose, value in zip(DOSES, series)},
            "monotonic": bool(series[0] <= series[1] <= series[2]
                              or series[0] >= series[1] >= series[2]),
            "direction_EC80": "вище DMSO" if top > 0 else ("нижче DMSO" if top < 0 else "без зсуву"),
            "abs_z_EC80": abs(top),
            "notable_EC80": abs(top) >= NOTABLE_Z,
            # Ознака може бути помітною на нижчій дозі й осісти на EC80; ховати це не можна.
            "max_abs_z_any_dose": max(abs(v) for v in series),
            "peak_dose": DOSES[max(range(3), key=lambda i: abs(series[i]))],
        })
    return pd.DataFrame(rows)


def phenotype(inventory: pd.DataFrame, coupling: pd.DataFrame, doses: pd.DataFrame,
              reliability: pd.DataFrame) -> pd.DataFrame:
    """Один рядок на ознаку: напрямок, величина і чим цей напрямок підкріплений.

    `verdict` зводить три незалежні умови: повтори дають той самий знак, зсув
    помітний (|z| >= 2) і ознака не є переказом кількості клітин. Це опис доказовості
    напрямку, а не твердження про механізм.
    """
    ec80 = reliability[reliability.dose.eq("EC80")][
        ["feature", "n_same_sign", "spread_z", "direction_reproduced", "wells"]]
    table = (inventory.merge(coupling, on="feature")
                      .merge(doses, on="feature")
                      .merge(ec80, on="feature"))
    def verdict(row):
        if row.duplicate_of:
            return f"дублікат колонки {row.duplicate_of}"
        # Сам лічильник - окреме спостереження: ТЗ прямо вимагає врахувати кількість
        # клітин. Надлишкові тут його проксі, а не він.
        if row.feature != COUNT_FEATURE and row.coupling == "лічильник або його проксі":
            return "надлишкова: переказує кількість клітин"
        if not row.notable_EC80:
            if row.max_abs_z_any_dose >= NOTABLE_Z:
                return f"помітна лише на {row.peak_dose}, на EC80 осідає"
            return "зсув у межах шуму"
        if not row.direction_reproduced:
            return "напрямок не відтворився в 3 лунках"
        if row.feature == COUNT_FEATURE:
            return "надійний напрямок: кількість клітин"
        if row.coupling == "зчеплена з густиною клітин":
            return "надійний напрямок, але зчеплений з густиною клітин"
        if not row.monotonic:
            return "надійний напрямок, але ряд немонотонний"
        return "надійний напрямок"
    table["verdict"] = table.apply(verdict, axis=1)
    table["usable_for_elimination"] = table.verdict.str.startswith("надійний")
    return table.sort_values("abs_z_EC80", ascending=False).reset_index(drop=True)


def elimination_template(table: pd.DataFrame) -> pd.DataFrame:
    """Порожній каркас: спостереження в рядках, класи A-E у стовпцях.

    ТЗ вимагає відкидати механізми за конкретними суперечностями, тому в каркасі
    є окрема колонка, куди вписують саме ту ознаку, що суперечить класу. Жодної
    біології тут не заповнено: це робота команди.
    """
    rows = []
    for i, row in enumerate(table[table.usable_for_elimination].itertuples(), start=1):
        rows.append({
            "observation": f"O{i}",
            "feature": row.feature,
            "object": row.object,
            "channel": row.channel,
            "direction_EC80": row.direction_EC80,
            "median_z_EC80": round(row.z_EC80, 2),
            "basis": f"3/3 лунки того ж знаку; ряд {'монотонний' if row.monotonic else 'немонотонний'}; "
                     f"зчепленість із густиною в DMSO r={row.r_in_dmso:.2f}"
                     + ("; УВАГА: зчеплена з густиною" if row.coupling == "зчеплена з густиною клітин" else ""),
            **{klass: "" for klass in CLASSES},
            "contradicting_feature": "",
            "source": "",
        })
    note = {"observation": "ЯК ЗАПОВНЮВАТИ", "feature": "", "object": "", "channel": "",
            "direction_EC80": "", "median_z_EC80": "",
            "basis": "у кожну клітинку A-E: + узгоджується, - суперечить, ? немає даних; "
                     "для кожного відхиленого класу назвати ознаку в contradicting_feature "
                     "і джерело в source",
            **{klass: "" for klass in CLASSES}, "contradicting_feature": "", "source": ""}
    return pd.DataFrame([note] + rows)


def figure(table: pd.DataFrame, reliability: pd.DataFrame, path: Path) -> None:
    """Усі 19 ознак на одній шкалі: величина на EC80, дозовий ряд і зчепленість."""
    colors = {"лічильник або його проксі": "#6B6B6B",
              "зчеплена з густиною клітин": "#E69F00",
              "рухається незалежно": "#0072B2"}
    order = table.sort_values("z_EC80")
    y = np.arange(len(order))
    fig, (ax, ax2) = plt.subplots(1, 2, figsize=(14, 7.5), width_ratios=[2.4, 1],
                                  constrained_layout=True)

    ax.barh(y, order.z_EC80, color=[colors[c] for c in order.coupling], height=.68,
            edgecolor="white")
    for i, row in enumerate(order.itertuples()):
        block = reliability[reliability.feature.eq(row.feature) & reliability.dose.eq("EC80")]
        wells = [float(v) for v in block.wells.iloc[0].split()]
        ax.scatter(wells, [i] * len(wells), s=16, color="#222222", zorder=3, alpha=.75)
        if row.duplicate_of:
            ax.annotate("дублікат", (row.z_EC80, i), xytext=(6 if row.z_EC80 >= 0 else -6, 0),
                        textcoords="offset points", fontsize=7, va="center",
                        ha="left" if row.z_EC80 >= 0 else "right", color="#555555")
    ax.axvline(0, color="#888888", linewidth=.8)
    for edge in (-NOTABLE_Z, NOTABLE_Z):
        ax.axvline(edge, color="#AAAAAA", linewidth=.8, linestyle="--")
    ax.set(yticks=y, yticklabels=order.feature, xlabel="z відносно DMSO на EC80",
           title="Бонус: усі 19 ознак на EC80\nКрапки - три окремі лунки; пунктир - |z| = 2")
    ax.tick_params(axis="y", labelsize=8)
    ax.grid(axis="x", alpha=.18)
    # У легенду йдуть лише ті класи, що справді трапилися: порожній рядок вводив би в оману.
    present = [k for k in colors if (order.coupling == k).any()]
    handles = [plt.Rectangle((0, 0), 1, 1, color=colors[k]) for k in present]
    ax.legend(handles, present, fontsize=8, loc="lower right", frameon=True,
              title="зв'язок із густиною клітин (r у лунках DMSO)", title_fontsize=8)

    for row in order.itertuples():
        series = [row.z_EC20, row.z_EC50, row.z_EC80]
        ax2.plot(range(3), series, marker="o", markersize=3.5, linewidth=1.2,
                 color=colors[row.coupling], alpha=.85 if row.usable_for_elimination else .3,
                 linestyle="-" if row.monotonic else ":")
    ax2.axhline(0, color="#888888", linewidth=.8)
    ax2.set(xticks=range(3), xticklabels=DOSES, ylabel="z відносно DMSO",
            xlabel="рівень EC (не спільна мкМ-доза)",
            title="Дозовий ряд кожної ознаки\nсуцільна - монотонна, пунктир - ні;\nбліді не йдуть у відхилення класів")
    ax2.grid(alpha=.18)
    save_figure(fig, path)


def run(results: Path, output: Path) -> dict[str, object]:
    """Порахувати все й записати в <output>/bonus/."""
    data = load(results)
    inventory = panel_inventory(data)
    coupling = count_coupling(data)
    reliability = replicate_reliability(data)
    doses = dose_profile(data)
    table = phenotype(inventory, coupling, doses, reliability)
    template = elimination_template(table)

    folder = output / "bonus"
    save_csv(inventory, folder / "panel_inventory.csv", index=False)
    save_csv(coupling, folder / "count_coupling.csv", index=False)
    save_csv(reliability, folder / "replicate_reliability.csv", index=False)
    save_csv(doses, folder / "dose_profile.csv", index=False)
    save_csv(table, folder / "phenotype.csv", index=False)
    save_csv(template, folder / "class_elimination_template.csv", index=False)
    figure(table, reliability, folder / "figures" / "bonus_features.png")
    return {"features": len(data["features"]),
            "unique": int((inventory.duplicate_of == "").sum()),
            "count_like": int((coupling.coupling == "лічильник або його проксі").sum()),
            "usable": int(table.usable_for_elimination.sum()),
            "folder": folder}


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--results", type=Path, default=Path("results"))
    parser.add_argument("--output", type=Path, default=Path("results"))
    args = parser.parse_args()
    out = run(args.results, args.output)
    print(f"ознак у панелі: {out['features']}, унікальних вимірювань: {out['unique']}")
    print(f"ознак, що переказують кількість клітин: {out['count_like']}")
    print(f"спостережень, придатних для відхилення класів: {out['usable']}")
    print(f"записано в {out['folder']}")


if __name__ == "__main__":
    main()
