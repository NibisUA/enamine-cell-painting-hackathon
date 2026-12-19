"""Позиційні перевірки планшета для розділу 7 docs/main-task-results.md.

Рахує статистику за колонками планшета з уже збережених подіагностик лунок,
z-профілів окремих лунок і карти планшета. Нічого не змінює в аналізі: лише
зводить наявні числа, щоб твердження в документі мали відтворюване джерело.

Ефект ряду тут не перевіряється, і це не прогалина: кожна умова займає рівно
один ряд, тож ряд і доза - одна й та сама змінна, і жоден тест їх не розділить.
Ефект стовпця перевіряється перестановочним тестом, бо стовпці 2-5 повністю
перехрещені з умовою. Тест переніс сюди з exploration/plate_position.py, щоб
він читав закомічені результати замість сирих даних.
"""

from __future__ import annotations

import argparse
import csv
import math
import re
import statistics
import sys

import numpy as np
from collections import defaultdict
from pathlib import Path

WELL = re.compile(r"^([A-Z]+)(\d+)$")


def split_well(well: str) -> tuple[str, int]:
    match = WELL.match(well.strip())
    if match is None:
        raise ValueError(f"не розпізнав лунку: {well!r}")
    return match.group(1), int(match.group(2))


def read_rows(path: Path) -> list[dict[str, str]]:
    with path.open(encoding="utf-8-sig", newline="") as handle:
        return list(csv.DictReader(handle))


def column_stats(diagnostics: list[dict[str, str]]) -> list[dict[str, object]]:
    rms_by_column: dict[int, list[float]] = defaultdict(list)
    cells_by_column: dict[int, list[float]] = defaultdict(list)
    by_condition: dict[str, dict[int, float]] = defaultdict(dict)

    for row in diagnostics:
        _, column = split_well(row["well"])
        rms = float(row["well_rms_z"])
        rms_by_column[column].append(rms)
        cells_by_column[column].append(float(row["cell_count"]))
        by_condition[row["condition"]][column] = rms

    complete = {c: v for c, v in by_condition.items() if len(v) == len(rms_by_column)}
    out: list[dict[str, object]] = []
    for column in sorted(rms_by_column):
        strongest = sum(
            1 for v in complete.values() if v[column] > max(x for k, x in v.items() if k != column)
        )
        weakest = sum(
            1 for v in complete.values() if v[column] < min(x for k, x in v.items() if k != column)
        )
        out.append(
            {
                "column": column,
                "n_wells": len(rms_by_column[column]),
                "mean_well_rms_z": round(statistics.mean(rms_by_column[column]), 4),
                "median_well_rms_z": round(statistics.median(rms_by_column[column]), 4),
                "median_cell_count": round(statistics.median(cells_by_column[column]), 1),
                "conditions_strongest": strongest,
                "conditions_weakest": weakest,
                "n_conditions": len(complete),
            }
        )
    return out


def permutation_columns(wells: list[dict[str, str]], seed: int = 11,
                        draws: int = 2000) -> list[dict[str, object]]:
    """Чи пояснює стовпець планшета залишок після вилучення середнього умови.

    Кожна умова займає всі чотири стовпці, тож мітки стовпців можна переставляти
    всередині умови: це і є нульова гіпотеза «стовпець ні на що не впливає».
    """
    meta = {"well", "compound", "dose", "role", "map_cell", "legend_cell", "source_label"}
    features = [c for c in wells[0] if c not in meta]
    count_feature = "Nuclei Nuclei Count wv1"

    by_condition: dict[tuple[str, str], list[int]] = defaultdict(list)
    for i, row in enumerate(wells):
        by_condition[(row["compound"], row["dose"])].append(i)
    groups = [sorted(idx, key=lambda i: split_well(wells[i]["well"])[1])
              for _, idx in sorted(by_condition.items())]
    width = len(groups[0])
    if any(len(g) != width for g in groups):
        raise ValueError("умови займають різну кількість стовпців; тест не застосовний")

    z = np.array([[float(row[f]) for f in features] for row in wells], dtype=float)
    residual = np.empty_like(z)
    for g in groups:
        residual[g] = z[g] - z[g].mean(axis=0)

    def explained(assignment: np.ndarray, data: np.ndarray) -> float:
        sums = np.zeros((width, data.shape[1]))
        for g, order in zip(groups, assignment):
            np.add.at(sums, order, data[g])
        return float((sums ** 2).sum() / len(groups))

    identity = np.tile(np.arange(width), (len(groups), 1))
    rng = np.random.default_rng(seed)
    out: list[dict[str, object]] = []
    for label, data in [("morphology", residual),
                        ("cell_count", residual[:, [features.index(count_feature)]])]:
        total = float((data ** 2).sum())
        if total == 0.0:
            # Жодної варіації всередині умов: пояснювати нічого, тест беззмістовний.
            out.append({"measure": label, "n_features": data.shape[1], "explained_pct": 0.0,
                        "null_median_pct": 0.0, "p_value": 1.0, "draws": draws, "seed": seed})
            continue
        observed = explained(identity, data)
        null = np.array([
            explained(rng.permuted(identity, axis=1), data) for _ in range(draws)
        ])
        out.append({
            "measure": label,
            "n_features": data.shape[1],
            "explained_pct": round(100 * observed / total, 3),
            "null_median_pct": round(100 * float(np.median(null)) / total, 3),
            "p_value": round((int((null >= observed).sum()) + 1) / (draws + 1), 4),
            "draws": draws,
            "seed": seed,
        })

    sd = math.sqrt(float((residual ** 2).sum()) / residual.size)
    per_column = len(wells) // width
    out.append({
        "measure": "sensitivity",
        "n_features": len(features),
        "explained_pct": round(sd, 4),
        "null_median_pct": round(sd / math.sqrt(per_column), 4),
        "p_value": round(2 * sd / math.sqrt(per_column), 4),
        "draws": per_column,
        "seed": seed,
    })
    return out


def layout(plate_map: list[dict[str, str]]) -> list[dict[str, object]]:
    rows_seen: dict[tuple[str, str], set[str]] = defaultdict(set)
    wells: dict[tuple[str, str], list[str]] = defaultdict(list)
    for row in plate_map:
        letter, _ = split_well(row["well"])
        key = (row["compound"], row["dose"])
        rows_seen[key].add(letter)
        wells[key].append(row["well"])
    out: list[dict[str, object]] = []
    for (compound, dose), letters in sorted(rows_seen.items()):
        out.append(
            {
                "compound": compound,
                "dose": dose,
                "plate_rows": "|".join(sorted(letters)),
                "n_plate_rows": len(letters),
                "wells": "|".join(sorted(wells[(compound, dose)], key=split_well)),
            }
        )
    return out


def write_csv(path: Path, rows: list[dict[str, object]]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(rows[0].keys()))
        writer.writeheader()
        writer.writerows(rows)


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path, default=Path("results/main"))
    parser.add_argument("--diagnostics", type=Path, default=Path("results/main/well_diagnostics.csv"))
    parser.add_argument("--plate-map", type=Path, default=Path("data/metadata/plate_map.csv"))
    parser.add_argument("--wells", type=Path,
                        default=Path("results/warmup/normalized_wells.csv"))
    args = parser.parse_args()

    # Консоль Windows за замовчуванням cp1252 і падає на кирилиці у виводі.
    if hasattr(sys.stdout, "reconfigure"):
        sys.stdout.reconfigure(encoding="utf-8", errors="replace")

    diagnostics = read_rows(args.diagnostics)
    plate_map = read_rows(args.plate_map)

    cols = column_stats(diagnostics)
    rowmap = layout(plate_map)
    permutation = permutation_columns(read_rows(args.wells))

    write_csv(args.output / "position_columns.csv", cols)
    write_csv(args.output / "position_layout.csv", rowmap)
    write_csv(args.output / "position_permutation.csv", permutation)

    one_row = sum(1 for r in rowmap if r["n_plate_rows"] == 1)
    print(f"Умов, що займають рівно один ряд планшета: {one_row} із {len(rowmap)}")
    for row in cols:
        print(
            f"  колонка {row['column']}: медіана RMS={row['median_well_rms_z']:>7} "
            f"медіана клітин={row['median_cell_count']:>7} "
            f"найсильніша у {row['conditions_strongest']}/{row['n_conditions']} умов, "
            f"найслабша у {row['conditions_weakest']}/{row['n_conditions']}"
        )
    for row in permutation:
        if row["measure"] == "sensitivity":
            print(f"  чутливість: SD залишку {row['explained_pct']} z, "
                  f"SE по стовпцю {row['null_median_pct']} z, "
                  f"виявили б лише зсув більший за ~{row['p_value']} z")
        else:
            print(f"  {row['measure']}: стовпцем пояснено {row['explained_pct']}%, "
                  f"випадково {row['null_median_pct']}%, p = {row['p_value']}")


if __name__ == "__main__":
    main()
