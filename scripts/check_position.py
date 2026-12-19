"""Позиційні перевірки планшета для розділу 7 docs/main-task-results.md.

Рахує статистику за колонками планшета з уже збережених подіагностик лунок
і карти планшета. Нічого не змінює в аналізі: лише зводить наявні числа,
щоб твердження в документі мали відтворюване джерело.
"""

from __future__ import annotations

import argparse
import csv
import re
import statistics
import sys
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
    args = parser.parse_args()

    # Консоль Windows за замовчуванням cp1252 і падає на кирилиці у виводі.
    if hasattr(sys.stdout, "reconfigure"):
        sys.stdout.reconfigure(encoding="utf-8", errors="replace")

    diagnostics = read_rows(args.diagnostics)
    plate_map = read_rows(args.plate_map)

    cols = column_stats(diagnostics)
    rowmap = layout(plate_map)

    write_csv(args.output / "position_columns.csv", cols)
    write_csv(args.output / "position_layout.csv", rowmap)

    one_row = sum(1 for r in rowmap if r["n_plate_rows"] == 1)
    print(f"Умов, що займають рівно один ряд планшета: {one_row} із {len(rowmap)}")
    for row in cols:
        print(
            f"  колонка {row['column']}: медіана RMS={row['median_well_rms_z']:>7} "
            f"медіана клітин={row['median_cell_count']:>7} "
            f"найсильніша у {row['conditions_strongest']}/{row['n_conditions']} умов, "
            f"найслабша у {row['conditions_weakest']}/{row['n_conditions']}"
        )


if __name__ == "__main__":
    main()
