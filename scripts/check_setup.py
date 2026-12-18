"""Check dependencies and the slide-derived plate map; no assay analysis."""

import csv
import importlib
import sys
from collections import Counter
from pathlib import Path


def main():
    root = Path(__file__).resolve().parents[1]
    if sys.version_info < (3, 11):
        raise SystemExit("Python 3.11+ is required.")

    for name in ("numpy", "pandas", "matplotlib", "seaborn", "openpyxl"):
        try:
            module = importlib.import_module(name)
        except ImportError as error:
            raise SystemExit(f"Cannot import {name}. Run uv sync --locked.") from error
        print(f"OK dependency: {name} {module.__version__}")

    with (root / "data/metadata/plate_map.csv").open(encoding="utf-8", newline="") as stream:
        reader = csv.DictReader(stream)
        if reader.fieldnames != ["well", "compound", "dose", "replicate", "role"]:
            raise SystemExit("Unexpected plate map columns.")
        rows = list(reader)

    # Slide 12: K is empty; Cmpd 2 EC20 is in row O.
    design = {
        "B": ("DMSO", "vehicle"),
        "C": ("Piperine", "EC90"), "D": ("Piperine", "EC50"), "E": ("Piperine", "EC20"),
        "F": ("Cmpd 1", "EC90"), "G": ("Cmpd 1", "EC50"), "H": ("Cmpd 1", "EC20"),
        "I": ("Cmpd 2", "EC90"), "J": ("Cmpd 2", "EC50"), "O": ("Cmpd 2", "EC20"),
        "L": ("Cmpd 3", "EC90"), "M": ("Cmpd 3", "EC50"), "N": ("Cmpd 3", "EC20"),
    }
    expected_wells = {f"{row}{column}" for row in design for column in range(2, 6)}
    actual_wells = [row["well"] for row in rows]
    if len(rows) != 52 or len(set(actual_wells)) != 52 or set(actual_wells) != expected_wells:
        raise SystemExit("Expected exactly 52 unique slide-defined wells.")

    for row in rows:
        well = row["well"]
        compound, dose = design[well[0]]
        expected_role = "control" if well[0] == "B" else "treatment"
        if (row["compound"], row["dose"], row["role"], row["replicate"]) != (
            compound, dose, expected_role, str(int(well[1:]) - 1)
        ):
            raise SystemExit(f"Metadata mismatch at well {well}.")

    conditions = Counter((row["compound"], row["dose"]) for row in rows)
    if len(conditions) != 13 or set(conditions.values()) != {4}:
        raise SystemExit("Expected 13 conditions with four replicates each.")
    print("OK metadata: 52 wells, 13 conditions, 4 technical replicates each.")
    print("Preparation only: experimental data and warm-up results are not checked.")


if __name__ == "__main__":
    main()
