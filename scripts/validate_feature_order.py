"""Regenerate results/validation/feature_order_sensitivity.csv.

The third mandatory filter drops one feature of every strongly correlated
pair, and which one it drops depends on the order the columns arrive in.
This script runs the whole warm-up twice - once in the supplied column
order, once reversed - and reports how far the per-condition numbers move.

It answers one question: do the conclusions survive that arbitrary choice?
The r >= 0.8 flags are the part the task actually asks for, so they are
reported per condition rather than only as a summary.

Run from the repository root:
    python scripts/validate_feature_order.py
"""

import argparse
import sys
from pathlib import Path

import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))

from analysis.warmup import (  # noqa: E402
    MAIN_CSV, MAIN_MAP, decode_plate, normalize, read_measurements,
    require, save_csv, select_features, summarize_main,
)

ROOT = Path(__file__).resolve().parents[1]


def summary_for(main, metadata, features, controls):
    kept, _ = select_features(main[features], controls)
    z = normalize(main[kept], controls)
    summary, _, _ = summarize_main(main, metadata, z)
    return kept, summary.set_index("condition")


def build(root):
    raw = root / "data/raw"
    main, features = read_measurements(raw / MAIN_CSV)
    metadata = decode_plate(main, raw / MAIN_MAP, "main")
    controls = metadata.role.eq("control")

    baseline_kept, baseline = summary_for(main, metadata, features, controls)
    reversed_kept, reverse = summary_for(main, metadata, list(reversed(features)), controls)
    require(list(baseline.index) == list(reverse.index), "Condition order must match between runs")

    table = pd.DataFrame({
        "rms_baseline": baseline.effect_rms_z,
        "rms_reversed": reverse.effect_rms_z,
        "r_baseline": baseline.median_pearson_r,
        "r_reversed": reverse.median_pearson_r,
        "flag_baseline": baseline.reproducible_signal,
        "flag_reversed": reverse.reproducible_signal,
    })
    table.insert(2, "rms_change_pct", 100 * (table.rms_reversed - table.rms_baseline) / table.rms_baseline)
    table = table[["rms_baseline", "rms_reversed", "rms_change_pct",
                   "r_baseline", "r_reversed", "flag_baseline", "flag_reversed"]]
    table.index.name = "condition"
    overlap = len(set(baseline_kept) & set(reversed_kept))
    return table, baseline_kept, reversed_kept, overlap


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path, default=ROOT / "results")
    args = parser.parse_args()
    table, baseline_kept, reversed_kept, overlap = build(ROOT)
    save_csv(table, args.output / "validation/feature_order_sensitivity.csv")

    changed = table.flag_baseline.ne(table.flag_reversed)
    print(f"Features kept: {len(baseline_kept)} baseline, {len(reversed_kept)} reversed, "
          f"{overlap} shared ({100 * overlap / len(baseline_kept):.2f}%)")
    print(f"Largest RMS change: {table.rms_change_pct.abs().max():.3f}% "
          f"on {table.rms_change_pct.abs().idxmax()}")
    print(f"Conditions whose r >= 0.8 flag changes: {int(changed.sum())}")
    print(f"Written to {args.output / 'validation/feature_order_sensitivity.csv'}")


if __name__ == "__main__":
    main()
