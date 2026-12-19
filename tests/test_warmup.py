"""Small analytical fixtures; no fabricated measurements enter results/."""

import itertools
import math
import statistics
import tempfile
import unittest
from pathlib import Path

import numpy as np
import pandas as pd

from analysis.warmup import COUNT, normalize, profile_statistics, read_measurements, select_features


class WarmupTests(unittest.TestCase):
    def test_filter_stages_and_negative_correlation(self):
        base = np.array([1, 2, 4, 8, 3, 5, 7, 9], dtype=float)
        values = pd.DataFrame({
            "first": base,
            "negative_duplicate": 20 - base,
            "constant": np.repeat(7., 8),
            "constant_in_control": [3., 3, 3, 3, 1, 2, 3, 4],
            "low_cv": [10000., 10000.1, 10000.2, 10000.3, 11000, 12000, 13000, 14000],
            "other": [3., 8, 2, 5, 9, 1, 6, 4],
        })
        kept, audit = select_features(values, [True] * 4 + [False] * 4)
        self.assertEqual(kept, ["first", "other"])
        self.assertEqual(audit.loc["constant", "status"], "zero_variance")
        self.assertEqual(audit.loc["constant_in_control", "status"], "low_control_cv")
        self.assertEqual(audit.loc["low_cv", "status"], "low_control_cv")
        self.assertEqual(audit.loc["negative_duplicate", "correlated_with"], "first")
        self.assertAlmostEqual(audit.loc["negative_duplicate", "correlation"], -1.)

    def test_normalization_uses_only_controls_and_sample_sd(self):
        values = pd.DataFrame({"x": [1., 2, 3, 4, 10]})
        z = normalize(values, [True, True, True, True, False])
        self.assertAlmostEqual(z.iloc[:4, 0].mean(), 0.)
        self.assertAlmostEqual(z.iloc[:4, 0].std(ddof=1), 1.)
        self.assertAlmostEqual(z.iloc[4, 0], 7.5 / math.sqrt(5 / 3))

    def test_median_profile_rms_and_six_pairs(self):
        values = np.array([[1., 2, 5], [3., 0, 1], [5., 4, 3], [7., 6, 7]])
        profile, effect, reproducibility, pairs = profile_statistics(values)
        np.testing.assert_array_equal(profile, [4., 3, 4])
        self.assertAlmostEqual(effect, math.sqrt(41 / 3))
        expected = [statistics.correlation(values[i], values[j])
                    for i, j in itertools.combinations(range(4), 2)]
        self.assertEqual(len(pairs), 6)
        self.assertAlmostEqual(reproducibility, statistics.median(expected))

    def test_undefined_correlation_stays_undefined(self):
        _, _, r, _ = profile_statistics([[1., 1, 1], [1., 2, 3], [2., 3, 1], [3., 1, 2]])
        self.assertTrue(math.isnan(r))

    def test_missing_measurements_are_not_imputed(self):
        values = pd.DataFrame({"a": [1., 2, np.nan, 4], "b": [2., 4, 1, 3]})
        with self.assertRaisesRegex(ValueError, "Non-finite"):
            select_features(values, [True, True, False, False])

    def test_zero_control_mean_requires_a_decision(self):
        values = pd.DataFrame({"a": [-1., 1, 2, 3], "b": [1., 2, 4, 8]})
        with self.assertRaisesRegex(ValueError, "zero control mean"):
            select_features(values, [True, True, False, False])

    def test_duplicate_wells_are_rejected(self):
        frame = pd.DataFrame({"Row": ["B", "B"], "Column": [2, 2], "WELL LABEL": ["B - 2", "B - 2"],
                              "Z": [1, 1], "T": [1, 1], "Plate ID": ["fixture", "fixture"], COUNT: [1., 2]})
        with tempfile.TemporaryDirectory() as directory:
            path = Path(directory) / "fixture.csv"
            frame.to_csv(path, index=False)
            with self.assertRaisesRegex(ValueError, "Duplicate wells"):
                read_measurements(path)


if __name__ == "__main__":
    unittest.main()
