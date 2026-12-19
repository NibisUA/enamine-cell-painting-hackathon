"""Small analytical fixtures; no fabricated measurements enter results/."""

import itertools
import contextlib
import hashlib
import io
import math
import shutil
import statistics
import tempfile
import unittest
from pathlib import Path
from unittest.mock import patch

import numpy as np
import pandas as pd

from analysis.warmup import COUNT, MAIN_CSV, MAIN_MAP, BONUS_CSV, BONUS_MAP, normalize, profile_statistics, read_measurements, run, select_features


class WarmupTests(unittest.TestCase):
    @unittest.skipUnless(all((Path(__file__).resolve().parents[1] / "data/raw" / name).is_file()
                             for name in [MAIN_CSV, MAIN_MAP, BONUS_CSV, BONUS_MAP]),
                         "Download the four provided inputs to check pipeline isolation")
    def test_custom_output_preserves_inputs_and_groups_doses(self):
        source = Path(__file__).resolve().parents[1]
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory)
            for name in [f"data/raw/{name}" for name in [MAIN_CSV, MAIN_MAP, BONUS_CSV, BONUS_MAP]] + [
                "data/metadata/plate_map.csv", "data/metadata/source_manifest.json",
            ]:
                target = root / name
                target.parent.mkdir(parents=True, exist_ok=True)
                shutil.copyfile(source / name, target)
            # Old --output behavior overwrote these existing files outside the output.
            for name in ["main_plate_map_verified.csv", "bonus_plate_map_verified.csv"]:
                (root / "data/metadata" / name).write_bytes(b"preserve existing metadata\n")
            (root / "results").mkdir()
            (root / "results/sentinel.txt").write_text("preserve existing results", encoding="utf-8")

            def fingerprint():
                return {p.relative_to(root).as_posix(): (hashlib.sha256(p.read_bytes()).hexdigest(), p.stat().st_mtime_ns)
                        for folder in [root / "data", root / "results"] for p in folder.rglob("*") if p.is_file()}

            before = fingerprint()
            output = root / "review-output"
            with patch("analysis.warmup.main_figures"), patch("analysis.warmup.bonus_outputs"), contextlib.redirect_stdout(io.StringIO()):
                run(root, output)
            self.assertEqual(before, fingerprint())
            for name, count in [("main_plate_map_verified.csv", 52), ("bonus_plate_map_verified.csv", 85)]:
                self.assertEqual(len(pd.read_csv(output / "metadata" / name)), count)
            expected = ["DMSO | vehicle", "Piperine | EC20", "Piperine | EC50", "Piperine | EC90",
                        "Cmpd 1 | EC20", "Cmpd 1 | EC50", "Cmpd 1 | EC90", "Cmpd 2 | EC20",
                        "Cmpd 2 | EC50", "Cmpd 2 | EC90", "Cmpd 3 | EC20", "Cmpd 3 | EC50", "Cmpd 3 | EC90"]
            summary = pd.read_csv(output / "warmup/summary.csv")
            profiles = pd.read_csv(output / "warmup/profiles.csv")
            pairs = pd.read_csv(output / "warmup/replicate_correlations.csv")
            self.assertEqual(summary.condition.tolist(), expected)
            self.assertEqual(profiles.condition.tolist(), expected)
            self.assertEqual(pairs.condition.drop_duplicates().tolist(), expected)
            self.assertEqual(len(pairs), 78)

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

    def test_column_order_decides_which_of_a_correlated_pair_survives(self):
        """The premise behind scripts/validate_feature_order.py.

        The third filter keeps whichever feature of a strongly correlated
        pair it meets first, so the retained list depends on input order.
        The count is stable; the membership is not.
        """
        base = np.array([1., 2, 4, 8, 3, 5, 7, 9])
        values = pd.DataFrame({
            "early": base,
            "late": base + 0.01 * np.array([1., -1, 1, -1, 1, -1, 1, -1]),
            "independent": [3., 8, 2, 5, 9, 1, 6, 4],
        })
        controls = [True] * 4 + [False] * 4
        forward, _ = select_features(values, controls)
        backward, _ = select_features(values[values.columns[::-1]], controls)
        self.assertEqual(len(forward), len(backward))
        self.assertIn("early", forward)
        self.assertNotIn("late", forward)
        self.assertIn("late", backward)
        self.assertNotIn("early", backward)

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



class ControlCentring(unittest.TestCase):
    """Z-оцінки контролю за побудовою сумуються в нуль по кожній ознаці.

    Саме цим пояснюється від'ємна медіанна кореляція DMSO (-0.379), і це
    найімовірніше питання на захисті. Число має бути відтворюваним, а не
    переказаним, тому воно тут під тестом.
    """

    WELLS = Path(__file__).resolve().parents[1] / "results" / "warmup" / "normalized_wells.csv"
    META = {"well", "compound", "dose", "role", "map_cell", "legend_cell",
            "source_label", "condition"}

    @unittest.skipUnless(WELLS.exists(), "пайплайн ще не запускали в цьому середовищі")
    def test_control_z_sums_to_zero_for_every_feature(self):
        import numpy as np
        import pandas as pd

        wells = pd.read_csv(self.WELLS)
        features = [c for c in wells.columns if c not in self.META]
        self.assertEqual(len(features), 108)
        control = wells[wells.compound.eq("DMSO")][features].to_numpy(dtype=float)
        self.assertEqual(len(control), 4, "контрольних лунок має бути рівно 4")
        worst = float(np.abs(control.sum(axis=0)).max())
        self.assertLess(worst, 1e-9,
                        f"сума z по контрольних лунках відхиляється на {worst:.3e}")


if __name__ == "__main__":
    unittest.main()
