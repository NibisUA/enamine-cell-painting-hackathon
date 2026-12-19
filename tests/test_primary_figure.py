"""Checks for the primary figure. Synthetic fixtures only; nothing fabricated reaches results/.

The suite runs before the pipeline has produced anything, so these tests must not
depend on results/. The one cross-check against real output skips when it is absent.
"""

import tempfile
import unittest
from pathlib import Path

import numpy as np
import pandas as pd

from analysis import primary_figure as pf
from analysis.main_task import COMPOUND_COLORS

ROOT = Path(__file__).resolve().parents[1]
RESULTS = ROOT / "results"

FEATURES = [
    "Nuclei Nuclei Count wv1", "Nuclei Area wv1", "Nuclei Intensity (Nuc) wv1",
    "Nuclei Energy wv1", "Nuclei cg X wv1", "Nuclei Bckg Intensity wv2",
    "Nuclei Form Factor wv3", "Cells Area wv2", "Cells Entropy wv3",
    "Cells Intensity (Cell) wv4", "Organelles Org per Cell wv4", "Organelles Skewness wv4",
]
CONDITIONS = [("DMSO", "vehicle")] + [(c, d) for c in pf.COMPOUNDS for d in pf.DOSES]


def fixture(tmp: Path, spike: float = 0.0) -> Path:
    """13 умов x 4 лунки з наростаючим ефектом; spike кладе одне значення за межу шкали."""
    rows, profiles = [], []
    for ci, (compound, dose) in enumerate(CONDITIONS):
        letter = "BCDEFGHIJLMNO"[ci]
        block = []
        for w in range(4):
            value = 0.0 if compound == "DMSO" else ci + w * 0.1
            z = [value + 0.01 * j for j in range(len(FEATURES))]
            if spike and compound == "Cmpd 2" and dose == "EC90":
                z[1] = spike
            block.append(z)
            rows.append({"well": f"{letter}{w + 2}", "compound": compound, "dose": dose,
                         "role": "control" if compound == "DMSO" else "treatment",
                         **dict(zip(FEATURES, z))})
        median = np.median(np.array(block), axis=0)
        profiles.append({"condition": f"{compound} | {dose}", **dict(zip(FEATURES, median))})

    (tmp / "warmup").mkdir(parents=True, exist_ok=True)
    (tmp / "main").mkdir(parents=True, exist_ok=True)
    pd.DataFrame(profiles).to_csv(tmp / "warmup" / "profiles.csv", index=False)
    wells = pd.DataFrame(rows)
    wells.to_csv(tmp / "warmup" / "normalized_wells.csv", index=False)
    wells.assign(cell_count=[2000 + i for i in range(len(wells))])[["well", "cell_count"]] \
        .to_csv(tmp / "main" / "well_diagnostics.csv", index=False)
    return tmp


class ParseFeature(unittest.TestCase):
    def test_object_channel_and_measure_come_from_the_name(self):
        r = pf.parse_feature("Nuclei Intensity (Nuc) wv2")
        self.assertEqual((r["object"], r["channel"], r["measure"]),
                         ("Nuclei", "wv2", "Intensity (Nuc)"))
        self.assertFalse(r["bckg"])

    def test_the_count_feature_is_its_own_family(self):
        self.assertEqual(pf.parse_feature(pf.COUNT_FEATURE)["family"], "Кількість")

    def test_background_features_are_flagged(self):
        self.assertTrue(pf.parse_feature("Cells Bckg Intensity wv2")["bckg"])

    def test_families_cover_the_four_kinds_of_measure(self):
        got = {pf.parse_feature(f)["family"] for f in [
            "Nuclei Area wv1", "Nuclei cg X wv1", "Cells Energy wv3", "Cells Intensity (Cell) wv2"]}
        self.assertEqual(got, {"Розмір/форма", "Положення/кут", "Текстура", "Інтенсивність"})

    def test_a_name_without_a_channel_is_rejected(self):
        with self.assertRaises(ValueError):
            pf.parse_feature("Nuclei Area")

    def test_an_unknown_object_is_rejected(self):
        with self.assertRaises(ValueError):
            pf.parse_feature("Mitochondria Area wv1")


class SignedLog(unittest.TestCase):
    def test_zero_stays_in_the_middle_and_the_scale_is_symmetric(self):
        self.assertEqual(pf.signed_log(0), 0.0)
        self.assertAlmostEqual(pf.signed_log(-7), -pf.signed_log(7))

    def test_the_clip_is_the_end_of_the_scale(self):
        self.assertAlmostEqual(pf.signed_log(40), 1.0)
        self.assertAlmostEqual(pf.signed_log(4000), 1.0)
        self.assertAlmostEqual(pf.signed_log(-99), -1.0)

    def test_small_differences_stay_visible(self):
        # Лінійна шкала злила б 1 і 3 проти максимуму 40; логарифмічна - ні.
        self.assertGreater(pf.signed_log(3) - pf.signed_log(1), 0.1)

    def test_the_ramp_hits_its_stops(self):
        self.assertAlmostEqual(pf.ramp(1.0)[0], 0xA5 / 255)
        self.assertAlmostEqual(pf.ramp(-1.0)[2], 0x8C / 255)
        self.assertAlmostEqual(pf.ramp(0.0)[0], 0xF7 / 255)


class OrderFeatures(unittest.TestCase):
    def test_no_feature_is_lost_or_duplicated(self):
        ordered = [r["feature"] for r in pf.order_features(FEATURES)]
        self.assertEqual(sorted(ordered), sorted(FEATURES))

    def test_the_count_comes_first_then_objects_in_order(self):
        ordered = pf.order_features(FEATURES)
        self.assertEqual(ordered[0]["feature"], pf.COUNT_FEATURE)
        seen = [r["object"] for r in ordered[1:]]
        self.assertEqual(seen, sorted(seen, key=pf.OBJECT_ORDER.get))

    def test_each_object_and_channel_forms_one_block(self):
        keys = [(r["object"], r["channel"]) for r in pf.order_features(FEATURES)[1:]]
        blocks = [k for i, k in enumerate(keys) if i == 0 or keys[i - 1] != k]
        self.assertEqual(len(blocks), len(set(blocks)), "блок розірвано на дві частини")


class Palette(unittest.TestCase):
    def test_the_figure_and_the_pipeline_use_one_palette(self):
        self.assertEqual(pf.PALETTE, COMPOUND_COLORS)

    def test_every_compound_has_its_own_colour(self):
        self.assertEqual(len(set(pf.PALETTE.values())), len(pf.PALETTE))


class Stats(unittest.TestCase):
    def test_profile_rms_and_wells_follow_the_fixture(self):
        with tempfile.TemporaryDirectory() as tmp:
            data = pf.load(fixture(Path(tmp)))
            stats = pf.condition_stats(data, draws=50, seed=1).set_index("condition")
            self.assertEqual(stats.rms_profile.idxmin(), "DMSO | vehicle")
            self.assertTrue(all(len(v) == 4 for v in stats.well_rms))
            self.assertTrue(all(len(v) == 4 for v in stats.cells_pct))
            self.assertTrue((stats.boot90_lo <= stats.boot90_hi).all())
            # Ефект росте разом з умовою, тому найсильніша умова - остання.
            self.assertEqual(stats.rms_profile.idxmax(), "Cmpd 3 | EC90")

    def test_a_condition_without_four_wells_is_refused(self):
        with tempfile.TemporaryDirectory() as tmp:
            out = fixture(Path(tmp))
            wells = pd.read_csv(out / "warmup" / "normalized_wells.csv")
            wells.drop(index=0).to_csv(out / "warmup" / "normalized_wells.csv", index=False)
            with self.assertRaises(ValueError):
                pf.load(out)

    @unittest.skipUnless((RESULTS / "main" / "effect_measures.csv").exists(),
                         "пайплайн ще не запускали в цьому середовищі")
    def test_profile_rms_matches_the_real_pipeline(self):
        stats = pf.condition_stats(pf.load(RESULTS), draws=10, seed=1).set_index("condition")
        want = pd.read_csv(RESULTS / "main" / "effect_measures.csv").set_index("condition")
        for condition in stats.index:
            self.assertAlmostEqual(stats.loc[condition, "rms_profile"],
                                   want.loc[condition, "effect_rms_z"], places=6)


class Build(unittest.TestCase):
    def test_the_figure_is_written_and_counts_the_clipping_it_shows(self):
        with tempfile.TemporaryDirectory() as tmp:
            out = fixture(Path(tmp), spike=120.0)
            result = pf.run(out, out, draws=20, dpi=50)
            self.assertTrue(result["figure"].exists())
            self.assertTrue(result["table"].exists())
            self.assertEqual(result["clipped"], 1)

    def test_nothing_is_clipped_when_every_value_is_inside_the_scale(self):
        with tempfile.TemporaryDirectory() as tmp:
            out = fixture(Path(tmp))
            self.assertEqual(pf.run(out, out, draws=20, dpi=50)["clipped"], 0)


if __name__ == "__main__":
    unittest.main()
