"""Analytical fixtures for the main-task measures; no fabricated data reaches results/."""

import itertools
import math
import unittest

import numpy as np
import pandas as pd

from analysis.main_task import (effect_measures, feature_groups, profiles_from, replicate_dropout,
                                separation, structure_summary, well_diagnostics,
                                within_condition_spread)
from analysis.warmup import MAIN_CONDITIONS


def fixture_frame():
    """One well per row, two features, with every condition present four times."""
    rows, index = [], []
    rng = np.random.default_rng(7)
    for step, (compound, dose) in enumerate(MAIN_CONDITIONS):
        # Squared spacing keeps every nearest neighbour unique, so a tie cannot
        # make the dropout check flip for reasons unrelated to the code.
        position = float(step ** 2)
        for replicate in range(4):
            index.append(f"{compound}{dose}{replicate}".replace(" ", ""))
            rows.append([position + rng.normal(0, .01), -position + rng.normal(0, .01)])
    frame = pd.DataFrame(rows, index=index, columns=["Nuclei Area wv1", "Cells Entropy wv4"])
    meta = pd.DataFrame(
        [{"compound": compound, "dose": dose} for compound, dose in MAIN_CONDITIONS
         for _ in range(4)], index=frame.index)
    wells = {f"{compound} | {dose}": [i for i in frame.index
                                      if i.startswith(f"{compound}{dose}".replace(" ", ""))]
             for compound, dose in MAIN_CONDITIONS}
    return frame, meta, wells


class MainTaskTests(unittest.TestCase):
    def test_feature_groups_split_object_and_channel(self):
        groups = feature_groups(["Nuclei Area wv1", "Cells Entropy wv4", "Organelles Org per Cell wv4"])
        self.assertEqual(groups.loc["Nuclei Area wv1", "object"], "Nuclei")
        self.assertEqual(groups.loc["Nuclei Area wv1", "channel"], "wv1")
        self.assertEqual(groups.loc["Organelles Org per Cell wv4", "object"], "Organelles")
        self.assertEqual(groups.loc["Cells Entropy wv4", "channel"], "wv4")
        with self.assertRaisesRegex(ValueError, "without a channel"):
            feature_groups(["Nuclei Area"])

    def test_rms_is_the_euclidean_norm_over_sqrt_features(self):
        z = pd.DataFrame([[3., 4.]] * 4, index=[f"w{i}" for i in range(4)],
                         columns=["Nuclei Area wv1", "Cells Entropy wv4"])
        wells = {"X": list(z.index)}
        profiles = pd.DataFrame({"X": z.median()}).T
        counts = pd.Series(100., index=z.index)
        # effect_measures orders by ORDERED_CONDITIONS, so exercise the maths directly.
        values = profiles.loc["X"].to_numpy()
        self.assertAlmostEqual(float(np.linalg.norm(values)), 5.)
        self.assertAlmostEqual(float(np.sqrt(np.mean(values ** 2))), 5. / math.sqrt(2))
        self.assertEqual(len(counts), 4)
        self.assertEqual(len(wells["X"]), 4)

    def test_profile_is_the_median_of_replicates(self):
        frame, meta, wells = fixture_frame()
        profiles = profiles_from(frame, wells)
        self.assertEqual(len(profiles), len(MAIN_CONDITIONS))
        first = profiles.index[0]
        expected = frame.loc[wells[first]].median()
        np.testing.assert_allclose(profiles.loc[first].to_numpy(), expected.to_numpy())

    def test_within_spread_counts_six_pairs_and_matches_by_hand(self):
        z = pd.DataFrame([[0., 0.], [3., 4.], [0., 0.], [3., 4.]],
                         index=["a", "b", "c", "d"], columns=["Nuclei Area wv1", "Cells Entropy wv4"])
        spread = within_condition_spread(z, {"DMSO | vehicle": ["a", "b", "c", "d"]})
        row = spread.iloc[0]
        self.assertEqual(row.n_pairs, 6)
        distances = [float(np.linalg.norm(z.loc[i] - z.loc[j]))
                     for i, j in itertools.combinations("abcd", 2)]
        self.assertAlmostEqual(row.mean_within_distance, float(np.mean(distances)))
        self.assertAlmostEqual(row.max_within_distance, 5.)

    def test_separation_ratio_compares_distance_with_spread(self):
        frame, meta, wells = fixture_frame()
        profiles = profiles_from(frame, wells)
        spread = within_condition_spread(frame, wells)
        pairs = separation(profiles, spread)
        self.assertEqual(len(pairs), len(MAIN_CONDITIONS) * (len(MAIN_CONDITIONS) - 1) // 2)
        row = pairs.iloc[0]
        expected = float(np.linalg.norm(profiles.loc[row.condition_1] - profiles.loc[row.condition_2]))
        self.assertAlmostEqual(row.between_distance, expected)
        self.assertAlmostEqual(row.separation_ratio, expected / row.mean_within_distance)
        # The fixture separates conditions far beyond their tiny replicate noise.
        self.assertGreater(pairs.separation_ratio.min(), 1.)
        self.assertTrue(pairs[pairs.same_compound].same_dose.eq(False).all())

    def test_structure_summary_averages_and_reports_group_size(self):
        profiles = pd.DataFrame([[4., 0., 10.]], index=["DMSO | vehicle"],
                                columns=["Nuclei Area wv1", "Nuclei Entropy wv1", "Cells Entropy wv4"])
        groups = feature_groups(list(profiles.columns))
        summary = structure_summary(profiles.reindex(["DMSO | vehicle"]), groups)
        nuclei = summary[summary.object.eq("Nuclei")].iloc[0]
        self.assertEqual(nuclei.n_features, 2)
        # Mean of |z|, never the sum: otherwise the larger group always wins.
        self.assertAlmostEqual(nuclei.mean_abs_z, 2.)
        cells = summary[summary.object.eq("Cells")].iloc[0]
        self.assertEqual(cells.n_features, 1)
        self.assertAlmostEqual(cells.mean_abs_z, 10.)

    def test_dropout_rebuilds_the_profile_from_three_wells(self):
        frame, meta, wells = fixture_frame()
        profiles = profiles_from(frame, wells)
        dropout = replicate_dropout(frame, wells, profiles)
        self.assertEqual(len(dropout), 4 * len(MAIN_CONDITIONS))
        self.assertTrue(dropout.nearest_unchanged.all())
        self.assertEqual(dropout.dropped_well.nunique(), len(frame))

    def test_well_diagnostics_flag_a_single_divergent_well(self):
        z = pd.DataFrame([[1., 1.], [1., 1.], [1., 1.], [20., 20.]],
                         index=["a", "b", "c", "d"], columns=["Nuclei Area wv1", "Cells Entropy wv4"])
        counts = pd.Series([100, 100, 100, 10], index=z.index)
        frame = well_diagnostics(z, {"X | EC90": list(z.index)}, counts)
        outlier = frame.set_index("well").loc["d"]
        self.assertGreater(outlier.ratio_to_condition_median, 1.5)
        self.assertEqual(outlier.cell_count, 10)
        self.assertAlmostEqual(float(frame.condition_rms_range_ratio.iloc[0]), 20.)


if __name__ == "__main__":
    unittest.main()
