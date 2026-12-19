"""Checks for scripts/profile_validation.py, on fixtures only.

Deliberately standard-library only, like the script itself, so the tool can be checked
on a bare interpreter with no data and no packages to install.
"""

import csv
import math
import os
import random
import sys
import tempfile
import unittest

sys.path.insert(0, os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))),
                                "scripts"))

from profile_validation import (  # noqa: E402
    ResidualSource, SyntheticSource, _median, _quantile, _rms, _sd, build_case,
    control_moments, negative_control, parse_grid, positive_control, read_case,
    read_table, run_pipeline, score_case, write_case)


def mean_abs_correlation(rows, n_features):
    """Mean |Pearson r| over every feature pair, straight from the definition."""
    cols = list(zip(*rows))
    means = [sum(c) / len(c) for c in cols]
    devs = [[x - m for x in c] for c, m in zip(cols, means)]
    norms = [math.sqrt(sum(d * d for d in col)) or 1e-12 for col in devs]
    total, count = 0.0, 0
    for i in range(n_features):
        for j in range(i + 1, n_features):
            r = sum(a * b for a, b in zip(devs[i], devs[j])) / (norms[i] * norms[j])
            total += abs(r)
            count += 1
    return total / count


class Helpers(unittest.TestCase):
    def test_median_handles_both_parities(self):
        self.assertEqual(_median([3, 1, 2]), 2)
        self.assertEqual(_median([4, 1, 3, 2]), 2.5)

    def test_rms_is_not_the_mean(self):
        self.assertAlmostEqual(_rms([3, 4]), math.sqrt(12.5))
        self.assertAlmostEqual(_rms([-2, 2]), 2.0)

    def test_sd_uses_ddof_one(self):
        self.assertAlmostEqual(_sd([1, 2, 3, 4]), math.sqrt(5 / 3))
        self.assertEqual(_sd([7]), 0.0)

    def test_quantile_spans_the_range(self):
        xs = list(range(1, 101))
        self.assertEqual(_quantile(xs, 0.5), 50)
        self.assertEqual(_quantile(xs, 0.95), 95)
        self.assertEqual(_quantile(xs, 1.0), 100)

    def test_parse_grid_rejects_nonsense(self):
        self.assertEqual(parse_grid(["5:20", "1.5:3"]), [(5.0, 20), (1.5, 3)])
        with self.assertRaises(SystemExit):
            parse_grid(["five features"])


class Pipeline(unittest.TestCase):
    def control(self):
        """Control values chosen so each feature has mean 10 and SD exactly 2."""
        return [[8.0, 8.0], [12.0, 12.0], [8.0, 12.0], [12.0, 8.0]]

    def test_control_moments_match_hand_computation(self):
        mu, sd = control_moments(self.control())
        self.assertEqual(mu, [10.0, 10.0])
        for s in sd:
            self.assertAlmostEqual(s, 2.0 * math.sqrt(4 / 3))

    def test_effect_size_of_a_known_shift(self):
        """A group sitting d SDs above the control must score exactly d."""
        mu, sd = control_moments(self.control())
        shifted = [[mu[0] + 3 * sd[0], mu[1] + 3 * sd[1]] for _ in range(4)]
        out = run_pipeline([self.control(), shifted])
        self.assertAlmostEqual(out["effect"][1], 3.0)
        for value in out["profiles"][1]:
            self.assertAlmostEqual(value, 3.0)

    def test_effect_size_spreads_over_untouched_features(self):
        """Shifting one of four features by d gives d*sqrt(1/4), not d."""
        control = [[8.0] * 4, [12.0] * 4, [8.0, 12.0, 8.0, 12.0], [12.0, 8.0, 12.0, 8.0]]
        mu, sd = control_moments(control)
        shifted = [[mu[i] + (4 * sd[i] if i == 0 else 0.0) for i in range(4)]
                   for _ in range(4)]
        out = run_pipeline([control, shifted])
        self.assertAlmostEqual(out["effect"][1], 4.0 * math.sqrt(1 / 4))

    def test_separation_ratio_matches_the_definition(self):
        """ratio = distance between profiles / mean replicate spread of the two."""
        control = self.control()
        mu, sd = control_moments(control)
        far = [[mu[0] + 5 * sd[0], mu[1] + 5 * sd[1]] for _ in range(4)]
        out = run_pipeline([control, far], separation=True)
        profiles, spread = out["profiles"], out["spread"]
        expected = math.dist(profiles[0], profiles[1]) / ((spread[0] + spread[1]) / 2)
        self.assertAlmostEqual(out["ratio"][(0, 1)], expected)
        self.assertEqual(spread[1], 0.0)          # identical replicates, no spread

    def test_true_moments_shrink_the_reported_effect(self):
        """Passing the true SD instead of the estimate must change what is reported."""
        rng = random.Random(4)
        source = SyntheticSource(12, 3, 0.4, rng)
        data = source.sample([4] * 4)
        estimated = max(run_pipeline(data)["effect"][1:])
        exact = max(run_pipeline(data, mu=list(source.offset),
                                 sd=source.true_sd)["effect"][1:])
        self.assertGreater(estimated, 0.0)
        self.assertNotAlmostEqual(estimated, exact)


class Sources(unittest.TestCase):
    def test_synthetic_shape_and_unit_loadings(self):
        source = SyntheticSource(9, 3, 0.5, random.Random(1))
        data = source.sample([4] * 5)
        self.assertEqual(len(data), 5)
        self.assertTrue(all(len(g) == 4 for g in data))
        self.assertTrue(all(len(row) == 9 for g in data for row in g))
        for loading in source.loadings:
            self.assertAlmostEqual(math.sqrt(sum(x * x for x in loading)), 1.0)

    def test_sources_honour_uneven_group_sizes(self):
        """A design with more control replicates than treatment ones must work."""
        sizes = [11, 3, 3, 3]
        synthetic = SyntheticSource(7, 2, 0.4, random.Random(31))
        self.assertEqual([len(g) for g in synthetic.sample(sizes)], sizes)
        grouped = synthetic.sample(sizes)
        residual = ResidualSource(grouped, random.Random(31), sign_flip=False)
        self.assertEqual([len(g) for g in residual.sample(sizes)], sizes)
        self.assertEqual(len(residual.pool), sum(sizes))

    def test_factor_share_controls_feature_correlation(self):
        flat = lambda src: [row for g in src.sample([4] * 60) for row in g]
        low = SyntheticSource(8, 3, 0.0, random.Random(11))
        high = SyntheticSource(8, 3, 0.95, random.Random(11))
        r_low = mean_abs_correlation(flat(low), 8)
        r_high = mean_abs_correlation(flat(high), 8)
        self.assertLess(r_low, 0.15)
        self.assertGreater(r_high, 0.4)
        self.assertGreater(r_high, r_low)

    def test_residual_source_removes_the_group_effect(self):
        """Groups far apart must still yield residuals centred on zero."""
        grouped = [[[10.0, 1.0], [14.0, 3.0], [12.0, 2.0], [12.0, 2.0]],
                   [[90.0, 50.0], [94.0, 52.0], [92.0, 51.0], [92.0, 51.0]]]
        source = ResidualSource(grouped, random.Random(2), sign_flip=False)
        self.assertEqual(len(source.pool), 8)
        for feature in range(2):
            self.assertAlmostEqual(sum(v[feature] for v in source.pool), 0.0)
        self.assertEqual(source.offset, [12.0, 2.0])     # the control group's mean

    def test_residual_rescaling_recovers_the_true_sd(self):
        """Residuals of a group of r lose 1/r of the variance; the factor restores it."""
        rng = random.Random(5)
        truth = 3.0
        grouped = [[[rng.gauss(0.0, truth)] for _ in range(4)] for _ in range(400)]
        source = ResidualSource(grouped, rng, sign_flip=False)
        self.assertAlmostEqual(source.true_sd[0], truth, delta=0.2)


class Controls(unittest.TestCase):
    def test_negative_control_finds_no_real_effect_but_a_nonzero_floor(self):
        source = SyntheticSource(20, 4, 0.3, random.Random(3))
        neg = negative_control(source, [4] * 6, 150, 3, random.Random(3))
        floor = _median(neg["single"])
        self.assertGreater(floor, 0.3)          # a noisy denominator guarantees a floor
        self.assertLess(floor, 4.0)
        self.assertGreater(_quantile(neg["max_over_groups"], 0.95), floor)
        self.assertEqual(len(neg["single"]), 150 * 5)

    def test_apparent_monotonicity_is_near_one_in_six(self):
        source = SyntheticSource(15, 3, 0.2, random.Random(8))
        neg = negative_control(source, [4] * 6, 600, 3, random.Random(8))
        self.assertAlmostEqual(neg["monotone_by_chance"], 1 / 6)
        self.assertAlmostEqual(neg["monotone_rate"], 1 / 6, delta=0.07)

    def test_monotonicity_is_skipped_when_the_series_cannot_fit(self):
        source = SyntheticSource(10, 2, 0.2, random.Random(9))
        neg = negative_control(source, [4] * 3, 20, 3, random.Random(9))
        self.assertIsNone(neg["monotone_rate"])

    def test_more_control_replicates_lower_the_noise_floor(self):
        """The floor is mostly the control SD estimate, so more controls shrink it."""
        source = SyntheticSource(30, 4, 0.3, random.Random(17))
        few = negative_control(source, [4] + [4] * 5, 200, 0, random.Random(17))
        many = negative_control(source, [16] + [4] * 5, 200, 0, random.Random(17))
        self.assertLess(_median(many["single"]), _median(few["single"]))

    def test_positive_control_recovers_a_large_planted_effect(self):
        source = SyntheticSource(24, 4, 0.3, random.Random(6))
        rows = positive_control(source, [4] * 5, 60, [(8, 12)], threshold=2.0,
                                rng=random.Random(6))
        row = rows[0]
        self.assertAlmostEqual(row["expected"], 8 * math.sqrt(12 / 24))
        self.assertGreater(row["recall"], 0.75)
        self.assertGreater(row["recall"], row["recall_by_chance"])
        self.assertEqual(row["power"], 1.0)

    def test_reported_effect_exceeds_the_planted_one(self):
        """The known bias: dividing by an estimated SD overstates the effect."""
        source = SyntheticSource(30, 4, 0.3, random.Random(12))
        row = positive_control(source, [4] * 5, 80, [(5, 15)], threshold=2.0,
                               rng=random.Random(12))[0]
        self.assertGreater(row["recovered"], row["expected"])

    def test_planted_effect_wider_than_the_table_is_skipped(self):
        source = SyntheticSource(6, 2, 0.2, random.Random(13))
        self.assertEqual(positive_control(source, [4] * 4, 5, [(3, 99)], 2.0,
                                          random.Random(13)), [])


class Table(unittest.TestCase):
    def write(self, rows, header):
        handle = tempfile.NamedTemporaryFile("w", suffix=".csv", delete=False,
                                             newline="", encoding="utf-8")
        writer = csv.writer(handle)
        writer.writerow(header)
        writer.writerows(rows)
        handle.close()
        self.addCleanup(os.unlink, handle.name)
        return handle.name

    def test_control_group_is_placed_first_and_text_columns_dropped(self):
        header = ["sample", "group", "note", "f1", "f2"]
        rows = [[f"s{i}", g, "text", i, i * 2]
                for g, start in (("treated", 0), ("untreated", 4))
                for i in range(start, start + 4)]
        path = self.write(rows, header)
        features, grouped, names = read_table(path, "group", "untreated", "sample")
        self.assertEqual(features, ["f1", "f2"])      # 'note' is not numeric
        self.assertEqual(names, ["untreated", "treated"])
        self.assertEqual(len(grouped), 2)
        self.assertEqual(grouped[0][0], [4.0, 8.0])

    def test_unequal_replicate_counts_are_accepted(self):
        """More control replicates than treatment ones is a normal design."""
        rows = ([[f"c{i}", "ctl", i, i] for i in range(8)] +
                [[f"t{i}", "x", i, i] for i in range(3)])
        path = self.write(rows, ["sample", "group", "f1", "f2"])
        _, grouped, names = read_table(path, "group", "ctl", "sample")
        self.assertEqual(names, ["ctl", "x"])
        self.assertEqual([len(g) for g in grouped], [8, 3])

    def test_a_control_group_without_replicates_is_refused(self):
        path = self.write([["a", "ctl", 1], ["b", "x", 2], ["c", "x", 3]],
                          ["sample", "group", "f1"])
        with self.assertRaises(SystemExit):
            read_table(path, "group", "ctl", "sample")

    def test_missing_group_or_column_is_refused(self):
        path = self.write([["a", "ctl", 1], ["b", "x", 2]], ["sample", "group", "f1"])
        with self.assertRaises(SystemExit):
            read_table(path, "group", "absent", "sample")
        with self.assertRaises(SystemExit):
            read_table(path, "absent", "ctl", "sample")


class BlindCase(unittest.TestCase):
    def build(self, groups=11, replicates=4, features=40, k=8, strength=2.5, seed=21):
        return build_case(groups, replicates, features, 4, 0.4, k, strength,
                          random.Random(seed))

    def test_roles_cover_every_group_exactly_once(self):
        data, key = self.build()
        indices = [m["index"] for m in key["groups"]]
        self.assertEqual(indices, list(range(11)))
        roles = [m["role"] for m in key["groups"]]
        self.assertEqual(roles.count("control"), 1)
        self.assertEqual(roles.count("series_rising"), 3)
        self.assertEqual(roles.count("series_peaking"), 3)
        self.assertEqual(roles.count("shared_mechanism"), 1)
        self.assertEqual(roles.count("single_replicate"), 1)
        self.assertEqual(roles.count("inactive"), 2)
        self.assertEqual(len(data), 11)

    def test_mechanisms_are_well_formed(self):
        _, key = self.build(k=8)
        for name, mech in key["mechanisms"].items():
            self.assertEqual(len(mech["features"]), 8)
            self.assertEqual(len(set(mech["features"])), 8)
            self.assertTrue(all(s in (-1.0, 1.0) for s in mech["signs"]))

    def test_the_shared_group_reuses_the_rising_series_mechanism(self):
        _, key = self.build()
        by_role = {}
        for m in key["groups"]:
            by_role.setdefault(m["role"], []).append(m)
        shared = by_role["shared_mechanism"][0]["mechanism"]
        rising = {m["mechanism"] for m in by_role["series_rising"]}
        peaking = {m["mechanism"] for m in by_role["series_peaking"]}
        self.assertEqual(rising, {shared})
        self.assertNotIn(shared, peaking)

    def test_the_peaking_series_really_peaks_in_the_middle(self):
        _, key = self.build()
        levels = [m["strength"] for m in key["groups"]
                  if m["role"] == "series_peaking"]
        self.assertEqual(levels.index(max(levels)), 1)
        rising = [m["strength"] for m in key["groups"]
                  if m["role"] == "series_rising"]
        self.assertEqual(rising, sorted(rising))

    def test_a_one_replicate_shift_claims_no_visible_effect(self):
        _, key = self.build()
        single = [m for m in key["groups"] if m["role"] == "single_replicate"][0]
        self.assertGreater(single["strength"], 0.0)
        self.assertEqual(single["expected_effect"], 0.0)
        self.assertEqual(single["replicates_hit"], 1)
        for m in key["groups"]:
            if m["role"] in ("control", "inactive"):
                self.assertEqual(m["strength"], 0.0)

    def test_expected_effect_follows_the_planted_shift(self):
        _, key = self.build(features=40, k=8, strength=2.0)
        for m in key["groups"]:
            if m["role"] in ("series_rising", "series_peaking", "shared_mechanism"):
                self.assertAlmostEqual(m["expected_effect"],
                                       m["strength"] * math.sqrt(8 / 40))

    def test_too_few_groups_or_too_many_features_are_refused(self):
        with self.assertRaises(SystemExit):
            build_case(5, 4, 40, 4, 0.4, 8, 2.5, random.Random(1))
        with self.assertRaises(SystemExit):
            build_case(11, 4, 10, 4, 0.4, 99, 2.5, random.Random(1))

    def test_case_survives_a_write_and_read_round_trip(self):
        data, key = self.build()
        directory = tempfile.mkdtemp()
        self.addCleanup(
            lambda: [os.unlink(os.path.join(directory, f))
                     for f in os.listdir(directory)] and os.rmdir(directory))
        write_case(directory, data, key)
        reread, key_back, names = read_case(directory)
        self.assertEqual(key_back, key)
        self.assertEqual(names[0], "control")
        self.assertEqual(len(reread), len(data))
        for original, copy in zip(data, reread):
            for row_a, row_b in zip(original, copy):
                self.assertEqual(row_a, row_b)      # repr() keeps full precision

    def test_scoring_refuses_to_run_without_the_key(self):
        data, key = self.build()
        directory = tempfile.mkdtemp()
        write_case(directory, data, key)
        os.unlink(os.path.join(directory, "key.json"))
        self.addCleanup(
            lambda: [os.unlink(os.path.join(directory, f))
                     for f in os.listdir(directory)] and os.rmdir(directory))
        with self.assertRaises(SystemExit):
            read_case(directory)

    def test_scoring_finds_the_strongest_planted_group(self):
        """An effect well clear of the threshold must be reported, blind.

        Nothing is asserted about false alarms: a p95 threshold is meant to let one
        through on about one effect-free dataset in twenty, so demanding none would be
        asserting that the threshold is miscalibrated.
        """
        data, key = self.build(features=40, k=8, strength=4.0)
        text = "\n".join(score_case(data, key, 120, random.Random(21)))
        self.assertIn("BLIND CASE SCORED AGAINST ITS KEY", text)
        self.assertIn("missed 0", text)
        self.assertRegex(text, r"correctly ignored\s+single_replicate")
        strongest = max((m for m in key["groups"]), key=lambda m: m["expected_effect"])
        self.assertRegex(text, rf"group_{strongest['index']:02d}.*found")

    def test_scoring_separates_the_two_mechanisms(self):
        data, key = self.build(features=40, k=8, strength=4.0)
        text = "\n".join(score_case(data, key, 120, random.Random(22)))
        self.assertIn("DO GROUPS SHARING A MECHANISM LOOK ALIKE", text)
        self.assertIn("same mechanism", text)
        self.assertIn("different mechanism", text)


if __name__ == "__main__":
    unittest.main()
