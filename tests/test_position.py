"""Fixtures for the plate-position checks; no fabricated data reaches results/."""

import unittest

from scripts.check_position import (column_stats, layout, permutation_columns,
                                    split_well)


def diagnostics(values):
    """One row per well from {condition: {column: rms}}, with a flat cell count."""
    rows = []
    for condition, columns in values.items():
        letter = condition[0]
        for column, rms in columns.items():
            rows.append(
                {
                    "condition": condition,
                    "well": f"{letter}{column}",
                    "well_rms_z": str(rms),
                    "cell_count": "1000",
                }
            )
    return rows


class SplitWell(unittest.TestCase):
    def test_splits_letter_and_number(self):
        self.assertEqual(split_well("L5"), ("L", 5))
        self.assertEqual(split_well("B12"), ("B", 12))

    def test_rejects_anything_else(self):
        with self.assertRaises(ValueError):
            split_well("5L")


class ColumnStats(unittest.TestCase):
    def test_counts_a_column_that_always_leads(self):
        stats = column_stats(diagnostics({
            "A | EC90": {2: 1.0, 3: 2.0, 4: 9.0},
            "B | EC50": {2: 1.0, 3: 2.0, 4: 9.0},
        }))
        by_column = {row["column"]: row for row in stats}
        self.assertEqual(by_column[4]["conditions_strongest"], 2)
        self.assertEqual(by_column[4]["conditions_weakest"], 0)
        self.assertEqual(by_column[2]["conditions_weakest"], 2)

    def test_a_tie_counts_as_neither_strongest_nor_weakest(self):
        stats = column_stats(diagnostics({"A | EC90": {2: 5.0, 3: 5.0}}))
        for row in stats:
            self.assertEqual(row["conditions_strongest"], 0)
            self.assertEqual(row["conditions_weakest"], 0)

    def test_skips_a_condition_that_misses_a_column(self):
        rows = diagnostics({"A | EC90": {2: 1.0, 3: 2.0}, "B | EC50": {2: 3.0}})
        stats = column_stats(rows)
        self.assertEqual({row["n_conditions"] for row in stats}, {1})


def wells(shift_by_column, rotate=False):
    """Eight conditions x four columns, two features.

    shift_by_column adds the same offset to one column everywhere, which is the
    effect the test should find. rotate instead moves that offset one column
    along per condition, so the spread is real but no column is special.
    """
    rows = []
    columns = (2, 3, 4, 5)
    for c_index in range(8):
        for position, column in enumerate(columns):
            if rotate:
                offset = 9.0 if position == c_index % 4 else 0.0
            else:
                offset = shift_by_column.get(column, 0.0)
            rows.append({
                "well": f"{chr(ord('A') + c_index)}{column}",
                "compound": f"C{c_index}",
                "dose": "EC90",
                "Nuclei Nuclei Count wv1": str(c_index + offset),
                "Cells Area wv4": str(-c_index + offset),
            })
    return rows


class PermutationColumns(unittest.TestCase):
    def test_a_strong_column_shift_is_detected(self):
        out = {r["measure"]: r for r in
               permutation_columns(wells({5: 9.0}), draws=200)}
        self.assertGreater(out["morphology"]["explained_pct"], 60)
        self.assertLess(out["morphology"]["p_value"], 0.02)

    def test_spread_that_no_column_explains_looks_like_chance(self):
        out = {r["measure"]: r for r in
               permutation_columns(wells({}, rotate=True), draws=200)}
        self.assertGreater(out["morphology"]["p_value"], 0.05)

    def test_a_flat_plate_leaves_nothing_to_explain(self):
        out = {r["measure"]: r for r in permutation_columns(wells({}), draws=20)}
        self.assertEqual(out["morphology"]["explained_pct"], 0.0)
        self.assertEqual(out["morphology"]["p_value"], 1.0)

    def test_sensitivity_row_reports_the_detectable_shift(self):
        out = {r["measure"]: r for r in
               permutation_columns(wells({5: 9.0}), draws=50)}
        row = out["sensitivity"]
        self.assertAlmostEqual(row["p_value"], 2 * row["explained_pct"] / (row["draws"] ** 0.5),
                               places=3)

    def test_rejects_conditions_of_unequal_width(self):
        rows = wells({})[:-1]
        with self.assertRaises(ValueError):
            permutation_columns(rows, draws=10)


class Layout(unittest.TestCase):
    def test_reports_one_row_per_condition(self):
        rows = layout([
            {"well": "L2", "compound": "Cmpd 3", "dose": "EC90"},
            {"well": "L5", "compound": "Cmpd 3", "dose": "EC90"},
        ])
        self.assertEqual(len(rows), 1)
        self.assertEqual(rows[0]["plate_rows"], "L")
        self.assertEqual(rows[0]["n_plate_rows"], 1)
        self.assertEqual(rows[0]["wells"], "L2|L5")

    def test_flags_a_condition_spread_over_two_rows(self):
        rows = layout([
            {"well": "L2", "compound": "X", "dose": "EC90"},
            {"well": "M2", "compound": "X", "dose": "EC90"},
        ])
        self.assertEqual(rows[0]["n_plate_rows"], 2)
        self.assertEqual(rows[0]["plate_rows"], "L|M")


if __name__ == "__main__":
    unittest.main()
