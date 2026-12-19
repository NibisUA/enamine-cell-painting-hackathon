"""Checks for the bonus layer. Synthetic fixtures; nothing fabricated reaches results/.

The suite runs before the pipeline writes anything, so nothing here may read
results/ at import time. The one cross-check against real output skips when absent.
"""

import tempfile
import unittest
from pathlib import Path

import numpy as np
import pandas as pd

from analysis import bonus_task as bt

ROOT = Path(__file__).resolve().parents[1]
RESULTS = ROOT / "results"

COUNT = bt.COUNT_FEATURE
DUPLICATE = "Cells Cell Count wv5"
PROXY = "Organelles 1 Cells with Org wv3"
STRONG = "Nuclei Area wv1"
EARLY = "Nuclei Max Intensity wv1"
TWIN_A, TWIN_B = "Organelles Org per Cell wv4", "Organelles 1 Org per Cell wv3"
FILLER = [f"Organelles 2 Intensity wv{c}" for c in (3, 4)] + \
         [f"Cells Intensity (Cell) wv{c}" for c in (3, 4, 5)] + \
         [f"Organelles Area wv{c}" for c in (3, 4, 5)] + \
         [f"Cells Max Intensity wv{c}" for c in (3, 4, 5)] + \
         ["Organelles 2 Average Fiber Length wv3"]
FEATURES = [COUNT, DUPLICATE, PROXY, STRONG, EARLY, TWIN_A, TWIN_B] + FILLER


def fixture(tmp: Path) -> Path:
    """11 DMSO + 3x3 лунок X із наперед заданою поведінкою кожної ознаки.

    Значення в DMSO задано детерміновано, щоб кореляції з лічильником були
    відтворювані: `ramp` антисиметрична, `vee` симетрична, тому їхня коваріація
    точно нульова. Так ознака може реагувати на дозу, не будучи зчепленою з
    густиною клітин у спокої - саме той випадок, який модуль має розрізняти.
    """
    assert len(FEATURES) == 19, len(FEATURES)
    v = np.linspace(-1.0, 1.0, 11)
    ramp = v * 0.5
    vee = np.abs(v) - np.abs(v).mean()
    level = {"EC20": 1.0, "EC50": 2.0, "EC80": 3.0}
    jitter = {0: -0.01, 1: 0.0, 2: 0.01}

    rows = []
    for i in range(11):
        rows.append({"well": f"H{14 + i % 4}_{i}", "compound": "DMSO", "dose": "vehicle",
                     "role": "control", COUNT: ramp[i], DUPLICATE: ramp[i],
                     PROXY: ramp[i] * 1.002 + 1e-4, STRONG: vee[i] * 0.30,
                     EARLY: vee[i] * 0.20, TWIN_A: vee[i] * 0.25,
                     TWIN_B: vee[i] * 0.25 * 0.98 + 0.01,
                     **{f: vee[i] * (0.10 + 0.01 * j) for j, f in enumerate(FILLER)}})
    for dose, k in level.items():
        for r in range(3):
            j = jitter[r]
            count = -2.0 * k + j
            twin = 1.2 * k + j
            rows.append({"well": f"{'IJK'[r]}{15 + bt.DOSES.index(dose)}", "compound": "X",
                         "dose": dose, "role": "treatment",
                         COUNT: count, DUPLICATE: count, PROXY: count * 1.002 + 1e-4,
                         STRONG: 4.0 * k + j,
                         # помітна лише на EC20 і ряд немонотонний: 3.0 -> 0.2 -> 0.6
                         EARLY: {1.0: 3.0, 2.0: 0.2, 3.0: 0.6}[k] + j,
                         TWIN_A: twin, TWIN_B: twin * 0.98 + 0.01,
                         **{f: 0.1 * k * (-1) ** n + j for n, f in enumerate(FILLER)}})

    frame = pd.DataFrame(rows)
    folder = tmp / "bonus"
    folder.mkdir(parents=True, exist_ok=True)
    frame.to_csv(folder / "normalized_wells.csv", index=False)
    profiles = (frame.assign(condition=frame.compound + " | " + frame.dose)
                     .groupby("condition")[FEATURES].median())
    profiles.to_csv(folder / "profiles.csv")
    return tmp


class ParseFeature(unittest.TestCase):
    def test_numbered_organelle_objects_are_kept_whole(self):
        self.assertEqual(bt.parse_feature("Organelles 2 Average Fiber Length wv3"),
                         ("Organelles 2", "Average Fiber Length", "wv3"))

    def test_plain_objects_parse(self):
        self.assertEqual(bt.parse_feature(COUNT), ("Nuclei", "Nuclei Count", "wv1"))

    def test_a_name_without_a_channel_is_rejected(self):
        with self.assertRaises(ValueError):
            bt.parse_feature("Nuclei Area")

    def test_an_unknown_object_is_rejected(self):
        with self.assertRaises(ValueError):
            bt.parse_feature("Mitochondria Area wv1")


class Load(unittest.TestCase):
    def test_the_fixture_loads(self):
        with tempfile.TemporaryDirectory() as tmp:
            data = bt.load(fixture(Path(tmp)))
            self.assertEqual(len(data["features"]), 19)

    def test_a_panel_that_is_not_nineteen_features_is_refused(self):
        with tempfile.TemporaryDirectory() as tmp:
            out = fixture(Path(tmp))
            frame = pd.read_csv(out / "bonus" / "normalized_wells.csv")
            frame.drop(columns=[FILLER[0]]).to_csv(out / "bonus" / "normalized_wells.csv", index=False)
            with self.assertRaises(ValueError):
                bt.load(out)

    def test_a_dose_without_three_replicates_is_refused(self):
        with tempfile.TemporaryDirectory() as tmp:
            out = fixture(Path(tmp))
            frame = pd.read_csv(out / "bonus" / "normalized_wells.csv")
            frame[frame.dose.ne("EC50") | (frame.index != frame.index[-1])] \
                .iloc[:-1].to_csv(out / "bonus" / "normalized_wells.csv", index=False)
            with self.assertRaises(ValueError):
                bt.load(out)


class Analysis(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.tmp = tempfile.TemporaryDirectory()
        out = fixture(Path(cls.tmp.name))
        cls.data = bt.load(out)
        cls.inventory = bt.panel_inventory(cls.data)
        cls.coupling = bt.count_coupling(cls.data).set_index("feature")
        cls.reliability = bt.replicate_reliability(cls.data)
        cls.doses = bt.dose_profile(cls.data).set_index("feature")
        cls.table = bt.phenotype(cls.inventory, bt.count_coupling(cls.data),
                                 bt.dose_profile(cls.data), cls.reliability).set_index("feature")

    @classmethod
    def tearDownClass(cls):
        cls.tmp.cleanup()

    def test_an_identical_column_is_reported_as_a_duplicate(self):
        inv = self.inventory.set_index("feature")
        self.assertEqual(inv.loc[DUPLICATE, "duplicate_of"], COUNT)
        self.assertEqual(inv.loc[STRONG, "duplicate_of"], "")

    def test_a_proxy_of_the_count_is_separated_from_an_independent_feature(self):
        self.assertEqual(self.coupling.loc[PROXY, "coupling"], "лічильник або його проксі")
        self.assertEqual(self.coupling.loc[STRONG, "coupling"], "рухається незалежно")

    def test_coupling_is_measured_on_control_wells_not_on_all_of_them(self):
        # STRONG сильно реагує на дозу, тому по всіх лунках він майже ідеально
        # антикорельований з лічильником; у спокої ж зв'язку немає зовсім.
        self.assertAlmostEqual(self.coupling.loc[STRONG, "r_in_dmso"], 0.0, places=9)
        self.assertGreater(abs(self.coupling.loc[STRONG, "r_all_wells"]), 0.9)
        self.assertTrue(self.coupling.loc[STRONG, "measures_disagree"])
        self.assertEqual(self.coupling.loc[STRONG, "coupling"], "рухається незалежно")

    def test_too_few_control_wells_are_refused(self):
        data = dict(self.data)
        data["wells"] = data["wells"][data["wells"].role.ne("control")]
        with self.assertRaises(ValueError):
            bt.count_coupling(data)

    def test_the_count_itself_stays_an_observation_but_its_copies_do_not(self):
        # ТЗ прямо вимагає врахувати кількість клітин, тому вона - окреме спостереження.
        self.assertTrue(self.table.loc[COUNT, "usable_for_elimination"])
        self.assertFalse(self.table.loc[DUPLICATE, "usable_for_elimination"])
        self.assertFalse(self.table.loc[PROXY, "usable_for_elimination"])

    def test_a_feature_loud_only_at_a_low_dose_is_surfaced_not_dropped(self):
        self.assertEqual(self.doses.loc[EARLY, "peak_dose"], "EC20")
        self.assertIn("помітна лише на EC20", self.table.loc[EARLY, "verdict"])
        self.assertFalse(self.table.loc[EARLY, "usable_for_elimination"])

    def test_monotonicity_is_flagged_per_feature(self):
        self.assertTrue(self.doses.loc[STRONG, "monotonic"])
        self.assertFalse(self.doses.loc[EARLY, "monotonic"])

    def test_replicates_are_counted_against_the_median_sign(self):
        row = self.reliability[self.reliability.feature.eq(STRONG)
                               & self.reliability.dose.eq("EC80")].iloc[0]
        self.assertEqual(row.n_same_sign, 3)
        self.assertTrue(row.direction_reproduced)
        self.assertEqual(len(row.wells.split()), 3)

    def test_correlated_features_are_both_kept(self):
        # Критерій warm-up r >= 0.8 до бонуса не застосовується (ТЗ, с. 6): пара
        # майже тотожних ознак має лишитися цілою, інакше ефект можна втратити.
        pair = self.data["wells"][[TWIN_A, TWIN_B]]
        self.assertGreater(abs(np.corrcoef(pair[TWIN_A], pair[TWIN_B])[0, 1]), 0.99)
        self.assertTrue(self.table.loc[TWIN_A, "usable_for_elimination"])
        self.assertTrue(self.table.loc[TWIN_B, "usable_for_elimination"])


class Template(unittest.TestCase):
    def test_the_scaffold_is_empty_of_biology_and_explains_itself(self):
        with tempfile.TemporaryDirectory() as tmp:
            out = fixture(Path(tmp))
            data = bt.load(out)
            table = bt.phenotype(bt.panel_inventory(data), bt.count_coupling(data),
                                 bt.dose_profile(data), bt.replicate_reliability(data))
            template = bt.elimination_template(table)
            self.assertEqual(template.observation.iloc[0], "ЯК ЗАПОВНЮВАТИ")
            body = template.iloc[1:]
            self.assertEqual(len(body), int(table.usable_for_elimination.sum()))
            for klass in bt.CLASSES:
                self.assertTrue((body[klass] == "").all(), f"клас {klass} уже заповнений")
            self.assertTrue((body.contradicting_feature == "").all())


class RealResults(unittest.TestCase):
    @unittest.skipUnless((RESULTS / "bonus" / "normalized_wells.csv").exists(),
                         "пайплайн ще не запускали в цьому середовищі")
    def test_the_real_panel_has_nineteen_features_and_one_duplicate_pair(self):
        data = bt.load(RESULTS)
        self.assertEqual(len(data["features"]), 19)
        inventory = bt.panel_inventory(data)
        self.assertEqual(int((inventory.duplicate_of != "").sum()), 1)

    @unittest.skipUnless((RESULTS / "bonus" / "normalized_wells.csv").exists(),
                         "пайплайн ще не запускали в цьому середовищі")
    def test_the_real_panel_has_no_wv2(self):
        data = bt.load(RESULTS)
        channels = {bt.parse_feature(f)[2] for f in data["features"]}
        self.assertNotIn("wv2", channels)



class DocumentMatchesData(unittest.TestCase):
    """Звіряє таблицю шести спостережень у docs/bonus-results.md із phenotype.csv.

    Документ читають біологи, а числа в ньому пишу я руками. Один раз я вже
    написав «монотонний» там, де дані кажуть протилежне, тож нехай стереже тест.
    """

    DOC = Path(__file__).resolve().parents[1] / "docs" / "bonus-results.md"
    TABLE = Path(__file__).resolve().parents[1] / "results" / "bonus" / "phenotype.csv"

    @unittest.skipUnless(TABLE.exists() and DOC.exists(),
                         "пайплайн ще не запускали в цьому середовищі")
    def test_six_observations_match_the_numbers(self):
        import re

        import pandas as pd

        rows = {}
        for line in self.DOC.read_text(encoding="utf-8").splitlines():
            found = re.match(
                r"\|\s*`([^`]+)`\s*\|\s*(вище|нижче) DMSO\s*\|"
                r"\s*(?:\*\*)?([-+]?[\d.]+)(?:\*\*)?\s*\|"
                r"\s*(?:\*\*)?(монотонний|немонотонний)(?:\*\*)?\s*\|",
                line.strip())
            if found:
                rows[found.group(1)] = (found.group(2) + " DMSO",
                                        float(found.group(3)),
                                        found.group(4) == "монотонний")
        self.assertEqual(len(rows), 6, f"у документі має бути 6 спостережень, а не {len(rows)}")

        data = pd.read_csv(self.TABLE).set_index("feature")
        usable = set(data.index[data.usable_for_elimination])
        self.assertEqual(set(rows), usable, "у документі не ті ознаки, що придатні за даними")
        for feature, (direction, z, monotonic) in rows.items():
            row = data.loc[feature]
            self.assertEqual(direction, row.direction_EC80, feature)
            self.assertAlmostEqual(z, float(row.z_EC80), places=2, msg=feature)
            self.assertEqual(monotonic, bool(row.monotonic),
                             f"{feature}: документ каже монотонний={monotonic}, "
                             f"дані кажуть {bool(row.monotonic)}")


if __name__ == "__main__":
    unittest.main()
