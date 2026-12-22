"""Tests of scripts/build_bench_case.py: which BMRB cases are eligible, their order, and the
walk over PubChem searches (docs/methods/benchmark_real_case.md). The peak lists are small
synthetic tables and PubChem is replaced by a stand-in, so no network is needed. Run from the
repository root with the pinned venv (scripts/install_reference_tools.sh):
    ~/.local/share/arise-reference/bin/python -I -m unittest discover -s scripts -p 'test_build_bench_case.py'
"""

import os
import sys
import unittest
from pathlib import Path

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))

import build_bench_case as b  # noqa: E402

REPO = Path(__file__).resolve().parent.parent

FULL = ["13C", "DEPT135", "DEPT90", "HSQC"]


def case(entry, sample="1", smiles="structure"):
    """One bmrb_cases.tsv line; only entry, sample and the structure are read."""
    return "\t".join([entry, sample, "D2O", "name", smiles, "atoms", "counts"])


def peak(entry, kind, sample="1", h_atoms="1", c_atoms="2"):
    """One bmrb_peaks.tsv or bmrb_hmbc.tsv line."""
    return "\t".join([entry, sample, kind, "1", "1.0", "20.0", "-", "-", h_atoms, c_atoms])


def lists(entry, kinds, sample="1"):
    return [peak(entry, kind, sample) for kind in kinds]


def hmbc(entry, assigned, unassigned=0, sample="1"):
    return ([peak(entry, "HMBC", sample) for _ in range(assigned)]
            + [peak(entry, "HMBC", sample, c_atoms="-") for _ in range(unassigned)])


def text(lines):
    return "# header\n" + "\n".join(lines) + "\n"


def eligible(cases, peaks, hmbc_lines):
    return b.eligible_cases(text(cases), text(peaks), text(hmbc_lines))


class Eligibility(unittest.TestCase):
    def test_a_case_with_every_list_and_assigned_hmbc_is_eligible(self):
        found = eligible([case("bmse1")], lists("bmse1", FULL), hmbc("bmse1", 3))
        self.assertEqual(found, [b.Case("bmse1", "1", 3, "structure")])

    def test_each_missing_list_makes_a_case_ineligible(self):
        for missing in FULL:
            with self.subTest(missing=missing):
                kinds = [k for k in FULL if k != missing]
                self.assertEqual(
                    eligible([case("bmse1")], lists("bmse1", kinds), hmbc("bmse1", 3)), [])

    def test_dept135_alone_is_not_enough(self):
        found = eligible([case("bmse1")], lists("bmse1", ["13C", "DEPT135", "HSQC"]),
                         hmbc("bmse1", 3))
        self.assertEqual(found, [])

    def test_only_cross_peaks_assigned_on_both_axes_count(self):
        found = eligible([case("bmse1")], lists("bmse1", FULL),
                         hmbc("bmse1", 2, unassigned=5)
                         + [peak("bmse1", "HMBC", h_atoms="-")])
        self.assertEqual([c.hmbc for c in found], [2])

    def test_an_hmbc_list_without_an_assigned_cross_peak_is_ineligible(self):
        found = eligible([case("bmse1")], lists("bmse1", FULL), hmbc("bmse1", 0, unassigned=4))
        self.assertEqual(found, [])

    def test_lists_on_another_sample_do_not_count(self):
        found = eligible([case("bmse1", sample="1")],
                         lists("bmse1", ["13C", "HSQC"]) + lists("bmse1", FULL, sample="2"),
                         hmbc("bmse1", 3, sample="2"))
        self.assertEqual(found, [])

    def test_peaks_of_an_entry_that_is_not_a_case_are_ignored(self):
        found = eligible([case("bmse1")], lists("bmse1", FULL) + lists("bmse9", FULL),
                         hmbc("bmse1", 1) + hmbc("bmse9", 7))
        self.assertEqual([c.entry for c in found], ["bmse1"])

    def test_a_list_kind_the_method_does_not_know_stops_the_build(self):
        with self.assertRaises(SystemExit):
            eligible([case("bmse1")], lists("bmse1", FULL + ["NOESY"]), hmbc("bmse1", 1))


class Order(unittest.TestCase):
    def test_most_assigned_hmbc_cross_peaks_first(self):
        cases = [b.Case("bmse1", "1", 2, "s"), b.Case("bmse2", "1", 9, "s"),
                 b.Case("bmse3", "1", 5, "s")]
        self.assertEqual([c.entry for c in b.ordered(cases)], ["bmse2", "bmse3", "bmse1"])

    def test_ties_by_entry_then_sample_as_a_number(self):
        cases = [b.Case("bmse2", "1", 4, "s"), b.Case("bmse1", "10", 4, "s"),
                 b.Case("bmse1", "2", 4, "s")]
        self.assertEqual([(c.entry, c.sample) for c in b.ordered(cases)],
                         [("bmse1", "2"), ("bmse1", "10"), ("bmse2", "1")])


class Verdict(unittest.TestCase):
    def test_the_row_bounds_are_inclusive(self):
        self.assertEqual(b.verdict(b.MIN_ROWS, True), "taken")
        self.assertEqual(b.verdict(b.MAX_ROWS, True), "taken")
        self.assertEqual(b.verdict(b.MIN_ROWS - 1, True), "too few rows")
        self.assertEqual(b.verdict(b.MAX_ROWS + 1, True), "too many rows")

    def test_the_bounds_are_the_chemists(self):
        self.assertEqual((b.MIN_ROWS, b.MAX_ROWS), (10000, 15000))

    def test_a_search_without_the_structure_is_not_taken(self):
        self.assertEqual(b.verdict(12000, False), "structure not among the cleaned candidates")

    def test_the_row_count_is_judged_before_the_structure(self):
        self.assertEqual(b.verdict(50, False), "too few rows")


class Walk(unittest.TestCase):
    def setUp(self):
        self.fetched = []

    def walk(self, order, rows, found=lambda smiles, formula: True, charged=()):
        def search(formula):
            self.fetched.append(formula)
            return rows[formula]

        def formula_of(smiles):
            return smiles.upper(), smiles in charged

        return b.walk(order, formula_of, search, found)

    def test_stops_at_the_first_case_taken(self):
        order = [b.Case("e1", "1", 9, "f1"), b.Case("e2", "1", 8, "f2"),
                 b.Case("e3", "1", 7, "f3")]
        walked, taken = self.walk(order, {"F1": 500, "F2": 12000, "F3": 12000})
        self.assertEqual(taken.case.entry, "e2")
        self.assertEqual([w.verdict for w in walked], ["too few rows", "taken"])
        self.assertEqual(self.fetched, ["F1", "F2"])

    def test_a_formula_is_searched_once(self):
        order = [b.Case("e1", "1", 9, "f1"), b.Case("e2", "1", 8, "f1")]
        walked, taken = self.walk(order, {"F1": 20000})
        self.assertIsNone(taken)
        self.assertEqual([w.rows for w in walked], [20000, 20000])
        self.assertEqual(self.fetched, ["F1"])

    def test_a_charged_structure_is_recorded_and_not_searched(self):
        order = [b.Case("e1", "1", 9, "f1"), b.Case("e2", "1", 8, "f2")]
        walked, taken = self.walk(order, {"F2": 11000}, charged=("f1",))
        self.assertEqual(walked[0].verdict, "charged")
        self.assertIsNone(walked[0].rows)
        self.assertEqual(taken.case.entry, "e2")
        self.assertEqual(self.fetched, ["F2"])

    def test_the_structure_check_runs_only_on_a_search_of_the_right_size(self):
        checked = []

        def found(smiles, formula):
            checked.append(formula)
            return False

        order = [b.Case("e1", "1", 9, "f1"), b.Case("e2", "1", 8, "f2")]
        walked, taken = self.walk(order, {"F1": 9, "F2": 11000}, found=found)
        self.assertIsNone(taken)
        self.assertEqual(checked, ["F2"])
        self.assertEqual(walked[1].verdict, "structure not among the cleaned candidates")

    def test_walks_every_case_when_none_is_taken(self):
        order = [b.Case(f"e{i}", "1", 9 - i, f"f{i}") for i in range(4)]
        walked, taken = self.walk(order, {f"F{i}": 100 for i in range(4)})
        self.assertIsNone(taken)
        self.assertEqual(len(walked), 4)

    def test_a_limit_stops_a_dry_run_early(self):
        order = [b.Case(f"e{i}", "1", 9 - i, f"f{i}") for i in range(4)]
        walked, _ = b.walk(order, lambda s: (s.upper(), False), lambda f: 1,
                           lambda s, f: True, limit=2)
        self.assertEqual(len(walked), 2)


class Formula(unittest.TestCase):
    def test_charge_agrees_with_rdkits_formula_on_every_committed_case(self):
        # No structure is typed here: the cases come from the committed BMRB extract.
        lines = (REPO / "tests" / "data" / "reference" / "bmrb_cases.tsv").read_text()
        for line in lines.splitlines():
            if line and not line.startswith("#"):
                smiles = line.split("\t")[4]
                formula, charged = b.formula_of(smiles)
                with self.subTest(entry=line.split("\t")[0]):
                    self.assertEqual(charged, formula[-1] in "+-")


if __name__ == "__main__":
    unittest.main()
