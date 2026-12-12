"""Tests of scripts/measure_hsqc_offsets.py on small synthetic peak tables (numbers only, no
molecules). Run from the repository root:
    python3 -I -m unittest discover -s scripts -p 'test_measure_hsqc_offsets.py'
"""

import io
import os
import sys
import unittest

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))

import measure_hsqc_offsets as m  # noqa: E402


def row(entry, kind, h="-", c="-", h_atoms="-", c_atoms="-", sample="1"):
    """One bmrb_peaks.tsv line (peak number, phase and integral are not used)."""
    return "\t".join([entry, sample, kind, "1", h, c, "-", "-", h_atoms, c_atoms])


def read(lines, solvents=None):
    peaks = io.StringIO("# header\n" + "\n".join(lines) + "\n")
    cases = io.StringIO(
        "# header\n"
        + "".join(
            f"{entry}\t1\t{solvent}\tname\tsmiles\tatoms\tcounts\n"
            for entry, solvent in (solvents or {}).items()
        )
    )
    return m.read_samples(peaks, cases)


class Quantile(unittest.TestCase):
    def test_nearest_rank(self):
        values = [5, 1, 4, 2, 3]
        self.assertEqual(m.quantile(values, 0.5), 3)
        self.assertEqual(m.quantile(values, 0.9), 5)
        self.assertEqual(m.quantile(values, 0.2), 1)
        self.assertEqual(m.quantile(values, 0.21), 2)
        self.assertEqual(m.quantile([7], 0.95), 7)

    def test_empty_is_none(self):
        self.assertIsNone(m.quantile([], 0.5))


class Matching(unittest.TestCase):
    def test_gaps_are_hsqc_minus_the_nearest_1d_peak_with_the_same_atoms(self):
        samples = read(
            [
                row("e1", "13C", c="30.00", c_atoms="2"),
                row("e1", "13C", c="30.50", c_atoms="2"),  # a split peak: the nearer counts
                row("e1", "13C", c="40.00", c_atoms="3"),
                row("e1", "1H", h="1.000", h_atoms="2"),
                row("e1", "1H", h="2.000", h_atoms="3"),
                row("e1", "HSQC", h="1.010", c="30.40", h_atoms="2", c_atoms="2"),
                row("e1", "HSQC", h="1.990", c="39.80", h_atoms="3", c_atoms="3"),
            ],
            {"e1": "D2O"},
        )
        gaps = m.matched_gaps(samples[("e1", "1")])
        self.assertEqual([round(g, 6) for g in gaps["13C"]], [-0.1, -0.2])
        self.assertEqual([round(g, 6) for g in gaps["1H"]], [0.01, -0.01])

    def test_atom_lists_match_in_any_order(self):
        samples = read(
            [
                row("e1", "13C", c="20.0", c_atoms="3,1"),
                row("e1", "HSQC", h="1.0", c="20.2", h_atoms="1,3", c_atoms="1,3"),
            ]
        )
        self.assertEqual([round(g, 6) for g in m.matched_gaps(samples[("e1", "1")])["13C"]], [0.2])

    def test_peaks_without_a_1d_partner_or_assignment_are_unmatched(self):
        samples = read(
            [
                row("e1", "13C", c="20.0", c_atoms="1"),
                row("e1", "13C", c="25.0"),  # unassigned: never a partner
                row("e1", "HSQC", h="1.0", c="25.0", h_atoms="2", c_atoms="2"),
                row("e1", "HSQC", h="1.0", c="20.0"),  # unassigned HSQC peak
            ]
        )
        sample = samples[("e1", "1")]
        gaps = m.matched_gaps(sample)
        self.assertEqual(gaps["13C"], [])
        self.assertEqual(m.unmatched(sample), {"13C": 2, "1H": 2})

    def test_samples_are_kept_apart_and_carry_their_solvent(self):
        samples = read(
            [
                row("e1", "13C", c="20.0", c_atoms="1"),
                row("e2", "HSQC", h="1.0", c="20.3", h_atoms="1", c_atoms="1"),
                row("e1", "HSQC", h="1.0", c="20.1", h_atoms="1", c_atoms="1"),
            ],
            {"e1": "CDCl3", "e2": "D2O"},
        )
        self.assertEqual([round(g, 6) for g in m.matched_gaps(samples[("e1", "1")])["13C"]], [0.1])
        self.assertEqual(m.matched_gaps(samples[("e2", "1")])["13C"], [])
        self.assertEqual(samples[("e1", "1")].solvent, "CDCl3")
        self.assertEqual(m.solvent_group(samples[("e2", "1")].solvent), "D2O")
        self.assertEqual(m.solvent_group("(CD3)2SO"), "other")


class Decomposition(unittest.TestCase):
    def test_a_constant_shift_per_sample_is_removed(self):
        # Gaps 0.30, 0.31, 0.29, 0.30: offset 0.30 (the median), residuals 0, 0.01, 0.01, 0.
        offset, residuals = m.split_offset([0.30, 0.31, 0.29, 0.30])
        self.assertAlmostEqual(offset, 0.30)
        self.assertEqual(sorted(round(r, 6) for r in residuals), [0.0, 0.0, 0.01, 0.01])

    def test_gross_gaps_are_left_out_and_small_samples_have_no_offset(self):
        self.assertTrue(m.is_gross("13C", 5.01))
        self.assertFalse(m.is_gross("13C", -5.0))
        self.assertTrue(m.is_gross("1H", -0.51))
        self.assertFalse(m.is_gross("1H", 0.5))
        self.assertIsNone(m.split_offset([0.1, 0.2]))


class Bootstrap(unittest.TestCase):
    def test_same_seed_same_interval(self):
        groups = [[0.1, 0.2], [0.3], [0.05, 0.4, 0.2], [0.6]]
        first = m.bootstrap(groups, lambda v: m.quantile(v, 0.5), seed=7, reps=200)
        second = m.bootstrap(groups, lambda v: m.quantile(v, 0.5), seed=7, reps=200)
        self.assertEqual(first, second)
        low, high = first
        self.assertLessEqual(low, high)
        self.assertGreaterEqual(low, 0.05)
        self.assertLessEqual(high, 0.6)

    def test_one_group_has_no_spread(self):
        self.assertEqual(m.bootstrap([[1.0, 2.0, 3.0]], lambda v: m.quantile(v, 0.5), 1, 50), (2.0, 2.0))


if __name__ == "__main__":
    unittest.main()
