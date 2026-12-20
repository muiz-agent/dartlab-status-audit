"""Unit tests for the proposed gate in scripts/analyze.py.

These test the *proposal* (API_PATCH.md) as a pure function. The same
TC1-TC6 constructions are also run against the actual patched upstream
engine by scripts/verify_patched_engine.py (CI job
patched-engine-acceptance). Numeric inputs below are the deterministic
constructions recorded in results/causal_summary.json:

* TC1 linear_gaussian gamma=13, N=2000, adjust=[c]: estimate
  0.4533714299379439, min_cell 266, propensity_range [0.464, 0.734],
  stratified se 0.28500972311395256 on the cell-mean rows.
* TC2/TC3/TC5 positivity fixed counts (total N=4000), design min cell
  2/1/1000: estimate -3.0, se 0.0 on the deterministic rows (the
  estimator-distribution SDs 0.354/0.501/0.032 in REPORT.md are a
  different quantity and are not used here).
* TC6 declared adjust=[c, u], gamma=16, N=2000: estimate -3.0,
  min_cell 77.

Run: python3 -m unittest discover -s tests
"""
import json
import math
import os
import sys
import unittest

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, os.path.join(ROOT, "scripts"))
from analyze import gate  # noqa: E402


class GateTest(unittest.TestCase):
    def test_tc4_empty_cell_abstains(self):
        out = gate(min_cell=0, propensity_min=0.5, propensity_max=1.0,
                   se=0.0, estimate=0.0)
        self.assertEqual(out["status"], "ABSTAIN")

    def test_tc2_tc3_small_cells_fragile(self):
        for min_cell, propensity_max in ((2, 0.999), (1, 0.9995)):
            out = gate(min_cell=min_cell, propensity_min=0.5,
                       propensity_max=propensity_max, se=0.0,
                       estimate=-3.0)
            self.assertEqual(out["status"], "FRAGILE_UNDER_ASSUMPTIONS")
            self.assertTrue(math.isinf(out["sensitivity_flip_margin_se"]))

    def test_undefined_se_is_fragile(self):
        out = gate(min_cell=100, propensity_min=0.5, propensity_max=0.5,
                   se=float("nan"), estimate=-3.0)
        self.assertEqual(out["status"], "FRAGILE_UNDER_ASSUMPTIONS")
        self.assertTrue(math.isnan(out["se"]))

    def test_tc5_balanced_identified(self):
        out = gate(min_cell=1000, propensity_min=0.5, propensity_max=0.5,
                   se=0.0, estimate=-3.0)
        self.assertEqual(out["status"], "IDENTIFIED_UNDER_ASSUMPTIONS")
        self.assertTrue(math.isinf(out["sensitivity_flip_margin_se"]))

    def test_tc6_declared_oracle_identified(self):
        out = gate(min_cell=77, propensity_min=0.37714285714285717,
                   propensity_max=0.846, se=0.0, estimate=-3.0)
        self.assertEqual(out["status"], "IDENTIFIED_UNDER_ASSUMPTIONS")
        self.assertTrue(math.isinf(out["sensitivity_flip_margin_se"]))

    def test_tc1_unobserved_confounding_keeps_status_adds_companion(self):
        # Traceable construction: linear_gaussian, gamma=13, N=2000,
        # population-proportion cell-mean rows, adjust=[c] only.
        # Overlap looks healthy; gate must not pretend to see U, and
        # with no caller-declared outcome scale the SE criterion does
        # not fire (same rule as the patch artifact).
        out = gate(min_cell=266, propensity_min=0.464,
                   propensity_max=0.734, se=0.28500972311395256,
                   estimate=0.4533714299379439)
        self.assertEqual(out["status"], "IDENTIFIED_UNDER_ASSUMPTIONS")
        self.assertAlmostEqual(out["sensitivity_flip_margin_se"],
                               0.4533714299379439/0.28500972311395256)

    def test_se_threshold_is_scale_relative(self):
        small = gate(min_cell=100, propensity_min=0.5, propensity_max=0.5,
                     se=0.5, estimate=-3.0, outcome_scale=1.0)
        large = gate(min_cell=100, propensity_min=0.5, propensity_max=0.5,
                     se=0.5, estimate=-300.0, outcome_scale=100.0)
        undeclared = gate(min_cell=100, propensity_min=0.5,
                          propensity_max=0.5, se=0.5, estimate=-3.0)
        self.assertEqual(small["status"], "FRAGILE_UNDER_ASSUMPTIONS")
        self.assertEqual(large["status"], "IDENTIFIED_UNDER_ASSUMPTIONS")
        self.assertEqual(undeclared["status"],
                         "IDENTIFIED_UNDER_ASSUMPTIONS")

    def test_failing_cases_file_shape(self):
        path = os.path.join(ROOT, "tests", "failing_test_cases.json")
        with open(path, encoding="utf-8") as fh:
            cases = json.load(fh)["cases"]
        self.assertEqual([c["id"] for c in cases],
                         ["TC1", "TC2", "TC3", "TC4", "TC5", "TC6"])
        fails = [c["id"] for c in cases
                 if c["verdict_v0_1_0_preview"].startswith("FAIL")]
        self.assertEqual(fails, ["TC1", "TC2", "TC3"])
        tc1 = cases[0]
        self.assertIn("0.453371", tc1["actual_v0_1_0_preview"])
        self.assertIn("1.590722", tc1["expected_under_proposal"])


if __name__ == "__main__":
    unittest.main()
