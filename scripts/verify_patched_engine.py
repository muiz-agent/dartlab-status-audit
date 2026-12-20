#!/usr/bin/env python3
"""Run TC1-TC6 against a *patched* DartLab causal engine.

Usage (CI does exactly this): check out the pinned upstream commit
31a25e2038fe7c1e89965b9f1e69ca21f9af3a29, apply
proposals/causal-diagnostics.patch, then

    DARTLAB_ENGINE_DIR=<checkout>/engines/six-engine-preview \
        python3 scripts/verify_patched_engine.py

Row constructions are the deterministic population-proportion /
fixed-count constructions already used for the 423 earlier engine
calls in scripts/causal_dtsa.py, so every expected number below is
traceable to results/causal_summary.json:

* TC1: linear_gaussian, gamma=13, N=2000, adjust=[c] (undeclared U).
  Committed engine_grid row: estimate 0.4533714299379439, mincell 266.
* TC2/TC3/TC4/TC5: linear_gaussian positivity fixed counts, total
  N=4000, design min cell 2/1/0/1000 (engine_positivity records).
* TC6: linear_gaussian, gamma=16, N=2000, declared adjust=[c, u]
  (engine_declared_oracle record: estimate exactly -3.0).

Against the *unpatched* engine this script must fail, because the
diagnostic fields do not exist there; that is the point of TC1-TC3.
"""
import math
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import causal_dtsa as cd  # noqa: E402  (imports causal via DARTLAB_ENGINE_DIR)

DIAGNOSTICS = ("min_cell", "propensity_range", "se",
               "sensitivity_flip_margin_se")
FAILURES = []


def check(case, condition, detail):
    print(("PASS" if condition else "FAIL"), case, detail)
    if not condition:
        FAILURES.append(case)


def expect(case, result, status, estimate=None, min_cell=None):
    check(case, result.get("status") == status,
          "status=%s expected=%s" % (result.get("status"), status))
    if status == "ABSTAIN":
        check(case, "estimate" not in result,
              "ABSTAIN carries no estimate")
        return result
    for field in DIAGNOSTICS:
        check(case, field in result, "diagnostic field %s present" % field)
    if estimate is not None:
        check(case,
              math.isclose(result.get("estimate", float("nan")), estimate,
                           rel_tol=0.0, abs_tol=1e-12),
              "estimate=%r expected=%r" % (result.get("estimate"), estimate))
        margin=result.get("sensitivity_flip_margin_se", float("nan"))
        se=result.get("se", float("nan"))
        expected=(abs(estimate)/se if se==se and se>0 else
                  float("inf") if se==0 and estimate!=0 else float("nan"))
        check(case, margin==expected or (math.isnan(margin) and math.isnan(expected)) or math.isclose(margin,expected,rel_tol=0.0,abs_tol=1e-12),
              "sensitivity_flip_margin_se=%r expected=%r" % (margin,expected))
    if min_cell is not None:
        check(case, result.get("min_cell") == min_cell,
              "min_cell=%r expected=%r" % (result.get("min_cell"), min_cell))
    lo, hi = result.get("propensity_range", (None, None))
    check(case, lo is not None and 0.0 <= lo <= hi <= 1.0,
          "propensity_range=%r" % (result.get("propensity_range"),))
    check(case, isinstance(result.get("se"), float) and (result["se"] >= 0.0 or math.isnan(result["se"])),
          "se=%r" % (result.get("se"),))
    return result


def main():
    if not os.environ.get("DARTLAB_ENGINE_DIR"):
        print("Set DARTLAB_ENGINE_DIR to the patched upstream "
              "engines/six-engine-preview checkout", file=sys.stderr)
        return 2

    # TC1: undeclared U, gamma=13, N=2000. Overlap is healthy, so the
    # status honestly stays IDENTIFIED; the sensitivity companion is
    # the new signal. Estimate/mincell are the committed grid row.
    ca = cd.cell_arrays("linear_gaussian", 13)
    counts = cd.largest_remainder_counts(ca["prob"], 2000)
    result = cd.causal.estimate(dict(cd.C_PROTOCOL),
                                cd.rows_from_counts(ca, counts, False))
    expect("TC1", result, "IDENTIFIED_UNDER_ASSUMPTIONS",
           estimate=0.4533714299379439, min_cell=266)
    check("TC1", result.get("propensity_range") == [0.464, 0.734],
          "propensity_range=%r expected=[0.464, 0.734]"
          % (result.get("propensity_range"),))

    # TC2-TC5: positivity fixed counts (total N=4000).
    for case, design_min, status in (
            ("TC2", 2, "FRAGILE_UNDER_ASSUMPTIONS"),
            ("TC3", 1, "FRAGILE_UNDER_ASSUMPTIONS"),
            ("TC4", 0, "ABSTAIN"),
            ("TC5", 1000, "IDENTIFIED_UNDER_ASSUMPTIONS")):
        ca, counts = cd.positivity_fixed_counts("linear_gaussian",
                                                design_min)
        result = cd.causal.estimate(
            dict(cd.C_PROTOCOL), cd.rows_from_counts(ca, counts, False))
        if case == "TC3":
            check(case, math.isnan(result.get("se", 0.0)),
                  "se=%r expected=nan for one-row arm" % (result.get("se"),))
        if status == "ABSTAIN":
            expect(case, result, status)
        else:
            expect(case, result, status, estimate=-3.0,
                   min_cell=design_min)

    # TC6: declared-U oracle control, gamma=16, N=2000.
    protocol = cd.protocol(
        ["c", "u"], ["t", "y", "c", "u"],
        [["c", "t"], ["c", "y"], ["u", "t"], ["u", "y"], ["t", "y"]],
        ["c", "u"])
    ca = cd.cell_arrays("linear_gaussian", 16)
    counts = cd.largest_remainder_counts(ca["prob"], 2000)
    result = cd.causal.estimate(dict(protocol),
                                cd.rows_from_counts(ca, counts, True))
    expect("TC6", result, "IDENTIFIED_UNDER_ASSUMPTIONS",
           estimate=-3.0, min_cell=77)

    if FAILURES:
        print("patched-engine acceptance FAILED:", sorted(set(FAILURES)),
              file=sys.stderr)
        return 1
    print("patched-engine acceptance TC1-TC6: all checks passed")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
