#!/usr/bin/env python3
"""Proposed FRAGILE/ABSTAIN gate (see API_PATCH.md) + results summariser.

Pure standard library. The gate functions are the executable form of
the proposal and are unit-tested in tests/. The CLI summarises the
committed causal results JSON (headline counts and key findings,
copied verbatim; missing fields are reported, never invented).

Usage:
  python3 scripts/analyze.py [--input results/causal_summary.json]
                             [--output results/analyze_summary.json]
"""
import argparse
import json
import math
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)

# Proposal thresholds (API_PATCH.md). The SE criterion is relative to
# a caller-declared outcome scale; with no declared scale it does not
# fire, exactly as in proposals/causal-diagnostics.patch (an absolute
# outcome-unit SE cutoff would be scale-dependent).
MIN_CELL_FRAGILE = 10
PROPENSITY_LOW = 0.01
PROPENSITY_HIGH = 0.99
SE_FRAGILE_RELATIVE = 0.10


def gate(min_cell, propensity_min, propensity_max, se, estimate,
         outcome_scale=None):
    """Return proposed status + diagnostic fields for one causal call."""
    diagnostics = {
        "min_cell": min_cell,
        "propensity_range": [propensity_min, propensity_max],
        "se": se,
        "sensitivity_flip_margin_se": (abs(estimate)/se if math.isfinite(se) and se>0 else float("inf") if se==0 and estimate!=0 else float("nan")),
    }
    if min_cell == 0:
        status = "ABSTAIN"
    elif (min_cell <= MIN_CELL_FRAGILE
          or propensity_min < PROPENSITY_LOW
          or propensity_max > PROPENSITY_HIGH
          or not math.isfinite(se)
          or (outcome_scale is not None
              and se >= SE_FRAGILE_RELATIVE * outcome_scale)):
        status = "FRAGILE_UNDER_ASSUMPTIONS"
    else:
        status = "IDENTIFIED_UNDER_ASSUMPTIONS"
    return {"status": status, **diagnostics}


def summarise(results):
    """Extract headline fields if present; never invent missing ones."""
    summary = {"keys_present": sorted(results)}
    for key in ("counts", "key_findings", "framing", "engine", "environment"):
        if key in results:
            summary[key] = results[key]
    return summary


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--input", default=os.path.join(ROOT, "results", "causal_summary.json"))
    ap.add_argument("--output", default=os.path.join(ROOT, "results", "analyze_summary.json"))
    args = ap.parse_args(argv)
    if not os.path.exists(args.input):
        print(f"input not found: {args.input}\n"
              "Run scripts/run_all.py first; refusing to fabricate numbers.",
              file=sys.stderr)
        return 2
    with open(args.input, encoding="utf-8") as fh:
        results = json.load(fh)
    summary = summarise(results)
    with open(args.output, "w", encoding="utf-8") as fh:
        json.dump(summary, fh, indent=2, sort_keys=True)
        fh.write("\n")
    print(f"wrote {args.output}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
