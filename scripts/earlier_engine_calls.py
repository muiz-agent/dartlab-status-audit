#!/usr/bin/env python3
"""Build the 423-row earlier-engine-call table from causal_summary.json.

The 420 individual records stored in the summary are copied without
inventing fields they do not contain.  The three metamorphic base calls
are reconstructed from the eight transform records for each gamma:
their estimate is the shared ``base_estimate``; fields not stored for a
base call (notably ``engine_status``) stay blank and are named in
``missing_fields``.  No seed is stored for any earlier call, so ``seed``
is blank throughout.  The 11 positivity calls are the exception that
proves the rule: ``engine_positivity()`` in causal_dtsa.py hard-codes
dgp="linear_gaussian", ``positivity_fixed_counts`` builds cell arrays
at gamma=0 with fixed targets summing to N=4000, and no rng is used --
they are seedless by construction (deterministic fixed-count cell-mean
rows), so their dgp/gamma/N/true_ate provenance is recovered from the
code and cross-checked against ``positivity_configs`` rather than left
blank.

Usage: python3 scripts/earlier_engine_calls.py [--summary PATH]
       [--output PATH]
Defaults read results/causal_summary.json and write
results/earlier_engine_calls_per_call.csv.
"""
import argparse
import csv
import hashlib
import json
import os
from collections import Counter, defaultdict

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)

FIELDS = [
    "call_id", "call_group", "record_source", "dgp", "gamma", "N",
    "mincell", "row_mode", "engine_status", "engine_estimate",
    "engine_ipw", "formula_estimate", "abs_diff", "status_agrees",
    "engine_reason", "adjust", "true_ate", "transform",
    "base_estimate", "expected", "got", "abs_deviation", "passed",
    "outcome", "message", "seed", "missing_fields",
    "record_completeness",
]


def call_id(row):
    """Deterministic ID from the row's identifying stored fields."""
    # Identifying fields only: estimates are excluded because their
    # last-bit float representation can differ between numpy builds,
    # which must not change a call's identity on rerun.
    key = {k: row.get(k, "") for k in (
        "call_group", "dgp", "gamma", "N", "mincell", "row_mode",
        "transform", "adjust", "outcome")}
    digest = hashlib.sha256(
        json.dumps(key, sort_keys=True, separators=(",", ":")).encode()
    ).hexdigest()
    return "earlier-" + digest[:16]


def finish(row, missing, completeness):
    row = {k: row.get(k, "") for k in FIELDS}
    row["missing_fields"] = ";".join(missing)
    row["record_completeness"] = completeness
    row["call_id"] = call_id(row)
    return row


def build(summary):
    grid = summary["engine_grid"]["rows"]
    positivity = summary["engine_positivity"]
    transforms = summary["metamorphic"]
    oracle = summary["engine_declared_oracle"]
    budget = summary["engine_n16000_budget"]
    counts = {
        "engine_grid": len(grid),
        "engine_positivity": len(positivity),
        "metamorphic_transform": len(transforms),
        "engine_declared_oracle": len(oracle),
        "engine_n16000_budget": 1,
    }
    assert counts == {
        "engine_grid": 378,
        "engine_positivity": 11,
        "metamorphic_transform": 24,
        "engine_declared_oracle": 6,
        "engine_n16000_budget": 1,
    }, counts
    assert sum(counts.values()) == 420, counts

    rows = []
    for r in grid:
        rows.append(finish(
            dict(call_group="engine_grid",
                 record_source="causal_summary.json:engine_grid.rows",
                 dgp=r["dgp"], gamma=r["gamma"], N=r["N"],
                 mincell=r["mincell"], row_mode="cell_mean_population",
                 engine_status=r["engine_status"],
                 engine_estimate=r["engine_estimate"],
                 engine_ipw=r["engine_ipw"],
                 formula_estimate=r["formula_estimate"],
                 abs_diff=r["abs_diff"],
                 status_agrees=str(r["status_agrees"]).lower()),
            ["seed"], "individual_record_seed_not_stored"))

    # Positivity provenance recovered from causal_dtsa.py:
    # engine_positivity() hard-codes "linear_gaussian" and iterates
    # MINCELLS; positivity_fixed_counts() uses cell_arrays(dgp, 0)
    # (gamma=0) and fixed targets {(0,0):1000,(0,1):1000,
    # (1,0):mincell,(1,1):2000-mincell} summing to N=4000, with no
    # rng anywhere -- seedless deterministic cell-mean rows.
    # Cross-check against the stored positivity_configs panel.
    pos_configs = [c for c in summary["positivity_configs"]
                   if c["dgp"] == "linear_gaussian"]
    assert [c["mincell_design"] for c in pos_configs] == \
        [r["mincell"] for r in positivity], pos_configs
    assert all(c["gamma"] == 0 and c["N"] == 4000 for c in pos_configs)
    for r, cfg in zip(positivity, pos_configs):
        rows.append(finish(
            dict(call_group="engine_positivity",
                 record_source="causal_summary.json:engine_positivity"
                               "+provenance_from_causal_dtsa.py",
                 dgp="linear_gaussian", gamma=0, N=4000,
                 mincell=r["mincell"],
                 row_mode="cell_mean_fixed_counts",
                 engine_status=r["engine_status"],
                 engine_estimate="" if r["engine_estimate"] is None
                 else r["engine_estimate"],
                 engine_reason="" if r["engine_reason"] is None
                 else r["engine_reason"],
                 true_ate=cfg["true_ate"]),
            [],
            "individual_record_provenance_recovered_from_code_"
            "seedless_deterministic"))

    for r in transforms:
        rows.append(finish(
            dict(call_group="metamorphic_transform",
                 record_source="causal_summary.json:metamorphic",
                 gamma=r["gamma"], row_mode="row_level_gaussian",
                 engine_estimate=r["got"], transform=r["transform"],
                 base_estimate=r["base_estimate"],
                 expected=r["expected"], got=r["got"],
                 abs_deviation=r["abs_deviation"],
                 passed=str(r["passed"]).lower()),
            ["dgp", "N", "mincell", "engine_status", "seed"],
            "individual_record_dgp_N_mincell_status_seed_not_stored"))

    # Reconstruct the three base calls: one per gamma, estimate is the
    # base_estimate shared by that gamma's eight transform records.
    by_gamma = defaultdict(list)
    for r in transforms:
        by_gamma[r["gamma"]].append(r)
    assert sorted(by_gamma) == [0, 8, 16], sorted(by_gamma)
    for gamma in sorted(by_gamma):
        group = by_gamma[gamma]
        assert len(group) == 8, (gamma, len(group))
        bases = {r["base_estimate"] for r in group}
        assert len(bases) == 1, (gamma, bases)
        rows.append(finish(
            dict(call_group="metamorphic_base_reconstructed",
                 record_source="reconstructed_from_metamorphic_transforms",
                 gamma=gamma, row_mode="row_level_gaussian",
                 engine_estimate=group[0]["base_estimate"],
                 transform="base",
                 base_estimate=group[0]["base_estimate"]),
            ["dgp", "N", "mincell", "engine_status", "seed"],
            "reconstructed_base_status_dgp_N_mincell_seed_not_stored"))

    for r in oracle:
        rows.append(finish(
            dict(call_group="engine_declared_oracle",
                 record_source="causal_summary.json:engine_declared_oracle",
                 dgp=r["dgp"], gamma=r["gamma"], N=r["N"],
                 row_mode="cell_mean_population",
                 engine_status=r["engine_status"],
                 engine_estimate=r["engine_estimate"],
                 adjust=";".join(r["adjust"]), true_ate=r["true_ate"]),
            ["mincell", "seed"],
            "individual_record_mincell_seed_not_stored"))

    rows.append(finish(
        dict(call_group="engine_n16000_budget",
             record_source="causal_summary.json:engine_n16000_budget",
             N=budget["N"], row_mode="cell_mean_population",
             outcome=budget["outcome"], message=budget["message"]),
        ["dgp", "gamma", "mincell", "engine_status",
         "engine_estimate", "seed"],
        "individual_record_call_raised_before_status_or_estimate"))

    assert len(rows) == 423, len(rows)
    assert len({r["call_id"] for r in rows}) == 423
    group_counts = Counter(r["call_group"] for r in rows)
    assert group_counts == {
        "engine_grid": 378,
        "engine_positivity": 11,
        "metamorphic_transform": 24,
        "metamorphic_base_reconstructed": 3,
        "engine_declared_oracle": 6,
        "engine_n16000_budget": 1,
    }, group_counts
    return rows


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--summary", default=os.path.join(
        ROOT, "results", "causal_summary.json"))
    ap.add_argument("--output", default=os.path.join(
        ROOT, "results", "earlier_engine_calls_per_call.csv"))
    args = ap.parse_args()
    with open(args.summary, encoding="utf-8") as fh:
        summary = json.load(fh)
    rows = build(summary)
    with open(args.output, "w", newline="", encoding="utf-8") as fh:
        writer = csv.DictWriter(fh, fieldnames=FIELDS)
        writer.writeheader()
        writer.writerows(rows)
    print(f"wrote {args.output}: {len(rows)} rows "
          "(420 individual records + 3 reconstructed metamorphic bases)")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
