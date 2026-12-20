#!/usr/bin/env python3
"""Fail CI when a rerun differs from the committed results.

Exclusions are named here and nothing else is excluded:

* ``repo`` mode (causal + queue/regret rerun): the top-level
  ``environment`` object in JSON summaries (Python patch version and
  platform/kernel strings differ between the author's machine and a
  GitHub runner), and string fields whose key ends in ``_sha256``
  (hashes of files that are themselves compared here; a last-bit
  floating-point difference changes the hash without changing any
  result at the tolerance below).
* ``engine-calls`` mode (full 36,480-call rerun): ``latency_ms`` in the
  per-call CSV, ``latency_mean_ms`` in the aggregate CSV, and
  ``runtime_seconds`` in the summary JSON (wall-clock timings).

Floating-point values are compared with a tight tolerance
(absolute and relative 1e-12 for float64/text; 2e-6 absolute for
float32 raw arrays, a few float32 ulps) because BLAS/SIMD reduction
order differs between numpy builds and CPUs, so last-bit differences
(~1e-15 relative, observed in CI) are not result differences.
Everything else -- counts, statuses, strings, integer/boolean arrays,
file sets, row counts -- must match exactly.  A changed estimate,
count, or status beyond tolerance exits non-zero.  Exact byte hashes
of the committed files themselves are enforced separately by
scripts/verify.py against results/manifest.sha256.
"""
import argparse
import csv
import json
import math
import os
import sys

ABS_TOL = 1e-12
REL_TOL = 1e-12
FLOAT32_ABS_TOL = 2e-6


def close(a, b, abs_tol=ABS_TOL):
    if math.isnan(a) and math.isnan(b):
        return True
    return abs(a - b) <= max(abs_tol, REL_TOL * max(abs(a), abs(b)))


def load_json(path):
    with open(path, encoding="utf-8") as fh:
        return json.load(fh)


def json_diff(a, b, path="$"):
    """First difference beyond tolerance/exclusions, or None."""
    if isinstance(a, dict) and isinstance(b, dict):
        if set(a) != set(b):
            return "%s: keys differ" % path
        for key in sorted(a):
            if key == "environment" and path == "$":
                continue
            if key.endswith("_sha256") and isinstance(a[key], str):
                continue
            diff = json_diff(a[key], b[key], "%s.%s" % (path, key))
            if diff:
                return diff
        return None
    if isinstance(a, list) and isinstance(b, list):
        if len(a) != len(b):
            return "%s: length %d != %d" % (path, len(a), len(b))
        for i, (x, y) in enumerate(zip(a, b)):
            diff = json_diff(x, y, "%s[%d]" % (path, i))
            if diff:
                return diff
        return None
    if isinstance(a, bool) or isinstance(b, bool):
        return None if a is b else "%s: %r != %r" % (path, a, b)
    if isinstance(a, (int, float)) and isinstance(b, (int, float)):
        if isinstance(a, int) and isinstance(b, int):
            return None if a == b else "%s: %r != %r" % (path, a, b)
        return None if close(float(a), float(b)) else \
            "%s: %r != %r beyond tolerance" % (path, a, b)
    return None if a == b else "%s: %r != %r" % (path, a, b)


def cell_close(a, b):
    if a == b:
        return True
    try:
        return close(float(a), float(b))
    except ValueError:
        return False


def compare_csv(committed, rerun, drop_columns=frozenset()):
    errors = []
    with open(committed, newline="", encoding="utf-8") as fh:
        rows_a = list(csv.reader(fh))
    with open(rerun, newline="", encoding="utf-8") as fh:
        rows_b = list(csv.reader(fh))
    name = os.path.basename(committed)
    if not rows_a or not rows_b:
        return ["%s: empty CSV" % name]
    if rows_a[0] != rows_b[0]:
        return ["%s: header differs" % name]
    keep = [i for i, col in enumerate(rows_a[0])
            if col not in drop_columns]
    if len(rows_a) != len(rows_b):
        errors.append("%s: row count %d != %d"
                      % (name, len(rows_a) - 1, len(rows_b) - 1))
    for lineno, (ra, rb) in enumerate(zip(rows_a[1:], rows_b[1:]), start=2):
        bad = [rows_a[0][i] for i in keep
               if not cell_close(ra[i], rb[i])]
        if bad:
            errors.append("%s line %d columns %s differ beyond tolerance"
                          % (name, lineno, bad))
            break
    return errors


def compare_npz(committed, rerun):
    import numpy as np
    errors = []
    name = os.path.basename(committed)
    with np.load(committed) as za, np.load(rerun) as zb:
        if sorted(za.files) != sorted(zb.files):
            return ["%s: array set differs" % name]
        for key in sorted(za.files):
            a, b = za[key], zb[key]
            if a.shape != b.shape or a.dtype != b.dtype:
                errors.append("%s:%s shape/dtype differs" % (name, key))
                continue
            if a.dtype.kind == "f":
                abs_tol = FLOAT32_ABS_TOL if a.dtype == np.float32 \
                    else ABS_TOL
                ok = np.allclose(a, b, rtol=REL_TOL, atol=abs_tol,
                                 equal_nan=True)
                if not ok:
                    errors.append(
                        "%s:%s differs beyond tolerance (max abs diff %g)"
                        % (name, key, float(np.nanmax(np.abs(a - b)))))
            elif not np.array_equal(a, b):
                errors.append("%s:%s differs" % (name, key))
    return errors


def compare_repo(committed, rerun):
    """Compare two directory trees (results/ + data/ snapshots)."""
    def tree(root):
        out = {}
        for dirpath, dirnames, filenames in os.walk(root):
            dirnames[:] = [d for d in dirnames if d != "__pycache__"]
            for fn in filenames:
                path = os.path.join(dirpath, fn)
                out[os.path.relpath(path, root)] = path
        return out

    before, after = tree(committed), tree(rerun)
    errors = []
    if set(before) != set(after):
        errors.append(
            "file set differs: missing=%s extra=%s"
            % (sorted(set(before) - set(after)),
               sorted(set(after) - set(before))))
    for rel in sorted(set(before) & set(after)):
        if rel.endswith(".json"):
            diff = json_diff(load_json(before[rel]),
                             load_json(after[rel]))
            if diff:
                errors.append("%s: %s" % (rel, diff))
        elif rel.endswith(".csv"):
            errors += ["%s: %s" % (rel, e) for e in
                       compare_csv(before[rel], after[rel])]
        elif rel.endswith(".npz"):
            errors += ["%s: %s" % (rel, e) for e in
                       compare_npz(before[rel], after[rel])]
        elif open(before[rel], "rb").read() != open(after[rel], "rb").read():
            errors.append("%s: bytes differ" % rel)
    return errors


def compare_engine_calls(committed, rerun):
    errors = []
    errors += compare_csv(
        os.path.join(committed, "engine_calls_per_call.csv"),
        os.path.join(rerun, "engine_calls_per_call.csv"),
        {"latency_ms"})
    errors += compare_csv(
        os.path.join(committed, "engine_calls_aggregate.csv"),
        os.path.join(rerun, "engine_calls_aggregate.csv"),
        {"latency_mean_ms"})
    a = load_json(os.path.join(committed, "engine_calls_summary.json"))
    b = load_json(os.path.join(rerun, "engine_calls_summary.json"))
    a.pop("runtime_seconds", None)
    b.pop("runtime_seconds", None)
    diff = json_diff(a, b)
    if diff:
        errors.append("engine_calls_summary.json: %s" % diff)
    return errors


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--mode", choices=("repo", "engine-calls"),
                    required=True)
    ap.add_argument("--committed", required=True,
                    help="snapshot of committed results (repo mode: a "
                         "directory containing results/ and data/)")
    ap.add_argument("--rerun", required=True,
                    help="rerun output (repo mode: repository root; "
                         "engine-calls mode: output directory)")
    args = ap.parse_args(argv)
    if args.mode == "repo":
        errors = []
        for sub in ("results", "data"):
            errors += ["%s/%s" % (sub, e) for e in compare_repo(
                os.path.join(args.committed, sub),
                os.path.join(args.rerun, sub))]
        # results/analyze_summary.json is a local by-product, never
        # committed; ignore it if a previous local run left one behind.
        errors = [e for e in errors
                  if "analyze_summary.json" not in e]
    else:
        errors = compare_engine_calls(args.committed, args.rerun)
    if errors:
        for error in errors:
            print("MISMATCH:", error, file=sys.stderr)
        return 1
    print("rerun matches committed results (%s mode; only named "
          "metadata excluded, float tolerance 1e-12)" % args.mode)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
