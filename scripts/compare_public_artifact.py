#!/usr/bin/env python3
"""Cell-by-cell diff of the public full-run artifact zip vs committed tables.

Usage: python3 scripts/compare_public_artifact.py <artifact.zip>

Exits non-zero if any non-timing cell differs by more than 1e-12 or any
non-numeric cell differs at all. Timing columns (latency_ms,
latency_mean_ms, runtime_seconds) are reported but excluded from the
verdict, matching scripts/compare_rerun.py.
"""
import csv
import io
import json
import os
import sys
import zipfile
from collections import Counter

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
TIMING = {"latency_ms", "latency_mean_ms"}


def compare_csv(zf, name):
    art = list(csv.DictReader(io.TextIOWrapper(
        zf.open(name), encoding="utf-8", newline="")))
    with open(os.path.join(ROOT, "results", name), newline="",
              encoding="utf-8") as fh:
        committed = list(csv.DictReader(fh))
    assert len(art) == len(committed), (name, len(art), len(committed))
    assert list(art[0]) == list(committed[0]), (name, "header differs")
    diffs, max_diff, bad = Counter(), {}, []
    for a, b in zip(art, committed):
        for col in a:
            if a[col] == b[col]:
                continue
            diffs[col] += 1
            try:
                d = abs(float(a[col]) - float(b[col]))
            except ValueError:
                bad.append((col, a[col], b[col]))
                continue
            max_diff[col] = max(max_diff.get(col, 0.0), d)
            if col not in TIMING and d > 1e-12:
                bad.append((col, a[col], b[col]))
    print(name, len(art), "rows; differing cells by column:",
          dict(diffs))
    print("  max abs numeric diff:", max_diff)
    return bad


def main(argv):
    if len(argv) != 2:
        print(__doc__)
        return 2
    bad = []
    with zipfile.ZipFile(argv[1]) as zf:
        names = sorted(zf.namelist())
        print("zip contents:", names)
        for name in ("engine_calls_per_call.csv",
                     "engine_calls_aggregate.csv"):
            bad += compare_csv(zf, name)
        art = json.loads(zf.read("engine_calls_summary.json"))
    with open(os.path.join(ROOT, "results",
                           "engine_calls_summary.json")) as fh:
        committed = json.load(fh)
    art_runtime = art.pop("runtime_seconds", None)
    committed_runtime = committed.pop("runtime_seconds", None)
    print("summary runtime_seconds: artifact", art_runtime,
          "committed", committed_runtime)
    if art != committed:
        bad.append(("engine_calls_summary.json", "differs beyond runtime"))
    if bad:
        print("FAIL: differences beyond timing/last-bit float:", bad[:5])
        return 1
    print("OK: artifact differs from committed tables only in timing "
          "fields and last-bit float cells (<=1e-12)")
    return 0


if __name__ == "__main__":
    raise SystemExit(main(sys.argv))
