#!/usr/bin/env python3
"""Regenerate figures/*.svg from committed results (no new measurement).

Figure 1: FSR (delta=1, stratified) vs gamma, linear DGP, N=8000,
from results/main_summary.csv. Figure 2: estimator SD vs design
min cell (log10 x), linear DGP positivity panel, from
results/positivity_summary.csv (min cell 0 abstains, SD undefined,
so the curve starts at min cell 1).
"""
import csv
import math
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
sys.path.insert(0, HERE)
from plot import svg_line_chart  # noqa: E402


def rows(name):
    with open(os.path.join(ROOT, "results", name), newline="",
              encoding="utf-8") as fh:
        return list(csv.DictReader(fh))


def main():
    fig1 = [(float(r["gamma"]), float(r["fsr_1.0"]))
            for r in rows("main_summary.csv")
            if r["dgp"] == "linear_gaussian" and r["N"] == "8000"
            and r["estimator"] == "stratified"]
    fig1.sort()
    assert len(fig1) == 21, len(fig1)
    fig2 = [(math.log10(float(r["mincell_design"])), float(r["sd"]))
            for r in rows("positivity_summary.csv")
            if r["dgp"] == "linear_gaussian"
            and r["estimator"] == "stratified" and r["sd"] not in ("", "None")
            and float(r["mincell_design"]) >= 1]
    fig2.sort()
    assert len(fig2) == 10, len(fig2)
    os.makedirs(os.path.join(ROOT, "figures"), exist_ok=True)
    out1 = os.path.join(ROOT, "figures", "figure1-fsr-vs-gamma.svg")
    with open(out1, "w", encoding="utf-8") as fh:
        fh.write(svg_line_chart(
            fig1, "False Safe Rate (delta=1) vs gamma, linear DGP N=8000",
            "gamma (unobserved-confounding strength)",
            "FSR delta=1 (stratified)", y_min=0, y_max=1, annotations=[(13,0.0,"gamma=13: 0",-54,-18),(16,0.927,"gamma=16: 0.927",-62,-18)]))
    out2 = os.path.join(ROOT, "figures", "figure2-positivity-sd.svg")
    with open(out2, "w", encoding="utf-8") as fh:
        fh.write(svg_line_chart(
            fig2, "Estimator SD vs min cell, linear DGP positivity panel",
            "log10(design min cell)  [0=1, 1=10, 2=100, 3=1000]",
            "estimator SD (stratified)", y_min=0, annotations=[(0,0.5,"min cell 1: SD 0.500",76,-14),(3,0.032,"min cell 1000: SD 0.032",-84,-18)]))
    print("wrote", out1, len(fig1), "points;", out2, len(fig2), "points")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
