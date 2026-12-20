#!/usr/bin/env python3
"""Independent verification of causal DTSA outputs.

Recomputes metrics from the raw per-seed arrays (a different code path
from causal_dtsa.py's aggregation), checks analytic predictions derived
from first principles, decision loss from stored codes, engine-call
records, and determinism hashes. Exit code 0 iff all checks pass.
Usage: python3 scripts/verify_causal_dtsa.py [results_dir] [data_dir]
Defaults: ../results and ../data relative to this script (repo layout).
"""
import csv, hashlib, json, math, os, sys
from collections import Counter

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
R = sys.argv[1] if len(sys.argv) > 1 else os.path.join(ROOT, "results")
D = sys.argv[2] if len(sys.argv) > 2 else os.path.join(ROOT, "data")
Z95 = 1.959963984540054
fails = []
def check(name, ok, detail=""):
    print(("PASS " if ok else "FAIL ") + name + (f"  {detail}" if detail else ""))
    if not ok:
        fails.append(name)

summary = json.load(open(os.path.join(R, "causal_summary.json")))
det = json.load(open(os.path.join(R, "causal_determinism.json")))
main = np.load(os.path.join(D, "main_raw.npz"))
pos = np.load(os.path.join(D, "positivity_raw.npz"))
dec = np.load(os.path.join(D, "decision_codes.npz"))
EST = list(main["estimators"])

# ---- counts
c = summary["counts"]
check("counts.main_draws", c["main"]["draws"] == 6 * 21 * 6 * 1000 == main["estimates"].shape[0],
      str(c["main"]["draws"]))
check("counts.positivity_draws", c["positivity"]["draws"] == 6 * 11 * 2000 == pos["estimates"].shape[0])
check("counts.decision_draws", c["decision"]["draws"] == 6 * 21 * 3 * 10000 == dec["codes"].shape[0])
check("counts.total", c["total_estimator_distribution_draws"] == 756000 + 132000 + 3780000)
earlier_path = os.path.join(R, "earlier_engine_calls_per_call.csv")
earlier_rows = (list(csv.DictReader(open(earlier_path, newline="")))
                if os.path.exists(earlier_path) else [])
earlier_groups = Counter(r["call_group"] for r in earlier_rows)
earlier_ok = (
    len(summary["engine_grid"]["rows"]) == 378
    and len(summary["engine_positivity"]) == 11
    and len(summary["metamorphic"]) == 24
    and len(summary["engine_declared_oracle"]) == 6
    and isinstance(summary["engine_n16000_budget"], dict)
    and 378 + 11 + 24 + 6 + 1 == 420
    and 420 + 3 == 423
    and len(earlier_rows) == 423
    and len({r["call_id"] for r in earlier_rows}) == 423
    and earlier_groups == {
        "engine_grid": 378,
        "engine_positivity": 11,
        "metamorphic_transform": 24,
        "metamorphic_base_reconstructed": 3,
        "engine_declared_oracle": 6,
        "engine_n16000_budget": 1,
    }
    and [int(r["mincell"]) for r in earlier_rows
         if r["call_group"] == "engine_positivity"]
        == [0, 1, 2, 5, 10, 20, 50, 100, 200, 500, 1000]
    and all(r["dgp"] == "linear_gaussian" and r["gamma"] == "0"
            and r["N"] == "4000"
            and r["row_mode"] == "cell_mean_fixed_counts"
            and not r["seed"] and not r["missing_fields"]
            and "seedless_deterministic" in r["record_completeness"]
            for r in earlier_rows
            if r["call_group"] == "engine_positivity")
    and all(not r["engine_status"]
            and "engine_status" in r["missing_fields"]
            for r in earlier_rows
            if r["call_group"] == "metamorphic_base_reconstructed"))
check("counts.engine_calls",
      c["actual_engine_calls"] == 378 + 11 + 27 + 6 + 1 == 423
      and earlier_ok,
      f"earlier_csv_rows={len(earlier_rows)} groups={dict(earlier_groups)}")

# ---- recompute main metrics from raw float32 arrays
est, se = main["estimates"].astype(float), main["standard_errors"].astype(float)
seeds = int(main["seeds_per_config"])
worst = dict(bias=0.0, rmse=0.0, flip=0.0, coverage=0.0, emit=0.0)
for cfg in summary["main_configs"]:
    i = cfg["config_id"]; sl = slice(i * seeds, (i + 1) * seeds)
    true = cfg["true_ate"]
    for j, name in enumerate(EST):
        e, s = est[sl, j], se[sl, j]
        em = np.isfinite(e); m = cfg["metrics"][name]
        worst["emit"] = max(worst["emit"], abs(em.mean() - m["emit_rate"]))
        if em.any() and m["bias"] is not None:
            worst["bias"] = max(worst["bias"], abs((e[em] - true).mean() - m["bias"]))
            worst["rmse"] = max(worst["rmse"],
                                abs(np.sqrt(((e[em] - true) ** 2).mean()) - m["rmse"]))
            worst["flip"] = max(worst["flip"], abs(
                (np.sign(e[em]) != np.sign(true)).mean() - m["flip_rate"]))
        ci = em & np.isfinite(s)
        if ci.any() and m["ci_coverage"] is not None:
            cov = (np.abs(e[ci] - true) <= Z95 * s[ci]).mean()
            worst["coverage"] = max(worst["coverage"], abs(cov - m["ci_coverage"]))
check("raw_recompute.main_metrics", worst["bias"] < 5e-6 and worst["rmse"] < 5e-6
      and worst["flip"] < 1e-9 and worst["emit"] < 1e-9 and worst["coverage"] <= 0.002,
      str({k: f"{v:.2e}" for k, v in worst.items()}))

# IPW == stratified on raw draws
both = np.isfinite(est[:, 1]) & np.isfinite(est[:, 2])
ipw_diff = float(np.abs(est[both, 1] - est[both, 2]).max())
check("raw.ipw_equals_stratified", ipw_diff < 1e-5, f"max|diff|={ipw_diff:.2e} (float32 raw)")

# ---- analytic linear-DGP bias slope from first principles
def sigmoid(x):
    return 1.0 / (1.0 + math.exp(-x))
slope = 0.0
for c_ in (0, 1):
    prev = {}
    for t in (0, 1):
        num = den = 0.0
        for u in (0, 1):
            pu = (0.3 + 0.2 * c_) if u else (0.7 - 0.2 * c_)
            e = sigmoid(-0.5 + 1.0 * c_ + 1.2 * u)
            w = pu * (e if t else 1 - e)
            num += w * u; den += w
        prev[t] = num / den
    slope += 0.5 * (prev[1] - prev[0])
fit = summary["key_findings"]["linear_bias_slope_per_gamma_N8000"]
check("analytic.linear_slope", abs(fit - slope) < 0.01,
      f"analytic={slope:.6f} fitted={fit:.6f} flip_gamma={3/slope:.3f}")
cfg16 = next(x for x in summary["main_configs"] if x["dgp"] == "linear_gaussian"
             and x["gamma"] == 16 and x["N"] == 16000)
check("analytic.linear_bias_gamma16_N16000",
      abs(cfg16["metrics"]["stratified"]["bias"] - 16 * slope) < 0.03,
      f"bias={cfg16['metrics']['stratified']['bias']:.4f} predicted={16*slope:.4f}")

# oracle unbiased at gamma=16, all DGPs, N=16000 (where it emits)
ok, detail = True, []
for cfg in summary["main_configs"]:
    if cfg["gamma"] == 16 and cfg["N"] == 16000:
        m = cfg["metrics"]["oracle"]
        detail.append(f"{cfg['dgp']}:bias={m['bias']:.4f},emit={m['emit_rate']:.3f}")
        tol = 0.02 if cfg["dgp"] != "binary_probit" else 0.005
        ok &= m["bias"] is not None and abs(m["bias"]) < tol
check("analytic.oracle_unbiased_gamma16", ok, "; ".join(detail))

# ---- positivity analytic SD (linear, gamma=0, sigma=1, fixed counts)
pseeds = int(pos["seeds_per_config"])
ok, detail = True, []
for cfg in summary["positivity_configs"]:
    if cfg["dgp"] != "linear_gaussian":
        continue
    mcell = cfg["mincell_design"]; i = cfg["config_id"]
    e = pos["estimates"][i * pseeds:(i + 1) * pseeds, 1].astype(float)
    if mcell == 0:
        ok &= not np.isfinite(e).any()
        detail.append("m=0:all-abstain")
        continue
    analytic = math.sqrt(0.25 * (1/1000 + 1/1000 + 1/mcell + 1/(2000 - mcell)))
    emp = float(np.nanstd(e, ddof=1))
    ok &= abs(emp / analytic - 1) < 0.05
    detail.append(f"m={mcell}:emp={emp:.4f}/ana={analytic:.4f}")
check("analytic.positivity_sd", ok, " ".join(detail))

# ---- decision loss recomputed from stored codes
codes = dec["codes"]; dseeds = int(dec["seeds_per_config"])
worst = 0.0
for cfg in summary["decision_configs"]:
    i = cfg["config_id"]; sl = slice(i * dseeds, (i + 1) * dseeds)
    true = cfg["true_ate"]
    for j, name in enumerate(EST):
        cd = codes[sl, j]
        loss = np.where(cd == 1, 0.0, np.where(cd == -1, abs(true), abs(true) / 2))
        worst = max(worst, abs(loss.mean() - cfg["decision_loss"][name]))
check("raw_recompute.decision_loss", worst < 1e-9, f"max|diff|={worst:.2e}")

# ---- engine records
g = summary["engine_grid"]
check("engine.grid_status_agree", g["n_calls"] == 378 and g["status_agree"] == 378)
check("engine.grid_formula_diff", g["max_abs_diff_vs_formula"] < 1e-12,
      f"{g['max_abs_diff_vs_formula']:.2e}")
check("engine.positivity_status",
      summary["engine_positivity"][0]["engine_status"] == "ABSTAIN" and
      all(r["engine_status"] == "IDENTIFIED_UNDER_ASSUMPTIONS"
          for r in summary["engine_positivity"][1:]))
check("engine.declared_oracle_exact",
      all(abs(r["engine_estimate"] + 3.0) < 1e-9
          for r in summary["engine_declared_oracle"]))
check("engine.n16000_budget",
      summary["engine_n16000_budget"]["outcome"] == "ValueError")
meta = summary["metamorphic"]
check("metamorphic.8x3", len(meta) == 24 and all(r["passed"] for r in meta)
      and len({r["transform"] for r in meta}) == 8,
      f"max_dev={max(r['abs_deviation'] for r in meta):.2e}")

# ---- determinism hashes match files on disk
def sha(path):
    return hashlib.sha256(open(path, "rb").read()).hexdigest()
check("determinism.hashes",
      det["causal_summary_json_sha256"] == sha(os.path.join(R, "causal_summary.json")) and
      det["main_raw_npz_sha256"] == sha(os.path.join(D, "main_raw.npz")) and
      det["positivity_raw_npz_sha256"] == sha(os.path.join(D, "positivity_raw.npz")) and
      det["decision_codes_npz_sha256"] == sha(os.path.join(D, "decision_codes.npz")),
      det["causal_summary_json_sha256"][:16])

print(f"\n{'ALL CHECKS PASSED' if not fails else 'FAILURES: ' + str(fails)}")
sys.exit(1 if fails else 0)
