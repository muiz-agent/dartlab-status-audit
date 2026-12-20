#!/usr/bin/env python3
"""Queue + regret experiment for POIDH Base bounty 1618 (DartLab Genome).

Authorized by Muiz in chat: "Izinkan, jalankan kode DartLab Genome untuk
eksperimen bounty 1618, Muse." No publish/submit without explicit order.

QUEUE (18,000 real Lindley simulations)
  rho in {0.5, 0.8, 0.9, 0.95, 0.99, 0.995}, warmup in {0, 100, 1000}
  customers, 1,000 independent seeds per (rho, warmup) cell
  => 6 * 3 * 1000 = 18,000 independent runs. Each warmup cell uses its own
  seed streams (not one run reused across warmups), so the count is literal.
  mu = 10, lambda = rho*mu, 50,000 customers per run, start empty.
  Estimand per run: mean system time (wait + service) over customers with
  index >= warmup. Compared with the engine's stationary mean 1/(mu-lambda).
  Lindley recursion W_{n+1} = max(0, W_n + S_n - A_{n+1}) is evaluated with
  the exact Skorokhod reflection identity
  W_n = C_n - min_{k<=n} C_k,  C_n = sum_{i<n} (S_i - A_{i+1}), C_0 = 0,
  vectorised in numpy over customers and seed chunks. The identity is
  verified against the literal recursion in-script before the main run.

REGRET (10,000 engine calls)
  5 payoff families x 2,000 games = 10,000 regret_matching.regret calls,
  steps = 1000 (feasible: ~5-9 ms/call measured), square sizes cycling
  3x3, 4x4, 5x5 deterministically by index within each family.
  Families:
    1 random_dense    entries U(-1,1)
    2 scaled          U(-1,1) * 10^U(-6,6)          (payoff-scale stress)
    3 shifted         U(-1,1) + U(-100,100)          (constant-shift stress)
    4 sparse_ties     entries in {-1,0,1} p=(.25,.5,.25);
                      every 200th game constant in {-2,0,3} (zero range)
    5 near_additive   A_ij = r_i + c_j + eps, r,c U(-1,1),
                      eps U(-delta,delta), delta = 10^U(-6,-2)
  Exact verification for EVERY game: lower/upper/gap recomputed in exact
  rational arithmetic (fractions.Fraction over the exact binary values of
  the float payoffs and returned policies); policy simplex feasibility;
  engine-reported values vs exact values. Independent game value from an
  LP (scipy HiGHS) checked for containment in [lower, upper].
  Metrics: relative gap = gap / payoff_range (0 if range = 0);
  naive absolute certificate = gap <= 0.01; false certificate = naive
  certificate issued while relative gap > 0.01; missed certificate =
  relative gap <= 0.01 while gap > 0.01; guardrail certificate =
  relative gap <= 0.01 (range-0 games pass only if gap = 0);
  decision loss (row) = (value - lower)/range, (column) =
  (upper - value)/range, i.e. worst-case shortfall from committing to the
  engine policy, normalised by payoff range (0 if range = 0).

Outputs: summary.json (canonical, no wall-clock/paths, rerun-comparable)
and SUMMARY.md in --out (default ../results); raw.npz (compressed raw
arrays incl. payoffs and policies) in --datadir (default ../data),
matching the committed repo layout.
"""
import argparse
import hashlib
import json
import math
import os
import platform
import sys
from fractions import Fraction

import numpy as np
from scipy.optimize import linprog
import scipy

HERE = os.path.dirname(os.path.abspath(__file__))
ENGINE_DIR = os.environ.get("DARTLAB_ENGINE_DIR", os.path.join(HERE, "..", "..", "repo", "engines", "six-engine-preview"))
sys.path.insert(0, os.path.abspath(ENGINE_DIR))
import queue_mm1          # noqa: E402  (DartLab engine, authorized execution)
import regret_matching    # noqa: E402

# ---------------- queue design ----------------
MU = 10.0
RHOS = [0.5, 0.8, 0.9, 0.95, 0.99, 0.995]
WARMUPS = [0, 100, 1000]
SEEDS_PER_CELL = 1000
CUSTOMERS_PER_RUN = 50_000
QUEUE_SEED_ROOT = 1618
SEED_CHUNK = 25

# ---------------- regret design ----------------
REGRET_STEPS = 1000
GAMES_PER_FAMILY = 2000
FAMILIES = ["random_dense", "scaled", "shifted", "sparse_ties", "near_additive"]
REGRET_SEED = 1618
CERT_EPS = 0.01


def sha256_file(path):
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for block in iter(lambda: f.read(1 << 20), b""):
            h.update(block)
    return h.hexdigest()


def verify_reflection_identity():
    """Reflection formula vs literal Lindley recursion on a fixed sample."""
    rng = np.random.default_rng(20261220)
    n = 5000
    service = rng.exponential(1.0 / MU, size=n)
    interarrival = rng.exponential(1.0 / 9.95, size=n - 1)
    # literal recursion
    wait_lit = np.zeros(n)
    w = 0.0
    for i in range(n):
        wait_lit[i] = w
        if i < n - 1:
            w = max(0.0, w + service[i] - interarrival[i])
    # reflection identity
    c = np.empty(n)
    c[0] = 0.0
    np.cumsum(service[:-1] - interarrival, out=c[1:])
    wait_ref = c - np.minimum.accumulate(c)
    return float(np.max(np.abs(wait_lit - wait_ref)))


def run_queue():
    """Returns (seed_means[rho,warmup,seed], engine_rows)."""
    seed_means = np.empty((len(RHOS), len(WARMUPS), SEEDS_PER_CELL))
    engine_rows = []
    n = CUSTOMERS_PER_RUN
    for ri, rho in enumerate(RHOS):
        lam = rho * MU
        eng = queue_mm1.queue({"arrival_rate": lam, "service_rate": MU})
        analytic = 1.0 / (MU - lam)
        engine_rows.append({
            "rho": rho, "arrival_rate": lam, "service_rate": MU,
            "engine": eng,
            "analytic_mean_system_time": analytic,
            "engine_minus_analytic": eng["mean_system_time"] - analytic,
        })
        for wi, warmup in enumerate(WARMUPS):
            for start in range(0, SEEDS_PER_CELL, SEED_CHUNK):
                idx = range(start, min(start + SEED_CHUNK, SEEDS_PER_CELL))
                k = len(list(idx))
                service = np.empty((k, n))
                interarrival = np.empty((k, n - 1))
                for row, si in enumerate(idx):
                    rng = np.random.default_rng(np.random.SeedSequence(
                        [QUEUE_SEED_ROOT, ri, wi, si]))
                    service[row] = rng.exponential(1.0 / MU, size=n)
                    interarrival[row] = rng.exponential(1.0 / lam, size=n - 1)
                c = np.empty((k, n))
                c[:, 0] = 0.0
                np.cumsum(service[:, :-1] - interarrival, axis=1, out=c[:, 1:])
                wait = c - np.minimum.accumulate(c, axis=1)
                system = wait + service
                seed_means[ri, wi, start:start + k] = \
                    system[:, warmup:].mean(axis=1)
            print(f"queue rho={rho} warmup={warmup} done", flush=True)
    return seed_means, engine_rows


def queue_summary(seed_means, engine_rows):
    rows = []
    for ri, rho in enumerate(RHOS):
        exact = engine_rows[ri]["engine"]["mean_system_time"]
        warm_rows = []
        for wi, warmup in enumerate(WARMUPS):
            v = seed_means[ri, wi]
            mean = float(v.mean())
            sd = float(v.std(ddof=1))
            half = 1.959964 * sd / math.sqrt(len(v))  # normal approx, n=1000
            q = np.quantile(v, [0.05, 0.25, 0.5, 0.75, 0.95])
            warm_rows.append({
                "warmup_customers": warmup,
                "counted_customers_per_run": CUSTOMERS_PER_RUN - warmup,
                "seeds": int(len(v)),
                "sim_mean_of_seed_means": mean,
                "sim_sd_across_seeds": sd,
                "ci95_mean_normal_approx": [mean - half, mean + half],
                "relative_bias_vs_stationary": (mean - exact) / exact,
                "seed_mean_quantiles_q05_q25_q50_q75_q95":
                    [float(x) for x in q],
                "seed_mean_min": float(v.min()),
                "seed_mean_max": float(v.max()),
                "frac_seeds_within_10pct_of_stationary":
                    float(np.mean(np.abs(v - exact) / exact <= 0.10)),
                "frac_seeds_underestimate_gt_10pct":
                    float(np.mean(v < 0.90 * exact)),
                "frac_seeds_underestimate_gt_25pct":
                    float(np.mean(v < 0.75 * exact)),
                "frac_seeds_underestimate_gt_50pct":
                    float(np.mean(v < 0.50 * exact)),
                "frac_seeds_overestimate_gt_10pct":
                    float(np.mean(v > 1.10 * exact)),
            })
        rows.append({**engine_rows[ri], "warmup_rows": warm_rows})
    return rows


def gen_game(rng, family, i):
    size = 3 + (i % 3)
    if family == "random_dense":
        a = rng.uniform(-1.0, 1.0, size=(size, size))
    elif family == "scaled":
        a = rng.uniform(-1.0, 1.0, size=(size, size)) \
            * (10.0 ** rng.uniform(-6.0, 6.0))
    elif family == "shifted":
        a = rng.uniform(-1.0, 1.0, size=(size, size)) \
            + rng.uniform(-100.0, 100.0)
    elif family == "sparse_ties":
        if i % 200 == 199:
            a = np.full((size, size), [-2.0, 0.0, 3.0][(i // 200) % 3])
        else:
            a = rng.choice([-1.0, 0.0, 1.0], size=(size, size),
                           p=[0.25, 0.5, 0.25])
    elif family == "near_additive":
        r = rng.uniform(-1.0, 1.0, size=(size, 1))
        c = rng.uniform(-1.0, 1.0, size=(1, size))
        delta = 10.0 ** rng.uniform(-6.0, -2.0)
        a = r + c + rng.uniform(-delta, delta, size=(size, size))
    else:
        raise ValueError(family)
    return a


def lp_value(a):
    """Exact-ish game value via HiGHS LP for the row player."""
    m = a.shape[0]
    c_obj = np.zeros(m + 1)
    c_obj[-1] = -1.0                      # maximise v
    a_ub = np.hstack([-a.T, np.ones((a.shape[1], 1))])
    a_eq = np.zeros((1, m + 1))
    a_eq[0, :m] = 1.0
    bounds = [(0.0, None)] * m + [(None, None)]
    res = linprog(c_obj, A_ub=a_ub, b_ub=np.zeros(a.shape[1]),
                  A_eq=a_eq, b_eq=np.ones(1), bounds=bounds, method="highs")
    return (float(res.x[-1]) if res.success else float("nan")), bool(res.success)


def run_regret():
    rng = np.random.default_rng(REGRET_SEED)
    total = len(FAMILIES) * GAMES_PER_FAMILY
    raw = {
        "regret_family_idx": np.empty(total, dtype=np.int8),
        "regret_size": np.empty(total, dtype=np.int8),
        "regret_payoffs_padded": np.full((total, 5, 5), np.nan),
        "regret_row_policy_padded": np.full((total, 5), np.nan),
        "regret_col_policy_padded": np.full((total, 5), np.nan),
        "regret_range": np.empty(total),
        "regret_gap_engine": np.empty(total),
        "regret_gap_exact": np.empty(total),
        "regret_lower_exact": np.empty(total),
        "regret_upper_exact": np.empty(total),
        "regret_lp_value": np.empty(total),
        "regret_rel_gap": np.empty(total),
        "regret_row_loss_rel": np.empty(total),
        "regret_col_loss_rel": np.empty(total),
        "regret_naive_cert": np.empty(total, dtype=bool),
        "regret_false_cert": np.empty(total, dtype=bool),
        "regret_missed_cert": np.empty(total, dtype=bool),
        "regret_guardrail_pass": np.empty(total, dtype=bool),
        "regret_cert_valid_exact": np.empty(total, dtype=bool),
        "regret_lp_contained": np.empty(total, dtype=bool),
        "regret_engine_mismatch_scaled": np.empty(total),
        "regret_policy_simplex_dev": np.empty(total),
    }
    g = 0
    for fi, family in enumerate(FAMILIES):
        for i in range(GAMES_PER_FAMILY):
            a = gen_game(rng, family, i)
            size = a.shape[0]
            payoffs = a.tolist()
            eng = regret_matching.regret(
                {"payoffs": payoffs, "steps": REGRET_STEPS})
            x, y = eng["row_policy"], eng["column_policy"]
            # exact rational certificate recomputation
            fx = [Fraction(v) for v in x]
            fy = [Fraction(v) for v in y]
            fa = [[Fraction(payoffs[r][c]) for c in range(size)]
                  for r in range(size)]
            lower_exact = min(sum(fx[r] * fa[r][c] for r in range(size))
                              for c in range(size))
            upper_exact = max(sum(fa[r][c] * fy[c] for c in range(size))
                              for r in range(size))
            gap_exact = upper_exact - lower_exact
            lo_f, hi_f, gap_f = float(lower_exact), float(upper_exact), \
                float(gap_exact)
            payoff_range = float(a.max() - a.min())
            value, lp_ok = lp_value(a)
            rel_gap = gap_f / payoff_range if payoff_range > 0 else 0.0
            naive = gap_f <= CERT_EPS
            truly = rel_gap <= CERT_EPS
            guardrail = truly and (payoff_range > 0 or gap_f == 0.0)
            scale = max(payoff_range, abs(lo_f), abs(hi_f), 1e-300)
            mismatch = max(abs(eng["lower_value"] - lo_f),
                           abs(eng["upper_value"] - hi_f),
                           abs(eng["duality_gap"] - gap_f)) / scale
            simplex_dev = max(abs(sum(x) - 1.0), abs(sum(y) - 1.0),
                              -min(min(x), min(y), 0.0))
            tol = 1e-7 * payoff_range + 1e-12
            raw["regret_family_idx"][g] = fi
            raw["regret_size"][g] = size
            raw["regret_payoffs_padded"][g, :size, :size] = a
            raw["regret_row_policy_padded"][g, :size] = x
            raw["regret_col_policy_padded"][g, :size] = y
            raw["regret_range"][g] = payoff_range
            raw["regret_gap_engine"][g] = eng["duality_gap"]
            raw["regret_gap_exact"][g] = gap_f
            raw["regret_lower_exact"][g] = lo_f
            raw["regret_upper_exact"][g] = hi_f
            raw["regret_lp_value"][g] = value
            raw["regret_rel_gap"][g] = rel_gap
            raw["regret_row_loss_rel"][g] = \
                (value - lo_f) / payoff_range if payoff_range > 0 else 0.0
            raw["regret_col_loss_rel"][g] = \
                (hi_f - value) / payoff_range if payoff_range > 0 else 0.0
            raw["regret_naive_cert"][g] = naive
            raw["regret_false_cert"][g] = naive and not truly
            raw["regret_missed_cert"][g] = truly and not naive
            raw["regret_guardrail_pass"][g] = guardrail
            raw["regret_cert_valid_exact"][g] = bool(
                lower_exact <= upper_exact and simplex_dev <= 1e-9)
            raw["regret_lp_contained"][g] = bool(
                lp_ok and lo_f - tol <= value <= hi_f + tol)
            raw["regret_engine_mismatch_scaled"][g] = mismatch
            raw["regret_policy_simplex_dev"][g] = simplex_dev
            g += 1
        print(f"regret family {family} done ({g} games)", flush=True)
    assert g == total == 10000
    return raw


def regret_summary(raw):
    rows = []
    for fi, family in enumerate(FAMILIES):
        m = raw["regret_family_idx"] == fi
        rel = raw["regret_rel_gap"][m]
        loss = np.maximum(raw["regret_row_loss_rel"][m],
                          raw["regret_col_loss_rel"][m])
        naive = raw["regret_naive_cert"][m]
        false_c = raw["regret_false_cert"][m]
        guard = raw["regret_guardrail_pass"][m]
        rows.append({
            "family": family,
            "games": int(m.sum()),
            "size_counts_3x3_4x4_5x5": [
                int(np.sum(raw["regret_size"][m] == s)) for s in (3, 4, 5)],
            "zero_range_games": int(np.sum(raw["regret_range"][m] == 0)),
            "payoff_range_median": float(np.median(raw["regret_range"][m])),
            "abs_gap_median": float(np.median(raw["regret_gap_exact"][m])),
            "rel_gap_mean": float(rel.mean()),
            "rel_gap_median": float(np.median(rel)),
            "rel_gap_q90": float(np.quantile(rel, 0.90)),
            "rel_gap_q95": float(np.quantile(rel, 0.95)),
            "rel_gap_max": float(rel.max()),
            "naive_abs_cert_count": int(naive.sum()),
            "false_cert_count": int(false_c.sum()),
            "false_cert_rate_among_naive_certified":
                float(false_c.sum() / naive.sum()) if naive.sum() else None,
            "missed_cert_count": int(raw["regret_missed_cert"][m].sum()),
            "guardrail_pass_count": int(guard.sum()),
            "guardrail_max_decision_loss_rel_among_passed":
                float(loss[guard].max()) if guard.sum() else None,
            "decision_loss_rel_max_of_row_col_mean": float(loss.mean()),
            "decision_loss_rel_median": float(np.median(loss)),
            "decision_loss_rel_q95": float(np.quantile(loss, 0.95)),
            "decision_loss_rel_max": float(loss.max()),
            "row_loss_rel_mean": float(raw["regret_row_loss_rel"][m].mean()),
            "col_loss_rel_mean": float(raw["regret_col_loss_rel"][m].mean()),
            "exact_cert_invalid_count":
                int(np.sum(~raw["regret_cert_valid_exact"][m])),
            "lp_containment_failure_count":
                int(np.sum(~raw["regret_lp_contained"][m])),
            "engine_vs_exact_mismatch_scaled_max":
                float(raw["regret_engine_mismatch_scaled"][m].max()),
            "policy_simplex_dev_max":
                float(raw["regret_policy_simplex_dev"][m].max()),
        })
    naive = raw["regret_naive_cert"]
    totals = {
        "games": int(len(naive)),
        "naive_abs_cert_count": int(naive.sum()),
        "false_cert_count": int(raw["regret_false_cert"].sum()),
        "false_cert_rate_among_naive_certified":
            float(raw["regret_false_cert"].sum() / naive.sum())
            if naive.sum() else None,
        "missed_cert_count": int(raw["regret_missed_cert"].sum()),
        "guardrail_pass_count": int(raw["regret_guardrail_pass"].sum()),
        "exact_cert_invalid_count":
            int(np.sum(~raw["regret_cert_valid_exact"])),
        "lp_containment_failure_count":
            int(np.sum(~raw["regret_lp_contained"])),
        "rel_gap_median_overall": float(np.median(raw["regret_rel_gap"])),
        "rel_gap_max_overall": float(raw["regret_rel_gap"].max()),
    }
    return rows, totals


def arrays_sha256(arrays):
    h = hashlib.sha256()
    for name in sorted(arrays):
        arr = np.ascontiguousarray(arrays[name])
        h.update(name.encode())
        h.update(str(arr.dtype).encode())
        h.update(str(arr.shape).encode())
        h.update(arr.tobytes())
    return h.hexdigest()


def write_markdown(summary, path):
    q = summary["queue"]["rows"]
    lines = [
        "# Queue + regret — summary",
        "",
        f"Queue: {summary['counts']['queue_lindley_sims']} independent "
        f"Lindley runs, {CUSTOMERS_PER_RUN} customers/run, mu={MU}, "
        f"{SEEDS_PER_CELL} seeds per (rho, warmup) cell.",
        "",
        "| rho | stationary mean | warmup | sim mean | rel. bias | "
        "seeds within 10% | seeds under by >25% |",
        "|---|---|---|---|---|---|---|",
    ]
    for row in q:
        exact = row["engine"]["mean_system_time"]
        for w in row["warmup_rows"]:
            lines.append(
                f"| {row['rho']} | {exact:.6g} | {w['warmup_customers']} | "
                f"{w['sim_mean_of_seed_means']:.6g} | "
                f"{w['relative_bias_vs_stationary']:+.2%} | "
                f"{w['frac_seeds_within_10pct_of_stationary']:.1%} | "
                f"{w['frac_seeds_underestimate_gt_25pct']:.1%} |")
    lines += [
        "",
        f"Regret: {summary['counts']['regret_engine_calls']} engine calls, "
        f"steps={REGRET_STEPS}, {GAMES_PER_FAMILY} games/family. "
        f"Certificate eps={CERT_EPS} (naive: absolute gap; "
        "guardrail: relative gap).",
        "",
        "| family | rel gap median | rel gap q95 | naive cert | false cert "
        "| missed cert | guardrail pass | decision loss median | "
        "decision loss q95 | exact cert invalid | LP containment fail |",
        "|---|---|---|---|---|---|---|---|---|---|---|",
    ]
    for r in summary["regret"]["rows"]:
        lines.append(
            f"| {r['family']} | {r['rel_gap_median']:.4g} | "
            f"{r['rel_gap_q95']:.4g} | {r['naive_abs_cert_count']} | "
            f"{r['false_cert_count']} | {r['missed_cert_count']} | "
            f"{r['guardrail_pass_count']} | "
            f"{r['decision_loss_rel_median']:.4g} | "
            f"{r['decision_loss_rel_q95']:.4g} | "
            f"{r['exact_cert_invalid_count']} | "
            f"{r['lp_containment_failure_count']} |")
    lines += ["", "See summary.json for full numbers, ../data/raw.npz for raw arrays.",
              ""]
    with open(path, "w") as f:
        f.write("\n".join(lines))


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--out", default=os.path.join(HERE, "..", "results"))
    ap.add_argument("--datadir", default=os.path.join(HERE, "..", "data"))
    args = ap.parse_args()
    os.makedirs(args.out, exist_ok=True)
    os.makedirs(args.datadir, exist_ok=True)

    reflection_diff = verify_reflection_identity()
    assert reflection_diff < 1e-9, reflection_diff
    print(f"reflection vs literal Lindley max abs diff {reflection_diff:.3e}")

    seed_means, engine_rows = run_queue()
    assert seed_means.shape == (6, 3, 1000)
    queue_sims = int(seed_means.size)
    assert queue_sims == 18000

    regret_raw = run_regret()

    arrays = {
        "queue_seed_means": seed_means,
        "queue_rhos": np.array(RHOS),
        "queue_warmups": np.array(WARMUPS),
        **regret_raw,
    }
    raw_path = os.path.join(args.datadir, "raw.npz")
    np.savez_compressed(raw_path, **arrays)

    regret_rows, regret_totals = regret_summary(regret_raw)
    summary = {
        "experiment": "planb-queue-regret",
        "bounty": "poidh base 1618",
        "counts": {
            "queue_lindley_sims": queue_sims,
            "queue_engine_calls": len(RHOS),
            "queue_customers_per_run": CUSTOMERS_PER_RUN,
            "queue_total_customers_simulated":
                queue_sims * CUSTOMERS_PER_RUN,
            "regret_engine_calls": int(len(regret_raw["regret_gap_exact"])),
            "regret_exact_fraction_verified":
                int(len(regret_raw["regret_gap_exact"])),
            "regret_lp_value_checks":
                int(len(regret_raw["regret_gap_exact"])),
        },
        "environment": {
            "python_version": platform.python_version(),
            "numpy_version": np.__version__,
            "scipy_version": scipy.__version__,
            "os": platform.system(),
            "machine": platform.machine(),
        },
        "engine_sha256": {
            "queue_mm1.py": sha256_file(
                os.path.join(ENGINE_DIR, "queue_mm1.py")),
            "regret_matching.py": sha256_file(
                os.path.join(ENGINE_DIR, "regret_matching.py")),
        },
        "verification": {
            "lindley_reflection_vs_literal_recursion_max_abs_diff":
                reflection_diff,
            "queue_seed_stream": "SeedSequence([1618, rho_idx, warmup_idx, "
                                 "seed_idx]), seed_idx 0..999, independent "
                                 "per warmup cell",
            "regret_rng": f"numpy default_rng({REGRET_SEED}), families in "
                          "listed order",
        },
        "queue": {
            "design": f"mu={MU}, lambda=rho*mu, start empty, "
                      f"{CUSTOMERS_PER_RUN} customers/run, mean system time "
                      "over customers index>=warmup, exact Lindley via "
                      "Skorokhod reflection identity (verified in-script)",
            "rhos": RHOS, "warmups": WARMUPS,
            "seeds_per_cell": SEEDS_PER_CELL,
            "rows": queue_summary(seed_means, engine_rows),
        },
        "regret": {
            "design": f"steps={REGRET_STEPS}, square sizes cycle 3,4,5 by "
                      f"index, {GAMES_PER_FAMILY} games/family, cert eps="
                      f"{CERT_EPS}; relative gap=gap/payoff_range; decision "
                      "loss vs LP value normalised by payoff range",
            "steps": REGRET_STEPS,
            "families": FAMILIES,
            "cert_eps": CERT_EPS,
            "rows": regret_rows,
            "totals": regret_totals,
        },
        "raw_arrays_sha256": arrays_sha256(arrays),
    }
    canonical = json.dumps(summary, sort_keys=True, allow_nan=False,
                           separators=(",", ":")).encode()
    with open(os.path.join(args.out, "summary.json"), "wb") as f:
        f.write(canonical + b"\n")
    write_markdown(summary, os.path.join(args.out, "SUMMARY.md"))
    print("wrote", args.out)
    print("counts", json.dumps(summary["counts"], sort_keys=True))
    print("summary_sha256", hashlib.sha256(canonical).hexdigest())
    print("raw_arrays_sha256", summary["raw_arrays_sha256"])
    print("raw_npz_bytes", os.path.getsize(raw_path))


if __name__ == "__main__":
    main()
