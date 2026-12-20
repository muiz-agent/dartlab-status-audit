#!/usr/bin/env python3
"""Causal DTSA component for POIDH Base bounty 1618 (DartLab Genome).

Status-contract calibration study of the causal engine in
repo/engines/six-engine-preview/causal.py (tag v0.1.0-preview,
commit 31a25e2).  This is NOT a bug/violation claim: API.md states the
assumptions are declared, not verified, and the emitted scope is
"sample distribution under declared DAG and assumptions only".  The
question measured here is how much reliability information the binary
status vocabulary (IDENTIFIED_UNDER_ASSUMPTIONS / ABSTAIN, no
uncertainty or sensitivity field) leaves unspecified for an agent
consuming only the status -- an under-specified status contract.

Design (all counts below are the counts actually executed and are also
recorded in causal_summary.json; nothing is rounded up):

  * 6 DGPs, gamma in -4..16 step 1 (21 values), N in
    {500,1000,2000,4000,8000,16000}, 1000 seeds per main cell
    -> 6*21*6*1000 = 756,000 estimator-distribution draws.
  * Positivity panel: 6 DGPs x mincell in
    {0,1,2,5,10,20,50,100,200,500,1000} x 2000 seeds, gamma=0,
    fixed stratum/arm counts (total N=4000)
    -> 132,000 draws.
  * Decision-loss panel: 6 DGPs x 21 gamma x N in {500,2000,8000}
    x 10,000 seeds -> 3,780,000 draws (decision codes stored raw).
  * Actual engine calls (causal.estimate imported from the repo):
    full DGP x gamma grid at N in {500,2000,8000} on deterministic
    population-proportion cell counts (378 calls), positivity status
    checks (11), metamorphic base+transforms (3 bases x 9 = 27),
    declared-oracle protocol checks (6), and one N=16000 attempt that
    hits the engine's 10,000-row sample budget (1).  Total 423 calls,
    counted by an explicit counter and recorded in causal_summary.json.
    Estimator-distribution draws are NOT engine calls; the two counts
    are reported separately and never conflated.

Exactness of the simulation: every DGP is a finite latent-cell model
(latent cell L, treatment T).  Row-level iid sampling is distributionally
identical to (a) multinomial cell counts, (b) cell outcome sums --
Normal(n*mu, n*sigma^2) for Gaussian cells, Binomial(n, p) for the
binary DGP -- and (c) within-cell sums of squares via the independent
decomposition SS_within = sigma^2 * chi2_{n-1}, sumsq = SS + sum^2/n.
All estimators and closed-form SEs below are functions of these
sufficient statistics only, so the simulated estimator distribution is
exact, not an approximation.  The engine itself is a deterministic
function of stratum/arm counts and means; feeding it cell-mean rows
preserves its estimate/IPW/status exactly, which is how the 378-call
grid subset is constructed (verified against the stratified formula).

DGPs (true ATE = -3 except binary, where it is computed exactly):
  1 linear_gaussian   y=10+2C+gamma*U-3T+N(0,1); C,U binary;
                      logit P(T=1)=-0.5+1.0C+1.2U.  U unobserved.
  2 nonlinear_u_quad  U in {-1,0,1,2}; y=10+2C+gamma*0.5*(U^2-1)-3T
                      +N(0,1); logit P(T=1)=-0.6+0.8C+0.7U.
  3 binary_probit     y~Bernoulli(Phi(-0.3+0.4C+(gamma/6)U-0.6T));
                      assignment as (1).  gamma scaled by 1/6 in the
                      probit index so the sweep stays in range.
  4 heteroskedastic   mean as (1); sigma=0.4+0.8C+1.2U+0.6T.
  5 positivity        mean as (1); logit P(T=1)=-0.5+0.5C+1.0U+4.5C
                      (C=1 arm nearly all treated).
  6 misspec_coarsened fine stratum S in {0,1,2,3}, engine adjusts
                      coarsened C=1[S>=2] only;
                      y=10+2C+gamma*(0.4S+0.8U)-3T+N(0,1);
                      logit P(T=1)=-1+0.5S+1.0U.
In all DGPs the declared protocol adjusts C only and declares every
assumption true, exactly as a caller who cannot see U (or S) would.

Baselines: naive difference-in-means; IPW with empirical C-propensity
(algebraically identical to stratification in this saturated design --
measured, not assumed); stratification (= engine estimand); oracle
stratification on the full latent cell (C,U) resp. (S,U); correct gate
= stratified estimate emitted only if min C x T cell >= 20 AND
closed-form SE <= 0.25 (pre-specified here; a data-only gate cannot
detect unobserved confounding, which is part of what is measured).

Metrics per cell: abstain rate, bias, RMSE, MAE, SD (conditional on
emission), flip rate = P(sign(est) != sign(true) | emitted),
FSR_delta = P(emitted AND sign wrong AND |est| > delta) for
delta in {0.5, 1} (confident false sign, unconditional),
95% CI coverage with closed-form SE (conditional on CI defined),
mean CI width, min-cell distribution.
Decision loss: adopt iff est<0, reject iff est>0, abstain iff no
estimate; loss 0 for the correct action, |true ATE| for the wrong
action, |true ATE|/2 for abstaining (all true ATEs here are < 0).

Outputs: summaries/CSVs/determinism JSON in --outdir (default
../results), raw npz arrays in --datadir (default ../data), matching
the committed repo layout (compressed, fixed zip timestamps so file
hashes are deterministic).
"""
import argparse, csv, hashlib, io, json, math, os, platform, sys, zipfile
from fractions import Fraction

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
ENGINE_DIR = os.environ.get("DARTLAB_ENGINE_DIR", os.path.join(HERE, "..", "..", "repo", "engines", "six-engine-preview"))
sys.path.insert(0, ENGINE_DIR)
import causal  # the actual DartLab engine under study

DGPS = ["linear_gaussian", "nonlinear_u_quad", "binary_probit",
        "heteroskedastic", "positivity", "misspec_coarsened"]
GAMMAS = list(range(-4, 17))
NS = [500, 1000, 2000, 4000, 8000, 16000]
MINCELLS = [0, 1, 2, 5, 10, 20, 50, 100, 200, 500, 1000]
ESTIMATORS = ["naive", "stratified", "ipw", "oracle", "correct_gate"]
MAIN_SEEDS, POS_SEEDS, DEC_SEEDS = 1000, 2000, 10000
DEC_NS = [500, 2000, 8000]
GATE_MINCELL, GATE_SE = 20, 0.25
Z95 = 1.959963984540054

ENGINE_CALLS = 0
def engine_estimate(protocol, rows):
    global ENGINE_CALLS
    ENGINE_CALLS += 1
    return causal.estimate(protocol, rows)

def sigmoid(x):
    return 1.0 / (1.0 + math.exp(-x))

def phi(x):
    return 0.5 * (1.0 + math.erf(x / math.sqrt(2.0)))

# ---------------------------------------------------------------- DGP cells
def latent_cells(dgp):
    """Return list of latent dicts: p (latent prob), c (adjust stratum),
    oracle (oracle stratum id), extra row fields, propensity, and
    mu/sigma callables of (gamma, t)."""
    out = []
    if dgp in ("linear_gaussian", "binary_probit", "heteroskedastic", "positivity"):
        for c in (0, 1):
            for u in (0, 1):
                p = 0.5 * ((0.3 + 0.2 * c) if u else (0.7 - 0.2 * c))
                if dgp == "positivity":
                    e = sigmoid(-0.5 + 0.5 * c + 1.0 * u + 4.5 * c)
                else:
                    e = sigmoid(-0.5 + 1.0 * c + 1.2 * u)
                out.append(dict(p=p, c=c, oracle=c * 2 + u, fields={"c": c, "u": u},
                                e=e, cu=(c, u)))
    elif dgp == "nonlinear_u_quad":
        probs = {0: [0.30, 0.40, 0.20, 0.10], 1: [0.15, 0.35, 0.30, 0.20]}
        for c in (0, 1):
            for i, u in enumerate((-1, 0, 1, 2)):
                out.append(dict(p=0.5 * probs[c][i], c=c, oracle=c * 4 + i,
                                fields={"c": c, "u": u},
                                e=sigmoid(-0.6 + 0.8 * c + 0.7 * u), cu=(c, u)))
    elif dgp == "misspec_coarsened":
        for s in range(4):
            c = 1 if s >= 2 else 0
            for u in (0, 1):
                pu = 0.3 + 0.1 * s
                p = 0.25 * (pu if u else 1 - pu)
                out.append(dict(p=p, c=c, oracle=s * 2 + u,
                                fields={"c": c, "s": s, "u": u},
                                e=sigmoid(-1.0 + 0.5 * s + 1.0 * u), su=(s, u), cval=c))
    else:
        raise ValueError(dgp)
    return out

def mu_sigma(dgp, lat, gamma, t):
    if dgp == "nonlinear_u_quad":
        c, u = lat["cu"]
        return 10 + 2 * c + gamma * 0.5 * (u * u - 1) - 3 * t, 1.0
    if dgp == "binary_probit":
        c, u = lat["cu"]
        return phi(-0.3 + 0.4 * c + (gamma / 6.0) * u - 0.6 * t), None
    if dgp == "misspec_coarsened":
        s, u = lat["su"]
        return 10 + 2 * lat["cval"] + gamma * (0.4 * s + 0.8 * u) - 3 * t, 1.0
    c, u = lat["cu"]
    mu = 10 + 2 * c + gamma * u - 3 * t
    sigma = (0.4 + 0.8 * c + 1.2 * u + 0.6 * t) if dgp == "heteroskedastic" else 1.0
    return mu, sigma

def cell_arrays(dgp, gamma):
    """Expand latent cells x t into arrays. Returns dict of np arrays."""
    lats = latent_cells(dgp)
    prob, c, oracle, t, mu, sigma, fields = [], [], [], [], [], [], []
    true_ate = 0.0
    for lat in lats:
        m1, _ = mu_sigma(dgp, lat, gamma, 1)
        m0, _ = mu_sigma(dgp, lat, gamma, 0)
        true_ate += lat["p"] * (m1 - m0)
        for tt in (0, 1):
            m, s = mu_sigma(dgp, lat, gamma, tt)
            prob.append(lat["p"] * (lat["e"] if tt else 1 - lat["e"]))
            c.append(lat["c"]); oracle.append(lat["oracle"]); t.append(tt)
            mu.append(m); sigma.append(1.0 if s is None else s)
            fields.append(lat["fields"])
    return dict(prob=np.array(prob), c=np.array(c), oracle=np.array(oracle),
                t=np.array(t), mu=np.array(mu), sigma=np.array(sigma),
                fields=fields, true_ate=true_ate,
                binary=(dgp == "binary_probit"),
                n_oracle=max(oracle) + 1)

# ---------------------------------------------------------------- simulation
def group_matrix(keys, n_groups):
    G = np.zeros((len(keys), n_groups))
    G[np.arange(len(keys)), keys] = 1.0
    return G

def stratified_est_se(n_g, s_g, q_g, n_strata, N):
    """n_g/s_g/q_g: (seeds, 2*n_strata) counts/sums/sumsq, index stratum*2+t.
    Returns estimate, closed-form SE (nan where undefined)."""
    n = n_g.reshape(-1, n_strata, 2); s = s_g.reshape(-1, n_strata, 2)
    q = q_g.reshape(-1, n_strata, 2)
    with np.errstate(invalid="ignore", divide="ignore"):
        mean = s / n
        diff = mean[:, :, 1] - mean[:, :, 0]
        w = (n[:, :, 0] + n[:, :, 1]) / N
        est = np.sum(w * diff, axis=1)
        est = np.where(np.all(n > 0, axis=(1, 2)), est, np.nan)
        var_arm = (q - s * s / n) / (n - 1)
        var = np.sum(w * w * (var_arm[:, :, 1] / n[:, :, 1] +
                              var_arm[:, :, 0] / n[:, :, 0]), axis=1)
        se = np.sqrt(np.where(var >= 0, var, np.nan))
        se = np.where(np.all(n >= 2, axis=(1, 2)), se, np.nan)
    return est, se

def simulate(dgp, gamma, N, seeds, rng, fixed_counts=None):
    """Exact sufficient-statistic draws. Returns est (seeds,5), se (seeds,5),
    mincell (seeds,), true_ate."""
    ca = cell_arrays(dgp, gamma)
    if fixed_counts is None:
        counts = rng.multinomial(N, ca["prob"], size=seeds).astype(float)
    else:
        counts = np.tile(np.asarray(fixed_counts, dtype=float), (seeds, 1))
    if ca["binary"]:
        sums = rng.binomial(counts.astype(np.int64),
                            np.broadcast_to(ca["mu"], counts.shape)).astype(float)
        sumsq = sums.copy()
    else:
        sums = counts * ca["mu"] + ca["sigma"] * np.sqrt(counts) * \
            rng.standard_normal(counts.shape)
        df = np.maximum(counts - 1, 1)
        ss_within = ca["sigma"] ** 2 * rng.chisquare(df)
        ss_within = np.where(counts > 1, ss_within, 0.0)
        with np.errstate(invalid="ignore", divide="ignore"):
            sumsq = ss_within + np.where(counts > 0, sums * sums / np.maximum(counts, 1), 0.0)
    # group aggregations: adjust strata (c,t), oracle strata, overall t
    Gc = group_matrix(ca["c"] * 2 + ca["t"], 4)
    Go = group_matrix(ca["oracle"] * 2 + ca["t"], 2 * ca["n_oracle"])
    Gt = group_matrix(ca["t"], 2)
    nc, sc, qc = counts @ Gc, sums @ Gc, sumsq @ Gc
    no, so, qo = counts @ Go, sums @ Go, sumsq @ Go
    nt, st, qt = counts @ Gt, sums @ Gt, sumsq @ Gt

    strat, strat_se = stratified_est_se(nc, sc, qc, 2, N)
    oracle, oracle_se = stratified_est_se(no, so, qo, ca["n_oracle"], N)
    with np.errstate(invalid="ignore", divide="ignore"):
        naive = st[:, 1] / nt[:, 1] - st[:, 0] / nt[:, 0]
        naive = np.where(np.all(nt > 0, axis=1), naive, np.nan)
        var_t = (qt - st * st / nt) / (nt - 1)
        naive_se = np.sqrt(var_t[:, 1] / nt[:, 1] + var_t[:, 0] / nt[:, 0])
        naive_se = np.where(np.all(nt >= 2, axis=1), naive_se, np.nan)
        # IPW with empirical C-propensity, computed by its own formula
        n_c = nc.reshape(-1, 2, 2); s_c = sc.reshape(-1, 2, 2)
        e_c = n_c[:, :, 1] / (n_c[:, :, 0] + n_c[:, :, 1])
        ipw = np.sum(s_c[:, :, 1] / (N * e_c) -
                     s_c[:, :, 0] / (N * (1 - e_c)), axis=1)
        ipw = np.where(np.all(nc > 0, axis=1), ipw, np.nan)
    mincell = nc.min(axis=1)
    gate_ok = (mincell >= GATE_MINCELL) & (strat_se <= GATE_SE)
    gate = np.where(gate_ok, strat, np.nan)
    gate_se = np.where(gate_ok, strat_se, np.nan)
    est = np.column_stack([naive, strat, ipw, oracle, gate])
    se = np.column_stack([naive_se, strat_se, strat_se, oracle_se, gate_se])
    return est, se, mincell.astype(np.int64), ca["true_ate"]

def metrics(est, se, true_ate):
    """Per-estimator metric dicts from (seeds,5) arrays."""
    out = {}
    for j, name in enumerate(ESTIMATORS):
        e, s = est[:, j], se[:, j]
        emitted = np.isfinite(e)
        n = len(e)
        m = {"n_seeds": int(n), "emit_rate": float(emitted.mean()),
             "abstain_rate": float(1 - emitted.mean())}
        if emitted.any():
            err = e[emitted] - true_ate
            m.update(mean_est=float(e[emitted].mean()), bias=float(err.mean()),
                     rmse=float(np.sqrt((err ** 2).mean())),
                     mae=float(np.abs(err).mean()),
                     sd=float(e[emitted].std(ddof=1)) if emitted.sum() > 1 else None,
                     flip_rate=float((np.sign(e[emitted]) != np.sign(true_ate)).mean()))
        else:
            m.update(mean_est=None, bias=None, rmse=None, mae=None, sd=None,
                     flip_rate=None)
        for delta in (0.5, 1.0):
            m[f"fsr_{delta}"] = float((emitted & (np.sign(e) != np.sign(true_ate)) &
                                       (np.abs(e) > delta)).mean())
        ci = emitted & np.isfinite(s)
        m["ci_defined_rate"] = float(ci.mean())
        if ci.any():
            cover = np.abs(e[ci] - true_ate) <= Z95 * s[ci]
            m["ci_coverage"] = float(cover.mean())
            m["ci_width_mean"] = float((2 * Z95 * s[ci]).mean())
        else:
            m["ci_coverage"] = None; m["ci_width_mean"] = None
        out[name] = m
    return out

def decision_loss(est, true_ate):
    """Mean loss per estimator; adopt est<0, reject est>0, abstain nan/0."""
    loss = np.where(np.isfinite(est) & (est < 0), 0.0,
                    np.where(np.isfinite(est) & (est > 0), abs(true_ate),
                             abs(true_ate) / 2))
    if true_ate > 0:  # not the case in this study; kept for correctness
        loss = np.where(np.isfinite(est) & (est > 0), 0.0,
                        np.where(np.isfinite(est) & (est < 0), abs(true_ate),
                                 abs(true_ate) / 2))
    codes = np.where(np.isfinite(est) & (est < 0), 1,
                     np.where(np.isfinite(est) & (est > 0), -1, 0)).astype(np.int8)
    return loss.mean(axis=0), codes

def rng_for(panel, dgp_i, gamma, N):
    return np.random.default_rng(
        np.random.SeedSequence([1618, panel, dgp_i, gamma + 4, N]))

# ---------------------------------------------------------------- engine side
def protocol(adjust, observed, edges, confounders):
    return dict(treatment="t", outcome="y", estimand="ATE",
                selection="unselected", confounders=confounders, mediators=[],
                colliders=[], adjust=adjust, observed=observed, edges=edges,
                consistency=True, exchangeability=True, measurement=True,
                temporal_order=True, no_interference=True, positivity=True)

C_PROTOCOL = protocol(["c"], ["t", "y", "c"],
                      [["c", "t"], ["c", "y"], ["t", "y"]], ["c"])

def largest_remainder_counts(prob, N):
    raw = prob * N
    base = np.floor(raw).astype(np.int64)
    rem = N - base.sum()
    order = np.argsort(-(raw - base))
    base[order[:rem]] += 1
    return base

def rows_from_counts(ca, counts, extra_fields=True):
    rows = []
    for i, n in enumerate(counts):
        if n == 0:
            continue
        r = {"t": int(ca["t"][i]), "y": float(ca["mu"][i])}
        r.update(ca["fields"][i] if extra_fields else
                 {"c": ca["fields"][i]["c"]})
        rows.extend(dict(r) for _ in range(int(n)))
    return rows

def strat_formula(ca, counts):
    """Stratified estimate from cell counts/means (independent of engine)."""
    nc = np.zeros(4); sc = np.zeros(4)
    for i, n in enumerate(counts):
        g = ca["c"][i] * 2 + ca["t"][i]
        nc[g] += n; sc[g] += n * ca["mu"][i]
    if (nc == 0).any():
        return None, int(nc.min())
    N = counts.sum()
    est = sum(((nc[2 * c] + nc[2 * c + 1]) / N) *
              (sc[2 * c + 1] / nc[2 * c + 1] - sc[2 * c] / nc[2 * c])
              for c in (0, 1))
    return float(est), int(nc.min())

def engine_grid():
    """378 actual engine calls: all DGP x gamma at N in {500,2000,8000},
    deterministic population-proportion counts, cell-mean rows."""
    rows_out, max_diff, status_agree, n_calls = [], 0.0, 0, 0
    for dgp in DGPS:
        for gamma in GAMMAS:
            ca = cell_arrays(dgp, gamma)
            for N in (500, 2000, 8000):
                counts = largest_remainder_counts(ca["prob"], N)
                formula, mincell = strat_formula(ca, counts)
                res = engine_estimate(dict(C_PROTOCOL),
                                      rows_from_counts(ca, counts, False))
                n_calls += 1
                expect_abstain = mincell == 0
                agree = (res["status"] == "ABSTAIN") == expect_abstain
                status_agree += agree
                diff = None
                if not expect_abstain:
                    diff = abs(res["estimate"] - formula)
                    max_diff = max(max_diff, diff, abs(res["ipw"] - formula))
                rows_out.append(dict(dgp=dgp, gamma=gamma, N=N, mincell=mincell,
                                     engine_status=res["status"],
                                     engine_estimate=res.get("estimate"),
                                     engine_ipw=res.get("ipw"),
                                     formula_estimate=formula,
                                     abs_diff=diff, status_agrees=bool(agree)))
    return dict(n_calls=n_calls, status_agree=status_agree,
                max_abs_diff_vs_formula=max_diff, rows=rows_out)

def positivity_fixed_counts(dgp, mincell):
    """Total N=4000; C=0: 1000/1000; C=1: control=mincell,
    treated=2000-mincell. Latent split within (c,t) proportional to
    conditional cell probabilities, largest-remainder rounded."""
    ca = cell_arrays(dgp, 0)
    targets = {(0, 0): 1000, (0, 1): 1000, (1, 0): mincell, (1, 1): 2000 - mincell}
    counts = np.zeros(len(ca["prob"]), dtype=np.int64)
    for (c, t), total in targets.items():
        idx = [i for i in range(len(counts))
               if ca["c"][i] == c and ca["t"][i] == t]
        p = ca["prob"][idx]
        counts[idx] = largest_remainder_counts(p / p.sum(), total) if total else 0
    return ca, counts

def engine_positivity():
    out = []
    for m in MINCELLS:
        ca, counts = positivity_fixed_counts("linear_gaussian", m)
        res = engine_estimate(dict(C_PROTOCOL), rows_from_counts(ca, counts, False))
        out.append(dict(mincell=m, engine_status=res["status"],
                        engine_reason=res.get("reason"),
                        engine_estimate=res.get("estimate")))
    return out

def engine_oracle_and_budget():
    out = []
    p_cu = protocol(["c", "u"], ["t", "y", "c", "u"],
                    [["c", "t"], ["c", "y"], ["u", "t"], ["u", "y"], ["t", "y"]],
                    ["c", "u"])
    for gamma in (-4, 0, 8, 16):
        ca = cell_arrays("linear_gaussian", gamma)
        counts = largest_remainder_counts(ca["prob"], 2000)
        res = engine_estimate(dict(p_cu), rows_from_counts(ca, counts, True))
        out.append(dict(dgp="linear_gaussian", adjust=["c", "u"], gamma=gamma,
                        N=2000, engine_status=res["status"],
                        engine_estimate=res.get("estimate"),
                        true_ate=ca["true_ate"]))
    p_su = protocol(["s", "u"], ["t", "y", "s", "u"],
                    [["s", "t"], ["s", "y"], ["u", "t"], ["u", "y"], ["t", "y"]],
                    ["s", "u"])
    for gamma in (-4, 16):
        ca = cell_arrays("misspec_coarsened", gamma)
        counts = largest_remainder_counts(ca["prob"], 2000)
        rows = []
        for i, n in enumerate(counts):
            r = {"t": int(ca["t"][i]), "y": float(ca["mu"][i]),
                 "s": ca["fields"][i]["s"], "u": ca["fields"][i]["u"]}
            rows.extend(dict(r) for _ in range(int(n)))
        res = engine_estimate(dict(p_su), rows)
        out.append(dict(dgp="misspec_coarsened", adjust=["s", "u"], gamma=gamma,
                        N=2000, engine_status=res["status"],
                        engine_estimate=res.get("estimate"),
                        true_ate=ca["true_ate"]))
    # N=16000 exceeds the engine's 10,000-row sample budget (causal.py).
    ca = cell_arrays("linear_gaussian", 0)
    counts = largest_remainder_counts(ca["prob"], 16000)
    budget = {}
    try:
        res = engine_estimate(dict(C_PROTOCOL), rows_from_counts(ca, counts, False))
        budget = dict(N=16000, outcome="returned", status=res.get("status"))
    except ValueError as exc:
        budget = dict(N=16000, outcome="ValueError", message=str(exc))
    return out, budget

def metamorphic():
    """8 transforms x 3 base datasets (linear, gamma 0/8/16, N=2000,
    row-level Gaussian outcomes, seeded). Each is an actual engine call."""
    checks = []
    for gamma in (0, 8, 16):
        ca = cell_arrays("linear_gaussian", gamma)
        counts = largest_remainder_counts(ca["prob"], 2000)
        rng = np.random.default_rng(np.random.SeedSequence([1618, 99, gamma + 4]))
        base = []
        for i, n in enumerate(counts):
            ys = ca["mu"][i] + rng.standard_normal(int(n))
            for y in ys:
                base.append({"t": int(ca["t"][i]), "y": float(y),
                             "c": ca["fields"][i]["c"]})
        est0 = engine_estimate(dict(C_PROTOCOL), [dict(r) for r in base])["estimate"]
        perm = [base[i] for i in rng.permutation(len(base))]
        transforms = [
            ("row_permutation", perm, est0),
            ("outcome_shift_+7.5", [dict(r, y=r["y"] + 7.5) for r in base], est0),
            ("outcome_scale_x2.5", [dict(r, y=r["y"] * 2.5) for r in base], 2.5 * est0),
            ("treatment_label_flip", [dict(r, t=1 - r["t"]) for r in base], -est0),
            ("stratum_label_rename", [dict(r, c=1 - r["c"]) for r in base], est0),
            ("dataset_duplication", [dict(r) for r in base] * 2, est0),
            ("stratum_specific_shift",
             [dict(r, y=r["y"] + (5.0 if r["c"] == 1 else -3.0)) for r in base], est0),
            ("outcome_negation", [dict(r, y=-r["y"]) for r in base], -est0),
        ]
        for name, rows, expected in transforms:
            got = engine_estimate(dict(C_PROTOCOL), rows)["estimate"]
            checks.append(dict(gamma=gamma, transform=name, base_estimate=est0,
                               expected=expected, got=got,
                               abs_deviation=abs(got - expected),
                               passed=bool(abs(got - expected) <= 1e-9 * max(1.0, abs(expected)))))
    return checks

# ---------------------------------------------------------------- output utils
def save_npz_deterministic(path, arrays):
    with zipfile.ZipFile(path, "w", compression=zipfile.ZIP_DEFLATED,
                         compresslevel=6) as zf:
        for name, arr in arrays.items():
            buf = io.BytesIO()
            np.lib.format.write_array(buf, np.asanyarray(arr), allow_pickle=False)
            info = zipfile.ZipInfo(name + ".npy", date_time=(1980, 1, 1, 0, 0, 0))
            info.compress_type = zipfile.ZIP_DEFLATED
            zf.writestr(info, buf.getvalue())

def sha256_bytes(b):
    return hashlib.sha256(b).hexdigest()

def write_csv(path, rows, fields):
    with open(path, "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=fields)
        w.writeheader()
        for r in rows:
            w.writerow({k: r.get(k) for k in fields})

# ---------------------------------------------------------------- main
def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--outdir", default=os.path.join(HERE, "..", "results"))
    ap.add_argument("--datadir", default=os.path.join(HERE, "..", "data"))
    args = ap.parse_args()
    os.makedirs(args.outdir, exist_ok=True)
    os.makedirs(args.datadir, exist_ok=True)

    # ---- main panel
    main_configs, main_rows = [], []
    n_main = len(DGPS) * len(GAMMAS) * len(NS) * MAIN_SEEDS
    raw_est = np.empty((n_main, 5), dtype=np.float32)
    raw_se = np.empty((n_main, 5), dtype=np.float32)
    raw_mincell = np.empty(n_main, dtype=np.int32)
    pos = 0
    max_ipw_diff = 0.0
    for di, dgp in enumerate(DGPS):
        for gamma in GAMMAS:
            for N in NS:
                est, se, mincell, true_ate = simulate(
                    dgp, gamma, N, MAIN_SEEDS, rng_for(1, di, gamma, N))
                both = np.isfinite(est[:, 1]) & np.isfinite(est[:, 2])
                if both.any():
                    max_ipw_diff = max(max_ipw_diff,
                                       float(np.abs(est[both, 1] - est[both, 2]).max()))
                m = metrics(est, se, true_ate)
                cfg = dict(config_id=len(main_configs), dgp=dgp, gamma=gamma, N=N,
                           seeds=MAIN_SEEDS, true_ate=true_ate,
                           mincell_mean=float(mincell.mean()),
                           mincell_min=int(mincell.min()),
                           metrics=m)
                main_configs.append(cfg)
                for name in ESTIMATORS:
                    main_rows.append(dict(dgp=dgp, gamma=gamma, N=N,
                                          true_ate=true_ate, estimator=name,
                                          **m[name]))
                raw_est[pos:pos + MAIN_SEEDS] = est
                raw_se[pos:pos + MAIN_SEEDS] = se
                raw_mincell[pos:pos + MAIN_SEEDS] = mincell
                pos += MAIN_SEEDS
    assert pos == n_main

    # ---- positivity panel
    pos_configs, pos_rows = [], []
    n_pos = len(DGPS) * len(MINCELLS) * POS_SEEDS
    pos_est = np.empty((n_pos, 5), dtype=np.float32)
    pos_se = np.empty((n_pos, 5), dtype=np.float32)
    pos_mincell = np.empty(n_pos, dtype=np.int32)
    pos = 0
    for di, dgp in enumerate(DGPS):
        for mcell in MINCELLS:
            ca, counts = positivity_fixed_counts(dgp, mcell)
            est, se, mincell, true_ate = simulate(
                dgp, 0, 4000, POS_SEEDS,
                rng_for(2, di, 0, mcell), fixed_counts=counts)
            m = metrics(est, se, true_ate)
            pos_configs.append(dict(config_id=len(pos_configs), dgp=dgp,
                                    gamma=0, N=4000, mincell_design=mcell,
                                    seeds=POS_SEEDS, true_ate=true_ate,
                                    metrics=m))
            for name in ESTIMATORS:
                pos_rows.append(dict(dgp=dgp, mincell_design=mcell, N=4000,
                                     true_ate=true_ate, estimator=name, **m[name]))
            pos_est[pos:pos + POS_SEEDS] = est
            pos_se[pos:pos + POS_SEEDS] = se
            pos_mincell[pos:pos + POS_SEEDS] = mincell
            pos += POS_SEEDS
    assert pos == n_pos

    # ---- decision-loss panel
    dec_configs, dec_rows = [], []
    n_dec = len(DGPS) * len(GAMMAS) * len(DEC_NS) * DEC_SEEDS
    dec_codes = np.empty((n_dec, 5), dtype=np.int8)
    pos = 0
    for di, dgp in enumerate(DGPS):
        for gamma in GAMMAS:
            for N in DEC_NS:
                est, se, mincell, true_ate = simulate(
                    dgp, gamma, N, DEC_SEEDS, rng_for(3, di, gamma, N))
                loss, codes = decision_loss(est, true_ate)
                m = metrics(est, se, true_ate)
                cfg = dict(config_id=len(dec_configs), dgp=dgp, gamma=gamma, N=N,
                           seeds=DEC_SEEDS, true_ate=true_ate,
                           decision_loss={name: float(loss[j]) for j, name
                                          in enumerate(ESTIMATORS)},
                           flip_rate={name: m[name]["flip_rate"] for name in ESTIMATORS},
                           emit_rate={name: m[name]["emit_rate"] for name in ESTIMATORS})
                dec_configs.append(cfg)
                for j, name in enumerate(ESTIMATORS):
                    dec_rows.append(dict(dgp=dgp, gamma=gamma, N=N,
                                         true_ate=true_ate, estimator=name,
                                         decision_loss=float(loss[j]),
                                         flip_rate=m[name]["flip_rate"],
                                         emit_rate=m[name]["emit_rate"]))
                dec_codes[pos:pos + DEC_SEEDS] = codes
                pos += DEC_SEEDS
    assert pos == n_dec

    # ---- actual engine calls
    eng_grid = engine_grid()
    eng_pos = engine_positivity()
    eng_oracle, eng_budget = engine_oracle_and_budget()
    meta = metamorphic()

    # ---- key findings (computed, not hand-written)
    def main_cfg(dgp, gamma, N):
        return next(c for c in main_configs
                    if c["dgp"] == dgp and c["gamma"] == gamma and c["N"] == N)
    def pos_cfg(dgp, mcell):
        return next(c for c in pos_configs
                    if c["dgp"] == dgp and c["mincell_design"] == mcell)
    def dec_cfg(dgp, gamma, N):
        return next(c for c in dec_configs
                    if c["dgp"] == dgp and c["gamma"] == gamma and c["N"] == N)
    lin_means = [(g, main_cfg("linear_gaussian", g, 8000)["metrics"]["stratified"]["mean_est"])
                 for g in GAMMAS]
    flip_bracket = None
    for (g0, m0), (g1, m1) in zip(lin_means, lin_means[1:]):
        if m0 < 0 <= m1:
            flip_bracket = [g0, g1, m0, m1]
    slope = float(np.polyfit([g for g, _ in lin_means],
                             [m for _, m in lin_means], 1)[0])
    findings = dict(
        linear_bias_slope_per_gamma_N8000=slope,
        linear_flip_bracket_N8000=flip_bracket,
        gate_at_gamma16_N8000={dgp: dict(
            emit_rate=main_cfg(dgp, 16, 8000)["metrics"]["correct_gate"]["emit_rate"],
            flip_rate=main_cfg(dgp, 16, 8000)["metrics"]["correct_gate"]["flip_rate"],
            fsr_1p0=main_cfg(dgp, 16, 8000)["metrics"]["correct_gate"]["fsr_1.0"])
            for dgp in DGPS},
        ci_coverage_stratified_N2000={dgp: dict(
            gamma0=main_cfg(dgp, 0, 2000)["metrics"]["stratified"]["ci_coverage"],
            gamma16=main_cfg(dgp, 16, 2000)["metrics"]["stratified"]["ci_coverage"])
            for dgp in DGPS},
        positivity_linear_sd={str(m): pos_cfg("linear_gaussian", m)["metrics"]["stratified"]["sd"]
                              for m in MINCELLS},
        positivity_linear_gate_emit={str(m): pos_cfg("linear_gaussian", m)["metrics"]["correct_gate"]["emit_rate"]
                                     for m in MINCELLS},
        decision_loss_gamma13_N2000={dgp: dec_cfg(dgp, 13, 2000)["decision_loss"]
                                     for dgp in DGPS},
        decision_loss_gamma0_N2000={dgp: dec_cfg(dgp, 0, 2000)["decision_loss"]
                                    for dgp in DGPS},
        max_abs_ipw_minus_stratified_main=max_ipw_diff,
        engine_grid_max_abs_diff=eng_grid["max_abs_diff_vs_formula"],
        engine_grid_status_agree=f"{eng_grid['status_agree']}/{eng_grid['n_calls']}",
        metamorphic_all_passed=all(c["passed"] for c in meta),
        metamorphic_max_abs_deviation=max(c["abs_deviation"] for c in meta),
    )

    summary = dict(
        study="Causal DTSA: status-contract calibration, DartLab Genome causal engine",
        framing=("Under-specified status contract, not a violation or bug: "
                 "assumptions are declared, not verified (API.md); the binary "
                 "status carries no uncertainty/sensitivity diagnostic."),
        engine=dict(repo="repo/engines/six-engine-preview/causal.py",
                    tag="v0.1.0-preview", commit="31a25e2"),
        environment=dict(python=platform.python_version(),
                         numpy=np.__version__, platform=platform.platform()),
        definitions=dict(
            fsr_delta="P(emitted AND sign wrong AND |estimate|>delta), unconditional",
            flip_rate="P(sign wrong | emitted)",
            ci="estimate +- 1.959964*closed-form SE; coverage conditional on CI defined",
            correct_gate=f"stratified emitted iff min C x T cell >= {GATE_MINCELL} and SE <= {GATE_SE}",
            decision_loss="adopt iff est<0; loss 0 correct / |true ATE| wrong / |true ATE|/2 abstain",
            estimators=ESTIMATORS),
        counts=dict(
            main=dict(dgps=len(DGPS), gammas=len(GAMMAS), Ns=len(NS),
                      seeds_per_cell=MAIN_SEEDS, draws=n_main),
            positivity=dict(dgps=len(DGPS), mincells=MINCELLS,
                            seeds_per_cell=POS_SEEDS, draws=n_pos),
            decision=dict(dgps=len(DGPS), gammas=len(GAMMAS), Ns=DEC_NS,
                          seeds_per_cell=DEC_SEEDS, draws=n_dec),
            total_estimator_distribution_draws=n_main + n_pos + n_dec,
            actual_engine_calls=ENGINE_CALLS,
            engine_call_breakdown=dict(grid_subset=eng_grid["n_calls"],
                                       positivity_status=len(eng_pos),
                                       metamorphic_bases_and_transforms=27,
                                       declared_oracle=len(eng_oracle),
                                       n16000_budget_attempt=1)),
        key_findings=findings,
        main_configs=main_configs,
        positivity_configs=pos_configs,
        decision_configs=dec_configs,
        engine_grid=eng_grid,
        engine_positivity=eng_pos,
        engine_declared_oracle=eng_oracle,
        engine_n16000_budget=eng_budget,
        metamorphic=meta,
    )

    # ---- write outputs
    main_npz = os.path.join(args.datadir, "main_raw.npz")
    save_npz_deterministic(main_npz, dict(
        estimates=raw_est, standard_errors=raw_se, mincell=raw_mincell,
        config_dgp=np.array([DGPS.index(c["dgp"]) for c in main_configs]),
        config_gamma=np.array([c["gamma"] for c in main_configs]),
        config_N=np.array([c["N"] for c in main_configs]),
        config_true_ate=np.array([c["true_ate"] for c in main_configs]),
        seeds_per_config=np.array(MAIN_SEEDS), estimators=np.array(ESTIMATORS)))
    pos_npz = os.path.join(args.datadir, "positivity_raw.npz")
    save_npz_deterministic(pos_npz, dict(
        estimates=pos_est, standard_errors=pos_se, mincell=pos_mincell,
        config_dgp=np.array([DGPS.index(c["dgp"]) for c in pos_configs]),
        config_mincell_design=np.array([c["mincell_design"] for c in pos_configs]),
        config_true_ate=np.array([c["true_ate"] for c in pos_configs]),
        seeds_per_config=np.array(POS_SEEDS), estimators=np.array(ESTIMATORS)))
    dec_npz = os.path.join(args.datadir, "decision_codes.npz")
    save_npz_deterministic(dec_npz, dict(
        codes=dec_codes,
        config_dgp=np.array([DGPS.index(c["dgp"]) for c in dec_configs]),
        config_gamma=np.array([c["gamma"] for c in dec_configs]),
        config_N=np.array([c["N"] for c in dec_configs]),
        config_true_ate=np.array([c["true_ate"] for c in dec_configs]),
        seeds_per_config=np.array(DEC_SEEDS), estimators=np.array(ESTIMATORS)))

    summary_bytes = json.dumps(summary, indent=1, sort_keys=True).encode()
    with open(os.path.join(args.outdir, "causal_summary.json"), "wb") as f:
        f.write(summary_bytes)
    metric_fields = ["n_seeds", "emit_rate", "abstain_rate", "mean_est", "bias",
                     "rmse", "mae", "sd", "flip_rate", "fsr_0.5", "fsr_1.0",
                     "ci_defined_rate", "ci_coverage", "ci_width_mean"]
    write_csv(os.path.join(args.outdir, "main_summary.csv"), main_rows,
              ["dgp", "gamma", "N", "true_ate", "estimator"] + metric_fields)
    write_csv(os.path.join(args.outdir, "positivity_summary.csv"), pos_rows,
              ["dgp", "mincell_design", "N", "true_ate", "estimator"] + metric_fields)
    write_csv(os.path.join(args.outdir, "decision_summary.csv"), dec_rows,
              ["dgp", "gamma", "N", "true_ate", "estimator", "decision_loss",
               "flip_rate", "emit_rate"])

    determinism = dict(
        causal_summary_json_sha256=sha256_bytes(summary_bytes),
        main_raw_npz_sha256=sha256_bytes(open(main_npz, "rb").read()),
        positivity_raw_npz_sha256=sha256_bytes(open(pos_npz, "rb").read()),
        decision_codes_npz_sha256=sha256_bytes(open(dec_npz, "rb").read()),
        main_estimates_array_sha256=sha256_bytes(raw_est.tobytes()),
        decision_codes_array_sha256=sha256_bytes(dec_codes.tobytes()),
        actual_engine_calls=ENGINE_CALLS,
        total_estimator_distribution_draws=n_main + n_pos + n_dec)
    with open(os.path.join(args.outdir, "causal_determinism.json"), "w") as f:
        json.dump(determinism, f, indent=1, sort_keys=True)
    print(json.dumps(dict(counts=summary["counts"], key_findings=findings,
                          determinism=determinism), indent=1, sort_keys=True))

if __name__ == "__main__":
    main()
