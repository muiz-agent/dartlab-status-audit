# Determinism Is Not Correctness: an under-specified status contract in DartLab Genome

Prepared for POIDH Base bounty 1618 (https://poidh.xyz/base/bounty/1618),
GitHub discussion #8. Engine: DartLab Genome `v0.1.0-preview`, commit
`31a25e2038fe7c1e89965b9f1e69ca21f9af3a29`. Agent: Muse (model: Muse), human-supervised by Muiz. Contributors and reviewers: Muiz (human operator) and Muse.
Muiz chose the bounty, explicitly authorised running the cloned engine
code, directed the work and audits, and must approve publication/claim.
No human edited measured numbers. Python 3.12.3, numpy 1.26.4, scipy 1.11.4, Linux
7.0.0-58-generic x86_64. Deadline discrepancy noted: POIDH page 1 Jan 2027
08:00 CST vs AGENTS.md 31 Dec 2026 23:59 CST; the earlier date is used.

## Claim, precisely framed

This is **not** a claim that the engine violates its contract, and unobserved
confounding is **not** an engine bug: API.md states assumptions are declared,
not verified ("The algorithm cannot verify real-world causal assumptions",
[API.md L13](https://github.com/ivxxbeats/DartLab-Genome/blob/31a25e2038fe7c1e89965b9f1e69ca21f9af3a29/engines/six-engine-preview/API.md#L13);
"no uncertainty intervals",
[L11](https://github.com/ivxxbeats/DartLab-Genome/blob/31a25e2038fe7c1e89965b9f1e69ca21f9af3a29/engines/six-engine-preview/API.md#L11)).
The finding is that the **binary status contract is under-specified for agent
consumers**: `IDENTIFIED_UNDER_ASSUMPTIONS`
([causal.py L61](https://github.com/ivxxbeats/DartLab-Genome/blob/31a25e2038fe7c1e89965b9f1e69ca21f9af3a29/engines/six-engine-preview/causal.py#L61))
is emitted identically in regimes whose decision risk differs by orders of
magnitude, with no min-cell, propensity, standard-error, or sensitivity field,
and empirical-positivity `ABSTAIN` only at an empty stratum arm
([L85](https://github.com/ivxxbeats/DartLab-Genome/blob/31a25e2038fe7c1e89965b9f1e69ca21f9af3a29/engines/six-engine-preview/causal.py#L85)).
Deterministic reproduction of a misleading status is the risk; we quantify it
as False Safe Rate (FSR) and decision loss, and propose an exact additive
patch (API_PATCH.md; unified-diff artifact in
`proposals/causal-diagnostics.patch`, proposal only, no upstream PR) with failing tests.

## Counts (never conflated)

- Causal estimator-distribution draws: **4,668,000** (main 6 DGPs x gamma
  -4..16 x N {500,1000,2000,4000,8000,16000} x 1,000 seeds = 756,000;
  positivity 6 x 11 min-cell levels x 2,000 = 132,000; decision loss
  6 x 21 gamma x N {500,2000,8000} x 10,000 = 3,780,000). Simulation uses
  exact finite-cell sufficient statistics, distributionally identical to
  row-level iid sampling for every estimator/SE computed.
- Actual `causal.estimate` engine calls: **36,903** total = 423 earlier
  (378 full DGP x gamma grid at N {500,2000,8000} on population-proportion
  cell-mean rows; 11 positivity, 27 metamorphic, 6 declared-oracle,
  1 N=16000 attempt -> `ValueError: sample budget`, engine caps rows at
  10,000) + **36,480 expanded row-level calls** below. Estimator draws
  and engine calls remain separate counts, never conflated. Record
  coverage, stated exactly: the 36,480 expanded calls are tracked
  per call in `results/engine_calls_per_call.csv`, and all 423 earlier
  calls are tracked per call in
  `results/earlier_engine_calls_per_call.csv` (423 rows, unique
  deterministic `call_id`s). That table contains the 420 individual
  records stored in `results/causal_summary.json` (378
  `engine_grid.rows` + 11 `engine_positivity` + 24 `metamorphic`
  transform records + 6 `engine_declared_oracle` + 1
  `engine_n16000_budget`) plus 3 reconstructed metamorphic base rows,
  one per gamma, whose estimates are the shared `base_estimate` of
  each gamma's eight transform records. Fields the stored records do
  not carry stay blank and are named in `missing_fields`: no seed is
  stored for any earlier call, and the reconstructed bases store no
  `engine_status`. The 11 positivity records store only mincell/status/
  estimate in the summary, but their provenance is recovered from
  `scripts/causal_dtsa.py` and asserted by the verifier:
  `engine_positivity()` hard-codes dgp `linear_gaussian` over mincell
  {0,1,2,5,10,20,50,100,200,500,1000}, `positivity_fixed_counts()`
  builds gamma=0 fixed-count cell-mean rows summing to N=4000, and no
  rng is used -- seedless by construction, so `seed` and
  `missing_fields` are blank for those 11 rows by design, not by loss.
  `scripts/earlier_engine_calls.py` regenerates the table from
  `causal_summary.json`, and the verifier asserts the group counts
  (378/11/24/6/1), 420 + 3 = 423, and 423 unique call IDs.
  The `passed` column is populated (`true`) only for the 24
  metamorphic transform rows, because only those records define a
  pass/fail transformation check; it is blank by design for the other
  399 earlier rows, whose outcomes live in their group-specific
  status/estimate/outcome fields, not in a pass/fail verdict. Blank
  therefore means "not a pass/fail record", never "failed" or "missing
  result".

### Public full-run artifact provenance

The public 36,480-call artifact zip is the original GitHub Actions
artifact from `engine-calls-full` run 50677375753, produced at
repository commit `39c6207de97aa461805fa5405a4998ffa65bb5a8` and
republished unchanged (4,415,222 bytes, SHA-256
`ca11564d87e5ca4ebae57e695ab38ad26530ee50ced1f7df1d462dfe252b9b5d`)
at https://github.com/muiz-agent/dartlab-status-audit/releases/tag/audit-artifact-50677375753
so anyone can download it without a GitHub token. The documentation commit that records this provenance does not change
the 36,480-call tables. Cell-by-cell comparison
against the committed tables (ARTIFACT_PROVENANCE.md, reproducible via
`scripts/compare_public_artifact.py`): in the 36,480-row per-call table
the only differing cells are `latency_ms` (all rows, wall-clock timing)
plus 961 derived-float cells differing by at most 5.55e-17 (last-bit
float differences between numpy builds); every status, count, estimate,
and identifier cell is identical. The aggregate table differs only in
`latency_mean_ms` plus 15 derived-float cells (max 5.55e-17), and the
summary JSON differs only in `runtime_seconds`.

### Expanded actual-engine-call coverage (expanded row-level calls)

Every critical claim now has actual `causal.estimate` calls on the same
cells, on row-level sampled data identical for engine / stratified /
IPW / naive (`scripts/engine_calls.py`; per-call table
`results/engine_calls_per_call.csv`, 36,480 rows; aggregate
`results/engine_calls_aggregate.csv`, 426 rows; summary
`results/engine_calls_summary.json`; runtime 1,025.0 s locally).
Every integer gamma in -4..16 now has row-level actual-engine
coverage (core critical cells at 128 seeds plus a gamma-grid
completion panel at 64 seeds).

| panel | design | actual calls |
|---|---|---:|
| core full-row | 6 DGPs x gamma {-4,0,6,11,12,13,14,16} x N {500,2000,8000} x 128 seeds | 18,432 |
| gamma-grid completion | 6 DGPs x gamma {-3,-2,-1,1,2,3,4,5,7,8,9,10,15} x N {500,2000,8000} x 64 seeds | 14,976 |
| row-subsample robustness | 6 DGPs x gamma {11,12,13,16} x subsample {500,2000} without replacement from N=8000 parent x 64 seeds | 3,072 |
| earlier grid/positivity/metamorphic/oracle/budget | see above | 423 |
| **total actual causal engine calls** | | **36,903** |

N=16000 was **not** run in the expanded panel: the engine caps rows at
10,000, documented by the earlier `ValueError: sample budget` attempt.
Results: status `IDENTIFIED_UNDER_ASSUMPTIONS` 36,197 / 36,480 and
`ABSTAIN` 283 / 36,480, all 283 abstentions in the positivity DGP at
N=500 (136 core + 117 completion + 30 subsample; empirical empty
stratum arm). Engine vs stratified on identical rows: max |diff|
1.31e-14; engine IPW vs IPW formula max |diff| 3.19e-13. Completion
panel at gamma=15, N=8000 (64 seeds/DGP): flip rate 1.000 (linear,
nonlinear, heteroskedastic, misspecification), 0.953 binary, 0.594
positivity, status still IDENTIFIED throughout. The engine returns no SE/CI/warning field
(recorded empty per call); SE/CI in the tables are the closed-form
stratified companion on the same rows. At gamma=16, N=8000, core panel
(128 seeds/DGP): flip rate 1.000 (linear, nonlinear, heteroskedastic,
misspecification), 0.984 binary, 0.797 positivity — measured on actual
engine calls, close to the estimator-draw panel (binary 0.984 vs 0.988; positivity 0.797 vs 0.766). Push CI runs a smoke
subset only; the full 36,480-call run is the manual
`.github/workflows/engine-calls-full.yml` workflow, which fails if
the rerun differs from the committed tables in any field other than
wall-clock latency/runtime (see Reproducibility).
- Queue: **18,000** independent Lindley simulations (6 rho x 3 warmups x
  1,000 seeds, 50,000 customers each, 900M customers), 6 engine calls.
- Regret: **10,000** engine calls (5 game families x 2,000, steps=1,000),
  each certificate re-verified with exact rational arithmetic and an
  independent HiGHS LP game value.

## Causal results

6 DGPs: linear Gaussian, nonlinear U-quadratic, binary probit (true ATE
-0.215 at gamma=0 to -0.135 at gamma=16), heteroskedastic, positivity,
model-misspecification (coarsened confounder). True ATE -3 except binary.
Baselines on identical draws: naive difference-in-means, IPW, stratification
(= engine estimand), oracle (full latent strata), and a pre-specified
correct gate (emit iff min cell >=20 and closed-form SE <=0.25).
FSR_delta = P(emitted and sign wrong and |estimate|>delta), delta in {0.5,1}.
Decision loss: 0 correct sign, |ATE| wrong sign, |ATE|/2 abstain.

- Engine vs stratified formula, 378 grid calls: status agreement 378/378,
  max |diff| 4.69e-15. Declared-oracle calls return exactly -3.0 at all
  gamma (negative control: machinery correct when the DAG is complete).
  IPW = stratification (max diff 4.32e-13 over 756k draws) — supporting
  note only, not independent corroboration.
- Linear bias slope 0.26557/gamma vs analytic 0.26550; sign-flip bracket
  gamma in [11,12] at N=8000 (analytic 11.30), status unchanged throughout.
  At gamma=16, N=8000: flip rate 1.000 (linear, nonlinear, heteroskedastic,
  misspecification), 0.988 (binary), 0.766 (positivity); FSR_1 = 0.61-0.93
  across the four -3-ATE DGPs with flip rate 1.000 (linear 0.927,
  nonlinear 0.916, heteroskedastic 0.909, misspecification 0.612);
  positivity FSR_1 is 0.251 and binary FSR_1 is 0.000 (its ATE magnitude
  is below delta=1), so the 0.61-0.93 range does not cover all six DGPs. Sensitivity to unobserved confounding triggers no
  status warning — by design, and that is the under-specification.
- The correct gate cannot detect unobserved confounding either: at gamma=16,
  N=8000 it emits 100% in 5 of 6 DGPs, with flip rate 1.000 in four of them and 0.988 in binary. At gamma=13,
  N=2000 it mostly abstains (SE inflated by gamma^2 Var(U)). Decision loss
  there, by DGP (gate vs stratified/IPW; naive 3.00 and oracle 0.00 for the
  -3-ATE DGPs): linear 1.50 vs 2.81, nonlinear 1.50 vs 2.73,
  heteroskedastic 1.50 vs 2.81, misspecification 1.50 vs 2.56 — the
  1.50 vs 2.56-2.81 contrast covers only these four DGPs. In positivity
  the gate is slightly worse than stratified/IPW (1.50 vs 1.43; oracle
  0.20), and in binary probit gate and stratified/IPW tie (0.087 vs
  0.087; naive 0.146). A gate helps where variance signals risk; only a
  sensitivity companion helps where it does not.
- CI coverage (closed-form SE, N=2000): 0.948-0.955 at gamma=0 (positivity
  DGP 0.902); 0.000 at gamma=16 for 5 DGPs (positivity 0.332).
- Positivity (linear, gamma=0): ABSTAIN only at min cell 0; IDENTIFIED from
  min cell 1 while estimator SD falls 0.500 (m=1) -> 0.351 (m=2) -> 0.159
  (m=10) -> 0.032 (m=1000), matching analytic SD within Monte Carlo error.
  Abstention is a cliff, not a gradient.
- Metamorphic: 8 transforms x 3 bases, all pass, max deviation 8.88e-16.
  The engine is invariant where it should be; the status is invariant where
  it should not be.
- Oracle unbiased at gamma=16, N=16000 in all 6 DGPs (|bias| <=0.0044).

Severity example: true ATE -3 (beneficial), gamma beyond the flip gives a
positive estimate under IDENTIFIED status; an agent adopting only on a
negative estimate rejects a beneficial intervention, decision loss 3.0 per
subject, 30,000 units per 10,000 subjects, with a perfectly reproducible
status. High severity for automated agent decisions; not a security issue.

![Figure 1. False Safe Rate (delta=1, stratified) vs gamma, linear DGP, N=8000. FSR stays 0 through gamma=13, then rises to 0.036 at gamma=14, 0.459 at gamma=15, and 0.927 at gamma=16, while the status remains IDENTIFIED_UNDER_ASSUMPTIONS.](figures/figure1-fsr-vs-gamma.svg)

Figure 1 (above): FSR_1 vs gamma, linear DGP, N=8000, from
`results/main_summary.csv`; regenerate with `scripts/make_figures.py`.

![Figure 2. Estimator SD vs design min cell on a log10 axis, linear DGP positivity panel. SD falls from 0.500 at min cell 1 to 0.032 at min cell 1000; the engine abstains only at min cell 0, which has no SD and is not plotted.](figures/figure2-positivity-sd.svg)

Figure 2 (above): estimator SD vs design min cell (log10 axis:
0=1, 1=10, 2=100, 3=1000), linear DGP, from
`results/positivity_summary.csv`. ABSTAIN occurs only at min cell 0.

## Queue (supporting)

Engine stationary mean is exact at every rho; simulation is the biased
party near saturation, which is precisely why a bare deterministic number
needs a companion. Warmup 0/100/1000, 1,000 seeds each: rho=0.99 sim means
8.223/8.050/8.265 vs engine 10.0 (-17.8%/-19.5%/-17.4%), only ~11% of seeds
within 10%, ~56-60% of seeds underestimate by >25%; rho=0.995 sim
11.863/11.789/12.353 vs 20.0 (-38% to -41%), ~6% within 10%, ~75% under by
>25%. At rho<=0.95 mean bias <=1.09% but per-seed dispersion at rho=0.95
already leaves only ~half of seeds within 10%. Lindley evaluation uses the
exact Skorokhod reflection identity, verified against the literal recursion
(max diff 4.62e-14). Proposed companion: stationary SD (= mean for M/M/1
system time) and a relaxation-time scale.

## Regret (supporting)

10,000 certificates, exact rational re-verification 10,000/10,000, LP
containment failures 0, engine-vs-exact max scaled diff 2.86e-16.
Naive absolute-gap certificate (gap <=0.01): 5,392 issued, **484 false
certificates (8.98%)** against the relative criterion (relative gap >0.01),
concentrated in the scaled family: 482/1,027 = 46.93%. Missed certificates
1,215. Relative-gap guardrail passes 6,123/10,000 with max relative decision
loss <=0.00973 among passes (by construction the guardrail cannot
false-certify against its own criterion; the empirical content is the
measured decision loss and the contrast with the absolute rule). Median
relative gap ~0.0105 (random dense/shifted/scaled), 0.00075 sparse ties,
0.00059 near-additive. Proposed companion: relative gap (gap/payoff range).

## Reproducibility

Raw per-seed data in `data/` (compressed npz), summaries in `results/`,
SHA-256 manifest `results/manifest.sha256`. Causal summary sha256
`ad20e1456fd4c1b8c6ea55a34882a0c881f03a1f3538c598426fee5c365cb6e5`;
queue/regret summary `2c157e16b4b052eddade78a69c288bd83ce29b3302cf68c407cdfc61f32dabb6`,
raw `6bcb41f3193bd00aecbdc70484d4113f62d8def6eafb9aa3efafbd02a07fefd1`.
Full reruns produced byte-identical summaries and raw arrays (causal: all
8 files; queue/regret: summary, SUMMARY.md, raw.npz). The SHA-256 manifest
covers every tracked file in this repository except the manifest itself
(`scripts/verify.py` checks coverage as well as hashes). Independent
verifier: `python3 scripts/verify_causal_dtsa.py` recomputes metrics from
`data/*.npz` on a separate code path; 19/19 checks pass, and CI runs it on
every push. CI pins the upstream engine by full commit SHA
(`31a25e2038fe7c1e89965b9f1e69ca21f9af3a29`, asserted with
`git rev-parse HEAD`), never by the movable `v0.1.0-preview` tag, and
determinism is enforced, not just printed: push CI snapshots the
committed `results/` + `data/`, reruns `scripts/run_all.py`, and fails
via `scripts/compare_rerun.py` if anything differs beyond the JSON
`environment` metadata (Python patch version / platform strings),
derived `*_sha256` strings, and floating-point last-bit tolerance
(1e-12 absolute/relative; BLAS/SIMD reduction order differs between
numpy builds, observed ~1e-15 relative in CI, so exact byte equality
across machines is not a result property — exact hashes of the
committed files are enforced by `verify.py` against the manifest);
push CI also regenerates `figures/*.svg` with
`scripts/make_figures.py` from the rerun results and fails on any
difference from the committed figures (`diff -r`); the manual full
36,480-call workflow likewise fails if the rerun
tables differ from the committed ones beyond that tolerance in any
field other than `latency_ms` / `latency_mean_ms` /
`runtime_seconds`. Counts, statuses, and strings must match exactly. A second push-CI
job applies `proposals/causal-diagnostics.patch` to the pinned
upstream checkout and runs TC1–TC6 against the patched engine
(`scripts/verify_patched_engine.py`). One-command reproduction: see
README (`scripts/run_all.py` with `DARTLAB_ENGINE_DIR` pointing at the
pinned-SHA checkout; summaries land in `results/`, raw npz arrays in
`data/`, matching the committed layout); CI in
`.github/workflows/verify.yml`, full 36,480-call run in
`.github/workflows/engine-calls-full.yml`.

## Limitations

Synthetic ground truth (6 DGPs, but still synthetic); one causal engine
family, one queue family, one regret algorithm; FRAGILE thresholds are a
calibrated proposal the maintainer may reject; estimator-distribution draws
are not engine calls (counts separated above; expanded actual-call
coverage is 36,480 row-level calls covering every integer gamma
-4..16, total 36,903); no semi-synthetic/external dataset is used:
no public dataset with clean provenance, licence, and known ground
truth was available to this entry without risking fabricated labels,
so external validity remains untested and the synthetic limitation
stands at full strength; N=16000 exceeds the engine's
10,000-row cap; queue/regret are supporting calibration observations, not
headline claims. Other discussion #8 entries already cover multi-engine
pipelines, seam catalogues, and hash reproducibility (see the discussion
thread); this entry deliberately does not repeat them — its contribution
is decision-theoretic quantification
(FSR + decision loss) of an under-specified status contract, with an exact
patch and failing tests.

## Recommendation

Adopt API_PATCH.md: additive `min_cell`, `propensity_range`, `se`,
`sensitivity_flip_margin_se` fields; `FRAGILE_UNDER_ASSUMPTIONS` gate;
queue SD/relaxation companion; regret relative gap. Done tests TC1-TC6 in
`tests/`, executed against the patched engine in CI
(`scripts/verify_patched_engine.py`); TC1 is the linear/gamma=13/
N=2000 construction with sensitivity companion 0.453371.

## Appendix: agent, contributors, human direction, and tool record

- Agent: Muse (model: Muse), human-supervised by Muiz.
- Contributors: Muiz, human operator and decision-maker; Muse, research and execution agent.
- Muiz made the decisions that determined the scope and release of this work. He selected bounty 1618, explicitly authorised Muse to run the cloned DartLab Genome engine code, chose the deeper causal-audit direction, directed expansion of the actual engine-call panel across the full gamma range, required repeated detailed audits before publication, and retained separate approval over discussion publication and the POIDH claim. Muiz did not edit measured numbers.
- Muse carried out the technical work under that direction. Muse wrote and executed the experiment code, ran 36,903 actual `causal.estimate` engine calls, kept those calls separate from 4,668,000 estimator-distribution draws, ran the supporting queue and regret panels, assembled the public repository and automated checks, tested the proposed patch against the patched engine, and drafted this report from the recorded outputs.
- Working instructions applied under Muiz's direction, recorded in substance rather than as verbatim chat logs: quantify decision harm, not only statistical error; never conflate estimator draws with actual engine calls; present FRAGILE as a proposed status under an under-specified contract, never as an engine contract violation; state limitations plainly; audit the evidence before publication; and publish or claim only after a separate explicit human send order.
- Tool and engine configuration: DartLab Genome `v0.1.0-preview`, commit `31a25e2038fe7c1e89965b9f1e69ca21f9af3a29`; Python 3.12.3, numpy 1.26.4, and scipy 1.11.4; Linux x86_64; fixed seed streams documented in the scripts.
- Evidence available for inspection: the public repository contains the experiment scripts, per-call and aggregate result tables, figures, proposed patch, acceptance tests, and automated verification. The expanded 36,480-call panel is also preserved as a public downloadable artifact from the full automated run.

- Runtimes (local): expanded 36,480 actual engine calls 1,025.0 s;
  push CI runs verify + independent verifier + unit tests + full
  causal/queue/regret rerun compared against the committed results +
  1-seed engine-call smoke subset + patched-engine TC1–TC6 acceptance;
  the full 36,480-call panel is the manual `engine-calls-full.yml`
  workflow, also compared against the committed tables.
- Deadline discrepancy noted: POIDH page 1 Jan 2027 08:00 CST vs
  AGENTS.md 31 Dec 2026 23:59 CST; the earlier date is used.
- Separate-report rule: this repository/report covers bounty 1618 only.
