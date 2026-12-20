# Proposed API patch — status-contract diagnostics (not applied)

Additive proposal for DartLab Genome `v0.1.0-preview` causal engine
(commit `31a25e2038fe7c1e89965b9f1e69ca21f9af3a29`). No upstream
code is modified or copied here; this is a specification with done
tests, for the maintainer to accept, recalibrate, or reject.
`scripts/analyze.py` implements the gate as pure functions so the
proposal is executable and unit-tested (`tests/`). A formal
unified-diff artifact against the upstream causal engine is in
`proposals/causal-diagnostics.patch` (see `proposals/README.md` for
apply/verify instructions); CI applies that patch to the pinned
upstream commit and runs TC1–TC6 against the patched
`causal.estimate` (`scripts/verify_patched_engine.py`, job
`patched-engine-acceptance`). It is a proposal only — not merged,
and no upstream PR has been opened.

## Problem

Binary status (`IDENTIFIED_UNDER_ASSUMPTIONS` / `ABSTAIN`), identical
output keys, and no diagnostic field across reliability regimes
that differ by orders of magnitude (see `REPORT.md`). The contract
is honest but under-specified for an agent consumer.

## Proposed additive fields (causal output)

| Field | Definition | Cost |
|---|---|---|
| `min_cell` | Smallest treated/control count over adjustment strata | rows already read |
| `propensity_range` | `[min, max]` empirical treated share per stratum | rows already read |
| `se` | Closed-form stratified standard error; NaN when any arm has fewer than two rows | closed form |
| `sensitivity_flip_margin_se` | `|estimate| / se` — standardized distance from estimate to sign flip; NaN if se undefined, inf if se=0 and estimate nonzero. This measures sampling margin, not unobserved-confounding detection | estimate and se |

## Proposed graded status

- `ABSTAIN` if `min_cell == 0` (current behaviour, keep; other
  existing protocol/DAG abstention paths unchanged).
- `FRAGILE_UNDER_ASSUMPTIONS` if any of: `min_cell <= 10`;
  propensity outside `[0.01, 0.99]`; or — only when the caller
  declares an outcome scale or effect-size floor — `se` at/above
  10% of that declared scale. With no declared scale the SE
  criterion does not fire (an absolute outcome-unit threshold is
  scale-dependent and must not ship as-is); this is exactly the
  rule in `scripts/analyze.py` and in the patch artifact.
- `IDENTIFIED_UNDER_ASSUMPTIONS` otherwise.
- Diagnostic fields are emitted in **all** non-ABSTAIN regimes,
  including when unobserved confounding is possible: an overlap
  gate cannot detect undeclared U, so the sensitivity companion —
  not a status change — is the correct signal there (test TC1).

Thresholds are a proposal calibrated to the measured min-cell
grid, not a claimed true cutoff.

## Supporting companions (queue / regret)

- Queue: emit stationary SD of system time (`1/(mu-lambda)`, equal
  to the mean for M/M/1) and a relaxation/transient scale beside
  `mean_system_time`, with guidance that finite-horizon means near
  saturation are biased low.
- Regret: emit `relative_duality_gap` (gap / payoff range) beside
  the absolute `duality_gap`; 0 on the zero game at every scale.
- Docs: state that IPW equals the stratified estimate under
  saturated categorical adjustment, and its scope.

## Done tests

`tests/failing_test_cases.json` (TC1–TC6) is the acceptance set:

| ID | Input | Expected under proposal | v0.1.0-preview actual |
|---|---|---|---|
| TC1 | linear gamma=13, N=2000 population-proportion rows, adjust=[c], undeclared U | IDENTIFIED + flip product 0.453371 emitted (min_cell 266, propensity [0.464, 0.734], se 0.285010) | IDENTIFIED, estimate +0.453371, no diagnostic fields — FAIL (missing companion) |
| TC2 | positivity fixed counts N=4000, min cell 2 | FRAGILE | IDENTIFIED — FAIL |
| TC3 | positivity fixed counts N=4000, min cell 1 | FRAGILE | IDENTIFIED — FAIL |
| TC4 | positivity fixed counts N=4000, min cell 0 | ABSTAIN | ABSTAIN — PASS |
| TC5 | positivity fixed counts N=4000, min cell 1000 | IDENTIFIED, estimate −3.0 | IDENTIFIED, −3.0 — PASS |
| TC6 | declared-U control gamma=16, N=2000, adjust=[c, u] | IDENTIFIED, estimate −3 exactly | IDENTIFIED, −3.0 — PASS |

Constructions are the deterministic rows recorded in
`results/causal_summary.json` (TC1 is its linear/gamma=13/N=2000
engine-grid row). Numeric expectations are pinned in
`tests/test_gate.py` and executed against the patched upstream
engine by `scripts/verify_patched_engine.py` in CI.
