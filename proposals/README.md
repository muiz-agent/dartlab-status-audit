# Proposal artifact — causal diagnostics patch (not merged, no upstream PR)

`causal-diagnostics.patch` is a unified diff against DartLab Genome
`v0.1.0-preview` (commit `31a25e2038fe7c1e89965b9f1e69ca21f9af3a29`),
file `engines/six-engine-preview/causal.py`. It implements the additive
diagnostics specified in `../API_PATCH.md` as a **proposal only**: it has
not been merged upstream and no upstream pull request has been opened.
The maintainer may accept, recalibrate, or reject it.

Apply to a clean upstream checkout pinned by full commit SHA (never
by movable tag) for review:

```bash
git clone https://github.com/ivxxbeats/DartLab-Genome && cd DartLab-Genome
git checkout --detach 31a25e2038fe7c1e89965b9f1e69ca21f9af3a29
test "$(git rev-parse HEAD)" = 31a25e2038fe7c1e89965b9f1e69ca21f9af3a29
git apply /path/to/causal-diagnostics.patch
```

What it adds to every non-ABSTAIN `causal.estimate` result:
`min_cell`, `propensity_range`, `se` (closed-form stratified; NaN if any arm has <2 rows),
`sensitivity_flip_margin_se` (= |estimate|/se; standardized sign-flip margin), and a graded
`FRAGILE_UNDER_ASSUMPTIONS` status when `min_cell <= 10` or an empirical
propensity leaves `[0.01, 0.99]`. The `se` field is emitted but no
absolute outcome-unit SE cutoff is applied (scale-dependent; see
API_PATCH.md). ABSTAIN paths are unchanged, including the empty-cell
case (`min_cell=0` abstains before the diagnostic code runs).

Acceptance: CI job `patched-engine-acceptance` in
`.github/workflows/verify.yml` checks out the pinned SHA above,
applies this patch, and runs TC1–TC6 against the patched
`causal.estimate` via `scripts/verify_patched_engine.py`. The same
script fails against the unpatched engine (diagnostic fields absent,
TC2/TC3 not FRAGILE), which is the point of the acceptance set.
Constructions are the deterministic rows recorded in
`results/causal_summary.json`:

| Case | Construction | Patched result |
|---|---|---|
| TC1 | linear, gamma=13, N=2000, adjust=[c], undeclared U | IDENTIFIED, estimate +0.4533714299379439, min_cell 266, propensity_range [0.464, 0.734], se 0.28500972311395256, sensitivity_flip_margin_se 1.5907226777546708 |
| TC2 | positivity fixed counts, N=4000, min cell 2 | FRAGILE_UNDER_ASSUMPTIONS, estimate -3.0 |
| TC3 | positivity fixed counts, N=4000, min cell 1 | FRAGILE_UNDER_ASSUMPTIONS, estimate -3.0 |
| TC4 | positivity fixed counts, N=4000, min cell 0 | ABSTAIN (unchanged) |
| TC5 | positivity fixed counts, N=4000, min cell 1000 | IDENTIFIED_UNDER_ASSUMPTIONS, estimate -3.0 |
| TC6 | linear, gamma=16, N=2000, declared adjust=[c, u] | IDENTIFIED_UNDER_ASSUMPTIONS, estimate -3.0, min_cell 77 |

Unit tests for the proposal gate as a pure function:
`tests/test_gate.py` (same TC1–TC6 numbers pinned there and in
`tests/failing_test_cases.json`).
