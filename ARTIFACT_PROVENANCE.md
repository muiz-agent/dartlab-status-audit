# Public artifact provenance and cell-by-cell comparison

## Provenance

- Artifact: `engine-calls-full-50644684741.zip` (original GitHub Actions
  artifact bytes, republished unchanged as a public release asset).
- Producing workflow run: `engine-calls-full` run 50644684741,
  https://github.com/muiz-agent/dartlab-status-audit/actions/runs/50644684741
- Repository commit that produced it:
  `25f418e9e14a1b079d15e6e59212366d2a043701`
- Public release:
  https://github.com/muiz-agent/dartlab-status-audit/releases/tag/audit-artifact-50644684741
- Direct download (no GitHub token needed):
  https://github.com/muiz-agent/dartlab-status-audit/releases/download/audit-artifact-50644684741/engine-calls-full-50644684741.zip
- Zip size: 4,420,740 bytes.
- Zip SHA-256:
  `e629c1c4f6f0db9c3b91149ace2b1508cacbf29e833b35dfad21c4fec6a91c0a`
  (matches the digest reported by the GitHub Actions API for the
  original artifact).
- Contents: `engine_calls_per_call.csv` (36,480 rows),
  `engine_calls_aggregate.csv` (426 rows), `engine_calls_summary.json`.

Later commits after `25f418e` only reconstructed earlier-call (423-row)
provenance and made maintenance/documentation changes; they did not
change the 36,480-call tables, so the artifact remains the full-run
evidence for the committed tables. The lightweight citation tag for
this audit state is `audit-v1.0`.

## Cell-by-cell comparison against committed tables

Reproduce with:

```bash
curl -L -o /tmp/engine-calls-full-50644684741.zip \
  https://github.com/muiz-agent/dartlab-status-audit/releases/download/audit-artifact-50644684741/engine-calls-full-50644684741.zip
python3 scripts/compare_public_artifact.py /tmp/engine-calls-full-50644684741.zip
```

Measured result (artifact cell vs committed cell, all rows/columns):

- `engine_calls_per_call.csv`: 36,480 rows in both, identical header.
  Differing cells only in:
  - `latency_ms`: 36,480 cells (wall-clock timing; max abs diff
    108.69 ms);
  - derived floats `true_ate` (192), `bias_engine` (181), `bias_ipw`
    (192), `bias_naive` (191), `bias_stratified` (179),
    `decision_loss_engine` (13), `decision_loss_gate` (13) — 961 cells
    total, maximum absolute difference 5.55e-17.
  Every other cell — call IDs, DGP, gamma, N, seed, statuses,
  estimates, IPW, abs_diff, flip/FSR flags — is byte-identical.
- `engine_calls_aggregate.csv`: 426 rows in both, identical header.
  Differing cells only in `latency_mean_ms` (426 cells, timing) plus
  15 derived-float cells (`true_ate` 3, `bias_engine` 3,
  `bias_stratified` 1, `bias_naive` 2, `bias_ipw` 2,
  `decision_loss_engine` 2, `decision_loss_gate` 2), maximum absolute
  difference 5.55e-17.
- `engine_calls_summary.json`: identical except `runtime_seconds`
  (artifact 1209.05 s on the GitHub runner vs 1024.99 s locally).

Conclusion: the public artifact and the committed tables differ only in
wall-clock timing fields and last-bit floating-point differences
(<= 5.55e-17, far below the 1e-12 comparison tolerance enforced by
`scripts/compare_rerun.py`) in derived bias/decision-loss columns,
caused by reduction-order differences between numpy builds. No count,
status, estimate, or identifier differs.
