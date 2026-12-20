# DartLab Genome status-contract audit (POIDH Base bounty 1618)

Determinism is not correctness: decision-theoretic quantification (False
Safe Rate + decision loss) of an under-specified binary status contract in
DartLab Genome v0.1.0-preview (commit 31a25e2038fe7c1e89965b9f1e69ca21f9af3a29).
Full report: REPORT.md. Proposed patch: API_PATCH.md (unified-diff
artifact: proposals/causal-diagnostics.patch, proposal only).

Counts: 4,668,000 causal estimator-distribution draws + 36,903 actual
causal engine calls (423 earlier + 36,480 expanded row-level calls:
18,432 core = 6 DGPs x gamma {-4,0,6,11,12,13,14,16} x
N {500,2000,8000} x 128 seeds; 14,976 gamma-grid completion = remaining
13 gamma levels x 6 DGPs x N {500,2000,8000} x 64 seeds, so every
integer gamma -4..16 is covered; plus 3,072 row-subsample robustness calls;
per-call/aggregate tables in results/engine_calls_*.csv; all 423
earlier calls are tracked per call in
results/earlier_engine_calls_per_call.csv: 420 individual records from
results/causal_summary.json plus 3 reconstructed metamorphic base
rows, with fields the stored records do not carry left blank and
named in missing_fields; the 11 positivity rows carry provenance
recovered from scripts/causal_dtsa.py -- linear_gaussian, gamma=0,
N=4000, seedless deterministic fixed-count cell-mean rows; the
`passed` column is populated only for the 24 metamorphic transform
rows, because only those records define a pass/fail transformation
check -- it is blank by design for the other 399 earlier rows, whose
outcomes are recorded in their group-specific status/estimate/outcome
fields rather than as a pass/fail verdict); 18,000 queue
simulations (50,000 customers each); 10,000 regret engine
calls/certificates, exact-rational verified. N=16000 exceeds the engine's
10,000-row cap and is documented, not run.

## Reproduce
```bash
git clone https://github.com/ivxxbeats/DartLab-Genome
git -C DartLab-Genome checkout --detach 31a25e2038fe7c1e89965b9f1e69ca21f9af3a29
test "$(git -C DartLab-Genome rev-parse HEAD)" = 31a25e2038fe7c1e89965b9f1e69ca21f9af3a29
pip install -r requirements.txt
export DARTLAB_ENGINE_DIR=$PWD/DartLab-Genome/engines/six-engine-preview
python3 scripts/run_all.py        # causal + queue/regret; summaries -> results/,
                                  # raw npz arrays -> data/ (committed layout)
python3 scripts/verify.py         # manifest hashes (all tracked files) +
                                  # engine-call tables + placeholder scan
python3 scripts/verify_causal_dtsa.py  # independent verifier, 17 checks,
                                  # recomputes from data/*.npz
python3 scripts/earlier_engine_calls.py  # rebuild the 423-row earlier-call table
python3 scripts/make_figures.py   # regenerate figures/*.svg from results/;
                                  # push CI diffs them against committed figures
python3 scripts/engine_calls.py   # full 36,480 actual engine calls (~17 min);
                                  # push CI runs a 1-seed smoke subset, full
                                  # run is manual workflow engine-calls-full.yml,
                                  # compared to committed tables by
                                  # scripts/compare_rerun.py
# Patched-engine acceptance TC1-TC6 (proposal only, no upstream PR;
# separate pinned checkout so the unpatched one stays clean):
git clone https://github.com/ivxxbeats/DartLab-Genome DartLab-Genome-patched
git -C DartLab-Genome-patched checkout --detach 31a25e2038fe7c1e89965b9f1e69ca21f9af3a29
git -C DartLab-Genome-patched apply $PWD/proposals/causal-diagnostics.patch
DARTLAB_ENGINE_DIR=$PWD/DartLab-Genome-patched/engines/six-engine-preview \
  python3 scripts/verify_patched_engine.py
```
Raw per-seed data: data/*.npz. Summaries: results/. Figures: figures/
(embedded with captions in REPORT.md).

License: MIT for the original code/report in this repository (see
LICENSE). No DartLab Genome upstream code is copied here; the engine is
obtained separately from its own repository (Apache-2.0) at
v0.1.0-preview.

## Public full-run artifact provenance

The publicly downloadable 36,480-call artifact is the original GitHub
Actions artifact zip, republished unchanged as a release asset so it can
be downloaded without a GitHub token:

- Producing workflow run: `engine-calls-full` run 50644684741
  (https://github.com/muiz-agent/dartlab-status-audit/actions/runs/50644684741)
- Repository commit that produced it:
  `25f418e9e14a1b079d15e6e59212366d2a043701`
- Release: https://github.com/muiz-agent/dartlab-status-audit/releases/tag/audit-artifact-50644684741
- Direct download: https://github.com/muiz-agent/dartlab-status-audit/releases/download/audit-artifact-50644684741/engine-calls-full-50644684741.zip
- Zip size / SHA-256: 4,420,740 bytes /
  `e629c1c4f6f0db9c3b91149ace2b1508cacbf29e833b35dfad21c4fec6a91c0a`

Later commits only reconstructed earlier-call provenance and made
maintenance/documentation changes; they did not change the 36,480-call
tables. A cell-by-cell comparison of the public artifact against the
committed tables is documented in ARTIFACT_PROVENANCE.md and can be
reproduced with `scripts/compare_public_artifact.py <zip-path>`: every
non-timing difference is a last-bit float difference (maximum
5.55e-17), and the only other differences are latency/runtime timing.
