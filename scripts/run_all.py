#!/usr/bin/env python3
"""One-command reproduction: causal + queue/regret into the repo layout
(summaries in results/, raw npz arrays in data/)."""
import os, subprocess, sys
HERE = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.dirname(HERE)
if not os.environ.get("DARTLAB_ENGINE_DIR"):
    sys.exit("Set DARTLAB_ENGINE_DIR to a DartLab-Genome v0.1.0-preview engines/six-engine-preview checkout")
for cmd in [[sys.executable, f"{HERE}/causal_dtsa.py",
             "--outdir", f"{ROOT}/results", "--datadir", f"{ROOT}/data"],
            [sys.executable, f"{HERE}/earlier_engine_calls.py"],
            [sys.executable, f"{HERE}/queue_regret.py",
             "--out", f"{ROOT}/results", "--datadir", f"{ROOT}/data"]]:
    print("+", " ".join(cmd)); subprocess.run(cmd, check=True)
print("done; compare results/ + data/ hashes with results/manifest.sha256")
