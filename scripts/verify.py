#!/usr/bin/env python3
"""Verify manifest hashes, structure, engine-call tables, gate tests."""
import csv, hashlib, json, os, platform, re
ROOT=os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
def main():
    print("python",platform.python_version(),platform.platform())
    report=open(os.path.join(ROOT,"REPORT.md")).read()
    # No stale placeholder markers in any tracked text file, including
    # the patch artifact, .gitignore, and workflow YAML. This file is
    # excluded because it contains the marker patterns themselves;
    # the word "placeholder" in explanatory prose is not a marker.
    marker=re.compile(r"\b("+"|".join(["TO"+"DO","FIX"+"ME","X"+"XX","T"+"BD"])+r")\b")
    for dirpath,dirnames,filenames in os.walk(ROOT):
        dirnames[:]=[d for d in dirnames if d not in (".git","__pycache__")]
        for fn in filenames:
            rel=os.path.relpath(os.path.join(dirpath,fn),ROOT)
            if rel=="scripts/verify.py":
                continue
            if fn.endswith((".md",".py",".yml",".yaml",".txt",".json",".csv",".svg",".patch")) or fn in ("LICENSE","Dockerfile",".gitignore"):
                body=open(os.path.join(dirpath,fn),errors="ignore").read()
                assert not marker.search(body), f"placeholder marker remains in {rel}"
    assert "figures/figure1-fsr-vs-gamma.svg" in report
    assert "figures/figure2-positivity-sd.svg" in report
    assert "36,903" in report and "36,480" in report, "engine-call counts missing from REPORT.md"
    # Record coverage of the 423 earlier calls, stated exactly:
    # 420 individual records + 3 reconstructed metamorphic bases,
    # all tracked per call in the earlier-calls CSV.
    assert "results/earlier_engine_calls_per_call.csv" in report
    assert "420 individual" in report
    assert "3 reconstructed metamorphic base" in report
    causal=json.load(open(os.path.join(ROOT,"results/causal_summary.json")))
    group_counts={
        "engine_grid":len(causal["engine_grid"]["rows"]),
        "engine_positivity":len(causal["engine_positivity"]),
        "metamorphic_transform":len(causal["metamorphic"]),
        "engine_declared_oracle":len(causal["engine_declared_oracle"]),
        "engine_n16000_budget":1,
    }
    assert group_counts=={
        "engine_grid":378,"engine_positivity":11,
        "metamorphic_transform":24,"engine_declared_oracle":6,
        "engine_n16000_budget":1}, group_counts
    individual=sum(group_counts.values())
    assert individual==420, individual
    assert 420+3==423
    with open(os.path.join(
            ROOT,"results/earlier_engine_calls_per_call.csv")) as f:
        earlier=list(csv.DictReader(f))
    assert len(earlier)==423, len(earlier)
    assert len(set(r["call_id"] for r in earlier))==423
    from collections import Counter
    assert Counter(r["call_group"] for r in earlier)=={
        "engine_grid":378,"engine_positivity":11,
        "metamorphic_transform":24,
        "metamorphic_base_reconstructed":3,
        "engine_declared_oracle":6,
        "engine_n16000_budget":1}
    pos_rows=[r for r in earlier if r["call_group"]=="engine_positivity"]
    assert [int(r["mincell"]) for r in pos_rows]==[0,1,2,5,10,20,50,100,200,500,1000]
    assert all(r["dgp"]=="linear_gaussian" and r["gamma"]=="0"
               and r["N"]=="4000"
               and r["row_mode"]=="cell_mean_fixed_counts"
               and not r["seed"] and not r["missing_fields"]
               and "seedless_deterministic" in r["record_completeness"]
               for r in pos_rows)
    assert all(not r["engine_status"] for r in earlier
               if r["call_group"]=="metamorphic_base_reconstructed")
    # passed is a metamorphic-transform verdict only: true on those 24
    # rows, blank by design on the other 399 (not a pass/fail record).
    assert sum(r["passed"]=="true" for r in earlier)==24
    assert sum(not r["passed"] for r in earlier)==399
    assert all(r["passed"]=="true" for r in earlier
               if r["call_group"]=="metamorphic_transform")
    assert "blank by design for the other" in report
    assert "50644684741" in report
    assert "25f418e9e14a1b079d15e6e59212366d2a043701" in report
    assert os.path.exists(os.path.join(ROOT,"ARTIFACT_PROVENANCE.md"))
    for wf in ("verify.yml","engine-calls-full.yml"):
        body=open(os.path.join(ROOT,".github/workflows",wf)).read()
        assert "actions/checkout@v5" in body, wf
        assert "actions/setup-python@v6" in body, wf
        assert "actions/checkout@v4" not in body, wf
        assert "actions/setup-python@v5" not in body, wf
    cases=json.load(open(os.path.join(ROOT,"tests/failing_test_cases.json")))["cases"]
    assert [c["id"] for c in cases]==["TC1","TC2","TC3","TC4","TC5","TC6"]
    assert "0.4533714299379439" in cases[0]["actual_v0_1_0_preview"]
    assert "0.4533714299379439" in cases[0]["expected_under_proposal"]
    # CI must pin upstream by full SHA (never the movable tag), assert
    # it, compare reruns, run patched acceptance, and stay read-only.
    for wf in ("verify.yml","engine-calls-full.yml"):
        body=open(os.path.join(ROOT,".github/workflows",wf)).read()
        assert "31a25e2038fe7c1e89965b9f1e69ca21f9af3a29" in body, wf
        assert "checkout v0.1.0-preview" not in body, wf
        assert "rev-parse HEAD" in body, wf
        assert "permissions:\n  contents: read" in body, wf
        assert "compare_rerun.py" in body, wf
    verify_wf=open(os.path.join(ROOT,".github/workflows/verify.yml")).read()
    assert "verify_patched_engine.py" in verify_wf
    assert "causal-diagnostics.patch" in verify_wf
    assert "make_figures.py" in verify_wf
    assert "diff -r /tmp/committed/figures figures" in verify_wf
    # expanded actual engine-call coverage (committed full run)
    s=json.load(open(os.path.join(ROOT,"results/engine_calls_summary.json")))
    assert s["counts"]=={"completion_calls":14976,"core_calls":18432,
        "earlier_actual_engine_calls":423,"new_actual_engine_calls":36480,
        "subsample_calls":3072,"total_actual_causal_engine_calls":36903}, s["counts"]
    assert s["design"]["core"]["seeds"]==128 and s["design"]["completion"]["seeds"]==64 and s["design"]["subsample"]["seeds"]==64
    assert sorted(s["design"]["core"]["gammas"]+s["design"]["completion"]["gammas"])==list(range(-4,17))
    assert s["max_abs_diff_engine_stratified"]<1e-12, s["max_abs_diff_engine_stratified"]
    assert s["max_abs_diff_engine_ipw"]<1e-9, s["max_abs_diff_engine_ipw"]
    with open(os.path.join(ROOT,"results/engine_calls_per_call.csv")) as f:
        per=list(csv.DictReader(f))
    assert len(per)==36480, len(per)
    assert len(set(r["call_id"] for r in per))==36480
    assert sum(r["row_mode"]=="full_row" for r in per)==18432
    assert sum(r["row_mode"]=="full_row_completion" for r in per)==14976
    assert sum(r["row_mode"]=="row_subsample_from_8000" for r in per)==3072
    with open(os.path.join(ROOT,"results/engine_calls_aggregate.csv")) as f:
        agg=list(csv.DictReader(f))
    assert len(agg)==426, len(agg)
    assert sum(int(r["n_calls"]) for r in agg)==36480
    print("engine calls OK: 36480 expanded (18432 core + 14976 completion + 3072 subsample), total 36903,",
          "max|engine-stratified|",s["max_abs_diff_engine_stratified"],
          "status",s["status_counts"])
    entries={}
    for line in open(os.path.join(ROOT,"results/manifest.sha256")):
        digest,rel=line.split(None,1); entries[rel.strip()]=digest
    # manifest must cover every tracked file except itself (generated
    # analyze_summary.json is a local by-product, not tracked)
    expected=set()
    for dirpath,dirnames,filenames in os.walk(ROOT):
        dirnames[:]=[d for d in dirnames if d not in (".git","__pycache__")]
        for fn in filenames:
            rel=os.path.relpath(os.path.join(dirpath,fn),ROOT)
            if rel not in ("results/manifest.sha256","results/analyze_summary.json"):
                expected.add(rel)
    assert set(entries)==expected, (sorted(expected-set(entries)),sorted(set(entries)-expected))
    for rel in sorted(entries):
        data=open(os.path.join(ROOT,rel),"rb").read()
        assert hashlib.sha256(data).hexdigest()==entries[rel], rel
        print("OK",rel,len(data),entries[rel])
    print(f"verify passed: {len(entries)} manifest files (full tracked-file coverage), no placeholders, TC1-TC6 present")
    return 0
if __name__=="__main__": raise SystemExit(main())
