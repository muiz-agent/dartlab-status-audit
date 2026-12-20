#!/usr/bin/env python3
"""Expanded actual causal.estimate coverage for DartLab bounty 1618.

Core: 6 DGP x gamma {-4,0,6,11,12,13,14,16} x N {500,2000,8000}
x seeds (default 128) = 18,432 actual engine calls on row-level sampled
data. Gamma-grid completion: 6 DGP x remaining gamma
{-3,-2,-1,1,2,3,4,5,7,8,9,10,15} x N {500,2000,8000} x 64 seeds
= 14,976 calls, so every integer gamma in -4..16 now has row-level
actual-engine coverage. Robustness: 6 DGP x gamma {11,12,13,16} x
subsample {500,2000} without replacement from an N=8000 parent x 64
seeds = 3,072 calls. Total expanded calls 36,480 (tracked per call in
engine_calls_per_call.csv); plus the 423 earlier calls = 36,903 actual
causal engine calls. Of those 423, 420 have individual records in
causal_summary.json and 3 metamorphic base calls are implicit in its
24 transform records. N=16000 is not run: engine caps rows at 10,000
(documented ValueError in causal_summary.json).

Engine, stratified, IPW and naive estimates are computed on identical
rows. Engine returns no SE/CI/warning (recorded as empty); SE/CI here
are the closed-form stratified companion on the same rows.
"""
import argparse, csv, hashlib, importlib.util, json, math, os, sys, time
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
spec = importlib.util.spec_from_file_location("causal_dtsa", os.path.join(HERE, "causal_dtsa.py"))
cd = importlib.util.module_from_spec(spec); spec.loader.exec_module(cd)

CORE_GAMMAS = [-4, 0, 6, 11, 12, 13, 14, 16]
COMPLETION_GAMMAS = [-3,-2,-1,1,2,3,4,5,7,8,9,10,15]
CORE_NS = [500, 2000, 8000]
SUB_GAMMAS = [11, 12, 13, 16]
SUB_SIZES = [500, 2000]
Z95 = cd.Z95

def sample_rows(ca, N, rng):
    cells = rng.choice(len(ca["prob"]), size=N, p=ca["prob"])
    if ca["binary"]:
        y = (rng.random(N) < ca["mu"][cells]).astype(float)
    else:
        y = ca["mu"][cells] + ca["sigma"][cells] * rng.standard_normal(N)
    return cells, y

def formulas(ca, cells, y):
    c, t = ca["c"][cells], ca["t"][cells]
    N = len(y); nc = np.zeros((2,2)); sc = np.zeros((2,2)); qc = np.zeros((2,2))
    for cc in (0,1):
        for tt in (0,1):
            m = (c==cc)&(t==tt); nc[cc,tt]=m.sum(); sc[cc,tt]=y[m].sum(); qc[cc,tt]=(y[m]**2).sum()
    mincell = int(nc.min())
    if mincell == 0:
        return dict(stratified=None, ipw=None, naive=None, se=None, mincell=0)
    w = nc.sum(axis=1)/N; mean = sc/nc
    strat = float(np.sum(w*(mean[:,1]-mean[:,0])))
    e = nc[:,1]/nc.sum(axis=1)
    ipw = float(np.sum(sc[:,1]/(N*e) - sc[:,0]/(N*(1-e))))
    nt = nc.sum(axis=0); st = sc.sum(axis=0)
    naive = float(st[1]/nt[1]-st[0]/nt[0])
    se = None
    if (nc>=2).all():
        var_arm=(qc-sc**2/nc)/(nc-1)
        var=float(np.sum(w**2*(var_arm[:,1]/nc[:,1]+var_arm[:,0]/nc[:,0])))
        se=math.sqrt(var) if var>=0 else None
    return dict(stratified=strat, ipw=ipw, naive=naive, se=se, mincell=mincell)

def loss(est, true_ate):
    if est is None or est==0: return abs(true_ate)/2
    return 0.0 if (est<0)==(true_ate<0) else abs(true_ate)

def one_call(dgp, gamma, N, seed, row_mode, subsample_size, ca, cells, y, index_hash=""):
    rows=[{"t":int(ca["t"][i]),"y":float(y[j]),"c":int(ca["c"][i])} for j,i in enumerate(cells)]
    t0=time.perf_counter(); res=cd.engine_estimate(dict(cd.C_PROTOCOL), rows)
    latency=(time.perf_counter()-t0)*1000
    f=formulas(ca,cells,y); true=float(ca["true_ate"])
    est=res.get("estimate"); eipw=res.get("ipw"); se=f["se"]
    gate = est if (est is not None and f["mincell"]>=20 and se is not None and se<=0.25) else None
    def bias(v): return None if v is None else v-true
    def fsr(d): return int(est is not None and (est<0)!=(true<0) and abs(est)>d)
    cid=hashlib.sha256(f"{dgp}|{gamma}|{N}|{seed}|{row_mode}|{subsample_size}".encode()).hexdigest()[:16]
    return dict(dgp=dgp,gamma=gamma,N=N,seed=seed,row_mode=row_mode,
        subsample_size=subsample_size,call_id=cid,index_hash=index_hash,
        engine_status=res["status"],engine_reason=res.get("reason",""),
        engine_estimate=est,engine_ipw=eipw,engine_se="",engine_ci_low="",
        engine_ci_high="",engine_warning="",
        stratified_estimate=f["stratified"],ipw_estimate=f["ipw"],
        naive_estimate=f["naive"],stratified_se=se,
        ci_low=None if est is None or se is None else est-Z95*se,
        ci_high=None if est is None or se is None else est+Z95*se,
        ci_cover="" if est is None or se is None else int(abs(est-true)<=Z95*se),
        true_ate=true,mincell=f["mincell"],
        bias_engine=bias(est),bias_stratified=bias(f["stratified"]),
        bias_ipw=bias(f["ipw"]),bias_naive=bias(f["naive"]),
        abs_diff_engine_stratified=None if est is None else abs(est-f["stratified"]),
        abs_diff_engine_ipw=None if eipw is None else abs(eipw-f["ipw"]),
        flip_engine="" if est is None else int((est<0)!=(true<0)),
        fsr_flag_delta05=fsr(0.5),fsr_flag_delta10=fsr(1.0),
        gate_estimate=gate,decision_loss_engine=loss(est,true),
        decision_loss_gate=loss(gate,true),latency_ms=latency)

def aggregate(rows):
    groups={}
    for r in rows:
        k=(r["dgp"],r["gamma"],r["N"],r["row_mode"],r["subsample_size"])
        groups.setdefault(k,[]).append(r)
    out=[]
    for k in sorted(groups, key=lambda x:(cd.DGPS.index(x[0]),x[1],x[2],x[3],x[4])):
        g=groups[k]; em=[r for r in g if r["engine_estimate"] is not None]
        def mean(key,src=g):
            v=[r[key] for r in src if isinstance(r[key],(int,float))]
            return float(np.mean(v)) if v else None
        out.append(dict(dgp=k[0],gamma=k[1],N=k[2],row_mode=k[3],subsample_size=k[4],
            n_calls=len(g),true_ate=g[0]["true_ate"],
            status_identified_rate=float(np.mean([r["engine_status"]=="IDENTIFIED_UNDER_ASSUMPTIONS" for r in g])),
            status_abstain_rate=float(np.mean([r["engine_status"]=="ABSTAIN" for r in g])),
            mean_engine=mean("engine_estimate"),mean_stratified=mean("stratified_estimate"),
            mean_ipw=mean("ipw_estimate"),mean_naive=mean("naive_estimate"),
            bias_engine=mean("bias_engine"),bias_stratified=mean("bias_stratified"),
            bias_ipw=mean("bias_ipw"),bias_naive=mean("bias_naive"),
            sd_engine=float(np.std([r["engine_estimate"] for r in em],ddof=1)) if len(em)>1 else None,
            ci_cover_rate=mean("ci_cover"),fsr_delta05=mean("fsr_flag_delta05"),
            fsr_delta10=mean("fsr_flag_delta10"),
            decision_loss_engine=mean("decision_loss_engine"),
            decision_loss_gate=mean("decision_loss_gate"),
            flip_rate_engine=mean("flip_engine"),
            max_abs_diff_engine_stratified=max([r["abs_diff_engine_stratified"] for r in em],default=None),
            max_abs_diff_engine_ipw=max([r["abs_diff_engine_ipw"] for r in em],default=None),
            latency_mean_ms=mean("latency_ms")))
    return out

def main():
    ap=argparse.ArgumentParser()
    ap.add_argument("--outdir",default=os.path.join(HERE,"..","results"))
    ap.add_argument("--seeds",type=int,default=128)
    ap.add_argument("--subsample-seeds",type=int,default=64)
    ap.add_argument("--completion-seeds",type=int,default=64)
    a=ap.parse_args(); os.makedirs(a.outdir,exist_ok=True)
    t_start=time.time(); rows=[]
    for di,dgp in enumerate(cd.DGPS):
        for gamma in CORE_GAMMAS:
            ca=cd.cell_arrays(dgp,gamma)
            for N in CORE_NS:
                for seed in range(a.seeds):
                    rng=np.random.default_rng(np.random.SeedSequence([1618,10,di,gamma+4,N,seed]))
                    cells,y=sample_rows(ca,N,rng)
                    rows.append(one_call(dgp,gamma,N,seed,"full_row",N,ca,cells,y))
        print(dgp,"core done",len(rows),round(time.time()-t_start,1),"s",flush=True)
    core_n=len(rows)
    for di,dgp in enumerate(cd.DGPS):
        for gamma in COMPLETION_GAMMAS:
            ca=cd.cell_arrays(dgp,gamma)
            for N in CORE_NS:
                for seed in range(a.completion_seeds):
                    rng=np.random.default_rng(np.random.SeedSequence([1618,12,di,gamma+4,N,seed]))
                    cells,y=sample_rows(ca,N,rng)
                    rows.append(one_call(dgp,gamma,N,seed,"full_row_completion",N,ca,cells,y))
        print(dgp,"completion done",len(rows),round(time.time()-t_start,1),"s",flush=True)
    completion_n=len(rows)-core_n
    for di,dgp in enumerate(cd.DGPS):
        for gamma in SUB_GAMMAS:
            ca=cd.cell_arrays(dgp,gamma)
            for seed in range(a.subsample_seeds):
                rng=np.random.default_rng(np.random.SeedSequence([1618,11,di,gamma+4,8000,seed]))
                cells,y=sample_rows(ca,8000,rng)
                for size in SUB_SIZES:
                    idx=rng.choice(8000,size=size,replace=False)
                    ih=hashlib.sha256(idx.astype(np.int64).tobytes()).hexdigest()
                    rows.append(one_call(dgp,gamma,size,seed,"row_subsample_from_8000",size,ca,cells[idx],y[idx],ih))
        print(dgp,"subsample done",len(rows),round(time.time()-t_start,1),"s",flush=True)
    agg=aggregate(rows)
    per=os.path.join(a.outdir,"engine_calls_per_call.csv")
    with open(per,"w",newline="") as fh:
        w=csv.DictWriter(fh,fieldnames=list(rows[0].keys())); w.writeheader(); w.writerows(rows)
    aggp=os.path.join(a.outdir,"engine_calls_aggregate.csv")
    with open(aggp,"w",newline="") as fh:
        w=csv.DictWriter(fh,fieldnames=list(agg[0].keys())); w.writeheader(); w.writerows(agg)
    em=[r for r in rows if r["engine_estimate"] is not None]
    summary=dict(
        design=dict(core=dict(dgps=cd.DGPS,gammas=CORE_GAMMAS,Ns=CORE_NS,seeds=a.seeds,calls=core_n),
            completion=dict(gammas=COMPLETION_GAMMAS,Ns=CORE_NS,
                seeds=a.completion_seeds,calls=completion_n),
            subsample=dict(gammas=SUB_GAMMAS,sizes=SUB_SIZES,parent_N=8000,
                seeds=a.subsample_seeds,calls=len(rows)-core_n-completion_n),
            n16000="not run: engine caps rows at 10000 (documented ValueError)"),
        counts=dict(new_actual_engine_calls=len(rows),core_calls=core_n,
            completion_calls=completion_n,
            subsample_calls=len(rows)-core_n-completion_n,earlier_actual_engine_calls=423,
            total_actual_causal_engine_calls=423+len(rows)),
        runtime_seconds=time.time()-t_start,
        status_counts={s:sum(r["engine_status"]==s for r in rows) for s in sorted(set(r["engine_status"] for r in rows))},
        max_abs_diff_engine_stratified=max(r["abs_diff_engine_stratified"] for r in em),
        max_abs_diff_engine_ipw=max(r["abs_diff_engine_ipw"] for r in em),
        aggregate_rows=len(agg),
        files=dict(per_call_csv="engine_calls_per_call.csv",aggregate_csv="engine_calls_aggregate.csv"))
    with open(os.path.join(a.outdir,"engine_calls_summary.json"),"w") as fh:
        json.dump(summary,fh,indent=1,sort_keys=True)
    print(json.dumps(summary,indent=1,sort_keys=True))

if __name__=="__main__":
    main()
