#!/usr/bin/env python
"""Parse ColabFold 8A cost run: per-design wall time, per-model time, JIT recompile overhead,
peak GPU. Every number comes from the job's own log or the nvidia-smi sample file."""
import re, sys, glob, json, csv, os
import numpy as np

def parse(outdir, logf, gpuf, label):
    log=open(logf, errors="replace").read()
    print("="*100); print(f"{label}"); print("="*100)
    for pat,name in [(r"^(Tesla|NVIDIA).*$","gpu"),(r"jax [0-9.]+","jax")]:
        m=re.search(pat,log,re.M)
        if m: print(f"  {name}: {m.group(0).strip()}")
    m=re.search(r"=== START (\S+) ===",log); m2=re.search(r"=== END (\S+) ===",log)
    # colabfold per-model lines: "Query 1/5: NAME (length 235)" then "model_1_multimer_v3_pred_0 took 12.3s (3 recycles)"
    q=re.findall(r"Query (\d+)/(\d+): (\S+) \(length (\d+)\)",log)
    took=re.findall(r"(\S+)_pred_\d+ took ([0-9.]+)s",log)
    done=re.findall(r"Done with (\S+)",log)
    tot=re.findall(r"Query (\S+) \(length (\d+)\) predicted in ([0-9.]+)s",log)
    print(f"  queries found: {len(q)}   per-model timings: {len(took)}")
    rows=[]
    if q:
        print(f"\n  {'#':>3} {'design':46}{'totalL':>8}")
        for a,b,n,L in q: print(f"  {a:>3} {n:46}{L:>8}")
    if took:
        t=np.array([float(x[1]) for x in took])
        print(f"\n  per-MODEL prediction times (n={len(t)}): median {np.median(t):.1f}s  mean {t.mean():.1f}s"
              f"  min {t.min():.1f}s  max {t.max():.1f}s  SUM {t.sum():.1f}s")
        print(f"  first model (includes JIT compile) {t[0]:.1f}s vs median of the rest {np.median(t[1:]):.1f}s"
              f"  -> compile premium ~{t[0]-np.median(t[1:]):.1f}s")
    wall=None
    m3=re.search(r"Elapsed \(wall clock\) time \(h:mm:ss or m:ss\): (\S+)",log)
    if m3:
        p=[float(x) for x in m3.group(1).split(":")]
        wall=p[0]*60+p[1] if len(p)==2 else p[0]*3600+p[1]*60+p[2]
        print(f"\n  WALL CLOCK (whole colabfold_batch): {m3.group(1)} = {wall:.1f}s")
    m4=re.search(r"Maximum resident set size \(kbytes\): (\d+)",log)
    if m4: print(f"  max host RSS: {int(m4.group(1))/1e6:.2f} GB")
    for k in ["peak_gpu_mem_MiB","peak_gpu_util_pct"]:
        m5=re.search(rf"{k}=(\S+)",log)
        if m5: print(f"  {k}: {m5.group(1)}")
    if os.path.exists(gpuf):
        g=[l.split(",") for l in open(gpuf) if l.strip()]
        mem=[float(x[1].replace(" MiB","")) for x in g if len(x)>2]
        if mem: print(f"  GPU samples {len(mem)}: peak {max(mem):.0f} MiB = {max(mem)/1024:.2f} GiB")
    n=len(q) if q else 5
    if wall: print(f"\n  >>> {wall/n:.1f} s per design ({n} designs, 5 models each, wall/n incl. startup)")
    npdb=len(glob.glob(f"{outdir}/*.pdb")); njson=len(glob.glob(f"{outdir}/*.json"))
    print(f"  outputs: {npdb} pdb, {njson} json")
    return {"label":label,"wall_s":wall,"n":n,"per_design_s":wall/n if wall else None,
            "per_model_median_s":float(np.median(t)) if took else None,
            "peak_gpu_mib":max(mem) if os.path.exists(gpuf) and mem else None,
            "n_pdb":npdb}
if __name__=="__main__":
    out=[]
    for od,lg,gf,lb in [("runs/8a_af2_cost","logs/8a/AF2_3REC","logs/8a/gpu_8a.csv","A: --num-recycle 3 (explicit)"),
                        ("runs/8a_af2_cost_default","logs/8a/AF2_DEF","logs/8a/gpu_8a_default.csv","B: colabfold default recycling (early-stop 0.5)")]:
        cand=sorted(glob.glob(lg.replace("AF2_3REC","af2_8a_*.out").replace("AF2_DEF","af2_8a_def_*.out")))
        if not cand: print(f"NO LOG for {lb}"); continue
        out.append(parse(od,cand[-1],gf,lb)); print()
    json.dump(out,open("work/8a/cost.json","w"),indent=2)
