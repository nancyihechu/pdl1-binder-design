import csv, json, numpy as np
from scipy import stats
R=list(csv.DictReader(open("runs/campaign/analysis/designs_long.csv")))
B={r["key"]:float(r["binder_only_bb_rmsd"]) for r in csv.DictReader(open("work/7c/binder_rmsd.csv"))}
ff=lambda v: float(v) if v not in ("","nan",None) else np.nan
for r in R: r["_b"]=B[f"{r['cell']}|{r['design_id']}"]
BINS=["50_70","71_95","96_120"]; GUID=["nohot","focused","spread"]
CELLS=[f"{b}_{g}" for b in BINS for g in GUID]
CL=json.load(open("work/7c/cluster_results.json"))
TIER={"user":"ORIGINAL (yours)","strict":"STRICT (7C)","repoppi":"REPO ppi"}

print("="*104); print("ITEM 4: UNIQUE FOLDS, NOT DESIGNS  (repo's diversity_foldseek, TM 0.5 - the paper's own threshold)")
print("="*104)
h=f"  {'cell':18}"+"".join(f"{t:>26}" for t in ["ORIGINAL","STRICT"])
print(f"  {'cell':18}{'ORIG pass':>10}{'folds':>7}{'uniq%':>7}{'reuse':>7}   {'STRICT pass':>12}{'folds':>7}{'uniq%':>7}{'reuse':>7}")
print("  "+"-"*86)
S={}
for c in CELLS:
    row=f"  {c:18}"
    for t in ("user","strict"):
        g=CL[f"{t}|{c}"]; n,k=g["n"],g["n_clusters"]
        S[(t,c)]=(n,k)
        row+=f"{n:10}{k:7}{k/max(n,1)*100:6.1f}%{n/max(k,1):7.1f}" if t=="user" else f"   {n:12}{k:7}{k/max(n,1)*100:6.1f}%{n/max(k,1):7.1f}"
    print(row)
print("  "+"-"*86)
for t in ("user","strict"):
    n=sum(S[(t,c)][0] for c in CELLS); k=sum(S[(t,c)][1] for c in CELLS)
    print(f"  {TIER[t]:24} total passes {n:5}   sum of per-cell folds {k:4}   mean reuse {n/k:.1f} designs per fold")

print()
print("="*104); print("CLUSTERED PASS RATE, defined exactly as the paper defines it")
print("="*104)
print("  paper: 'distinct passing structural clusters divided by 200 original attempts per target,")
print("         including failures ... clustered using Foldseek (TM-score threshold 0.5)'")
print("  mine : distinct passing folds / 1100 attempts per cell.  I ran recycle medium/front_loaded,")
print("         so the paper's comparable number is MEDIUM thinking = 9.7%.")
print(f"\n  {'cell':18}{'ORIG unclust%':>15}{'ORIG clustered%':>17}{'STRICT unclust%':>17}{'STRICT clustered%':>19}")
print("  "+"-"*88)
for c in CELLS:
    nu,ku=S[("user",c)]; ns,ks=S[("strict",c)]
    print(f"  {c:18}{nu/1100*100:14.1f}%{ku/1100*100:16.1f}%{ns/1100*100:16.1f}%{ks/1100*100:18.1f}%")
print("  "+"-"*88)
nu=sum(S[("user",c)][0] for c in CELLS); ku=sum(S[("user",c)][1] for c in CELLS)
ns=sum(S[("strict",c)][0] for c in CELLS); ks=sum(S[("strict",c)][1] for c in CELLS)
print(f"  {'MEAN over 9 cells':18}{nu/9900*100:14.1f}%{ku/9900*100:16.1f}%{ns/9900*100:16.1f}%{ks/9900*100:18.1f}%")
best=max(CELLS,key=lambda c:S[("user",c)][1])
print(f"\n  best single cell (ORIGINAL, clustered): {best} = {S[('user',best)][1]}/1100 = {S[('user',best)][1]/1100*100:.1f}%")
print(f"  paper, medium thinking, protein binding, averaged over 24 targets: 9.7%")

print()
print("="*104); print("ITEM 5 CONTINUED: DOES THE INTERACTION SURVIVE ON UNIQUE FOLDS?")
print("="*104)
print("  CAVEAT: clusters are not independent Bernoulli trials, so this LRT p-value is approximate")
print("  (anti-conservative). Reported because the clustered rate is the quantity the field uses.")
def lrt(kk,nn,label):
    X=[];y=[];w=[]
    for i in range(3):
        for j in range(3):
            X.append([1.0]+[1.0 if i==t else 0.0 for t in (1,2)]+[1.0 if j==t else 0.0 for t in (1,2)])
            y.append(kk[i,j]); w.append(nn[i,j])
    X=np.array(X);y=np.array(y);w=np.array(w); beta=np.zeros(5)
    for _ in range(300):
        p=1/(1+np.exp(-(X@beta))); W=w*p*(1-p)
        beta+=np.linalg.solve(X.T@(X*W[:,None])+1e-10*np.eye(5), X.T@(y-w*p))
    p=1/(1+np.exp(-(X@beta)))
    ll=lambda pr:(y*np.log(np.clip(pr,1e-12,1-1e-12))+(w-y)*np.log(np.clip(1-pr,1e-12,1))).sum()
    G=2*(ll(y/w)-ll(p)); pv=stats.chi2.sf(G,4)
    print(f"  {label:42} G={G:8.2f} df=4 p={pv:.3e}  {'INTERACTION' if pv<0.05 else 'NO interaction'}")
    return G,pv
def inv(kk,nn,label):
    print(f"    {label}")
    for jj,gn in [(0,"nohot"),(1,"focused")]:
        o=[]
        for i in (0,1):
            a,b_,c_,d=kk[i,2]+.5,nn[i,2]-kk[i,2]+.5,kk[i,jj]+.5,nn[i,jj]-kk[i,jj]+.5
            o.append((np.log(a*d/(b_*c_)),np.sqrt(1/a+1/b_+1/c_+1/d)))
        dl=o[1][0]-o[0][0]; se=np.sqrt(o[0][1]**2+o[1][1]**2); z=dl/se
        print(f"      spread vs {gn:8}: logOR 50-70 {o[0][0]:+.3f}  71-95 {o[1][0]:+.3f}  diff {dl:+.3f}  z={z:+.2f}"
              f"  p={2*stats.norm.sf(abs(z)):.2e}  {'SIGN FLIP' if o[0][0]*o[1][0]<0 else 'same sign'}")
res={}
for t in ("user","strict"):
    kk=np.zeros((3,3)); nn=np.full((3,3),1100.0)
    for i,b in enumerate(BINS):
        for j,g in enumerate(GUID): kk[i,j]=S[(t,f"{b}_{g}")][1]
    print(f"\n  {TIER[t]} - UNIQUE FOLDS per 1100 attempts:")
    print(f"    {'bin':10}{'nohot':>9}{'focused':>9}{'spread':>9}")
    for i,b in enumerate(BINS): print(f"    {b:10}"+"".join(f"{kk[i,j]:9.0f}" for j in range(3)))
    G,pv=lrt(kk,nn,f"{TIER[t]} clustered-rate interaction")
    inv(kk,nn,"the inversion on unique folds:")
    res[t]={"G":G,"p":pv,"folds":kk.tolist()}
json.dump({"clustered":res,"per_cell":{f"{t}|{c}":S[(t,c)] for t in ("user","strict") for c in CELLS}},
          open("work/7c/clustered_results.json","w"),indent=2)
print("\n  WROTE work/7c/clustered_results.json")
