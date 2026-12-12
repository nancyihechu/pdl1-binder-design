#!/usr/bin/env python
"""PHASE 6D analysis: funnel table, near-miss counts, length x guidance interaction.
Reads only runs/campaign/analysis/designs_long.csv (built from pipeline outputs)."""
import csv, json, itertools
import numpy as np
from scipy import stats
from scipy.optimize import minimize

ROOT="/path/to/PROJECT5"
BINS=["50_70","71_95","96_120"]; GUID=["nohot","focused","spread"]
CELLS=[f"{b}_{g}" for b in BINS for g in GUID]
R=list(csv.DictReader(open(f"{ROOT}/runs/campaign/analysis/designs_long.csv")))
F=lambda r,k: float(r[k]) if r[k] not in ("","nan") else np.nan
by={c:[r for r in R if r["cell"]==c] for c in CELLS}

# ---------------------------------------------------------------- FUNNEL
print("="*108)
print("FUNNEL  (sequential: each stage counts only designs that survived the previous one)")
print("="*108)
h=f"{'cell':16}{'generated':>10}{'geom ok':>9}{'pre-oracle':>11}{'AF3 scored':>11}{'min_ipae':>10}{'+ptm':>8}{'+rmsd=PASS':>12}{'pass %':>8}"
print(h); print("-"*len(h))
funnel={}
for c in CELLS:
    rs=by[c]; n0=len(rs)
    s_geom=[r for r in rs if r["geom_ok"]=="1.0"]
    s_pre =[r for r in s_geom if F(r,"pre_oracle_pass")==1]
    s_af3 =[r for r in s_pre if not np.isnan(F(r,"af3_min_ipae_coi"))]
    s_1   =[r for r in s_af3 if r["pass_min_ipae_coi"]=="1"]
    s_2   =[r for r in s_1   if r["pass_ptm_coi"]=="1"]
    s_3   =[r for r in s_2   if r["pass_rmsd"]=="1"]
    funnel[c]=dict(generated=n0,geom=len(s_geom),pre=len(s_pre),af3=len(s_af3),
                   leg1=len(s_1),leg12=len(s_2),passed=len(s_3))
    print(f"{c:16}{n0:10}{len(s_geom):9}{len(s_pre):11}{len(s_af3):11}{len(s_1):10}{len(s_2):8}{len(s_3):12}{len(s_3)/n0*100:7.1f}%")
tot={k:sum(funnel[c][k] for c in CELLS) for k in funnel[CELLS[0]]}
print("-"*len(h))
print(f"{'TOTAL':16}{tot['generated']:10}{tot['geom']:9}{tot['pre']:11}{tot['af3']:11}{tot['leg1']:10}{tot['leg12']:8}{tot['passed']:12}{tot['passed']/tot['generated']*100:7.1f}%")

# ------------------------------------------------- repo criterion, honestly split
print()
print("="*108)
print("REPO's OWN ppi CRITERION, reported separately (user's filter is the one that decides)")
print("  genuine fail = ppi.pass==0 AND ppi.all_metrics_present==1 ; indeterminate = all_metrics_present==0")
print("="*108)
h2=f"{'cell':16}{'n':>7}{'ppi.pass=1':>12}{'genuine fail':>14}{'INDETERMINATE':>15}"
print(h2); print("-"*len(h2))
for c in CELLS:
    rs=by[c]
    p=sum(1 for r in rs if F(r,"ppi.pass")==1)
    gf=sum(1 for r in rs if r["repo_genuine_fail"]=="1")
    ind=sum(1 for r in rs if r["repo_indeterminate"]=="1")
    print(f"{c:16}{len(rs):7}{p:12}{gf:14}{ind:15}")
print("-"*len(h2))
print(f"{'TOTAL':16}{len(R):7}{sum(1 for r in R if F(r,'ppi.pass')==1):12}"
      f"{sum(1 for r in R if r['repo_genuine_fail']=='1'):14}{sum(1 for r in R if r['repo_indeterminate']=='1'):15}")

# ---------------------------------------------------------------- near-miss
rule=json.load(open(f"{ROOT}/runs/campaign/analysis/near_miss_rule.json"))
print()
print("="*108)
print("PASS / NEAR-MISS / FAIL")
print(f"  rule: a design is a NEAR-MISS if it fails exactly ONE criterion and that value lies in the")
print(f"        decile of that leg's failures NEAREST the threshold. Bands derived from all 9900 designs:")
for k,v in rule["bands"].items():
    print(f"          {k:14} {v['direction']:3} {v['threshold']:6} -> near-miss if {'<=' if v['direction']=='max' else '>='} "
          f"{v['near_miss_cut']:8.3f}   (margin {v['margin']:.3f}; {v['n_failing_leg']} designs fail this leg)")
print("="*108)
h3=f"{'cell':16}{'PASS':>7}{'NEAR-MISS':>11}{'FAIL':>7}{'  near-miss by leg (min_ipae / ptm / rmsd)':>44}"
print(h3); print("-"*len(h3))
nmtot=0
for c in CELLS:
    rs=by[c]
    p=sum(1 for r in rs if r["verdict"]=="pass"); nm=[r for r in rs if r["verdict"]=="near_miss"]
    f_=sum(1 for r in rs if r["verdict"]=="fail"); nmtot+=len(nm)
    bl={k:sum(1 for r in nm if r["failed_criterion"]==k) for k in ["min_ipae_coi","ptm_coi","rmsd"]}
    print(f"{c:16}{p:7}{len(nm):11}{f_:7}{'':6}{bl['min_ipae_coi']:6} /{bl['ptm_coi']:5} /{bl['rmsd']:5}")
print("-"*len(h3))
print(f"{'TOTAL':16}{sum(1 for r in R if r['verdict']=='pass'):7}{nmtot:11}{sum(1 for r in R if r['verdict']=='fail'):7}")
# distribution of failures by count of criteria failed
print()
print("how many criteria each design fails:")
for k in [0,1,2,3]:
    n=sum(1 for r in R if r["n_criteria_failed"]==str(k))
    print(f"  fails {k}: {n:5} ({n/len(R)*100:5.1f}%)")
print("of the 1-criterion failures, which leg:")
one=[r for r in R if r["n_criteria_failed"]=="1"]
for k in ["min_ipae_coi","ptm_coi","rmsd"]:
    sub=[r for r in one if r["failed_criterion"]==k]
    nm=sum(1 for r in sub if r["near_miss"]=="1")
    print(f"  {k:14} {len(sub):5} failures, {nm:5} of them near-misses ({nm/max(len(sub),1)*100:5.1f}%)")

# ---------------------------------------------------------------- INTERACTION
def ll_sat(y,cellidx,ncell):
    L=0.0
    for j in range(ncell):
        m=cellidx==j; k=y[m].sum(); n=m.sum()
        if n==0: continue
        p=k/n
        if 0<p<1: L+=k*np.log(p)+(n-k)*np.log(1-p)
    return L
def ll_add(y,Xb,Xg):
    X=np.column_stack([np.ones(len(y)),Xb,Xg])
    def nll(b):
        z=X@b; return np.sum(np.logaddexp(0,z)-y*z)
    r=minimize(nll,np.zeros(X.shape[1]),method="BFGS",options={"maxiter":500,"gtol":1e-10})
    return -r.fun
def interaction_test(outcome_fn,label):
    y=np.array([outcome_fn(r) for r in R],float)
    bi=np.array([BINS.index(r["length_bin"]) for r in R])
    gi=np.array([GUID.index(r["guidance"]) for r in R])
    cellidx=bi*3+gi
    Xb=np.column_stack([(bi==1).astype(float),(bi==2).astype(float)])
    Xg=np.column_stack([(gi==1).astype(float),(gi==2).astype(float)])
    Ls,La=ll_sat(y,cellidx,9),ll_add(y,Xb,Xg)
    G=2*(Ls-La); p=stats.chi2.sf(G,4)
    print(f"  {label:34} LRT G={G:9.2f}  df=4  p={p:.3e}  {'INTERACTION' if p<0.05 else 'no interaction'}")
    return G,p
print()
print("="*108)
print("LENGTH x GUIDANCE INTERACTION  (logistic likelihood-ratio test, additive vs saturated, df=4, n=9900)")
print("="*108)
res={}
res["pass3"]=interaction_test(lambda r: r["pass_user_filter"]=="1","full 3-leg pass (user filter)")
res["leg_ipae"]=interaction_test(lambda r: r["pass_min_ipae_coi"]=="1","leg: min_ipae_coi <= 1.5")
res["leg_ptm"]=interaction_test(lambda r: r["pass_ptm_coi"]=="1","leg: ptm_coi >= 80")
res["leg_rmsd"]=interaction_test(lambda r: r["pass_rmsd"]=="1","leg: refolded_backbone_rmsd <= 2.5")
res["pass2"]=interaction_test(lambda r: r["pass_min_ipae_coi"]=="1" and r["pass_rmsd"]=="1",
                              "2-leg pass, ptm leg REMOVED")
print()
print("cell pass rates (%), the table the interaction is about:")
print(f"  {'':10}" + "".join(f"{g:>12}" for g in GUID))
for b in BINS:
    row=f"  {b:10}"
    for g in GUID:
        rs=by[f"{b}_{g}"]; row+=f"{sum(1 for r in rs if r['pass_user_filter']=='1')/len(rs)*100:11.1f}%"
    print(row)
print()
print("ptm_coi leg pass rates (%):")
print(f"  {'':10}" + "".join(f"{g:>12}" for g in GUID))
for b in BINS:
    row=f"  {b:10}"
    for g in GUID:
        rs=by[f"{b}_{g}"]; row+=f"{sum(1 for r in rs if r['pass_ptm_coi']=='1')/len(rs)*100:11.1f}%"
    print(row)
print()
print("mean ptm_coi:")
print(f"  {'':10}" + "".join(f"{g:>12}" for g in GUID))
for b in BINS:
    row=f"  {b:10}"
    for g in GUID:
        rs=by[f"{b}_{g}"]; row+=f"{np.mean([F(r,'af3_ptm_coi') for r in rs]):12.2f}"
    print(row)

# the specific inversion: spread vs nohot, 50_70 vs 71_95
print()
print("THE INVERSION, tested directly (2x2: bins 50_70 vs 71_95, guidance nohot vs spread)")
def lor(a,b,c,d):
    a,b,c,d=[x+0.5 for x in (a,b,c,d)]
    l=np.log((a*d)/(b*c)); se=np.sqrt(1/a+1/b+1/c+1/d); return l,se
for other in ["nohot","focused"]:
    tab={}
    for b in ["50_70","71_95"]:
        for g in [other,"spread"]:
            rs=by[f"{b}_{g}"]; k=sum(1 for r in rs if r["pass_user_filter"]=="1")
            tab[(b,g)]=(k,len(rs)-k)
    l1,s1=lor(tab[("50_70","spread")][0],tab[("50_70","spread")][1],tab[("50_70",other)][0],tab[("50_70",other)][1])
    l2,s2=lor(tab[("71_95","spread")][0],tab[("71_95","spread")][1],tab[("71_95",other)][0],tab[("71_95",other)][1])
    d=l2-l1; sd=np.sqrt(s1**2+s2**2); z=d/sd; p=2*stats.norm.sf(abs(z))
    print(f"  spread vs {other:8}: log-OR 50_70 = {l1:+.3f} (OR {np.exp(l1):.3f}), "
          f"71_95 = {l2:+.3f} (OR {np.exp(l2):.3f})")
    print(f"  {'':20} difference {d:+.3f} +- {sd:.3f}, z = {z:+.2f}, p = {p:.3e}  "
          f"{'SIGN FLIP, significant' if p<0.05 and l1*l2<0 else 'significant' if p<0.05 else 'ns'}")
json.dump({k:{"G":v[0],"p":v[1]} for k,v in res.items()},
          open(f"{ROOT}/runs/campaign/analysis/interaction_tests.json","w"),indent=2)
# write funnel csv
with open(f"{ROOT}/runs/campaign/analysis/funnel.csv","w",newline="") as fh:
    w=csv.writer(fh); w.writerow(["cell","length_bin","guidance","generated","geom_ok","pre_oracle_pass",
        "af3_scored","leg_min_ipae","leg_min_ipae_and_ptm","passed_all_three","pass_pct",
        "near_miss","fail","repo_ppi_pass","repo_genuine_fail","repo_indeterminate"])
    for c in CELLS:
        rs=by[c]; f_=funnel[c]; b,g=c.rsplit("_",1)
        w.writerow([c,b,g,f_["generated"],f_["geom"],f_["pre"],f_["af3"],f_["leg1"],f_["leg12"],
            f_["passed"],round(f_["passed"]/f_["generated"]*100,3),
            sum(1 for r in rs if r["verdict"]=="near_miss"),sum(1 for r in rs if r["verdict"]=="fail"),
            sum(1 for r in rs if F(r,"ppi.pass")==1),sum(1 for r in rs if r["repo_genuine_fail"]=="1"),
            sum(1 for r in rs if r["repo_indeterminate"]=="1")])
print(f"\nWROTE {ROOT}/runs/campaign/analysis/funnel.csv and interaction_tests.json")
