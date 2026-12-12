"""Length x guidance test on UNIQUE FOLDS, same construction as 7C item 5.

Outcome per cell = (unique folds) out of 1100 attempts. Additive logistic model
(intercept + 2 bin + 2 guidance = 5 params) vs saturated (9 cell probabilities),
LRT df=4. Plus the 2x2 log-odds-ratio-difference test (Haldane correction) that
7C used to test the inversion directly.

CAVEAT carried over from 7C: cluster counts are not independent Bernoulli trials,
so these p-values are approximate and likely anti-conservative. Direction (sign of
each log-OR) does not depend on the p-value.
"""
import json, sys, numpy as np
from scipy.optimize import minimize
from scipy.stats import chi2, norm

BINS=["50_70","71_95","96_120"]; GUID=["nohot","focused","spread"]
N=1100

def loglik(p,k,n):
    p=np.clip(p,1e-12,1-1e-12)
    return float(np.sum(k*np.log(p)+(n-k)*np.log(1-p)))

def fit_additive(k,n):
    # logit p_ij = a + b_i + c_j, b_0=c_0=0  -> 5 free params
    def nll(th):
        a=th[0]; b=np.r_[0,th[1:3]]; c=np.r_[0,th[3:5]]
        eta=a+b[:,None]+c[None,:]
        p=1/(1+np.exp(-eta))
        return -loglik(p,k,n)
    best=None
    for s in range(6):
        r=minimize(nll,np.random.default_rng(s).normal(0,.3,5),method="BFGS")
        if best is None or r.fun<best.fun: best=r
    th=best.x; a=th[0]; b=np.r_[0,th[1:3]]; c=np.r_[0,th[3:5]]
    return 1/(1+np.exp(-(a+b[:,None]+c[None,:]))), -best.fun

def lrt(k,n,label):
    p_sat=k/n
    ll_sat=loglik(p_sat,k,n)
    p_add,ll_add=fit_additive(k,n)
    G=2*(ll_sat-ll_add); p=chi2.sf(G,4)
    print(f"{label:34} G={G:8.3f}  df=4  p={p:.4g}   {'INTERACTION' if p<0.05 else 'no interaction'}")
    return G,p

def or_diff(k,n,gi,gj,b1,b2,tag):
    # 2x2: bins b1 vs b2, guidance gj vs gi; Haldane +0.5
    def lor(bi):
        a=k[bi,gj]+.5; b=n-k[bi,gj]+.5; c=k[bi,gi]+.5; d=n-k[bi,gi]+.5
        return np.log(a*d/(b*c)), 1/a+1/b+1/c+1/d
    l1,v1=lor(b1); l2,v2=lor(b2)
    diff=l2-l1; se=np.sqrt(v1+v2); z=diff/se; p=2*norm.sf(abs(z))
    flip="YES" if np.sign(l1)!=np.sign(l2) else "no"
    print(f"  {tag:26} logOR {BINS[b1]}={l1:+.3f}  {BINS[b2]}={l2:+.3f}  diff={diff:+.3f}  z={z:+.2f}  p={p:.3g}  sign flip? {flip}")

if __name__=="__main__":
    cl=json.load(open(sys.argv[1]))
    k=np.zeros((3,3),int)
    for i,b in enumerate(BINS):
        for j,g in enumerate(GUID):
            k[i,j]=cl[f"{b}_{g}"]["n_clusters"]
    print("UNIQUE FOLDS per 1100 attempts (binder-only RMSD leg, 2,778 passes)")
    print(f"{'':10}" + "".join(f"{g:>10}" for g in GUID))
    for i,b in enumerate(BINS):
        print(f"{b:10}" + "".join(f"{k[i,j]:>10}" for j in range(3)))
    print(f"\nbest guidance per bin: " +
          ", ".join(f"{BINS[i]}={GUID[int(np.argmax(k[i]))]}" for i in range(3)))
    print()
    lrt(k,N,"FOLDS, repo ppi (binder-only)")
    print("\ninversion test (spread vs X, 50-70 vs 71-95):")
    or_diff(k,N,0,2,0,1,"spread vs nohot")
    or_diff(k,N,1,2,0,1,"spread vs focused")
    print("\nalso 50-70 vs 96-120:")
    or_diff(k,N,0,2,0,2,"spread vs nohot")
    or_diff(k,N,1,2,0,2,"spread vs focused")
    print(f"\npooled unique folds: {cl['POOLED_2778']['n_clusters']} "
          f"from {cl['POOLED_2778']['n']} designs "
          f"({cl['POOLED_2778']['n']/cl['POOLED_2778']['n_clusters']:.1f} designs/fold)")
    print(f"sum of per-cell folds: {k.sum()} (double-counts folds shared between cells)")
