#!/usr/bin/env python
"""INDEPENDENT recomputation of every TM-score foldseek reported, from foldseek's own
alignment path and superposition matrix, in numpy -- the same kind of self-check the
binder-only RMSD leg got in 7C before it was trusted.

TM-score = (1/Lnorm) * sum_aligned 1/(1 + (d_i/d0)^2),  d0 = 1.24*(Lnorm-15)^(1/3) - 1.8
(Zhang & Skolnick 2004, Proteins 57:702).  Lnorm = tlen for ttmscore, qlen for qtmscore.
d_i is the CA-CA distance after applying foldseek's reported rotation u and translation t.
The orientation of (u,t) is DETERMINED, not assumed: six candidate conventions were
tried on a sample (scratch conv2.py) and exactly one reproduces foldseek's own RMSD --
(u,t) maps the TARGET onto the QUERY as `T @ u.T + t`, every other convention being out
by 25-270 A.  Two recomputations are reported:
  MATRIX  d_i from foldseek's printed u and t.  u and t are printed to 3 decimals, so
          this carries a rounding error of order 0.05 A on a 100-A molecule.
  KABSCH  d_i after my own optimal (RMSD-minimising) superposition of the same aligned
          pairs, which does not use foldseek's matrix at all.  TMalign maximises TM
          rather than minimising RMSD, so the Kabsch TM is expected to be slightly
          LOWER than foldseek's, and that direction is checked.
"""
import csv, json, math, sys
import numpy as np
from biotite.structure.io.pdb import PDBFile

P5 = "/path/to/PROJECT5"

def ca(path):
    a = PDBFile.read(path).get_structure(model=1)
    a = a[a.atom_name == "CA"]
    return np.asarray(a.coord, dtype=float)

T = ca(f"{P5}/work/fsearch/target/pd1_4zqk_B.pdb")

def pairs(cigar, qs, ts):
    """aligned (qi, ti) index pairs, 0-based, from the CIGAR."""
    qi, ti, out, num = qs, ts, [], ""
    for ch in cigar:
        if ch.isdigit():
            num += ch; continue
        n = int(num) if num else 1; num = ""
        if ch == "M":
            for k in range(n): out.append((qi + k, ti + k))
            qi += n; ti += n
        elif ch == "I":      # residues in query only
            qi += n
        elif ch == "D":      # residues in target only
            ti += n
        else:
            raise ValueError(ch)
    return out

def tm(d2, Lnorm):
    d0 = 1.24 * (Lnorm - 15) ** (1 / 3) - 1.8
    return float(np.sum(1.0 / (1.0 + d2 / (d0 * d0))) / Lnorm)

rows, bad = [], []
with open(f"{P5}/work/fsearch/pd1_tm_aln.m8") as fh:
    for ln in fh:
        f = ln.rstrip("\n").split("\t")
        (q, tgt, qlen, tlen, qst, qen, tst, ten, cig, ttm, qtm, rmsd, us, ts_) = f
        qlen, tlen = int(qlen), int(tlen)
        Q = ca(f"{P5}/work/7c/chains_pdb/{q}.pdb")
        if len(Q) != qlen:
            bad.append((q, "qlen mismatch", len(Q), qlen)); continue
        P = pairs(cig, int(qst) - 1, int(tst) - 1)
        if not P:
            bad.append((q, "empty alignment")); continue
        qi = np.array([a for a, _ in P]); ti = np.array([b for _, b in P])
        if qi.max() >= len(Q) or ti.max() >= len(T):
            bad.append((q, "index past end", int(qi.max()), int(ti.max()))); continue
        u = np.array([float(x) for x in us.split(",")]).reshape(3, 3)
        tv = np.array([float(x) for x in ts_.split(",")])
        A, B = Q[qi], T[ti]
        d2 = np.sum((A - (B @ u.T + tv)) ** 2, axis=1)         # target -> query
        # KABSCH: my own optimal superposition of the same pairs, matrix-free
        Ac, Bc = A - A.mean(0), B - B.mean(0)
        V, S, Wt = np.linalg.svd(Bc.T @ Ac)
        d = np.sign(np.linalg.det(V @ Wt))
        R = V @ np.diag([1, 1, d]) @ Wt
        d2k = np.sum((Ac - Bc @ R) ** 2, axis=1)
        rows.append(dict(design_id=q.split("__", 1)[1], n_aln=len(P),
                         rmsd_mine=math.sqrt(d2.mean()), rmsd_fs=float(rmsd),
                         rmsd_kabsch=math.sqrt(d2k.mean()),
                         ttm_mine=tm(d2, tlen), ttm_fs=float(ttm),
                         ttm_kabsch=tm(d2k, tlen),
                         qtm_mine=tm(d2, qlen), qtm_fs=float(qtm)))

assert not bad, bad[:5]
assert len(rows) == 9900, len(rows)
dt = np.array([r["ttm_mine"] - r["ttm_fs"] for r in rows])
dq = np.array([r["qtm_mine"] - r["qtm_fs"] for r in rows])
dr = np.array([r["rmsd_mine"] - r["rmsd_fs"] for r in rows])
dk = np.array([r["ttm_kabsch"] - r["ttm_fs"] for r in rows])
drk = np.array([r["rmsd_kabsch"] - r["rmsd_fs"] for r in rows])
res = {"n": len(rows),
       "convention": "(u,t) maps TARGET onto QUERY as T@u.T + t; determined, not assumed",
       "ttmscore": dict(median_abs=float(np.median(abs(dt))), max_abs=float(abs(dt).max()),
                        within_0p01=int((abs(dt) <= 0.01).sum()),
                        pearson=float(np.corrcoef([r["ttm_mine"] for r in rows],
                                                  [r["ttm_fs"] for r in rows])[0, 1])),
       "qtmscore": dict(median_abs=float(np.median(abs(dq))), max_abs=float(abs(dq).max()),
                        within_0p01=int((abs(dq) <= 0.01).sum())),
       "rmsd": dict(median_abs=float(np.median(abs(dr))), max_abs=float(abs(dr).max()),
                    within_0p01=int((abs(dr) <= 0.01).sum())),
       "kabsch_ttmscore": dict(median_abs=float(np.median(abs(dk))),
                               max_abs=float(abs(dk).max()),
                               median_signed=float(np.median(dk)),
                               n_lower_than_foldseek=int((dk < 0).sum()),
                               within_0p01=int((abs(dk) <= 0.01).sum())),
       "kabsch_rmsd": dict(median_abs=float(np.median(abs(drk))),
                           max_abs=float(abs(drk).max()),
                           median_signed=float(np.median(drk)),
                           n_higher_than_foldseek=int((drk > 0).sum())),
       "d0_formula": "1.24*(Lnorm-15)^(1/3) - 1.8, Zhang & Skolnick 2004",
       "aligned_pairs": dict(median=int(np.median([r["n_aln"] for r in rows])),
                             min=min(r["n_aln"] for r in rows),
                             max=max(r["n_aln"] for r in rows))}
json.dump(res, open(f"{P5}/work/fsearch/verify_tm.json", "w"), indent=1)
print(json.dumps(res, indent=1))
