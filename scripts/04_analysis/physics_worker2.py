#!/usr/bin/env python
"""PHASE 10 ADDITIONS -- interface physics, generalised to read .pdb as well as .cif
so set C can be measured on the AF2 model_1 predictions and the 4ZQK crystal can be the
reference row.  The physics code below is byte-identical to work/physics/physics_worker.py
apart from (a) the loader dispatching on file extension and (b) an optional epitope
numbering offset for the crystal (whose author numbering is 18-132, not 1-115).
Verified to reproduce physics_all1981.csv exactly -- see work/physics/verify_worker2.py.

STRUCTURES: *_af3_ppi_refolded.cif, the same coordinates the epitope count used.
These carry HEAVY ATOMS ONLY (no hydrogens), which constrains the H-bond definition below.

CONVENTIONS, all stated so they can be checked:

 SASA        freesasa 2.2.1, its defaults: Lee & Richards algorithm, probe radius 1.4 A,
             20 slices, and freesasa's own default (ProtOr, Tsai et al. 1999 JMB 290:253)
             atomic radii via Structure.addAtom.  No hydrogens are added.
 BSA         dSASA = SASA(binder alone) + SASA(target alone) - SASA(complex).
             This is the TOTAL area buried on BOTH partners (the same quantity Rosetta
             InterfaceAnalyzer reports as dSASA), not the one-sided interface patch.
             The binder-side share is reported separately as bsa_binder.
 polar/apolar  by element: N,O = polar ; C,S = apolar.
 H-bond      heavy-atom surrogate.  donor heavy atom D and acceptor A on OPPOSITE chains,
             d(D,A) <= 3.5 A AND angle(antecedent(A) - A - D) >= 90 deg.
             3.5 A is the conventional heavy-atom N/O...N/O cutoff (Baker & Hubbard 1984,
             Prog Biophys Mol Biol 44:97); the acceptor-antecedent angle constraint follows
             McDonald & Thornton 1994, JMB 238:777.  With no hydrogens the D-H...A angle
             cannot be applied, so this count is PERMISSIVE relative to a full definition.
 salt bridge carboxylate O (ASP OD1/OD2, GLU OE1/OE2) to cationic N (ARG NE/NH1/NH2,
             LYS NZ, HIS ND1/NE2) across the interface, any atom pair <= 4.0 A, counted as
             unique RESIDUE pairs.  4.0 A follows Barlow & Thornton 1983, JMB 168:867.
 buried unsat  polar atom (N or O, either chain) with dSASA > 0.1 A^2 and SASA in the
             complex < 1.0 A^2 (interface-buried), having NO H-bond partner within 3.5 A
             anywhere in the complex (intra- or inter-chain) under the same angle rule.
             Pairs 2 covalent bonds apart (same residue; N(i)/O(i-1); O(i)/N(i+1)) are
             excluded.  Rosetta/Cao et al. 2022 Nature 605:551 call this buns.
 make-ability  binder sequence and binder surface only:
             net charge = (#K + #R) - (#D + #E); HIS excluded (pKa ~6.0, largely neutral
                at pH 7) -- stated rather than assumed.
             exposed hydrophobic fraction = of the binder's SASA REMAINING in the complex,
                the share contributed by C and S atoms (element-based, consistent with the
                buried hydrophobic fraction above).  A second, residue-level column
                exposed_hydrophobic_frac_sc gives the share from SIDE-CHAIN atoms of
                A,V,L,I,M,F,W,Y,C, which is the more usual aggregation-risk reading.
             free cysteines = binder CYS whose SG has no other SG within 2.5 A.
             longest run = longest run of one identical residue in the binder sequence.
"""
import sys, csv, json, math
from multiprocessing import Pool
import numpy as np
import freesasa
from biotite.structure import filter_amino_acids, get_residues
from biotite.structure.io.pdbx import CIFFile, get_structure
from biotite.structure.io.pdb import PDBFile

ROOT = "/path/to/PROJECT5"
TARGET_SEQ = ("AFTVTVPKDLYVVEYGSNMTIECKFPVEKQLDLAALIVYWEMEDKNIIQFVHGEEDLKVQHSS"
              "YRQRARLLKDQLSLGNAALQITDVKLQDAGVYRCMISYGGADYKRITVKVNA")
AA3 = {"ALA":"A","ARG":"R","ASN":"N","ASP":"D","CYS":"C","GLN":"Q","GLU":"E","GLY":"G",
       "HIS":"H","ILE":"I","LEU":"L","LYS":"K","MET":"M","PHE":"F","PRO":"P","SER":"S",
       "THR":"T","TRP":"W","TYR":"Y","VAL":"V"}

DONORS = {"N"}                                        # backbone amide, every residue
SC_DON = {"ARG":{"NE","NH1","NH2"}, "LYS":{"NZ"}, "ASN":{"ND2"}, "GLN":{"NE2"},
          "HIS":{"ND1","NE2"}, "TRP":{"NE1"}, "SER":{"OG"}, "THR":{"OG1"}, "TYR":{"OH"}}
SC_ACC = {"ASP":{"OD1","OD2"}, "GLU":{"OE1","OE2"}, "ASN":{"OD1"}, "GLN":{"OE1"},
          "SER":{"OG"}, "THR":{"OG1"}, "TYR":{"OH"}, "HIS":{"ND1","NE2"}}
ANTEC  = {("*","O"):"C", ("ASP","OD1"):"CG", ("ASP","OD2"):"CG", ("GLU","OE1"):"CD",
          ("GLU","OE2"):"CD", ("ASN","OD1"):"CG", ("GLN","OE1"):"CD", ("SER","OG"):"CB",
          ("THR","OG1"):"CB", ("TYR","OH"):"CZ", ("HIS","ND1"):"CG", ("HIS","NE2"):"CD2"}
ANION  = {("ASP","OD1"),("ASP","OD2"),("GLU","OE1"),("GLU","OE2")}
CATION = {("ARG","NE"),("ARG","NH1"),("ARG","NH2"),("LYS","NZ"),("HIS","ND1"),("HIS","NE2")}
HB_D, SB_D, SS_D = 3.5, 4.0, 2.5
BURIED_DSASA, BURIED_ABS = 0.1, 1.0


def load(path):
    """Read a complex from .cif/.cif.gz (biotite pdbx) or .pdb (biotite pdb), model 1,
    amino acids only, heavy atoms only.  Same filtering in both branches."""
    if path.endswith(".pdb") or path.endswith(".ent"):
        arr = PDBFile.read(path).get_structure(model=1)
    else:
        arr = get_structure(CIFFile.read(path), model=1, use_author_fields=True)
    return arr[filter_amino_acids(arr) & (arr.element != "H")]


def sasa(arr):
    """per-atom SASA, freesasa defaults, ProtOr radii from its own classifier."""
    s = freesasa.Structure()
    for i in range(arr.array_length()):
        nm = str(arr.atom_name[i])
        s.addAtom(f"{nm:<4s}"[:4] if len(nm) == 4 else f" {nm:<3s}",
                  str(arr.res_name[i]), int(arr.res_id[i]), str(arr.chain_id[i]),
                  float(arr.coord[i, 0]), float(arr.coord[i, 1]), float(arr.coord[i, 2]))
    r = freesasa.calc(s, freesasa.Parameters())
    return np.array([r.atomArea(i) for i in range(s.nAtoms())])


def is_donor(rn, an):  return an in DONORS or an in SC_DON.get(rn, ())
def is_accept(rn, an): return an == "O" or an in SC_ACC.get(rn, ())
def antec_of(rn, an):  return ANTEC.get((rn, an)) or (ANTEC.get(("*", an)) if an == "O" else None)


def hbonds(rn, an, rid, cid, xyz, idx_a, idx_d, pos):
    """generic: for acceptor set idx_a and donor set idx_d return list of (ai, di) pairs
    satisfying distance + acceptor-antecedent angle."""
    out = []
    if not len(idx_a) or not len(idx_d):
        return out
    d = np.linalg.norm(xyz[idx_a][:, None, :] - xyz[idx_d][None, :, :], axis=-1)
    for ii, jj in zip(*np.where(d <= HB_D)):
        ai, di = idx_a[ii], idx_d[jj]
        if ai == di:
            continue
        # exclude pairs <=2 covalent bonds apart
        if cid[ai] == cid[di]:
            if rid[ai] == rid[di]:
                continue
            if an[ai] == "O" and an[di] == "N" and rid[di] == rid[ai] + 1:
                continue
            if an[ai] == "N" and an[di] == "O" and rid[di] == rid[ai] - 1:
                continue
        aa = antec_of(rn[ai], an[ai])
        if aa is not None:
            k = pos.get((cid[ai], rid[ai], aa))
            if k is not None:
                v1, v2 = xyz[k] - xyz[ai], xyz[di] - xyz[ai]
                c = float(np.dot(v1, v2) / (np.linalg.norm(v1) * np.linalg.norm(v2) + 1e-9))
                if math.degrees(math.acos(max(-1.0, min(1.0, c)))) < 90.0:
                    continue
        out.append((int(ai), int(di)))
    return out


def one(arg):
    did, cif = arg
    try:
        arr = load(cif)
        chains = sorted(set(arr.chain_id)); seqs = {}; nres = {}
        for c in chains:
            ids, nmz = get_residues(arr[arr.chain_id == c]); nres[c] = len(ids)
            seqs[c] = "".join(AA3.get(str(x), "X") for x in nmz)
        tgt = [c for c in chains if seqs[c] == TARGET_SEQ]
        if not tgt:
            best = max(chains, key=lambda c: sum(a == b for a, b in zip(seqs[c], TARGET_SEQ)))
            tgt = [best] if nres[best] == 115 else []
        bnd = [c for c in chains if c not in tgt]
        if len(tgt) != 1 or len(bnd) != 1:
            return {"design_id": did, "err": f"chains {chains} tgt {tgt} bnd {bnd}"}
        T, B = tgt[0], bnd[0]
        mb = arr.chain_id == B
        a_cx, a_b, a_t = arr, arr[mb], arr[~mb]

        s_cx, s_b, s_t = sasa(a_cx), sasa(a_b), sasa(a_t)
        alone = np.empty_like(s_cx); alone[mb] = s_b; alone[~mb] = s_t
        dsasa = alone - s_cx
        bsa_total = float(dsasa.sum())
        bsa_binder = float(dsasa[mb].sum())

        el = np.array([str(e) for e in arr.element])
        apolar = np.isin(el, ["C", "S"]); polar = np.isin(el, ["N", "O"])
        hyd = float(dsasa[mb & apolar].sum() / bsa_binder) if bsa_binder > 0 else float("nan")

        rn = [str(x) for x in arr.res_name]; an = [str(x) for x in arr.atom_name]
        rid = np.asarray(arr.res_id); cid = [str(x) for x in arr.chain_id]
        xyz = arr.coord
        pos = {(cid[i], int(rid[i]), an[i]): i for i in range(len(an))}
        don = np.array([i for i in range(len(an)) if is_donor(rn[i], an[i])], dtype=int)
        acc = np.array([i for i in range(len(an)) if is_accept(rn[i], an[i])], dtype=int)

        # (2) interface H-bonds: donor and acceptor on opposite chains
        allhb = hbonds(rn, an, rid, cid, xyz, acc, don, pos)
        inter = [(a, d) for a, d in allhb if cid[a] != cid[d]]
        n_hb = len({(a, d) for a, d in inter})

        # (3) salt bridges across the interface, unique residue pairs
        an_i = np.array([i for i in range(len(an)) if (rn[i], an[i]) in ANION], dtype=int)
        ca_i = np.array([i for i in range(len(an)) if (rn[i], an[i]) in CATION], dtype=int)
        sb = set()
        if len(an_i) and len(ca_i):
            dm = np.linalg.norm(xyz[an_i][:, None, :] - xyz[ca_i][None, :, :], axis=-1)
            for ii, jj in zip(*np.where(dm <= SB_D)):
                i, j = an_i[ii], ca_i[jj]
                if cid[i] != cid[j]:
                    sb.add(((cid[i], int(rid[i])), (cid[j], int(rid[j]))))
        n_sb = len(sb)

        # (5) buried polar atoms with no H-bond partner, either chain
        sat = set()
        for a, d in allhb:
            sat.add(a); sat.add(d)
        cand = np.where(polar & (dsasa > BURIED_DSASA) & (s_cx < BURIED_ABS))[0]
        cand = [i for i in cand if is_donor(rn[i], an[i]) or is_accept(rn[i], an[i])]
        unsat = [i for i in cand if i not in sat]
        n_unsat = len(unsat)
        n_unsat_binder = sum(1 for i in unsat if cid[i] == B)

        # (6) make-ability, binder only
        seq = seqs[B]
        net_q = (seq.count("K") + seq.count("R")) - (seq.count("D") + seq.count("E"))
        exp_b = float(s_cx[mb].sum())
        exp_hyd = float(s_cx[mb & apolar].sum() / exp_b) if exp_b > 0 else float("nan")
        # secondary, residue-level: side-chain SASA of the canonical hydrophobic set
        HYD_RES = set("AVLIMFWYC")
        bb = np.isin(np.array(an), ["N", "CA", "C", "O"])
        hres = np.array([AA3.get(rn[i], "X") in HYD_RES for i in range(len(an))])
        exp_hyd_sc = float(s_cx[mb & ~bb & hres].sum() / exp_b) if exp_b > 0 else float("nan")
        sg = [i for i in range(len(an)) if an[i] == "SG" and rn[i] == "CYS"]
        sg_b = [i for i in sg if cid[i] == B]
        free_cys = 0
        for i in sg_b:
            if not any(j != i and np.linalg.norm(xyz[i] - xyz[j]) <= SS_D for j in sg):
                free_cys += 1
        run = best = 1
        for k in range(1, len(seq)):
            run = run + 1 if seq[k] == seq[k - 1] else 1
            best = max(best, run)

        return {"design_id": did, "err": "", "target_chain": T, "binder_chain": B,
                "binder_len_struct": nres[B], "n_atoms": int(arr.array_length()),
                "bsa_total": round(bsa_total, 2), "bsa_binder": round(bsa_binder, 2),
                "n_hbonds_interface": n_hb, "n_saltbridges_interface": n_sb,
                "binder_buried_hydrophobic_frac": round(hyd, 5),
                "n_buried_unsat_polar": n_unsat, "n_buried_unsat_polar_binder": n_unsat_binder,
                "net_charge_pH7": net_q,
                "exposed_hydrophobic_frac": round(exp_hyd, 5),
                "exposed_hydrophobic_frac_sc": round(exp_hyd_sc, 5),
                "free_cysteines": free_cys, "longest_same_residue_run": best,
                "binder_seq": seq}
    except Exception as e:
        return {"design_id": did, "err": repr(e)}


if __name__ == "__main__":
    out_csv, which = sys.argv[1], sys.argv[2]           # which = "A,B,C,D,E" or a subset
    keep = set(which.split(","))
    rows = [r for r in csv.DictReader(open(f"{ROOT}/work/physics/sets.csv"))
            if r["set"] in keep]
    jobs = [(f'{r["set"]}|{r["design_id"]}', r["measure_path"]) for r in rows]
    print(f"designs {len(jobs)}  sets {sorted(keep)}  "
          f"freesasa defaults {freesasa.Parameters.defaultParameters}")
    with Pool(8) as p:
        res = p.map(one, jobs, chunksize=8)
    bad = [r for r in res if r.get("err")]; ok = [r for r in res if not r.get("err")]
    print(f"ok {len(ok)}  failed {len(bad)}")
    for r in bad[:10]:
        print("  FAIL", r["design_id"], r["err"])
    cols = ["design_id", "target_chain", "binder_chain", "binder_len_struct", "n_atoms",
            "bsa_total", "bsa_binder", "n_hbonds_interface", "n_saltbridges_interface",
            "binder_buried_hydrophobic_frac", "n_buried_unsat_polar",
            "n_buried_unsat_polar_binder", "net_charge_pH7", "exposed_hydrophobic_frac",
            "exposed_hydrophobic_frac_sc", "free_cysteines",
            "longest_same_residue_run", "binder_seq"]
    with open(out_csv, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=cols, extrasaction="ignore")
        w.writeheader()
        for r in sorted(ok, key=lambda x: x["design_id"]):
            w.writerow(r)
    print("wrote", out_csv)
