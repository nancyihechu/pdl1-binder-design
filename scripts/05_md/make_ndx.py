#!/usr/bin/env python
"""Build the index files per system from topol.top's [ molecules ] ORDER plus each
chain itp, and identify the target BY SEQUENCE, never by chain letter or position.

WHY: topol.top puts Protein_chain_B FIRST in spread11 and c8_rep10, and
Protein_chain_A first in 4zqk.  Assuming "the first 1852 atoms are the target" would
have silently swapped target and binder in two of the three systems.

group order, fixed here so every gmx call can be driven by a deterministic echo:
  0 Protein  1 ProtHeavy  2 TargetBB  3 Binder  4 BinderBB  5 TargetHeavy  6 BinderHeavy
Written twice: *_full.ndx in system numbering, *_prot.ndx in protein-only numbering
(identical here only because the protein is the first block of the system -- asserted).
"""
import json, re

P5 = "/path/to/PROJECT5"
BB = {"N", "CA", "C", "O", "OC1", "OC2"}      # OC1/OC2 = the GROMACS C-terminal O pair
PDL1 = ("AFTVTVPKDLYVVEYGSNMTIECKFPVEKQLDLAALIVYWEMEDKNIIQFVHGEEDLKVQHSSYRQRARL"
        "LKDQLSLGNAALQITDVKLQDAGVYRCMISYGGADYKRITVKVNA")
T3 = {"ALA":"A","ARG":"R","ASN":"N","ASP":"D","CYS":"C","GLN":"Q","GLU":"E","GLY":"G",
      "HIS":"H","ILE":"I","LEU":"L","LYS":"K","MET":"M","PHE":"F","PRO":"P","SER":"S",
      "THR":"T","TRP":"W","TYR":"Y","VAL":"V"}


def itp_atoms(path):
    """-> list of (resnr, resname, atomname) in file order."""
    out, inside = [], False
    for ln in open(path):
        s = ln.strip()
        if s.startswith("["):
            inside = s.replace(" ", "").lower() == "[atoms]"
            continue
        if inside and s and not s.startswith(";") and re.match(r"^\d+\s", s):
            f = s.split()
            out.append((int(f[2]), f[3], f[4]))
    return out


def mol_order(top):
    out, inside = [], False
    for ln in open(top):
        s = ln.strip()
        if s.startswith("["):
            inside = s.replace(" ", "").lower() == "[molecules]"
            continue
        if inside and s and not s.startswith(";"):
            f = s.split()
            if f[0].startswith("Protein"):
                out.append((f[0], int(f[1])))
    return out


def write_ndx(path, groups):
    with open(path, "w") as f:
        for name, idx in groups:
            f.write(f"[ {name} ]\n")
            for i in range(0, len(idx), 15):
                f.write(" ".join(f"{j:6d}" for j in idx[i:i + 15]) + "\n")


def main(sysname):
    sd = f"{P5}/work/md/sys/{sysname}"
    order = mol_order(f"{sd}/topol.top")
    assert all(n == 1 for _, n in order), order
    blocks, off = [], 0
    for name, _ in order:
        suf = name.split("chain_")[1]
        at = itp_atoms(f"{sd}/topol_Protein_chain_{suf}.itp")
        seq = "".join(T3[r] for _, r, a in at if a == "CA")
        blocks.append(dict(name=name, chain=suf, first=off + 1, last=off + len(at),
                           n=len(at), seq=seq, atoms=at))
        off += len(at)
    npro = off

    tgt = [b for b in blocks if b["seq"] == PDL1]
    assert len(tgt) == 1, [(b["chain"], len(b["seq"])) for b in blocks]
    tgt = tgt[0]
    bnd = [b for b in blocks if b is not tgt]
    assert len(bnd) == 1
    bnd = bnd[0]

    gro = open(f"{sd}/npt.gro").read().splitlines()
    ntot = int(gro[1])
    gnames = [ln[10:15].strip() for ln in gro[2:2 + ntot]]
    # the gro must agree with the topology atom order over the whole protein block
    topnames = [a for b in blocks for (_, _, a) in b["atoms"]]
    assert gnames[:npro] == topnames, "gro/topology atom-order mismatch"

    def rng(b):      return list(range(b["first"], b["last"] + 1))
    def heavy(idx):  return [i for i in idx if not gnames[i - 1].startswith("H")]
    def bb(idx):     return [i for i in idx if gnames[i - 1] in BB]

    protein = list(range(1, npro + 1))
    g = [("Protein", protein), ("ProtHeavy", heavy(protein)),
         ("TargetBB", bb(rng(tgt))), ("Binder", rng(bnd)), ("BinderBB", bb(rng(bnd))),
         ("TargetHeavy", heavy(rng(tgt))), ("BinderHeavy", heavy(rng(bnd)))]
    write_ndx(f"{P5}/work/md/analysis/ndx/{sysname}_full.ndx", g)
    write_ndx(f"{P5}/work/md/analysis/ndx/{sysname}_prot.ndx", g)

    resi = [int(ln[0:5]) for ln in gro[2:2 + ntot]]
    meta = dict(system=sysname,
                molecule_order=[b["name"] for b in blocks],
                target_chain=tgt["chain"], target_atom_range=[tgt["first"], tgt["last"]],
                binder_chain=bnd["chain"], binder_atom_range=[bnd["first"], bnd["last"]],
                target_is_first=(tgt["first"] == 1),
                n_atoms_system=ntot, n_atoms_protein=npro,
                n_res_target=len(tgt["seq"]), n_res_binder=len(bnd["seq"]),
                binder_seq=bnd["seq"],
                n_heavy_protein=len(heavy(protein)),
                n_heavy_target=len(heavy(rng(tgt))), n_heavy_binder=len(heavy(rng(bnd))),
                n_bb_target=len(bb(rng(tgt))), n_bb_binder=len(bb(rng(bnd))),
                target_resid_range=[min(resi[tgt["first"]-1:tgt["last"]]),
                                    max(resi[tgt["first"]-1:tgt["last"]])],
                binder_resid_range=[min(resi[bnd["first"]-1:bnd["last"]]),
                                    max(resi[bnd["first"]-1:bnd["last"]])])
    return meta


if __name__ == "__main__":
    out = {}
    for s in ["4zqk", "spread11", "c8_rep10"]:
        out[s] = main(s)
        m = out[s]
        print(f"{s:9s} order={m['molecule_order']}  TARGET=chain {m['target_chain']} "
              f"atoms {m['target_atom_range']} first={m['target_is_first']}  "
              f"BINDER=chain {m['binder_chain']} atoms {m['binder_atom_range']} "
              f"({m['n_res_binder']} res, {m['n_heavy_binder']} heavy)")
    json.dump(out, open(f"{P5}/work/md/analysis/ndx/index_meta.json", "w"), indent=1)
