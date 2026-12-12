#!/usr/bin/env python
"""PD-1 structural targets for foldseek.
  pd1_4zqk_B        author chain B of the deposited crystal, amino acids only (106 res)
  pd1_4zqk_B_full   the same chain from the MODELLER-completed complex the MD used,
                    which additionally carries the 8 residues (auth 85-92) unmodelled
                    in the crystal -- included so the loop's effect on TM-score is
                    measurable rather than assumed.
Written with gemmi's PDB writer and asserted to start ATOM/HEADER (the Phase 8C
writer bug: a CIF writer will happily emit mmCIF into a .pdb name).
"""
import gemmi, sys
P5 = "/path/to/PROJECT5"
OUT = f"{P5}/work/fsearch/target"

def one(src, chain_auth, dst, expect_min):
    st = gemmi.read_structure(src)
    st.setup_entities()
    st.remove_alternative_conformations(); st.remove_hydrogens()
    st.remove_ligands_and_waters()
    keep = gemmi.Structure(); keep.add_model(gemmi.Model("1"))
    n = 0
    for ch in st[0]:
        if ch.name != chain_auth:
            continue
        nc = gemmi.Chain(chain_auth)
        for r in ch:
            if gemmi.find_tabulated_residue(r.name) and \
               gemmi.find_tabulated_residue(r.name).is_amino_acid():
                nc.add_residue(r); n += 1
        keep[0].add_chain(nc)
    assert n >= expect_min, (src, chain_auth, n)
    keep.setup_entities()
    keep.write_pdb(dst)
    head = open(dst, "rb").read(5)
    assert head[:4] in (b"ATOM", b"HEAD") or head[:5] == b"CRYST", head
    seq = gemmi.one_letter_code([r.name for r in keep[0][0]])
    print(f"{dst.split('/')[-1]}: {n} residues, {sum(1 for _ in keep[0][0])} res, "
          f"{sum(len(r) for r in keep[0][0])} atoms")
    print("   seq:", seq.upper())
    return seq.upper()

a = one(f"{P5}/downloads/4zqk/4zqk.cif", "B", f"{OUT}/pd1_4zqk_B.pdb", 100)
b = one(f"{P5}/work/md/prep/4zqk_full.B99990004.pdb", "B", f"{OUT}/pd1_4zqk_B_full.pdb", 108)
ref = __import__("json").load(open(f"{P5}/work/physics/ref4zqk.json"))["binder_seq"].strip().upper()
print("crystal chain B == ref4zqk.json binder_seq :", a == ref, f"({len(a)} vs {len(ref)})")
print("MODELLER chain B length                    :", len(b))
