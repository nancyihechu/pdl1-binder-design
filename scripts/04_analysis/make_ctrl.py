#!/usr/bin/env python
"""SPECIFICITY CONTROL target: PD-L1 chain A, the campaign's own 115-residue target.
It is a different immunoglobulin V-set domain from the same crystal.  If the designs
score against it as highly as against PD-1, then a high TM-score here means
"resembles an Ig-sized domain", not "resembles PD-1".
"""
import gemmi
P5 = "/path/to/PROJECT5"
st = gemmi.read_structure(f"{P5}/inputs/4zqk_pdl1_chainA.cif")
st.setup_entities(); st.remove_hydrogens()
keep = gemmi.Structure(); keep.add_model(gemmi.Model("1"))
nc = gemmi.Chain("A"); n = 0
for ch in st[0]:
    for r in ch:
        info = gemmi.find_tabulated_residue(r.name)
        if info and info.is_amino_acid():
            nc.add_residue(r); n += 1
keep[0].add_chain(nc); keep.setup_entities()
dst = f"{P5}/work/fsearch/ctrl_target/pdl1_4zqk_A.pdb"
keep.write_pdb(dst)
assert open(dst, "rb").read(4) in (b"ATOM", b"HEAD") or open(dst, "rb").read(5) == b"CRYST"
seq = gemmi.one_letter_code([r.name for r in keep[0][0]]).upper()
print(f"{dst.split('/')[-1]}: {n} residues, {sum(len(r) for r in keep[0][0])} atoms")
PDL1 = ("AFTVTVPKDLYVVEYGSNMTIECKFPVEKQLDLAALIVYWEMEDKNIIQFVHGEEDLKVQHSSYRQRARLL"
        "KDQLSLGNAALQITDVKLQDAGVYRCMISYGGADYKRITVKVNA")
print("sequence == the Phase 3 PD-L1 target string:", seq == PDL1, f"({len(seq)} aa)")
assert seq == PDL1
