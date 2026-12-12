#!/usr/bin/env python
"""Final MD-candidate selection among the both-pass children, on (source, child_id) keys.
Adds one audit the earlier passes lacked: PD-L1's own CYS23-CYS97 disulfide must be
formed in the refold (SG-SG < 2.2 A).  It is identical chemistry in all four systems, and
GROMACS specbond.dat links SG-SG only within 0.2 nm, so a refold that leaves it at 3+ A
would give the SAME protein two free cysteines in one system and a disulfide in the other
three -- a topology difference between systems that no comparison could absorb."""
import csv, json, itertools, gemmi
ROOT="/path/to/PROJECT5"
TARGET=("AFTVTVPKDLYVVEYGSNMTIECKFPVEKQLDLAALIVYWEMEDKNIIQFVHGEEDLKVQHSS"
        "YRQRARLLKDQLSLGNAALQITDVKLQDAGVYRCMISYGGADYKRITVKVNA")
PARBASE={"pdl1_96_120_spread_8_job1":  dict(occl=0.671, epi=21, bsa=2504.6, buns=12, q=-7, hb=16),
         "pdl1_71_95_spread_124_job0": dict(occl=0.633, epi=19, bsa=2277.7, buns=2,  q=-5, hb=25)}
M={x["uid"]:x for x in json.load(open(f"{ROOT}/work/job7/ranked_candidates.json"))}
R=[r for r in csv.DictReader(open(f"{ROOT}/work/job7/children_scored.csv")) if r["both_pass"]=="1"]
rows=[]
for r in R:
    st=gemmi.read_structure(r["ref_cif"]); st.setup_entities(); st.remove_hydrogens()
    while len(st)>1: del st[1]
    tc=[ch for ch in st[0] if gemmi.one_letter_code([q.name for q in ch]).upper()==TARGET][0]
    sg=[a.pos for q in tc if q.name=="CYS" for a in q if a.name=="SG"]
    ss=sg[0].dist(sg[1]) if len(sg)==2 else 99.0
    x=M[f'{r["source"]}|{r["child_id"]}']; P=PARBASE[r["parent"]]
    rows.append(dict(x, tgt_ss=ss, ss_ok=ss<2.2, free_cys=float(r["phy_free_cysteines"]),
                     maxrun=float(r["phy_longest_same_residue_run"])))
json.dump(rows, open(f"{ROOT}/work/job7/final_pick.json","w"), indent=1)
for pid,P in PARBASE.items():
    print("="*118); print(f"{pid}   parent: occl {P['occl']:.3f} epi {P['epi']}/21 BSA {P['bsa']:.1f} "
                          f"HB {P['hb']} buns {P['buns']} q {P['q']}")
    print(f"  {'child':>8} {'f':>4} {'marg':>6} {'tgtSS':>6} {'SS':>4} {'occl':>6} {'epi':>5} {'BSA':>7} "
          f"{'HB':>3} {'buns':>5} {'q':>4} {'Cys':>4} {'wins':>5} {'epi?':>5} {'ELIGIBLE':>9}")
    for x in sorted([y for y in rows if y["parent"]==pid], key=lambda y:-y["worst_margin"]):
        rep=x["child"].split("_generated_")[1].replace("_job0","")
        elig = x["ss_ok"] and x["free_cys"]==0 and x["epi_kept"] and x["n_wins"]>=1
        print(f"  {rep:>8} {x['f']:>4} {x['worst_margin']:6.2f} {x['tgt_ss']:6.2f} "
              f"{'ok' if x['ss_ok'] else 'NO':>4} {x['occl']:6.3f} {x['epi']:3d}/21 {x['bsa']:7.1f} "
              f"{x['hb']:3.0f} {x['buns']:3.0f}/{x['buns_binder']:.0f} {x['q']:4.0f} {x['free_cys']:4.0f} "
              f"{x['n_wins']:5d} {'KEPT' if x['epi_kept'] else 'lost':>5} {'YES' if elig else '-':>9}")
    print()
