#!/usr/bin/env python
"""Parent vs both-pass children, on MATCHED coordinates (AF3 refolded for both).
The parent baselines come from the set-D row for spread_8_job1 and the set-B row for
spread_124_job0 -- NOT set C, whose numbers are on AF2 coordinates (the Phase 10
coordinate rule), which would not be comparable with the children's AF3 refolds."""
import csv, json
ROOT="/path/to/PROJECT5"
PAR={"pdl1_96_120_spread_8_job1":  dict(occl=0.671, epi=21, den=21, bsa=2504.6, hb=16, sb=5,
                                        buns=12, bunsb=3, q=-7, L=101, leg="AF3 min_ipae +0.480"),
     "pdl1_71_95_spread_124_job0": dict(occl=0.633, epi=19, den=21, bsa=2277.7, hb=25, sb=8,
                                        buns=2,  bunsb=0, q=-5, L=87,  leg="AF2 binder RMSD +0.045")}
R=list(csv.DictReader(open(f"{ROOT}/work/job7/children_scored.csv")))
num=lambda r,k: (float(r[k]) if r.get(k) not in (None,"","None") else None)
summ={}
for pid,P in PAR.items():
    kids=[r for r in R if r["parent"]==pid]
    print("="*108)
    print(f"PARENT {pid}   L={P['L']}  fails {P['leg']}")
    print(f"  baseline (AF3 refolded): occl {P['occl']:.3f}  epi {P['epi']}/{P['den']}  "
          f"BSA {P['bsa']:.1f}  HB {P['hb']}  buns {P['buns']} (binder {P['bunsb']})  q {P['q']}")
    for src in ("pd07_s8","pd07_s124","pd03_s124","job4"):
        g=[r for r in kids if r["source"]==src]
        if not g: continue
        f=g[0]["f"]
        bp=[r for r in g if r["both_pass"]=="1"]
        print(f"  -- {src:10} f={f}  n={len(g):2d}  AF3 {sum(r['af3_pass']=='1' for r in g):2d}  "
              f"AF2 {sum(r['af2_pass']=='1' for r in g):2d}  BOTH {len(bp):2d}")
        if not bp: continue
        hdr=f"     {'child rep':>9} {'occl':>6} {'epi':>6} {'BSA':>7} {'HB':>3} {'SB':>3} {'buns':>5} {'q':>4} | {'beats parent on':<42}"
        print(hdr)
        for r in sorted(bp, key=lambda x:-num(x,"occl_frac")):
            o,e=num(r,"occl_frac"), int(float(r["n_epitope_blocked"]))
            bsa,hb,sb=num(r,"phy_bsa_total"), num(r,"phy_n_hbonds_interface"), num(r,"phy_n_saltbridges_interface")
            bu,bub,q=num(r,"phy_n_buried_unsat_polar"), num(r,"phy_n_buried_unsat_polar_binder"), num(r,"phy_net_charge_pH7")
            wins=[]
            if o   > P["occl"]: wins.append("occlusion")
            if bu  < P["buns"]: wins.append("stranded polars")
            if bsa > P["bsa"]:  wins.append("buried area")
            if abs(q) < abs(P["q"]): wins.append("charge")
            keep = e >= P["epi"]
            rep=r["child_id"].split("_generated_")[1].replace("_job0","")
            print(f"     {rep:>9} {o:6.3f} {e:3d}/{P['den']:<2} {bsa:7.1f} {hb:3.0f} {sb:3.0f} "
                  f"{bu:3.0f}/{bub:.0f} {q:4.0f} | {(', '.join(wins) if wins else '-'):<32}"
                  f" {'[epi KEPT]' if keep else '[epi LOST]'}")
            summ.setdefault(pid,[]).append(dict(child=r["child_id"], source=src, f=f, occl=o,
                epi=e, bsa=bsa, hb=hb, sb=sb, buns=bu, buns_binder=bub, q=q, wins=wins, epi_kept=keep,
                af3_min_ipae=num(r,"af3_min_ipae"), af3_ptm=num(r,"af3_ptm"), af3_rmsd=num(r,"af3_rmsd"),
                af2_plddt=num(r,"af2_binder_plddt"), af2_pae=num(r,"af2_pae_interaction"),
                af2_rmsd=num(r,"af2_binder_rmsd"), binder_len=len(r.get("binder_seq","")),
                binder_seq=r.get("binder_seq","")))
    print()
json.dump(dict(parents=PAR, both_pass_children=summ), open(f"{ROOT}/work/job7/compare.json","w"), indent=1)
print("wrote work/job7/compare.json")
