#!/usr/bin/env python
"""Phase 13 step 1: assemble the 639 designs that BOTH scorers accepted and that BLOCK
PD-1, with the physics columns the gate needs.

Nothing is recomputed here.  Every column is read from a file an earlier phase wrote:
  work/blocking/blocking_sets.csv   set, blocks, alignment_ok, occl_frac, n_epitope_blocked
  work/physics/sets_physics.csv     bsa_total, n_buried_unsat_polar, net_charge_pH7,
                                    free_cysteines, fold_set, count_of_22, binder_seq
  work/physics/ref4zqk.json         the natural 4ZQK complex, for the reference lines
Set A is the both-pass set, so "both models accepted it" is already true of every row;
`blocks` is the Phase 11 call (occl_frac >= 0.50 AND >= 1 heavy-atom pair < 2.5 A).
"""
import csv, json
P5 = "/path/to/PROJECT5"

def rows(p):
    with open(p) as f:
        return list(csv.DictReader(f))

blk = [r for r in rows(f"{P5}/work/blocking/blocking_sets.csv") if r["set"] == "A"]
phy = {r["design_id"]: r for r in rows(f"{P5}/work/physics/sets_physics.csv")
       if r["set"] == "A"}
ref = json.load(open(f"{P5}/work/physics/ref4zqk.json"))

print(f"set A rows in blocking_sets.csv : {len(blk)}")
print(f"set A rows in sets_physics.csv  : {len(phy)}")
kept = [r for r in blk if r["alignment_ok"] == "1"]
print(f"  alignment_ok=1                : {len(kept)}")
sel = [r for r in kept if r["blocks"] == "1"]
print(f"  and blocks=1                  : {len(sel)}   <- the set to gate")
assert len(sel) == 639, f"expected 639, got {len(sel)}"

out = []
for r in sel:
    p = phy[r["design_id"]]
    assert p["measure_source"] == r["measure_source"] == "AF3_refolded"
    out.append(dict(
        design_id=r["design_id"], guidance=p["guidance"], cell=p["cell"],
        binder_length=int(float(p["binder_length"])), fold=int(float(p["fold_set"])),
        count_of_22=int(float(p["count_of_22"])),
        occl_frac=float(r["occl_frac"]), n_epitope_blocked=int(float(r["n_epitope_blocked"])),
        bsa_total=float(p["bsa_total"]),
        n_buried_unsat_polar=int(float(p["n_buried_unsat_polar"])),
        n_buried_unsat_polar_binder=int(float(p["n_buried_unsat_polar_binder"])),
        net_charge_pH7=int(float(p["net_charge_pH7"])),
        abs_charge=abs(int(float(p["net_charge_pH7"]))),
        free_cysteines=int(float(p["free_cysteines"])),
        n_hbonds_interface=int(float(p["n_hbonds_interface"])),
        longest_same_residue_run=int(float(p["longest_same_residue_run"])),
        binder_seq=p["binder_seq"]))

# the whole both-pass set clusters into 193 folds; check the fold column is that one
allf = {int(float(p["fold_set"])) for p in phy.values()}
print(f"distinct fold_set ids over all 1,981 set-A designs: {len(allf)}")
assert len(allf) == 193, len(allf)
print(f"distinct folds among the {len(out)} blockers: "
      f"{len({r['fold'] for r in out})}")

print("\n4ZQK natural complex, the reference lines:")
for k in ("bsa_total", "n_buried_unsat_polar", "net_charge_pH7", "free_cysteines"):
    print(f"  {k:24s} {ref[k]}")

p = f"{P5}/work/gate/set639.csv"
with open(p, "w", newline="") as f:
    w = csv.DictWriter(f, fieldnames=list(out[0]))
    w.writeheader()
    w.writerows(sorted(out, key=lambda r: -r["bsa_total"]))
print(f"\nwrote {p}  ({len(out)} rows)")
