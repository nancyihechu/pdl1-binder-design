#!/usr/bin/env python
"""Phase 13: a physics gate on the 639 both-pass designs that block PD-1, reported as a
sweep so the cost of every cut is visible rather than one line being asserted.

Reads only work/gate/set639.csv (itself built from files earlier phases wrote) and
work/physics/ref4zqk.json for the reference lines.  Folds are the `fold_set` ids of the
both-pass clustering, i.e. the 193 folds the shortlist has; nothing is re-clustered.
"""
import csv, json, itertools
P5 = "/path/to/PROJECT5"
R = list(csv.DictReader(open(f"{P5}/work/gate/set639.csv")))
for r in R:
    for k in ("binder_length", "fold", "count_of_22", "n_epitope_blocked",
              "n_buried_unsat_polar", "n_buried_unsat_polar_binder",
              "net_charge_pH7", "abs_charge", "free_cysteines",
              "n_hbonds_interface", "longest_same_residue_run"):
        r[k] = int(r[k])
    for k in ("occl_frac", "bsa_total"):
        r[k] = float(r[k])
ref = json.load(open(f"{P5}/work/physics/ref4zqk.json"))
NAT_BSA = float(ref["bsa_total"])          # 1570.59
CAND = ["pdl1_71_95_spread_105_job2", "pdl1_50_70_spread_11_job2",
        "pdl1_71_95_nohot_201_job0"]

BUNS = [10, 6, 4, 2]
CHG = [12, 10, 8, 6, 4]
BSA = [("none", 0.0), ("nat", NAT_BSA), ("2000", 2000.0)]

def nf(rs):
    return len(rs), len({r["fold"] for r in rs})

def sel(rs, buns=None, chg=None, bsa=None, cys=None):
    out = rs
    if buns is not None: out = [r for r in out if r["n_buried_unsat_polar"] <= buns]
    if chg  is not None: out = [r for r in out if r["abs_charge"] <= chg]
    if bsa  is not None: out = [r for r in out if r["bsa_total"] >= bsa]
    if cys  is not None: out = [r for r in out if r["free_cysteines"] <= cys]
    return out

res = {"n_start": len(R), "folds_start": nf(R)[1], "nat_bsa": NAT_BSA}
print(f"START: {len(R)} designs, {nf(R)[1]} folds "
      f"(both models accepted them AND they block PD-1)\n")

# ---------- 1. one criterion at a time ----------
print("=== ONE AT A TIME, each applied alone to the 639 ===")
print(f"{'criterion':34s} {'designs':>8s} {'%':>6s} {'folds':>7s} {'%':>6s}")
one = []
def row(label, rs):
    n, f = nf(rs)
    print(f"{label:34s} {n:8d} {100*n/len(R):6.1f} {f:7d} {100*f/nf(R)[1]:6.1f}")
    one.append(dict(criterion=label, designs=n, folds=f))
for b in BUNS:
    row(f"buried unsat polars <= {b}", sel(R, buns=b))
for c in CHG:
    row(f"|net charge| <= {c}", sel(R, chg=c))
row(f"buried area >= {NAT_BSA:.0f} (natural)", sel(R, bsa=NAT_BSA))
row("buried area >= 2000", sel(R, bsa=2000.0))
row("free cysteines = 0", sel(R, cys=0))
res["one_at_a_time"] = one

# ---------- 2. the full grid, stacked ----------
print("\n=== STACKED: buried unsat polars x |net charge|, designs / folds ===")
grid = {}
for bname, bval in BSA:
    print(f"\n-- free cysteines = 0, buried area "
          + ("unconstrained" if bname == "none" else
             f">= {bval:.0f}" + (" (the natural complex)" if bname == "nat" else "")))
    print(f"{'buns \\ |q|':>12s} " + " ".join(f"{c:>12d}" for c in CHG))
    for b in BUNS:
        cells = []
        for c in CHG:
            n, f = nf(sel(R, buns=b, chg=c, bsa=(bval or None), cys=0))
            grid[f"{bname}|{b}|{c}"] = [n, f]
            cells.append(f"{n:>7d} /{f:>3d}")
        print(f"{'<= '+str(b):>12s} " + " ".join(f"{x:>12s}" for x in cells))
res["grid"] = grid
res["grid_axes"] = dict(buns=BUNS, charge=CHG, bsa=[[n, v] for n, v in BSA])

# ---------- 3. incremental cost, in a fixed order ----------
print("\n=== INCREMENTAL, cuts applied in order (middle setting) ===")
order = [("start", dict()), ("free cysteines = 0", dict(cys=0)),
         (f"+ buried area >= {NAT_BSA:.0f}", dict(cys=0, bsa=NAT_BSA)),
         ("+ buried unsat polars <= 6", dict(cys=0, bsa=NAT_BSA, buns=6)),
         ("+ |net charge| <= 8", dict(cys=0, bsa=NAT_BSA, buns=6, chg=8))]
inc = []
for lab, kw in order:
    n, f = nf(sel(R, **kw))
    print(f"{lab:34s} {n:8d} designs {f:7d} folds")
    inc.append(dict(step=lab, designs=n, folds=f))
res["incremental_middle"] = inc

# ---------- 4. the strictest point that still leaves more than one fold ----------
pts = []
for (bname, bval), b, c in itertools.product(BSA, BUNS, CHG):
    n, f = nf(sel(R, buns=b, chg=c, bsa=(bval or None), cys=0))
    if f > 1:
        pts.append(dict(bsa_name=bname, bsa=bval, buns=b, chg=c, n=n, folds=f))
# tightest = not dominated by any other surviving point on all three axes
def dominated(p, q):
    return (q["buns"] <= p["buns"] and q["chg"] <= p["chg"] and q["bsa"] >= p["bsa"]
            and (q["buns"], q["chg"], -q["bsa"]) != (p["buns"], p["chg"], -p["bsa"]))
pareto = [p for p in pts if not any(dominated(p, q) for q in pts)]
pareto.sort(key=lambda p: (p["n"], p["folds"]))
print("\n=== STRICTEST SETTINGS THAT STILL LEAVE MORE THAN ONE FOLD ===")
print("(no other surviving setting is tighter on all three axes at once)")
for p in pareto:
    print(f"  buns <= {p['buns']}, |q| <= {p['chg']}, bsa >= "
          f"{p['bsa']:.0f} ({p['bsa_name']}), cys 0  ->  {p['n']} designs, "
          f"{p['folds']} folds")
res["pareto_multifold"] = pareto

json.dump(res, open(f"{P5}/work/gate/sweep.json", "w"), indent=1)
print(f"\nwrote {P5}/work/gate/sweep.json")

# ---------- 5. where the three candidates sit ----------
print("\n=== THE THREE CURRENT CANDIDATES ===")
print(f"{'design':32s} {'fold':>5s} {'buns':>5s} {'q':>4s} {'|q|':>4s} "
      f"{'bsa':>8s} {'cys':>4s} {'occl':>6s} {'blocked':>8s}")
cand = {}
for d in CAND:
    m = [r for r in R if r["design_id"] == d]
    if not m:
        print(f"{d:32s}  NOT IN THE 639")
        cand[d] = None
        continue
    r = m[0]
    cand[d] = {k: r[k] for k in ("fold", "n_buried_unsat_polar", "net_charge_pH7",
                                 "abs_charge", "bsa_total", "free_cysteines",
                                 "occl_frac", "n_epitope_blocked", "guidance",
                                 "binder_length")}
    print(f"{d:32s} {r['fold']:5d} {r['n_buried_unsat_polar']:5d} "
          f"{r['net_charge_pH7']:4d} {r['abs_charge']:4d} {r['bsa_total']:8.1f} "
          f"{r['free_cysteines']:4d} {r['occl_frac']:6.3f} "
          f"{r['n_epitope_blocked']:>5d}/21")
json.dump(cand, open(f"{P5}/work/gate/candidates.json", "w"), indent=1)
