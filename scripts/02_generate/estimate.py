#!/usr/bin/env python
"""Campaign cost estimate, computed only from the sweep CSV the runs wrote.

Reads work/bench/sweep.csv (produced by collect.sh) and prints:
  - seconds per design at each measured batch size, both sampling-only and total wall
  - the per-length-bin generation cost, from whichever bench specs were measured
  - total GPU-hours for the 9x1100 grid, and Slurm array shapes

Any quantity it cannot derive from the CSV is printed as MISSING, never guessed.

Usage: python estimate.py <sweep.csv> <batch_size> [n_per_cell]
"""
import csv
import sys

path, B = sys.argv[1], int(sys.argv[2])
NPC = int(sys.argv[3]) if len(sys.argv) > 3 else 1100
BINS = {"50-70": ("bench_60", 60), "71-95": ("bench_95", 95), "96-120": ("bench_120", 120)}
GUIDANCE = ["no_hotspots", "focused", "spread"]

rows = [r for r in csv.DictReader(open(path)) if r["n_designs_written"] not in ("", "0")]
by = {}
for r in rows:
    by.setdefault(r["spec"], {})[int(r["batch_size"])] = r

print("== measured ==")
print(f"{'spec':<11}{'B':>4}{'n':>5}{'samp_s':>8}{'wall_s':>8}{'s/design(samp)':>16}"
      f"{'s/design(wall)':>16}{'peakGPU_MiB':>13}")
for spec in sorted(by):
    for b in sorted(by[spec]):
        r = by[spec][b]
        n = int(r["n_designs_written"]); s = float(r["sampling_elapsed_s"]); w = float(r["total_wall_s"])
        print(f"{spec:<11}{b:>4}{n:>5}{s:>8.0f}{w:>8.1f}{s/n:>16.2f}{w/n:>16.2f}{r['peak_gpu_mib']:>13}")

print(f"\n== campaign: 9 cells x {NPC} = {9*NPC} designs, batch_size={B} ==")
total_s = 0.0
missing = []
for label, (spec, L) in BINS.items():
    r = by.get(spec, {}).get(B)
    if r is None:
        missing.append(f"{label} (spec {spec}, batch {B} not measured)")
        continue
    n = int(r["n_designs_written"])
    per = float(r["total_wall_s"]) / n          # total wall: the honest planning number
    cell = per * NPC
    print(f"  {label:<8} ({L} res): {per:6.2f} s/design -> {cell/3600:7.2f} GPU-h per cell, "
          f"{len(GUIDANCE)*cell/3600:7.2f} GPU-h for its 3 guidance cells")
    total_s += len(GUIDANCE) * cell
for m in missing:
    print(f"  MISSING: {m}")
if not missing:
    print(f"\n  GENERATION TOTAL: {total_s/3600:.2f} GPU-hours ({total_s/86400:.2f} GPU-days)")
    for ngpu in (1, 3, 6, 9, 18):
        print(f"    {ngpu:>3} GPUs in a Slurm array -> {total_s/3600/ngpu:6.2f} h wall")
print("\n  SCORING: MISSING - no AF3 per-design cost measured (5B/5C/5D never ran).")
print("  Once measured as t_af3 (s/design, warm daemon), scoring wall =")
print(f"    {9*NPC} x survival_fraction x t_af3 / n_gpus;  pre-oracle filters are expected")
print("    to remove ~nothing for this task (see 6A.1), so survival_fraction ~ 1.0.")
