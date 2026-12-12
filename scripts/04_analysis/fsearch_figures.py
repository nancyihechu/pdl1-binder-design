#!/usr/bin/env python
"""Two figures, 150 dpi, white background. Colours are categorical slots 1-3 of the
dataviz reference palette, unchanged from every earlier figure in this project.
"""
import json, csv, statistics as st
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

P5 = "/path/to/PROJECT5"
C1, C2, C3 = "#257de0", "#f47230", "#00b894"
INK, MID, GRID = "#191919", "#666666", "#d9d9d9"
plt.rcParams.update({"figure.facecolor": "white", "axes.facecolor": "white",
                     "font.size": 10, "axes.edgecolor": MID, "axes.labelcolor": INK,
                     "text.color": INK, "xtick.color": MID, "ytick.color": MID,
                     "axes.spines.top": False, "axes.spines.right": False})

def tidy(ax):
    ax.grid(axis="y", color=GRID, lw=.7); ax.set_axisbelow(True)

# ---------------- FIGURE 1 : sequence clusters, 9,900 vs 1,981 ----------------
cc = json.load(open(f"{P5}/work/seqdiv9900/cluster_counts.json"))
IDS = [90, 70, 50, 30]
a = [cc["counts"][f"covmode0_c0.8_id{i/100:.1f}"]["all9900"] for i in IDS]
b = [cc["counts"][f"covmode0_c0.8_id{i/100:.1f}"]["bothpass1981"] for i in IDS]
a5 = [cc["counts"][f"covmode0_c0.5_id{i/100:.1f}"]["all9900"] for i in IDS]

fig, (ax, ax2) = plt.subplots(1, 2, figsize=(9.6, 4.6))
ax.plot(IDS, a, "o-", color=C1, lw=2.2, ms=6, label="all 9,900 generated")
ax.plot(IDS, a5, "o--", color=C1, lw=1.4, ms=4, alpha=.55,
        label="all 9,900, coverage −c 0.5")
ax.plot(IDS, b, "o-", color=C2, lw=2.2, ms=6, label="1,981 both-pass")
ax.axhline(561, color=C3, lw=1.6, ls=":")
ax.axhline(193, color=C3, lw=1.6, ls=":")
ax.text(89, 561 + 170, "561 structural folds (9,900)", color=C3, fontsize=8.5, va="bottom")
ax.text(89, 193 - 170, "193 structural folds (1,981)", color=C3, fontsize=8.5, va="top")
for x, y in zip(IDS, a):
    ax.annotate(f"{y:,}", (x, y), textcoords="offset points", xytext=(0, 9),
                ha="center", fontsize=8.5, color=C1)
for x, y in zip(IDS, b):
    ax.annotate(f"{y:,}", (x, y), textcoords="offset points", xytext=(0, -15),
                ha="center", fontsize=8.5, color=C2)
ax.set_xticks(IDS); ax.set_xticklabels([f"{i}%" for i in IDS]); ax.invert_xaxis()
ax.set_xlabel("MMseqs2 minimum sequence identity")
ax.set_ylabel("sequence clusters")
ax.set_ylim(0, 11200); tidy(ax)
ax.set_title("Sequence clusters vs identity threshold\n"
             "cov-mode 0, −c 0.8, −s 7.5 (dashed: −c 0.5)", fontsize=10.5, loc="left")
ax.legend(frameon=False, fontsize=8.5, loc="center left")

ax2.plot(IDS, [x / 9900 for x in a], "o-", color=C1, lw=2.2, ms=6, label="all 9,900")
ax2.plot(IDS, [x / 1981 for x in b], "o-", color=C2, lw=2.2, ms=6, label="1,981 both-pass")
ax2.axhline(561 / 9900, color=C3, lw=1.6, ls=":")
ax2.text(31, 561 / 9900 + .025, "structural folds per design, 9,900", color=C3,
         fontsize=8.5, ha="right")
for x, y in zip(IDS, [x / 9900 for x in a]):
    ax2.annotate(f"{y:.2f}", (x, y), textcoords="offset points", xytext=(0, -16),
                 ha="center", fontsize=8.5, color=C1)
for x, y in zip(IDS, [x / 1981 for x in b]):
    ax2.annotate(f"{y:.2f}", (x, y), textcoords="offset points", xytext=(0, 10),
                 ha="center", fontsize=8.5, color=C2)
ax2.set_xticks(IDS); ax2.set_xticklabels([f"{i}%" for i in IDS]); ax2.invert_xaxis()
ax2.set_xlabel("MMseqs2 minimum sequence identity")
ax2.set_ylabel("sequence clusters per design")
ax2.set_ylim(0, 1.09); tidy(ax2)
ax2.set_title("Same, normalised by set size\n(1.00 = every design its own sequence)",
              fontsize=10.5, loc="left")
ax2.legend(frameon=False, fontsize=8.5, loc="center left")
fig.tight_layout()
f1 = f"{P5}/work/seqdiv9900/seq_clusters_9900.png"
fig.savefig(f1, dpi=150); plt.close(fig)

# ---------------- FIGURE 2 : TM-score against PD-1, with the PD-L1 control ----------
tm = json.load(open(f"{P5}/work/fsearch/tm_summary.json"))
rows = [r for r in csv.DictReader(open(f"{P5}/work/fsearch/pd1_tm_per_design.csv"))
        if r["in_the_9900"] == "1"]
pd1 = np.array([float(r["ttm_pd1_crystal"]) for r in rows])
pdl1 = np.array([float(r["ttm_pdl1_control"]) for r in rows])
L = np.array([int(r["qlen"]) for r in rows])

fig, (ax, ax2) = plt.subplots(1, 2, figsize=(10.0, 4.6))
bins = np.arange(0, 1.001, 0.025)
ax.hist(pd1, bins=bins, color=C1, alpha=.75, label="vs PD-1 (4ZQK chain B)")
ax.hist(pdl1, bins=bins, histtype="step", lw=2.0, color=C2,
        label="vs PD-L1 chain A (control)")
ax.axvline(0.5, color=INK, lw=1.4, ls="--")
ax.text(0.485, ax.get_ylim()[1] * .55, "TM 0.5\nsame-fold convention",
        fontsize=8.5, va="center", ha="right", color=INK)
ax.set_xlabel("TM-score, normalised by the reference (ttmscore)")
ax.set_ylabel("designs")
ax.set_title("All 9,900 designed binder backbones vs PD-1\n"
             f"≥0.5: {tm['specificity_control']['ge0p5_vs_pd1']:,} vs PD-1, "
             f"{tm['specificity_control']['ge0p5_vs_pdl1']:,} vs the control",
             fontsize=10.5, loc="left")
tidy(ax); ax.grid(axis="y", color=GRID, lw=.7)
ax.legend(frameon=False, fontsize=8.5, loc="upper right")

dec = tm["specificity_detail"]["ttm_by_length_decade"]
xs = sorted(int(k) for k in dec)
med = [dec[str(k)]["median"] for k in xs]
ge = [100 * dec[str(k)]["ge0p5"] / dec[str(k)]["n"] for k in xs]
ax2.plot(xs, med, "o-", color=C1, lw=2.2, ms=6, label="median TM-score vs PD-1")
ax2.axhline(0.5, color=INK, lw=1.2, ls="--")
for x, y in zip(xs, med):
    ax2.annotate(f"{y:.2f}", (x, y), textcoords="offset points", xytext=(0, 11),
                 ha="center", fontsize=8.5, color=C1)
ax2.plot(xs, [g / 100 for g in ge], "s-", color=C2, lw=2.0, ms=5,
         label="fraction reaching TM ≥ 0.5")
for x, g in zip(xs, ge):
    dy = 10 if g < 5 else -16
    ax2.annotate(f"{g:.0f}%", (x, g / 100), textcoords="offset points", xytext=(0, dy),
                 ha="center", fontsize=8.5, color=C2)
ax2.set_xlabel("binder length (10-residue bands, label = band start)")
ax2.set_ylabel("TM-score vs PD-1   /   fraction ≥ 0.5")
ax2.set_ylim(0, 1.05); ax2.set_xticks(xs); tidy(ax2)
ax2.set_title("It tracks LENGTH, not PD-1\n"
              f"Pearson(length, TM) = "
              f"+{tm['specificity_detail']['spearman_like_pearson_len_vs_ttm']:.2f}",
              fontsize=10.5, loc="left")
ax2.legend(frameon=False, fontsize=8.5, loc="upper left")
fig.tight_layout()
f2 = f"{P5}/work/fsearch/tm_vs_pd1.png"
fig.savefig(f2, dpi=150); plt.close(fig)
print("wrote", f1); print("wrote", f2)
