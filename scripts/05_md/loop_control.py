#!/usr/bin/env python
"""Control figure: how much of 4ZQK PD-1's internal backbone RMSD is the 8-residue
loop (auth 85-92) that MODELLER built into the crystal's unmodelled gap, rather than
the protein coming apart.  Same gmx rms call, one index group narrower."""
import json
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D

P5 = "/path/to/PROJECT5"
X = f"{P5}/work/md/analysis/xvg"
LS = {1: "-", 2: "--", 3: ":"}
INK, INK2, GRID = "#191919", "#666666", "#d9d9d9"
C_ALL, C_NO = "#257de0", "#6a4ce2"          # palette slots 1 and 7


def roll(t, y, win=1000.0):
    n = max(1, int(round(win / (t[1] - t[0]))));  n += (n % 2 == 0)
    pad = n // 2
    yp = np.r_[np.full(pad, y[:pad].mean()), y, np.full(pad, y[-pad:].mean())]
    return np.convolve(yp, np.ones(n) / n, mode="valid")


plt.rcParams.update({"font.family": "DejaVu Sans", "figure.facecolor": "white",
                     "axes.facecolor": "white", "savefig.facecolor": "white"})
fig, ax = plt.subplots(figsize=(9.6, 5.0), dpi=150)
out = {}
for r in (1, 2, 3):
    a = np.loadtxt(f"{X}/4zqk_r{r}_rmsd_binder.xvg", comments=["@", "#"])
    b = np.loadtxt(f"{X}/4zqk_r{r}_rmsd_binder_noloop.xvg", comments=["@", "#"])
    t = a[:, 0] / 1000.0
    for y, c, k in ((a[:, 1] * 10, C_ALL, "all"), (b[:, 1] * 10, C_NO, "noloop")):
        ax.plot(t, y, color=c, lw=0.7, alpha=0.20, zorder=1)
        ax.plot(t, roll(a[:, 0], y), color=c, lw=2.0, ls=LS[r], zorder=3)
        m = a[:, 0] >= 30000
        out.setdefault(k, []).append(float(y[m].mean()))
        out.setdefault(k + "_sd", []).append(float(y[m].std(ddof=1)))
ax.axvspan(30, 50, color="#191919", alpha=0.04, zorder=0, lw=0)
ax.set_xlim(0, 50)
ax.set_xlabel("time (ns)   —   shaded band = the last 20 ns", color=INK2, fontsize=9.5)
ax.set_ylabel(u"PD-1 internal backbone RMSD (Å)", color=INK2, fontsize=10)
ax.set_title("Control: the natural binder's apparent unfolding is the rebuilt loop\n"
             "4ZQK PD-1, with and without the 8 residues (auth 85–92) MODELLER "
             "built into the crystal's gap", color=INK, fontsize=12.5, loc="left", pad=10)
ax.grid(True, color=GRID, lw=0.6); ax.set_axisbelow(True)
for s in ("top", "right"):
    ax.spines[s].set_visible(False)
for s in ("left", "bottom"):
    ax.spines[s].set_color(GRID)
ax.tick_params(colors=INK2, labelsize=9, length=3)
fig.subplots_adjust(left=0.085, right=0.70, top=0.825, bottom=0.235)
h1 = [Line2D([], [], color=C_ALL, lw=2.6, label="all 114 residues"),
      Line2D([], [], color=C_NO, lw=2.6, label="excluding the rebuilt loop 85–92")]
h2 = [Line2D([], [], color=INK2, lw=1.8, ls=LS[r], label=f"replicate {r}") for r in (1, 2, 3)]
fig.legend(handles=h1, loc="lower left", bbox_to_anchor=(0.082, 0.062), ncol=2,
           frameon=False, fontsize=9.5, labelcolor=INK, handlelength=1.9, columnspacing=2.2)
fig.legend(handles=h2, loc="lower left", bbox_to_anchor=(0.082, 0.004), ncol=3,
           frameon=False, fontsize=8.5, labelcolor=INK2, handlelength=2.4, columnspacing=2.2)
for lab, c, ys in (("all 114 residues", C_ALL, out["all"]),
                   ("excluding loop 85–92", C_NO, out["noloop"])):
    ax.annotate(lab, xy=(50, float(np.mean(ys))), xytext=(6, 0),
                textcoords="offset points", va="center", fontsize=9, color=INK,
                annotation_clip=False)
p = f"{P5}/work/md/analysis/png/md_3b_4zqk_loop_control.png"
fig.savefig(p); plt.close(fig)
res = {k: dict(per_replicate=[round(v, 3) for v in out[k]],
               sd_within=[round(v, 3) for v in out[k + "_sd"]],
               mean=round(float(np.mean(out[k])), 3),
               spread=round(float(max(out[k]) - min(out[k])), 3),
               mean_within_sd=round(float(np.mean(out[k + "_sd"])), 3))
       for k in ("all", "noloop")}
for k in res:
    res[k]["agree"] = bool(res[k]["spread"] <= res[k]["mean_within_sd"])
json.dump(res, open(f"{P5}/work/md/analysis/csv/loop_control.json", "w"), indent=1)
print(json.dumps(res, indent=1))
import os
print(os.path.getsize(p), p)
