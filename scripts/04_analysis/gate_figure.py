#!/usr/bin/env python
"""Phase 13 figure: survivors against each threshold.

Every bar is read from work/gate/sweep.json, which sweep.py wrote; nothing is
recomputed here.  Two series, designs and folds, both plain counts, so they share one
axis -- no second scale anywhere.

Colour: categorical slots 1 and 2 of the dataviz reference palette (#257de0, #f47230),
unchanged, the same pair the Phase 11C figures use.  The skill's validator could NOT be
run -- `node` is not installed anywhere on this cluster -- but palette.md documents the
first three slots as validating all-pairs in both modes, so the pair needs no re-stepping.
"""
import json
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

P5 = "/path/to/PROJECT5"
S = json.load(open(f"{P5}/work/gate/sweep.json"))
C_D, C_F = "#257de0", "#f47230"          # designs, folds
INK, INK2, GRID = "#191919", "#666666", "#d9d9d9"
one = {r["criterion"]: r for r in S["one_at_a_time"]}
N0, F0 = S["n_start"], S["folds_start"]

PANELS = [
    ("buried unsatisfied polar atoms",
     [("no cut", N0, F0)] +
     [(f"≤ {b}", one[f"buried unsat polars <= {b}"]["designs"],
       one[f"buried unsat polars <= {b}"]["folds"]) for b in S["grid_axes"]["buns"]],
     "the natural complex is 2"),
    ("|net charge| at pH 7",
     [("no cut", N0, F0)] +
     [(f"≤ {c}", one[f"|net charge| <= {c}"]["designs"],
       one[f"|net charge| <= {c}"]["folds"]) for c in S["grid_axes"]["charge"]],
     "the natural complex is +2"),
    ("buried area, and free cysteines",
     [("no cut", N0, F0),
      (f"≥ {S['nat_bsa']:.0f} Å²",
       one[f"buried area >= {S['nat_bsa']:.0f} (natural)"]["designs"],
       one[f"buried area >= {S['nat_bsa']:.0f} (natural)"]["folds"]),
      ("≥ 2000 Å²", one["buried area >= 2000"]["designs"],
       one["buried area >= 2000"]["folds"]),
      ("free Cys = 0", one["free cysteines = 0"]["designs"],
       one["free cysteines = 0"]["folds"])],
     "the natural complex buries 1,571 Å² and has 0 free Cys"),
    ("stacked, in order",
     list(zip(["start", "free Cys = 0", "+ area \u2265 1571", "+ unsat \u2264 6",
               "+ |q| \u2264 8"],
              [s["designs"] for s in S["incremental_middle"]],
              [s["folds"] for s in S["incremental_middle"]])),
     "each cut applied on top of the ones before it"),
]


def main():
    plt.rcParams.update({"font.family": "DejaVu Sans", "figure.facecolor": "white",
                         "axes.facecolor": "white", "savefig.facecolor": "white"})
    fig, axes = plt.subplots(2, 2, figsize=(12.0, 8.2), dpi=150)
    for ax, (title, data, note) in zip(axes.ravel(), PANELS):
        lab = [d[0] for d in data]
        dz = np.array([d[1] for d in data], float)
        fz = np.array([d[2] for d in data], float)
        x = np.arange(len(lab))
        w = 0.38
        ax.bar(x - w / 2 - 0.012, dz, w, color=C_D, label="designs", zorder=3)
        ax.bar(x + w / 2 + 0.012, fz, w, color=C_F, label="distinct folds", zorder=3)
        for xi, v in zip(x - w / 2 - 0.012, dz):
            ax.annotate(f"{int(v)}", (xi, v), xytext=(0, 3), textcoords="offset points",
                        ha="center", va="bottom", fontsize=8.5, color=INK)
        for xi, v in zip(x + w / 2 + 0.012, fz):
            ax.annotate(f"{int(v)}", (xi, v), xytext=(0, 3), textcoords="offset points",
                        ha="center", va="bottom", fontsize=8.5, color=INK)
        ax.set_xticks(x)
        ax.set_xticklabels(lab, fontsize=9, color=INK2)
        ax.set_ylim(0, max(dz) * 1.17)
        ax.set_title(title, loc="left", fontsize=11.5, color=INK, pad=16)
        ax.annotate(note, xy=(0, 1.012), xycoords="axes fraction", fontsize=8.5,
                    color=INK2, ha="left", va="bottom")
        ax.grid(True, axis="y", color=GRID, lw=0.6, alpha=0.9)
        ax.set_axisbelow(True)
        for sp in ("top", "right"):
            ax.spines[sp].set_visible(False)
        for sp in ("left", "bottom"):
            ax.spines[sp].set_color(GRID)
        ax.tick_params(colors=INK2, labelsize=8.5, length=3)
        ax.set_ylabel("surviving", color=INK2, fontsize=9.5)

    fig.suptitle("Physics gate on the 639 designs both models accepted and that block "
                 "PD-1\neach criterion alone (first three panels), then stacked",
                 x=0.045, y=0.985, ha="left", fontsize=13.5, color=INK)
    h, l = axes[0][0].get_legend_handles_labels()
    fig.legend(h, l, loc="lower left", bbox_to_anchor=(0.045, 0.008), ncol=2,
               frameon=False, fontsize=10, labelcolor=INK, handlelength=1.4)
    fig.text(0.985, 0.018,
             "all 639 start from 164 folds   |   no threshold here is a measurement; "
             "the natural complex's own value is noted under each panel title",
             fontsize=8.5, color=INK2, ha="right", va="bottom")
    fig.subplots_adjust(left=0.055, right=0.985, top=0.855, bottom=0.105, hspace=0.46,
                        wspace=0.14)
    p = f"{P5}/work/gate/gate_sweep.png"
    fig.savefig(p)
    plt.close(fig)
    import os
    print(f"{os.path.getsize(p):>9d}  {p}")


if __name__ == "__main__":
    main()
