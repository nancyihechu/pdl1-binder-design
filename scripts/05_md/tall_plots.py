#!/usr/bin/env python
"""Phase 11C: the same three curve figures, re-laid out for a narrow side panel.

600 x 1400 px at 150 dpi.  Same data, same files, same colours, same smoothing and the
same last-20-ns band as the 1440 x 750 versions written by analyse.py -- this module
imports analyse.py's own loader and panel so there is one implementation, not two.
The wide figures are NOT touched.

What changes, and why:
  - the two-line titles are re-wrapped to three short lines, because a 4-inch-wide
    figure cannot carry a 70-character title;
  - the right-edge direct labels are dropped.  They need ~25 % of the width, which at
    600 px leaves a 250 px plot, and in the COM and RMSD figures two of the three
    systems overlap, so moving them inside the axes would put them on top of the data.
    The legend below carries the colour key instead, with the text itself coloured so
    the key does not rest on the swatch alone;
  - the legend is stacked in two columns under the axes rather than spread across six
    slots, which does not fit at this width.
"""
import os, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
import analyse as A

TALL = [("com", "t_com", u"binder COM displacement (Å)",
         "1. Does the binder slide off?\nBinder centre-of-mass displacement,\n"
         "fitted on the target backbone",
         "md_1_com_displacement_tall"),
        ("bsa", "t_bsa", u"buried interface area (Å²)",
         "2. Does the grip hold?\nInterface buried area, the Phase 10\n"
         "convention (freesasa, ProtOr)",
         "md_2_interface_area_tall"),
        ("rmsd", "t_rmsd", u"binder internal backbone RMSD (Å)",
         "3. Does the binder stay folded?\nBinder backbone RMSD, the binder\n"
         "fitted on itself",
         "md_3_binder_rmsd_tall")]


def tall_panel(ax, D, key, tkey, ylab, title):
    A.panel(ax, D, key, tkey, ylab, title)      # same curves, same band, same smoothing
    ax.set_title(title, color=A.INK, fontsize=10.5, loc="left", pad=8)
    ax.set_xlabel("time (ns)\nshaded band = the last 20 ns", color=A.INK2, fontsize=8.5)
    ax.set_ylabel(ylab, color=A.INK2, fontsize=9.5)
    ax.tick_params(colors=A.INK2, labelsize=8.5, length=3)
    ax.set_xticks([0, 10, 20, 30, 40, 50])


def tall_legend(fig):
    h1 = [Line2D([], [], color=A.COL[s], lw=2.6, label=A.LABEL[s]) for s in A.SYS]
    h2 = [Line2D([], [], color=A.INK2, lw=1.8, ls=A.LS[r], label=f"replicate {r}")
          for r in A.REPS]
    l1 = fig.legend(handles=h1, loc="lower left", bbox_to_anchor=(0.045, 0.082),
                    ncol=1, frameon=False, fontsize=8.5, handlelength=1.8,
                    labelspacing=0.45)
    for t, s in zip(l1.get_texts(), A.SYS):     # colour the text, not just the swatch
        t.set_color(A.COL[s])
    fig.legend(handles=h2, loc="lower left", bbox_to_anchor=(0.045, 0.022), ncol=3,
               frameon=False, fontsize=8.0, labelcolor=A.INK2, handlelength=1.8,
               columnspacing=1.1)


def main():
    D = A.load()
    plt.rcParams.update({"font.family": "DejaVu Sans", "figure.facecolor": "white",
                         "axes.facecolor": "white", "savefig.facecolor": "white"})
    out = []
    for key, tkey, ylab, title, name in TALL:
        fig, ax = plt.subplots(figsize=(4.0, 9.3333), dpi=150)   # -> 600 x 1400 px
        tall_panel(ax, D, key, tkey, ylab, title)
        fig.subplots_adjust(left=0.235, right=0.965, top=0.915, bottom=0.215)
        tall_legend(fig)
        p = f"{A.PNG}/{name}.png"
        fig.savefig(p)
        plt.close(fig)
        out.append(p)
    for p in out:
        print(f"{os.path.getsize(p):>9d}  {p}")


if __name__ == "__main__":
    main()
