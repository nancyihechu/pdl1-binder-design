#!/usr/bin/env python
"""Phase 14 figure: MMseqs2 sequence-cluster count against identity threshold, with the
foldseek fold count (193) as a reference line.

Every point is read from the `*_cluster.tsv` files MMseqs2 wrote.  Colour: categorical
slots 1-3 of the dataviz reference palette, unchanged.  The skill's validator could not
be run -- `node` is not installed on this cluster -- but palette.md documents the first
three slots as validating all-pairs in both modes.
"""
import os, json
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

P5 = "/path/to/PROJECT5"
CLU = f"{P5}/work/seqdiv/clu"
IDS = [0.3, 0.5, 0.7, 0.9]
SER = [("m0c0.8", "coverage mode 0, c 0.8  (primary)", "#257de0", "-", "o", 11),
       ("m0c0.5", "coverage mode 0, c 0.5", "#f47230", "--", "s", -17),
       ("m1c0.8", "coverage mode 1, c 0.8", "#00b894", ":", "^", 25)]
INK, INK2, GRID = "#191919", "#666666", "#d9d9d9"
N_DESIGNS, N_FOLDS = 1981, 193


def count(tag):
    with open(f"{CLU}/{tag}_cluster.tsv") as f:
        return len({ln.split("\t")[0] for ln in f})


def main():
    plt.rcParams.update({"font.family": "DejaVu Sans", "figure.facecolor": "white",
                         "axes.facecolor": "white", "savefig.facecolor": "white"})
    fig, ax = plt.subplots(figsize=(9.6, 5.6), dpi=150)
    data = {}
    for key, lab, col, ls, mk, dy in SER:
        ys = [count(f"{key}_id{i}") for i in IDS]
        data[key] = ys
        ax.plot([i * 100 for i in IDS], ys, color=col, lw=2.0, ls=ls, marker=mk,
                ms=8, zorder=4, label=lab, solid_capstyle="round")
        # the three series converge above 70 %, so values are labelled only where
        # they differ; a right-edge direct label would have all three on one point
        for x, y in zip([i * 100 for i in IDS], ys):
            if x <= 50 or key == "m0c0.8":
                ax.annotate(f"{y}", (x, y), xytext=(0, dy),
                            textcoords="offset points", ha="center", fontsize=8.5,
                            color=col)

    for y, txt, c in ((N_DESIGNS, f"{N_DESIGNS:,} designs — every sequence distinct", INK2),
                      (N_FOLDS, f"{N_FOLDS} folds (foldseek, TM 0.5)", INK)):
        ax.axhline(y, color=c, lw=1.4, ls=(0, (6, 4)), zorder=2, alpha=0.85)
        ha, xa, dy = ("right", 94.5, -20) if y == N_DESIGNS else ("left", 30, 8)
        ax.annotate(txt, xy=(xa, y), xytext=(0, dy), textcoords="offset points",
                    fontsize=9.5, color=c, ha=ha)

    ax.set_xlim(25, 95)
    ax.set_ylim(0, 2200)
    ax.set_xticks([i * 100 for i in IDS])
    ax.set_xticklabels([f"{int(i*100)} %" for i in IDS])
    ax.set_xlabel("MMseqs2 minimum sequence identity for clustering", color=INK2,
                  fontsize=10)
    ax.set_ylabel("clusters over the 1,981 both-pass binders", color=INK2, fontsize=10)
    ax.set_title("Sequence clusters vs identity threshold, against the fold count\n"
                 "MMseqs2 18.8cc5c easy-cluster, -s 7.5, cluster-mode 0, "
                 "cluster-reassign, alignment-mode 3",
                 color=INK, fontsize=12.5, loc="left", pad=12)
    ax.grid(True, axis="y", color=GRID, lw=0.6, alpha=0.9)
    ax.set_axisbelow(True)
    for sp in ("top", "right"):
        ax.spines[sp].set_visible(False)
    for sp in ("left", "bottom"):
        ax.spines[sp].set_color(GRID)
    ax.tick_params(colors=INK2, labelsize=9, length=3)
    fig.legend(loc="lower left", bbox_to_anchor=(0.085, 0.015), ncol=3, frameon=False,
               fontsize=9.5, labelcolor=INK, handlelength=2.4, columnspacing=2.0)
    fig.subplots_adjust(left=0.085, right=0.965, top=0.825, bottom=0.215)
    p = f"{P5}/work/seqdiv/seq_clusters_vs_identity.png"
    fig.savefig(p)
    plt.close(fig)
    json.dump(data, open(f"{P5}/work/seqdiv/cluster_counts.json", "w"), indent=1)
    print(f"{os.path.getsize(p):>9d}  {p}")


if __name__ == "__main__":
    main()
