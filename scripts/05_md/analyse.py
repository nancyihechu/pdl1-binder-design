#!/usr/bin/env python
"""Phase 11C: the three stability measurements over 450 ns, their last-20-ns
statistics, and the PNGs.

Inputs are only files a tool wrote:
  <sys>_r<n>_com_binder.xvg   gmx traj -com   on the TARGET-fitted trajectory  (nm)
  <sys>_r<n>_rmsd_binder.xvg  gmx rms         BinderBB fitted on BinderBB      (nm)
  <sys>_r<n>_bsa.csv          freesasa, Phase 10 convention                    (A^2)
  <sys>_r<n>_mindist.xvg      gmx mindist, PBC-aware control                   (nm)

AGREEMENT CRITERION, fixed before looking at the numbers: the three replicates of a
system agree on a measurement if the spread of their last-20-ns means (max - min) is
no larger than the mean within-replicate SD over that same window -- i.e. the
replicates differ by less than each one fluctuates on its own.  Both numbers are
reported either way; nothing is averaged away.
"""
import json, csv
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D

P5 = "/path/to/PROJECT5"
X = f"{P5}/work/md/analysis/xvg"
PNG = f"{P5}/work/md/analysis/png"
SYS = ["4zqk", "spread11", "c8_rep10"]
REPS = [1, 2, 3]
LAST = 30000.0          # ps: "last 20 ns" of a 50 ns run

LABEL = {"4zqk": "4ZQK natural (PD-1)", "spread11": "spread11 design (68 aa)",
         "c8_rep10": "c8_rep10 design (101 aa)"}
# dataviz reference palette, categorical slots 1-3 (light mode), used unchanged.
# These three validate on the all-pairs list in both modes per references/palette.md.
COL = {"4zqk": "#257de0", "spread11": "#f47230", "c8_rep10": "#00b894"}
LS = {1: "-", 2: "--", 3: ":"}
INK, INK2, GRID = "#191919", "#666666", "#d9d9d9"


def xvg(path, col=1):
    d = np.loadtxt(path, comments=["@", "#"])
    return d[:, 0], d[:, col]


def load():
    out = {}
    for s in SYS:
        for r in REPS:
            t, xyz = np.loadtxt(f"{X}/{s}_r{r}_com_binder.xvg",
                                comments=["@", "#"])[:, 0], None
            d = np.loadtxt(f"{X}/{s}_r{r}_com_binder.xvg", comments=["@", "#"])
            disp = np.linalg.norm(d[:, 1:] - d[0, 1:], axis=1) * 10.0        # nm -> A
            tr, rm = xvg(f"{X}/{s}_r{r}_rmsd_binder.xvg")
            rm = rm * 10.0                                                   # nm -> A
            b = np.genfromtxt(f"{X}/{s}_r{r}_bsa.csv", delimiter=",", names=True)
            tm, md = xvg(f"{X}/{s}_r{r}_mindist.xvg")
            out[(s, r)] = dict(t_com=d[:, 0], com=disp, t_rmsd=tr, rmsd=rm,
                               t_bsa=b["time_ps"], bsa=b["bsa_total_A2"],
                               bsa_binder=b["bsa_binder_A2"], t_md=tm, md=md * 10.0)
    return out


def roll(t, y, win_ps=1000.0):
    """centred running mean over win_ps of trajectory time."""
    dt = t[1] - t[0]
    n = max(1, int(round(win_ps / dt)))
    if n % 2 == 0:
        n += 1
    k = np.ones(n) / n
    pad = n // 2
    yp = np.r_[np.full(pad, y[:pad].mean()), y, np.full(pad, y[-pad:].mean())]
    return np.convolve(yp, k, mode="valid")


def stats(D, key, tkey):
    """per-replicate last-20-ns mean/SD, then the across-replicate spread."""
    out = {}
    for s in SYS:
        per = []
        for r in REPS:
            t, y = D[(s, r)][tkey], D[(s, r)][key]
            m = t >= LAST
            per.append(dict(rep=r, n=int(m.sum()), mean=float(y[m].mean()),
                            sd=float(y[m].std(ddof=1)), min=float(y[m].min()),
                            max=float(y[m].max()),
                            final=float(y[-1]), traj_max=float(y.max())))
        means = np.array([p["mean"] for p in per])
        sds = np.array([p["sd"] for p in per])
        spread = float(means.max() - means.min())
        within = float(sds.mean())
        out[s] = dict(per_replicate=per,
                      mean_of_means=float(means.mean()),
                      sd_of_means=float(means.std(ddof=1)),
                      spread_across_reps=spread,
                      mean_within_rep_sd=within,
                      agree=bool(spread <= within),
                      ratio_spread_over_within=float(spread / within) if within else None)
    return out


def panel(ax, D, key, tkey, ylab, title, smooth=True):
    for s in SYS:
        for r in REPS:
            t, y = D[(s, r)][tkey] / 1000.0, D[(s, r)][key]
            ax.plot(t, y, color=COL[s], lw=0.7, alpha=0.22, zorder=1,
                    solid_capstyle="round")
            yy = roll(D[(s, r)][tkey], y) if smooth else y
            ax.plot(t, yy, color=COL[s], lw=2.0, ls=LS[r], alpha=0.95, zorder=3,
                    solid_capstyle="round", dash_capstyle="round")
    ax.axvspan(LAST / 1000.0, 50, color="#191919", alpha=0.04, zorder=0, lw=0)
    ax.set_xlim(0, 50)
    ax.set_xlabel("time (ns)   \u2014   shaded band = the last 20 ns, the window every "
                  "mean below is taken over", color=INK2, fontsize=9.5)
    ax.set_ylabel(ylab, color=INK2, fontsize=10)
    ax.set_title(title, color=INK, fontsize=12.5, loc="left", pad=10)
    ax.grid(True, color=GRID, lw=0.6, alpha=0.9); ax.set_axisbelow(True)
    for sp in ("top", "right"):
        ax.spines[sp].set_visible(False)
    for sp in ("left", "bottom"):
        ax.spines[sp].set_color(GRID)
    ax.tick_params(colors=INK2, labelsize=9, length=3)


def direct_labels(ax, D, key, tkey):
    """one label per system at the right edge: the relief rule for the two
    low-contrast hues, and it removes any need to read colour alone."""
    xmax = ax.get_xlim()[1]
    pos = []
    for s in SYS:
        ys = [roll(D[(s, r)][tkey], D[(s, r)][key])[-1] for r in REPS]
        pos.append((float(np.mean(ys)), s))
    pos.sort()
    lo, hi = ax.get_ylim()
    gap = (hi - lo) * 0.085
    for i in range(1, len(pos)):
        if pos[i][0] - pos[i - 1][0] < gap:
            pos[i] = (pos[i - 1][0] + gap, pos[i][1])
    for yv, s in pos:
        ax.annotate(LABEL[s], xy=(xmax, yv), xytext=(6, 0),
                    textcoords="offset points", va="center", ha="left",
                    fontsize=9, color=INK, annotation_clip=False)


def legends(fig):
    """Legends go UNDER the plot, in figure coordinates: in-axes placement collided
    with the data in the interface-area figure, and the bottom strip is always free."""
    h1 = [Line2D([], [], color=COL[s], lw=2.6, label=LABEL[s]) for s in SYS]
    h2 = [Line2D([], [], color=INK2, lw=1.8, ls=LS[r], label=f"replicate {r}")
          for r in REPS]
    fig.legend(handles=h1, loc="lower left", bbox_to_anchor=(0.082, 0.062), ncol=3,
               frameon=False, fontsize=9.5, labelcolor=INK, handlelength=1.9,
               columnspacing=2.2)
    fig.legend(handles=h2, loc="lower left", bbox_to_anchor=(0.082, 0.004), ncol=3,
               frameon=False, fontsize=8.5, labelcolor=INK2, handlelength=2.4,
               columnspacing=2.2)


FIGS = [("com", "t_com", u"binder COM displacement (Å)",
         "1. Does the binder slide off?  Binder centre-of-mass displacement\n"
         "fitted on the target backbone — 3 systems × 3 replicates, 50 ns each",
         "md_1_com_displacement"),
        ("bsa", "t_bsa", u"buried interface area (Å²)",
         "2. Does the grip hold?  Interface buried area, Phase 10 convention\n"
         "freesasa ProtOr, dSASA on both partners — sampled every 50 ps",
         "md_2_interface_area"),
        ("rmsd", "t_rmsd", u"binder internal backbone RMSD (Å)",
         "3. Does the binder stay folded?  Binder backbone RMSD\n"
         "binder fitted on itself, reference = its own t = 0 structure",
         "md_3_binder_rmsd")]


def main():
    D = load()
    plt.rcParams.update({"font.family": "DejaVu Sans", "figure.facecolor": "white",
                         "axes.facecolor": "white", "savefig.facecolor": "white"})
    written = []
    allstats = {}
    for key, tkey, ylab, title, name in FIGS:
        fig, ax = plt.subplots(figsize=(9.6, 5.0), dpi=150)
        panel(ax, D, key, tkey, ylab, title)
        fig.subplots_adjust(left=0.085, right=0.745, top=0.845, bottom=0.255)
        legends(fig)
        direct_labels(ax, D, key, tkey)
        p = f"{PNG}/{name}.png"
        fig.savefig(p); plt.close(fig)
        written.append(p)
        allstats[key] = stats(D, key, tkey)

    # control figure: PBC-aware target-binder minimum distance
    fig, ax = plt.subplots(figsize=(9.6, 5.0), dpi=150)
    panel(ax, D, "md", "t_md", u"target–binder minimum distance (Å)",
          "Control: PBC-aware minimum heavy-atom distance between target and binder\n"
          "a dissociation would show here as a rise; nothing else in this analysis would",
          smooth=True)
    fig.subplots_adjust(left=0.085, right=0.745, top=0.845, bottom=0.255)
    legends(fig)
    direct_labels(ax, D, "md", "t_md")
    p = f"{PNG}/md_0_mindist_control.png"
    fig.savefig(p); plt.close(fig)
    written.append(p)
    allstats["mindist"] = stats(D, "md", "t_md")

    # summary: per-replicate last-20-ns means, three panels, one dot per replicate
    fig, axs = plt.subplots(1, 3, figsize=(11.2, 4.2), dpi=150)
    for ax, (key, tkey, ylab, _t, _n) in zip(axs, FIGS):
        for i, s in enumerate(SYS):
            st = allstats[key][s]
            ys = [p["mean"] for p in st["per_replicate"]]
            es = [p["sd"] for p in st["per_replicate"]]
            for j, (y, e) in enumerate(zip(ys, es)):
                ax.errorbar(i + (j - 1) * 0.17, y, yerr=e, fmt="o", ms=8.5,
                            color=COL[s], ecolor=COL[s], elinewidth=1.4, capsize=3,
                            mfc=COL[s], mec="white", mew=1.6, alpha=0.95, zorder=3)
            ax.plot([i - 0.28, i + 0.28], [st["mean_of_means"]] * 2, color=INK,
                    lw=1.6, alpha=0.75, zorder=4)
        ax.set_xticks(range(len(SYS)))
        ax.set_xticklabels(["4ZQK\nnatural", "spread11", "c8_rep10"], fontsize=9,
                           color=INK)
        ax.set_ylabel(ylab, color=INK2, fontsize=9.5)
        ax.grid(True, axis="y", color=GRID, lw=0.6); ax.set_axisbelow(True)
        for sp in ("top", "right"):
            ax.spines[sp].set_visible(False)
        for sp in ("left", "bottom"):
            ax.spines[sp].set_color(GRID)
        ax.tick_params(colors=INK2, labelsize=9, length=3)
        ax.set_xlim(-0.5, len(SYS) - 0.5)
    axs[0].set_title("binder COM displacement", color=INK, fontsize=11, loc="left")
    axs[1].set_title("buried interface area", color=INK, fontsize=11, loc="left")
    axs[2].set_title("binder internal RMSD", color=INK, fontsize=11, loc="left")
    fig.suptitle("Last 20 ns of each replicate: one dot per replicate, bar = error of "
                 "one SD within that replicate, black line = mean of the three",
                 color=INK, fontsize=10.5, x=0.012, ha="left", y=0.985)
    fig.tight_layout(rect=(0, 0, 1, 0.92))
    p = f"{PNG}/md_4_last20ns_summary.png"
    fig.savefig(p); plt.close(fig)
    written.append(p)

    # tidy per-replicate CSV + the stats json
    with open(f"{P5}/work/md/analysis/csv/last20ns_per_replicate.csv", "w",
              newline="") as f:
        w = csv.writer(f)
        w.writerow(["measurement", "system", "replicate", "n_frames_window",
                    "mean", "sd_within", "min", "max", "value_at_50ns",
                    "max_over_whole_traj", "units"])
        U = {"com": "A", "bsa": "A^2", "rmsd": "A", "mindist": "A"}
        for key in ["com", "bsa", "rmsd", "mindist"]:
            for s in SYS:
                for p_ in allstats[key][s]["per_replicate"]:
                    w.writerow([key, s, p_["rep"], p_["n"], f"{p_['mean']:.3f}",
                                f"{p_['sd']:.3f}", f"{p_['min']:.3f}",
                                f"{p_['max']:.3f}", f"{p_['final']:.3f}",
                                f"{p_['traj_max']:.3f}", U[key]])
    json.dump(allstats, open(f"{P5}/work/md/analysis/csv/stats.json", "w"), indent=1)

    for key in ["com", "bsa", "rmsd", "mindist"]:
        print(f"\n===== {key} =====")
        for s in SYS:
            st = allstats[key][s]
            per = "  ".join(f"r{p['rep']}={p['mean']:.2f}+-{p['sd']:.2f}"
                            for p in st["per_replicate"])
            print(f"{s:9s} {per}   mean={st['mean_of_means']:.2f}  "
                  f"spread={st['spread_across_reps']:.2f}  "
                  f"within={st['mean_within_rep_sd']:.2f}  "
                  f"AGREE={st['agree']} (ratio {st['ratio_spread_over_within']:.2f})")
    print()
    import os
    for p_ in written:
        print(f"{os.path.getsize(p_):>9d}  {p_}")


if __name__ == "__main__":
    main()
