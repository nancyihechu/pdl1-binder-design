# PD-L1 binder design

**De novo mini-binders designed against the PD-1 epitope of PD-L1 with RFD4-Proteina, filtered by two independent structure predictors, and stress-tested with 450 ns of molecular dynamics.**

<p align="center">
  <img src="media/spread11_surface.gif" width="800" alt="50 ns of molecular dynamics: the natural PD-1/PD-L1 complex (left) beside designed binder spread11 on PD-L1 (right). PD-L1 is grey, its PD-1 contact epitope red, the binder translucent."><br>
  <em><b>Left:</b> the natural PD-1/PD-L1 complex. <b>Right:</b> designed binder <code>spread11</code> (68 residues) on the same epitope.<br>
  PD-L1 grey, its 22 PD-1 contact residues red, binder translucent. 50 ns, one camera, no per-frame fitting.</em>
</p>

<p align="center">
  <img src="media/c8_rep10_surface.gif" width="720" alt="The same comparison for designed binder c8_rep10, a 101-residue binder, against the natural complex."><br>
  <em>The same comparison for <code>c8_rep10</code> (101 residues), the campaign's strongest epitope blocker.</em>
</p>

Ribbon versions of both: [`media/spread11_ribbon.gif`](media/spread11_ribbon.gif) · [`media/c8_rep10_ribbon.gif`](media/c8_rep10_ribbon.gif)

---

## Why PD-L1

PD-L1 is the ligand half of the PD-1/PD-L1 checkpoint. When a tumour cell
displays PD-L1 and it engages PD-1 on a T cell, the T cell is switched off —
which is how many tumours evade an immune response. Blocking that contact is the
mechanism behind approved antibody drugs such as atezolizumab and pembrolizumab.

Antibodies are large, expensive to make, and poor at reaching the inside of a
solid tumour. A small designed protein that covers the same patch of PD-L1
would be cheaper to produce, more stable, and able to penetrate tissue — which
is why *de novo* mini-binders against this target are an active design problem.

The natural interaction is also a useful yardstick: it is a **well-characterised
but weak interaction, K<sub>d</sub> ≈ 8.2 µM** (Cheng et al., *JBC* 2013), and
there is a crystal structure of the complex ([PDB 4ZQK](https://www.rcsb.org/structure/4ZQK))
to measure everything against.

**The target was PD-L1 alone.** PD-1's sequence and structure were never shown
to the generator — only PD-L1's backbone, its sequence, and in some arms a
handful of hotspot atoms. PD-1 is used solely as a reference and as a control.

## Pipeline

```
     PD-L1 chain A (4ZQK)                       3 x 3 design campaign
     + 3 or 7 hotspot atoms         ─────>      3 length bins  x  3 hotspot settings
     + target backbone & sequence               1,100 designs per cell = 9,900
                                                      │
                   ┌──────────────────────────────────┴──────────────────────────┐
                   ▼                                                             ▼
          AlphaFold 3 refolding                                    AlphaFold2-Multimer v3
          min interface PAE <= 1.5                                 binder pLDDT > 80
          pTM >= 80                                                interface pAE < 10
          binder-only RMSD <= 2.5 A                                binder RMSD < 1.0 A
          ──> 2,778 designs (28.1%)                                ──> 3,890 designs (39.3%)
                   └──────────────────────────────┬──────────────────────────────┘
                                                  ▼
                                   BOTH scorers agree: 1,981 designs, 193 folds
                                                  ▼
                        interface physics  ──>  PD-1 blocking test  ──>  nature-anchored gate
                                                  ▼
                                   3 candidates ──> 450 ns molecular dynamics
```

Two predictors were used deliberately: AF3 was given a structural template of
the target, AF2 was given a target template but **no initial guess for the
binder**, so the binder is predicted from sequence alone. AF2 is the harder
test, and the two were never given matched information — which is stated rather
than hidden, because it shapes how the agreement should be read.

## Key results

### The two scorers agree less than you would hope

|  | AF2 pass | AF2 fail | total |
|---|---|---|---|
| **AF3 pass** | **1,981** | 797 | 2,778 |
| **AF3 fail** | 1,909 | 5,213 | 7,122 |
| **total** | 3,890 | 6,010 | 9,900 |

Raw agreement 72.7 %, **Cohen's κ = 0.397** — the scorers disagree on 2,706
designs, 27 % of the campaign. Anything filtered by one predictor alone is
carrying roughly a coin-flip's worth of unverified structure.

### Count folds, not designs

Clustering the passing backbones (foldseek, TM 0.5) changes the headline
completely — 1,981 designs are only **193 distinct shapes**, and 21 folds carry
half of all passes.

| Stage | Designs | Distinct folds | Designs per fold |
|---|---|---|---|
| generated | 9,900 | 561 | 17.7 |
| AF3 pass | 2,778 | 255 | 10.9 |
| AF2 pass | 3,890 | 308 | 12.6 |
| **both pass** | **1,981** | **193** | **10.3** |

This also killed the project's most eye-catching early finding. On designs,
hotspot guidance appeared to *invert* with binder length (p ≈ 2×10⁻¹⁸). On
folds, that interaction vanishes (p = 0.25) and the picture is simply that
**spreading hotspots out explores more fold space at every length**. The
inversion was an artefact of counting designs that collapse onto the same
backbone.

### Designs cover the epitope, but less of it than you would assume

![Gate sweep: survivors against each physics threshold](figures/gate_sweep.png)

A rigid-body test — superimpose the design on the crystal, put PD-1 back, and
measure how much of PD-1's own 804 Å² binding surface the design occupies —
found that **99.9 % of designs sterically clash with PD-1**, so clash alone
cannot discriminate. On the graded measure, **no design anywhere exceeds 0.757**
of PD-1's footprint. Every design leaves at least a quarter of it free.

Spreading the hotspots mattered enormously: binders guided to 7 widely spaced
anchors block at **81.6 %**, against 7.1 % for 3 clustered anchors and 5.5 % for
none — a 12-fold difference.

### 450 ns of MD: both designs held, and held better than nature

![Binder centre-of-mass drift over 50 ns](figures/md_1_com_displacement.png)
![Interface buried area over 50 ns](figures/md_2_interface_area.png)

Three systems × three independent replicates × 50 ns (GROMACS 2022.5,
AMBER99SB-ILDN/TIP3P). **Nothing dissociated anywhere** — the PBC-aware minimum
distance sat at 2.62–2.66 Å in all nine runs and never exceeded 2.94 Å.

| | binder COM drift | interface area | replicates agree? |
|---|---|---|---|
| `spread11` (68 aa) | **0.97 Å** | **2,085 Å²** | yes |
| `c8_rep10` (101 aa) | **1.12 Å** | **2,369 Å²** | yes |
| natural PD-1 (reference) | 2.80 Å | 1,586 Å² | **no** |

The designs move about a third as far as PD-1 does and bury 31–49 % more area,
and their replicates agree where the natural complex's do not. Unrestrained MD
also reproduced the crystal interface to **1 %** (1,586 Å² vs 1,570.6 Å²), which
is the best available check that the force field is not drifting on its own.

**One comparison reverses under its own control**, and is reported that way.
Binder internal RMSD looked better than the natural binder (1.44 and 1.71 Å vs
2.05 Å) — but excluding the 8 residues MODELLER rebuilt into PD-1's unmodelled
loop drops the natural binder to **1.28 Å**, making it the most stably folded of
the three. The designs are comparable to slightly worse. See
[`figures/md_3b_4zqk_loop_control.png`](figures/md_3b_4zqk_loop_control.png).

### The designs are genuinely new, by sequence and by shape

![TM-score against PD-1 with the PD-L1 specificity control](figures/tm_vs_pd1.png)

- **Sequence.** Identity to PD-1 is 16.0 / 18.9 / 18.3 % for the three
  candidates — and every value sits **inside its own measured chance
  distribution** (1,000 composition-preserving shuffles; chance mean 13–15 %,
  p95 17–19 %). 1,952 of 1,981 designs return no detectable alignment to PD-1
  at all.
- **Shape.** 2,737 of 9,900 designs reach TM ≥ 0.5 against PD-1 — but **2,616
  reach it against PD-L1 too**, the median PD-1-minus-PD-L1 margin is +0.015,
  and TM tracks binder *length* at Pearson +0.66. The apparent similarity is
  "Ig-sized compact domain", not "PD-1-like". The three candidates sit at
  0.289 / 0.297 / 0.274, below the campaign median.
- **Diversity.** All 9,900 binder sequences cluster into **9,763 groups at 90 %
  identity** (9,676 of them singletons) against 561 structural folds — a
  sequence-to-fold ratio of 14. The generator writes a different sequence
  almost every time it revisits a backbone.

Seven designs *do* carry both immunoglobulin V-set signature motifs and are the
structurally most PD-1-like subset. Since PD-1 was never supplied, that is
convergence on a common fold, not leakage.

### Refinement helps in proportion to how badly the parent fails

Partial diffusion (re-running the final fraction of the generative trajectory
from an existing design) was tested against the control it needs — simply
re-scoring the same design with a new random seed.

- On **failing** designs it genuinely wins: 80.4 % vs 50.8 % of parents rescued,
  McNemar p = 7×10⁻²⁴.
- The benefit scales with how badly the parent failed. By parent margin tertile
  the child success rate is **14.4 % / 24.5 % / 35.2 %** — and the worst third
  does *worse* than simply generating a fresh design.
- On an **already-passing** design it does nothing measurable: 82.0 % vs 87.0 %
  for doing nothing, p = 0.27, with all six per-metric medians inside the
  measured scorer-noise band and all six pointing the wrong way.
- It repairs **geometry**, not **confidence**. Improvements on RMSD and
  interface-PAE legs exceed scorer noise; improvements on AF3's pTM and
  min-interface-PAE legs do not.

### How solid is the shortlist?

Re-scoring 100 both-pass designs with both predictors at fresh seeds: **87 of
100 still pass both**, 8 lose the AF2 leg, 5 lose the AF3 leg, none loses both.
Within the passing population both scorers are noisiest **near their own
thresholds**, so the designs sitting exactly on a cutoff are the fragile ones.

## Honest limitations

- Everything here is **computational**. No binding assay, no expression, no
  structure. These are predictions and simulations.
- **No affinity is claimed anywhere.** No K<sub>d</sub>, K<sub>i</sub>,
  IC<sub>50</sub> or binding free energy is computed or implied, and none of
  these numbers supports one. A larger or longer-held interface is not a tighter
  one.
- The MD is **three replicates per system at one state point** — enough to see a
  disagreement between replicates, not enough to weight it. Where replicates
  disagree they are named, not averaged.
- The designs start from AF3 *predictions*; the natural reference is a crystal
  structure completed with MODELLER. The two arms do not start from evidence of
  the same kind.
- The blocking test is **rigid-body**, with no relaxation of either partner.
- Shape complementarity (`sc`) was **not computed** — PyRosetta needs a licence
  this account does not hold. Contact Molecular Surface was measured instead,
  and turned out to correlate with buried area at ρ ≈ 0.96, adding almost
  nothing independent.
- One candidate's MD system was **dropped**, not quietly fixed: PD-L1's own
  CYS23–CYS97 disulfide is 3.25 Å in that design's refold against 2.04 Å in the
  crystal, outside the range `pdb2gmx` will bond, so the system could only have
  been built with the target's structural disulfide missing.

## Repository layout

```
scripts/      146 analysis and job scripts, grouped by pipeline stage
  01_inputs/    target preparation, hotspot selection, spec generation
  02_generate/  campaign launch, batch tuning, partial-diffusion refinement
  03_scoring/   AF3 evaluation, ColabFold/AF2 input building and metrics
  04_analysis/  funnel, clustering, physics, blocking, sequence and shape
  05_md/        system build, production, trajectory analysis, rendering
data/         inputs small enough to ship: 4ZQK, the chain-A target, the 13
              design specs, GROMACS .mdp parameters, the epitope residue list
results/      final tables only - see docs/RESULTS_GUIDE.md
figures/      publication-ready plots (150 dpi)
media/        looping GIFs of the MD, plus first-frame stills
docs/         LAB_NOTEBOOK.md, TOOLS.md, RESULTS_GUIDE.md
```

## How to run

**You cannot run this end to end from this repository alone**, and it would be
misleading to imply otherwise. The full pipeline needs an HPC cluster with
GPUs, roughly 100 GPU-hours, ~70 GB of output, and three model weight sets that
cannot be redistributed. What this repository gives you is every script, every
parameter, and every final table, so each step can be reproduced or audited.

### Reproduce the analysis and figures (no GPU needed)

```bash
git clone https://github.com/nancyihechu/pdl1-binder-design.git
cd pdl1-binder-design
python -m venv .venv && source .venv/bin/activate
pip install -r requirements.txt          # or: conda env create -f environment.yml
```

The tables in `results/` are already final, so the plotting scripts run
directly against them:

```bash
python scripts/04_analysis/gate_figure.py      # the physics gate sweep
python scripts/04_analysis/fsearch_figures.py  # TM-score against PD-1
python scripts/05_md/analyse.py                # the MD curve figures
```

### Rebuild the GIFs from source video

```bash
ffmpeg -i movie.mp4 -vf "fps=12,scale=800:-1:flags=lanczos,palettegen=max_colors=192:stats_mode=diff" pal.png
ffmpeg -i movie.mp4 -i pal.png -lavfi "fps=12,scale=800:-1:flags=lanczos [x]; [x][1:v] paletteuse=dither=bayer:bayer_scale=3" -loop 0 out.gif
```

### Re-run the pipeline on your own cluster

1. `cp config.example.sh config.sh`, fill in your paths, `source config.sh`.
2. Install [RFD4-Proteina](https://github.com/RosettaCommons/RFD4-Proteina)
   at commit `db115af` — see `docs/TOOLS.md` for the CUDA-12 caveat.
3. Supply your own AF3 and AF2 weights (not included, not redistributable).
4. Work through `scripts/` in numbered order. `docs/LAB_NOTEBOOK.md` has the
   exact command for every stage, in the order they were run.

Python scripts carry the literal placeholder `/path/to/PROJECT5` where a cluster
path used to be; shell and Slurm scripts use `${PROJECT_ROOT}` and the other
variables from `config.example.sh`.

## Requirements

Analysis: Python 3.12, numpy, scipy, pandas, matplotlib, biotite, biopython,
gemmi, freesasa — all pinned in `requirements.txt`.

Full pipeline, with exact versions and several version-specific gotchas:
**[`docs/TOOLS.md`](docs/TOOLS.md)**. In brief — RFD4-Proteina 0.0.3, PyTorch
2.14.1+cu126, ColabFold 1.5.5, GROMACS 2022.5, foldseek 9-427df8a, MMseqs2
18.8cc5c, MODELLER 10.8, VMD 1.9.3.

### Model weights are not included

AlphaFold 3 parameters are gated by Google DeepMind and **are not
redistributable**; AlphaFold 2 parameters are CC BY 4.0 but are not vendored
here either. Neither is in this repository. Point `AF3_MODEL_DIR` and
`COLABFOLD_WEIGHTS` at your own copies.

## Author and collaborators

**Nancy Ihechu** ([@nancyihechu](https://github.com/nancyihechu)) — design,
execution and analysis.

Teammates: **Andrew McFall** ([@matthewmcfall13-alt](https://github.com/matthewmcfall13-alt))
and **Allen Wang** ([@yw4814](https://github.com/yw4814)).

## Citation

If you use this work, please cite this repository:

```bibtex
@misc{ihechu2026pdl1,
  author = {Ihechu, Nancy},
  title  = {PD-L1 binder design: de novo mini-binders against the PD-1 epitope,
            dual-predictor filtering and molecular dynamics validation},
  year   = {2026},
  url    = {https://github.com/nancyihechu/pdl1-binder-design}
}
```

Please also cite the methods this work depends on:

- **RFD4-Proteina** — bioRxiv [10.64898/2026.11.12.766037](https://doi.org/10.64898/2026.11.12.766037)
- **AlphaFold 3** — Abramson et al., *Nature* **630**, 493–500 (2024)
- **AlphaFold2-Multimer / ColabFold** — Evans et al., bioRxiv (2021); Mirdita et al., *Nat Methods* **19**, 679–682 (2022)
- **Binder design filters** — Watson et al., *Nature* **620**, 1089–1100 (2023); Bennett et al., *Nat Commun* **14**, 2625 (2023); Cao et al., *Nature* **605**, 551–560 (2022)
- **foldseek** — van Kempen et al., *Nat Biotechnol* **42**, 243–246 (2024)
- **MMseqs2** — Steinegger & Söding, *Nat Biotechnol* **35**, 1026–1028 (2017)
- **GROMACS** — Abraham et al., *SoftwareX* **1–2**, 19–25 (2015)
- **PD-1/PD-L1 structure** — Zak et al., *Structure* **23**, 2341–2348 (2015); PDB 4ZQK
- **PD-1/PD-L1 affinity** — Cheng et al., *J Biol Chem* **288**, 11771–11785 (2013)

## Licence

[MIT](LICENSE) for the code and analysis in this repository. The 4ZQK
coordinates in `data/structures/` are from the RCSB PDB and carry their own
terms. Model weights are governed by their respective licences and are not
included.
