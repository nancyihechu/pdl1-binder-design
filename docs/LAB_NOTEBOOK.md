# Lab notebook

This is the working notebook kept during the project, published unedited apart
from one change: every cluster path, username and Slurm account has been
replaced with a placeholder such as `<PROJECT_ROOT>` or `<USER_SCRATCH>`.

It is a primary record rather than a write-up. It is organised as phases in the
order they happened, and it deliberately keeps the failures, the dead ends and
the corrections alongside the results — including several places where a later
phase reverses an earlier conclusion, and the measurement that forced the
reversal. Where a number is quoted, the command and the file that produced it
are quoted with it.

Things worth knowing before reading:

- **"Phase N"** headings are chronological, not a clean narrative. Phase 7B
  contradicts Phase 7A; Phase 2 of Job 2 then contradicts 7B. Each says so.
- Sections marked **FAILURE** are real failures, kept on purpose. Several are
  bugs in my own analysis code that produced plausible wrong answers.
- No number anywhere in this notebook is converted into a binding affinity,
  K<sub>d</sub>, K<sub>i</sub> or IC<sub>50</sub>, and none of them supports one.

---

# READ-ME-FIRST SUMMARY (2026-12-01 20:15) -- plain text, nothing to rerun

## ADDENDUM 2026-12-07 -- READ THIS FIRST (supersedes the Dec-5 and Dec-6 addenda)
**The post-maintenance GPU queue IS DONE, and the refinement question is ANSWERED.**
History of the gap, kept because the lesson is: `work/postmaint/submit_all.sh` was staged on
Dec 2 and never fired (nothing fires a staged script automatically -- the same class of failure
as `work/8b/auto_resume.sh` dying with its parent shell), so **no GPU job ran between Dec 2
07:47 and Dec 5 ~14:00** and two days of availability were lost. All of it then ran on Dec 5:
Job 6 (`20084681`), Job 5 (`20084683/85/87/89/91/93`), AF2 on Job 4's children (`20084746`),
all `COMPLETED 0:0`. The four orphan `BadConstraints` concats were `scancel`-ed.

**ANALYSED 2026-12-06 (Jobs 4 and 6; Job 5 deliberately not analysed).** Headline:
**partial diffusion helps in proportion to how badly the parent fails, and on an
already-passing design it does nothing measurable.** The drift fraction `f` has to be matched
to the parent:
  - **failing parent, f=0.7** (Job 4, 288 set-(e) reps, 1,728 children, both scorers):
    **427/1,728 = 24.7 %** of children pass both (campaign fresh generation 20.0 %,
    Fisher OR 1.31, p=1.2e-05); **184/288 = 63.9 %** of parents yield >=1 both-pass child.
  - **how badly the parent fails is the whole story:** by parent worst-leg margin tertile the
    child both-pass rate is **14.4 % / 24.5 % / 35.2 %** (Cochran-Armitage z=+8.20, p=2.5e-16)
    and the parent-level rate **44.8 % / 68.8 % / 78.1 %**.
  - **it fixes GEOMETRY legs, not CONFIDENCE legs.** On the parent's own failing leg the median
    child improvement **exceeds Job 3's measured re-score band** for `af3_rmsd` (+0.83 A),
    `af2_rmsd` (+0.59 A), `af2_pae` (+3.18) and `af2_plddt` (+6.33), and is **inside** it for
    `af3_min_ipae` (+0.030) and `af3_ptm` (0.000) -- whose mean deltas are negative.
  - **passing parent, f=0.3** (Job 6, 186 both-pass reps, 1,116 children, both scorers):
    **915/1,116 = 82.0 %** of children still pass BOTH, against **87/100 = 87.0 %** for a plain
    re-score of both scorers (Job 3) -- OR 0.68, **p=0.272, indistinguishable from doing
    nothing**; AF3 alone 91.8 % vs 95.0 %, p=0.335. **All six** per-leg median deltas are inside
    Job 3's band and **all six point the wrong way**, the worst-leg margin falls from 1.400 to
    1.200 IQRs, and only 23.0 % of children are more robust than their own parent.
Full numbers, tests and files: section **PHASE 12** at the end of this file.

**MD IS DONE AND ANALYSED -- 450 ns, the first GPU MD in this project.** Nine production
replicates (3 systems x 3 seeds, 50 ns each; GROMACS 2022.5, AMBER99SB-ILDN/TIP3P,
dodecahedral 1.2 nm, 0.15 M NaCl) all `COMPLETED 0:0` on Dec 6 and were analysed on Dec 7.
**Both designs held for the whole 50 ns in every replicate and nothing dissociated anywhere**
-- the PBC-aware target-binder minimum distance sat at 2.62-2.66 A in all nine runs and never
exceeded 2.94 A.
  - **binder COM drift** (last 20 ns): `spread11` **0.97 A**, `c8_rep10` **1.12 A**, natural
    4ZQK **2.80 A** -- the designs move about a third as far as PD-1 does.
  - **interface buried area** (Phase 10 convention): **2,085** and **2,369 A^2** against
    **1,586 A^2** for the natural complex (+31 % and +49 %), and **both designs' three
    replicates agree while the natural complex's do not**. 50 ns of unrestrained MD reproduces
    the crystal interface to 1 % (1,586 vs the Phase 10 reference row's 1,570.6 A^2).
  - **binder internal RMSD**: 1.44 and 1.71 A against 2.05 A for PD-1 -- but **that comparison
    reverses under its own control**: excluding the 8 residues MODELLER built into PD-1's
    unmodelled loop (auth 85-92) drops the natural binder to **1.28 A**, so it is the most
    stably folded of the three and the designs are comparable to slightly worse.
  - the replicates that disagree are named, not averaged: **`c8_rep10` r1 steps to 2.41 A at
    ~23 ns** while its siblings sit at 1.15 and 1.56; `spread11` r1 drifts to 1.85 A vs 1.20
    and 1.28; `4zqk` r2 is the COM outlier at 3.73 A.
**`gmx trjconv -pbc mol -center` ALONE WAS NOT SUFFICIENT** -- run as specified it produced a
single 10 ps centre-of-mass jump of **12.324 nm**; it was replaced by `-pbc whole` +
`-pbc nojump` + `-center`, after `gmx mindist` on the untouched trajectory proved the complex
never separates. **MD system 4 is DROPPED**: `pdl1_71_95_spread_124_job0`'s own PD-L1
CYS23-CYS97 is **3.248 A** in its AF3 refold against **2.036 A** in the crystal, outside
`pdb2gmx`'s 1.80-2.20 A linking window, so that system could only have been built with PD-L1's
structural disulfide absent -- the target would have been a different molecule there. **That is
a prediction-quality observation about that one design, not a defect in the protocol**, which
reproduced the disulfide at 1.912 A and 1.827 A in the two systems that were run.
No number anywhere in this phase is converted into a Kd, Ki or affinity.
Full numbers, the five plots and the movie: section **PHASE 11C** at the end of this file.

**PHASE 15 (2026-12-08, CPU): THE CANDIDATES ARE DE NOVO BY SEQUENCE *AND* BY SHAPE,
AND THE ONE STRUCTURAL NUMBER THAT LOOKED ALARMING DIES UNDER ITS OWN CONTROL.**
  - **Identity to PD-1, with chance MEASURED** (Biopython global NW, BLOSUM62, -11/-1;
    1,000 composition-preserving shuffles as the null): B1 **16.0 %**, B2 **18.9 %**,
    B3 **18.3 %** against PD-1's 106 modelled residues, versus a chance mean of
    13.2-14.9 % and a chance p95 of 17.0-19.3 %. **Every value is inside its own null.**
    Between the three designs: 19.2 / 16.1 / 23.5 %, nulls 15.6 / 16.8 / 17.5 %. At these
    lengths ~13-18 % is what unrelated proteins score, which is why Phase 14's E-value
    search, not a percentage, is the decisive measurement.
  - **All 9,900 binder sequences clustered** (MMseqs2 18.8cc5c, settings identical to the
    1,981 run): **9,763 / 9,093 / 7,852 / 6,628** clusters at 90/70/50/30 % identity,
    with **9,676 singletons at 90 %**, against **561 structural folds** -- a
    sequence-to-fold ratio of **14.0**, higher than the survivors' 9.9. Five exact
    duplicate sequences exist, and all five are `focused`/`nohot` pairs at the same
    replicate and job: the seed pairing showing five draws where the hotspots changed
    nothing.
  - **Shape against PD-1** (foldseek 9-427df8a, `--alignment-type 1`, same settings as the
    fold clustering, exhaustive so all 9,900 x 2 pairs align): median TM **0.309**, max
    0.890, and **2,737 of 9,900 reach TM >= 0.5**. **But 2,616 reach it against PD-L1
    chain A too and 2,598 against both**; the median paired PD-1-minus-PD-L1 margin is
    **+0.015** and only **196 designs** exceed +0.10. TM tracks binder **length**
    (Pearson **+0.661**): 0 of 1,617 designs under 60 aa reach 0.5, 793 of 1,353 at
    110-119 aa do. **The three candidates are 0.289 / 0.297 / 0.274 -- below the campaign
    median, nowhere near 0.5.** `spread_13_job3` is 0.531 but scores 0.541 against the
    control, so it is Ig-sized, not PD-1-like. foldseek's TM-scores were **recomputed
    independently for all 9,900** (Kabsch reproduces its RMSD to a median 0.0003 A).
  - **Correction to Phase 14: the Ig-motif count is 7, not 6**, all 7 among the 29 PD-1
    sequence hits, and they are also the structurally most PD-1-like subset (median TM
    **0.749** against the population's 0.309).
Full numbers, controls and the two figures: section **PHASE 15** at the end of this file.

**PHASE 13 (2026-12-07, CPU): A PHYSICS GATE ON THE 639 BOTH-PASS DESIGNS THAT BLOCK
PD-1 FAILS ALL THREE OF THE CURRENT CANDIDATES.** The 639 (164 folds) swept against
buried unsatisfied polars, net charge, buried area and free cysteines, each level
reported alone and stacked. At a middle setting -- `buns<=6`, `|q|<=8`, `bsa>=1571 A^2`
(the natural complex), free Cys 0 -- **161 designs in 75 folds** survive, and **none of
them is a current candidate**: `spread_105_job2` and `nohot_201_job0` fail on **buried
unsatisfied polars, 8 against 6**, and `spread_11_job2` fails on **net charge, |-9|
against 8**. The strictest setting that still leaves more than one fold
(`buns<=2`, `|q|<=6`, `bsa>=2000`) leaves **4 designs in 4 folds**; one notch tighter
leaves exactly one, `pdl1_50_70_focused_34_job1`. The loosest gate all three candidates
survive keeps 298 of 639, i.e. does almost no work. Thresholds were not moved to flatter
them. Folds survive every cut far better than designs do (`buns<=6` keeps 74 % of
designs but 85 % of folds), so the gate thins crowded folds rather than fold space.
Full tables, the survivor lists and the figure: section **PHASE 13** at the end.

**Four MD movies now exist** -- ribbon and QuickSurf-surface, for `spread11` and for
`c8_rep10`, one camera across all of them; plus the three curve figures in a second
600x1400 layout. **No H.264 encoder exists on this cluster** (the only one,
`h264_v4l2m2m`, fails with `Could not find a valid device`), so the mp4s are MPEG-4
part 2 -- they decode with 0 errors and play in VLC/QuickTime but not in a browser's
HTML5 video; a GIF ships beside each. Section **PHASE 11C ADDENDUM**.

**Phase 10 (CPU, done Dec 5):** interface physics + a per-group epitope bar on all 1,981
both-pass designs. Headline: the per-group bar (nohot>=19 / focused>=20 / spread>=21 of 22)
leaves **93 designs in 62 folds**, but **89 of 93 are `spread`**, all 3 `nohot` survivors share
one fold and there is exactly 1 `focused` survivor -- subtracting the clues removes the
bookkeeping advantage, not the real one. Survivors bury **~29 % more area** (+480 A^2, p=1e-28)
with **+4 interface H-bonds**, yet carry **MORE buried unsatisfied polar atoms** (6 vs 4,
p=5e-14) -- better aimed and bigger, not cleanly better proteins. Both hold inside `spread`
alone. Deliverable `work/physics/bothpass_physics.csv` (476,695 B, 1,981 rows x 29 cols).
PyRosetta is **not installed anywhere on this cluster and needs a licence this account lacks**,
so shape complementarity was not computed; the repo's own CPU Contact Molecular Surface module
is the available substitute and was deliberately NOT run.


AF2 coverage: **9,900 of 9,900 COMPLETE.** AF2-Multimer v3, model_1, 3 recycles, target
templated / binder not, no MSA, nothing off-cluster. 8B finished 1,524/1,524 after the
hand-submitted resume; 8C was 8,376/8,376. Every number below is final.

AF3 filter (repo's own ppi): min_ipae_coi<=1.5 & ptm_coi>=80 & target-aligned binder-only
                             backbone RMSD<=2.5                       -> 2,778 / 9,900 = 28.1 %
AF2 filter (Watson et al. 2023 Nature 620:1089, Extended Data Fig. 8F):
         binder pLDDT>80 & pae_interaction<10 & binder RMSD vs design<1.0 A
                                                                      -> 3,890 / 9,900 = 39.3 %

THE 2x2  (rows = AF3, cols = AF2; n = 9,900, FINAL)
                    AF2 pass   AF2 fail      total
    AF3 pass            1981        797       2778
    AF3 fail            1909       5213       7122
    total               3890       6010       9900

  raw agreement 72.7 %   Cohen's kappa 0.397   Fisher OR 6.79
  of AF3 passes, AF2 also passes: 1981/2778 = 71.3 %
  of AF2 passes, AF3 also passes: 1981/3890 = 50.9 %
  Spearman: af3_min_ipae_coi vs af2_pae_interaction +0.685
            af3_ipae_coi     vs af2_pae_interaction +0.711
            af3_ptm_coi      vs af2_binder_plddt    +0.307
  The scorers disagree on 2,706 designs (27.3 %). AF2 is the more permissive overall, yet on
  the designs that pass BOTH it is satisfied with 3.6-6.6 IQRs of margin against AF3's 1.2-1.9
  (Job 6 rep analysis) -- permissive in aggregate, comfortable where it matters, so what is at
  risk on a re-score of a both-pass design is an AF3 leg.
  Caveat for the writeup: the scorers were NOT given matched information. AF3 (repo oracle) got
  a structural template of the conditioned target; AF2 got a target template too but NO initial
  guess for the binder, so the binder is predicted from sequence alone. AF2 is the harder test.

FOLD COUNTS (folds first; repo's diversity_foldseek, foldseek easy-cluster
--alignment-type 1 --cov-mode 0 --min-seq-id 0.0 --tmscore-threshold 0.5, clustered
within each group; stages are NOT nested -- AF3 and AF2 are two independent scorers)

  stage        folds   designs   designs/fold     (ALL FINAL, 9,900)
  generated      561      9900          17.7
  AF3 pass       255      2778          10.9
  AF2 pass       308      3890          12.6
  both pass      193      1981          10.3
  disagreement   269      2706          10.1

  folds per 1100 attempts, per cell:
                     nohot  focused  spread
  generated  50-70     103       89     208
             71-95      75       79     154
            96-120      60       73     132
  AF3 pass   50-70      36       50      70
             71-95      39       48      89
            96-120      23       35      72
  AF2 pass   50-70      56       64      86
             71-95      45       48      87
            96-120      27       39      68
  both pass  50-70      32       44      51
             71-95      34       35      67
            96-120      20       29      55

LENGTH x GUIDANCE ON FOLDS -- the headline, now on the full 9,900 and both scorers
  logistic LRT, additive (5 params) vs saturated (9 cell probabilities), df = 4:
    generated   G=3.445  p=0.486   NO interaction
    AF3 pass    G=3.665  p=0.453   NO interaction
    AF2 pass    G=2.601  p=0.627   NO interaction   (final 9,900)
    both pass   G=5.366  p=0.252   NO interaction   (final 9,900)
  Every log-odds-ratio is positive and nothing flips sign at any stage.
  CONCLUSION: there is no length x guidance interaction on folds. `spread` produces the
  most distinct folds in all three length bins at every funnel stage, and its advantage
  grows with length (not significantly: spread-vs-focused on both-pass folds is the
  strongest contrast at z=+1.73, p=0.083). The 6D "inversion" was an artifact of counting
  designs rather than folds, and that conclusion now survives a second, independent scorer.
  Caveat: cluster counts are not independent Bernoulli trials, so these p-values are
  approximate and likely anti-conservative. The direction does not depend on them.

REFINEMENT vs DOING NOTHING -- the control 7A omitted, now run (Job 2)
  Both arms on the SAME filter (headline AF3, binder-only RMSD leg, recomputed from CIF pairs
  for all 9,834 draws). PAIRED on the 449 parents that appear in both arms, 6 draws each:
                        P(>=1 of 6 passes)      per-draw
    partial diffusion         80.4 %              33.3 %
    plain AF3 re-score        50.8 %              22.0 %
    discordant: 161 rescued by diffusion only vs 28 by re-score only
    McNemar chi2 = 92.19, exact two-sided p = 6.8e-24
  PARTIAL DIFFUSION DOES BEAT PLAIN RE-SCORING. This REVERSES 7B's n=28 inference, which
  assumed the 6 re-score draws were independent; they are strongly positively correlated
  (observed P(>=1/6) 33.9 % against 59.3 % predicted by (1-p)^6 at p=13.9 %).
  7A's own 84.8 % headline is 79.3 % on the correct binder-only RMSD leg.

SHORTLIST SOLIDITY (Job 3: 100 both-pass designs re-scored by BOTH models, new seeds)
  still both-pass on the repeat          87 / 100
  lost AF2 leg only 8   lost AF3 leg only 5   lost both 0
  verdict flips: AF3 5 %, AF2 8 %  -- but AF2's VALUES are 5-10x more reproducible;
  its noise is concentrated in a few bistable designs (max |d| 58 pLDDT points) rather
  than spread. Within the passing population BOTH scorers are noisier NEAR their own
  thresholds (Spearman -0.31 to -0.56, all p<=0.002), which reverses 7B's +0.220:
  7B's "far from threshold" third was the bad tail, not the comfortable interior.

DOWNLOADABLE EXPORTS  (work/export/)
  af2_metrics_all.csv   651,805 B   9,900 rows x 7 cols
  funnel_folds.csv        1,482 B      40 rows x 5 cols
  epitope_counts.csv    506,154 B   9,900 rows x 6 cols

# PROJECT5 — PD-L1 binder design with RFD4-Proteina

Lab notebook. Exact versions + every command that worked, in order.
Root: `<PROJECT_ROOT>`

---

## PHASE 1 — Survey and install plan (2026-11-30)

### Environment as measured

| Thing | Value |
|---|---|
| Cluster / node | Hellbender, `g017.mgmt.hellbender` |
| OS | AlmaLinux 8.10 (Cerulean Leopard), Linux 4.18.0-553.184.1.el8_10, x86_64 |
| Slurm job | 20029218, partition `gpu`, account `<slurm-account>`, QOS normal |
| Allocation | cpu=8, mem=64G, gres/gpu=1, TimeLimit 07:00:00 |
| **GPU** | **NVIDIA A100 80GB PCIe** (81920 MiB) — *not* L40S |
| NVIDIA driver | 610.57.04, CUDA UMD 13.3 → CUDA 13 capable |
| `nvcc` | not present (not required — all wheels, no source build) |
| System Python | `/usr/bin/python3.12` = 3.12.15 ; `python3` on PATH = 3.14.7 (miniconda3 module) |
| `uv` | not installed (setup installs it) |
| apptainer | 1.5.5-1.el8 at `/usr/bin/apptainer` |
| docker | not available |
| Storage | `/cluster/pixstor` 60T fs, 23T avail; no user quota reported |
| `$HOME` | `<HOME>`, same mmfs1 filesystem; `~/.cache` already 19G |

Module search — **nothing preinstalled**, we install from source checkout:
```bash
module spider rfd4          # Unable to find: "rfd4"
module spider proteina      # Unable to find: "proteina"
module spider rfdiffusion   # Unable to find: "rfdiffusion"
```

### Repo identity
```bash
cd <PROJECT_ROOT>
git clone https://github.com/RosettaCommons/RFD4-Proteina.git   # (dir already present, tree clean)
```
- commit `db115afc6ebd9e00157e22151dda3dea94b8f183` (2026-11-24, "Preserve legacy paper URL with bioRxiv redirect (#114)")
- package version `0.0.3`, BSD-3-Clause
- paper: bioRxiv 10.64898/2026.11.12.766037

### Internet reachability from the compute node — WORKS
```bash
getent hosts github.com huggingface.co files.rcsb.org
curl -sS -o /dev/null -w "%{http_code}\n" https://api.github.com/zen        # 200
curl -sS -o /dev/null -w "%{http_code}\n" https://huggingface.co/api/...    # 307 (normal redirect)
curl -sS -o /dev/null -w "%{http_code}\n" https://files.rcsb.org/download/4ZQK.cif  # 200
curl -sS -o /dev/null -w "%{http_code}\n" https://pypi.org/simple/          # 200
```
No proxy variables set. Weights and PDB files can be fetched directly from this node;
no login-node staging needed.

### What the repo says it needs (README.md + docs/installation.rst)
- Linux x86_64 **only** (macOS/Windows unsupported)
- **Python 3.12** (`requires-python = ">=3.12,<3.15"`, badge and docs say 3.12;
  `scripts/setup_venv.sh` pins `>=3.12,<=3.12.10` and lets `uv` install its own interpreter)
- NVIDIA GPU + **CUDA 13**-compatible driver (default profile; CUDA 12 and CPU profiles exist)
- Torch **2.14.1**, wheel backend **cu132** for the default profile
- `git`, `curl`, C++ compiler + `nvcc` **only** if building TMol from source (we are not)
- **Installer is `uv` into a `.venv` — not conda, not pip directly.** `make setup` →
  `setup.sh` → `scripts/setup_venv.sh --runtime`, which curl-installs `uv`, runs
  `uv python install`, `uv venv`, then
  `uv pip install --build-constraint torch==2.14.1 --torch-backend cu132 -e ".[all-cuda13]"`
- Container option: **yes** — root `Dockerfile` (`RFD4_ACCELERATOR=cu13|cu12|cpu`), and
  Apptainer via `apptainer build rfd4.sif docker-daemon://rfd4-proteina:cu13`.
  Prebuilt `.sif` images also published on HF (`runtime/rfd4-proteina-cu13-amd64.sif`, 4.0 GB).
- Hardware table explicitly lists **A100 PCIe 80GB as tested/supported**. L40S also listed.
- `.ipd/setup.sh` is absent, so `make setup` takes the public native path (confirmed).

### Deviations from my expectations / the user's cluster conventions
1. **conda is not used by this repo.** Hellbender convention is
   `module load miniconda3/...` + `conda create -c conda-forge --override-channels`.
   The README's only supported native route is `uv` + `.venv`. Following the README.
2. **GPU is A100 80GB PCIe, not L40S.** Both are in the supported table, so fine.
3. `Makefile` `test` target hardcodes a Debian libstdc++ path
   (`/lib/x86_64-linux-gnu/libstdc++.so.6`) that does not exist on AlmaLinux 8, so
   `LD_PRELOAD` will be empty. Per the Makefile comment this guards an rdkit/posebusters
   SEGFAULT on uv's BOLT-optimized Python. Only affects `make test`/posebusters, not generation.

### Weights / disk budget
`make setup` (with `--skip-search-envs`) downloads, at pinned revision
`a06e2509c7033b010fc43614e9fd840303588502` of `nvidia/RFD4-Proteina`:
- `config.json` + `model.safetensors` — **1.74 GB** (denoiser + autoencoder bundle) → `HF_HOME`
- validation benchmarks `ae_pdb_temporal_holdout_2026_10_04`, `nanobody` — **~63 MB** → `data/benchmarks/`
- CDR torsion reference data (antibody metric) → HF cache

Optional, **not** needed for Phases 2–4 (we skip these):
- OpenFold3 refolding oracle: `of3_af3_refolding_env-cuda13.sif` 3.50 GB + weights 1.37 GB
- AlphaFold2: `alphafold2-pallas-cuda13-amd64.sif` 6.05 GB + DeepMind params tar (~5 GB)

Totals: Python env **~7 GB**, weights+benchmarks **~1.8 GB**, uv wheel cache a few GB.
Budget **~15 GB** for Phase 2. Plenty available (23 TB free, no quota).

### Install plan for Phase 2 (pending approval)
```bash
cd <PROJECT_ROOT>/RFD4-Proteina
bash setup.sh --native --skip-search-envs      # env + 1.74 GB weights + benchmarks
source .venv/bin/activate
bash skills/rfd4-proteina-setup/scripts/preflight.sh
rfd4-generate inputs=data/benchmarks/monomer subset_to_examples=monomer-short \
    num_replicates=1 out_dir=./runs/smoke '~metrics' compile_lengths=null
```
(The last two are the repo's own preflight and smoke test, from
`skills/rfd4-proteina-setup/SKILL.md` steps 3–4 and `docs/installation.rst`.)

Caches will be redirected into the project tree rather than `$HOME` via `.env.local`
(`HF_HOME`), since `~/.cache` is already 19 G — pending approval.

---

## PHASE 2 — Install + weights (2026-11-30, approved)

**Outcome: installed and verified. Preflight PASSED, repo smoke test PASSED.**
Two genuine failures on the way, both recorded below. Final profile is **CUDA 12
(`all-cuda12`)**, not the repo-default CUDA 13 — reason in failure #2.

### Cache redirects (written before install)
`.env.local` created by me (setup would only have written `DATA_PATH`):
```
DATA_PATH=${PROJECT_ROOT}/data_path
HF_HOME=${PROJECT_ROOT}/hf_home
```
`scripts/load_local_env.sh` sources this under `set -a`, so both get exported.
`UV_CACHE_DIR` is *not* read from `.env.local` (setup_venv.sh runs before the loader),
so it must be exported in the shell.

### FAILURE #1 — `setup.sh` dies installing uv (exit 1, 1 second)
```
>>> Installing uv...
downloading uv 0.13.10 x86_64-unknown-linux-gnu
installing to <HOME>/.local/bin
everything's installed!
scripts/setup_venv.sh: line 25: <HOME>/.local/bin/env: No such file or directory
```
Cause: `scripts/setup_venv.sh:21-26` installs uv with `UV_NO_MODIFY_PATH=1`, then
`source "$HOME/.local/bin/env"`. **uv 0.13.10 does not create that `env` file when
`UV_NO_MODIFY_PATH=1`.** Under `set -e` the failed `source` aborts the install.
Upstream bug; hits any host without uv preinstalled.
Fix without touching the repo: uv itself installed fine, and `~/.local/bin` is already
on PATH, so a re-run takes the `else` branch (`>>> uv already installed`) and never
reaches line 25.

### FAILURE #2 — `all-cuda13` is unsatisfiable on AlmaLinux 8 (hard blocker)
```
error: No solution found when resolving dependencies
  cause: Because bionemo-ir{sys_platform == 'linux'}>=0.2.1 has no wheels with a
  matching platform tag (e.g., `manylinux_2_28_x86_64`) and
  rfd4-proteina[all-cuda13]==0.0.3 depends on bionemo-ir ... unsatisfiable.
hint: Wheels are available for `bionemo-ir` (v0.2.2) on: manylinux_2_34_aarch64,
      manylinux_2_34_x86_64
```
This node is **glibc 2.28**. Wheel-tag audit on PyPI:

| Package | Platform tag | glibc 2.28? |
|---|---|---|
| `bionemo-ir` 0.2.2 (all versions) | `manylinux_2_34` only | **NO** |
| `tmol-ops-cu13` / `tmol-ops-cu12` 1.0.0 | `manylinux_2_28` | yes |
| `cuequivariance-ops-cu13` / `-cu12` 0.14.0 | `manylinux_2_24/2_28` | yes |
| `cuequivariance-ops-torch-cu13` / `-cu12` | `manylinux_2_27/2_28` | yes |

So **one optional dependency — BioIR — blocks the entire default profile.** BioIR is
opt-in (`inference_backend=bioir`); the default backend is `native`. Chose the
documented CUDA 12 row of the deployment table (`docs/installation.rst`), which the
docs describe as the same profile "without BioIR (CUDA 13 only)".

### Commands that worked (in order)
```bash
cd <PROJECT_ROOT>/RFD4-Proteina
export UV_CACHE_DIR="$PWD/.uv_cache" HF_HOME="$PWD/hf_home" DATA_PATH="$PWD/data_path"
export PATH="$HOME/.local/bin:$PATH"

# 1. env only (this is where failure #2 surfaced; the .venv it built is reused)
bash setup.sh --native --skip-search-envs        # exit 1 at dependency resolution

# 2. the documented CUDA 12 install, from docs/installation.rst
source .venv/bin/activate
.venv/bin/uv pip install --no-sources --torch-backend cu126 -e '.[all-cuda12]'   # exit 0
.venv/bin/uv pip check          # "Checked 164 packages ... All installed packages are compatible"

# 3. weights + benchmarks
bash scripts/download_assets.sh "$DATA_PATH" --skip-of3                          # exit 0

# 4. preflight (MUST be run with .venv activated - see failure #3)
bash skills/rfd4-proteina-setup/scripts/preflight.sh                             # PREFLIGHT PASSED

# 5. repo's own smoke test (skills/rfd4-proteina-setup/SKILL.md step 4)
rfd4-generate inputs=data/benchmarks/monomer subset_to_examples=monomer-short \
    num_replicates=1 out_dir=./runs/smoke '~metrics' compile_lengths=null         # exit 0
```

### FAILURE #3 (gotcha, recurs every new shell) — conda hijacks the interpreter
First preflight attempt: `ModuleNotFoundError: No module named 'atomworks'`, even
though atomworks 3.0.4 is installed in `.venv`.
Cause: `scripts/common.sh:163` — `source_venv()` honours an already-active interpreter:
```bash
if [[ -n "${VIRTUAL_ENV:-${CONDA_PREFIX:-}}" ]] && command -v python >/dev/null; then
    echo "Using active Python: $(command -v python)"; return 0
fi
```
The Hellbender `miniconda3/v26.7.1-1_py314` module sets `CONDA_PREFIX`, so the
dispatcher used conda's **Python 3.14.7** instead of `.venv`'s 3.12.10.
**Always `source .venv/bin/activate` before any `rfd4-*` command or script**, exactly as
the README and the setup skill say. Do not rely on the dispatcher.

### Installed versions (exact)
| Component | Version |
|---|---|
| Python (uv-managed, in `.venv`) | 3.12.10 (cpython-3.12.10-linux-x86_64-gnu) |
| uv | 0.13.10 (host) / 0.13.4 (in `.venv`) |
| rfd4-proteina | 0.0.3 (editable, commit `db115af`) |
| torch | **2.14.1+cu126** (CUDA runtime 12.6) |
| tmol / tmol-ops-cu12 | 0.2.0 / 0.2.0 |
| cuequivariance / -torch / -ops-cu12 / -ops-torch-cu12 | 0.13.0 (all four) |
| atomworks | 3.0.4 |
| biotite | 1.6.0 |
| hydra-core | 1.3.8 |
| lightning | 2.6.6 |
| numpy | 2.5.5 |
| transformers | 5.24.1 |
| bionemo-ir (BioIR) | **not installed** (glibc 2.28) |
| Model bundle | `nvidia/RFD4-Proteina` rev `a06e2509c7033b010fc43614e9fd840303588502` |
| Packages total | 164, `uv pip check` clean |

Torch sees the GPU: `cuda available True`, `NVIDIA A100 80GB PCIe`, capability `(8, 0)`,
2048x2048 matmul OK.

### Disk actually used
| Path | Size |
|---|---|
| `hf_home/` (model bundle 1.74 GB + CDR torsion data) | 1.7 G |
| `data/benchmarks/` | 75 M |
| `.venv/` + `.uv_cache/` | ~7-10 G |
| `data_path/` | empty (only needed for native ckpts / OF3) |

### Smoke test result
```
rfd4-generate inputs=data/benchmarks/monomer subset_to_examples=monomer-short \
    num_replicates=1 out_dir=./runs/smoke '~metrics' compile_lengths=null
```
- exit 0, **wall clock 43.81 s**, max RSS 5.81 GB (host RAM)
- `runs/smoke/inference_samples/monomer-short/monomer-short_generated.cif` — 830 ATOM
  records, 100-residue designed monomer, chain A, sequence written into
  `_entity_poly.pdbx_seq_one_letter_code`
- `runs/smoke/inference_metrics/per_example_metrics.csv` — one row, records seed
  `755613268`, `ckpt_path=nvidia/RFD4-Proteina`, nsteps 60, and the full sampling config
- No warnings of consequence. Two benign atomworks notices about unset `CCD_MIRROR_PATH`
  / `PDB_MIRROR_PATH` (optional mirrors), and one `torch.jit.script` FutureWarning.

### Known consequences of the CUDA 12 profile
- `inference_backend=bioir` is unavailable. Default `native` backend is in use.
- `make test` would run with an empty `LD_PRELOAD` (Makefile hardcodes a Debian
  libstdc++ path absent on AlmaLinux); posebusters may SEGFAULT. Untested, not needed.
- Repo working tree still clean; only untracked `hf_home/` added.

---

## PHASE 3 — Input preparation (2026-11-30, approved)

Files produced (durable):
- `PROJECT5/downloads/4zqk/4zqk.cif` — raw mmCIF from RCSB
- `PROJECT5/inputs/4zqk_pdl1_chainA.cif` — PD-L1 target, chain A only
- `PROJECT5/inputs/binder_pdl1.yaml` — the condition spec
- `PROJECT5/work/interface.py`, `make_target.py`, `check_annotated.py` — analysis scripts
- `PROJECT5/work/cifs/pdl1_binder_80.cif` — materialized annotated CIF (verification artifact)

### 1. Download
```bash
mkdir -p PROJECT5/downloads/4zqk && cd PROJECT5/downloads/4zqk
curl -sSL -o 4zqk.cif https://files.rcsb.org/download/4ZQK.cif        # 380,653 bytes
```
`_struct.title` = "Structure of the complex of human programmed death-1 (PD-1) and its
ligand PD-L1." Entities: 1 = 'Programmed cell death 1 ligand 1' (PD-L1), 2 = 'Programmed
cell death protein 1' (PD-1, mutation **C93S**, UNP residues 33-150), 3 = SODIUM ION.
Model 1 has 1666 atoms, **no hydrogens**.

### 2. Chain-A-only target
```bash
python -I work/make_target.py downloads/4zqk/4zqk.cif inputs/4zqk_pdl1_chainA.cif
```
Keeps author chain A + amino acids only; drops chain B (PD-1), the `NA` ion and `HOH`.
- 874 heavy atoms, **115 residues, auth 18-132, contiguous (no numbering gaps)**
- sequence:
  `AFTVTVPKDLYVVEYGSNMTIECKFPVEKQLDLAALIVYWEMEDKNIIQFVHGEEDLKVQHSSYRQRARLLKDQLSLGNAALQITDVKLQDAGVYRCMISYGGADYKRITVKVNA`
- **13 residues are missing sidechain heavy atoms** in the crystal (disordered surface
  residues), reported not repaired: GLU45, LYS46, LYS62, GLU71, ASP73, LEU74, LYS75,
  ARG82, GLN83, LYS89, GLN107, **ARG125**, LYS129.
  Only **ARG125** is also an interface residue (7/11 heavy atoms present). None of the
  three chosen hotspots is affected.

### THE NUMBERING TRAP (most important Phase 3 finding)
`docs/reference/yaml-json.md` states, for both `contig` and `conditions`:
> `res_id` ... resolves against the **original** input numbering (the mmCIF
> `label_seq_id`, not the `auth_seq_id`)

and warns that PyMOL shows `auth_seq_id` unless `set cif_use_auth, off`.

In **raw 4ZQK** the two differ: PD-L1 is `label_seq 1-115` but `auth_seq 18-132`,
a constant **offset of 17**. Using literature numbering against the raw file would
silently select the wrong residues (56 -> auth 73).

**But** biotite's `set_structure()` CIF round-trip writes `res_id` into *both*
`label_seq_id` and `auth_seq_id`. So in `inputs/4zqk_pdl1_chainA.cif` the two
**coincide at 18-132**. This is the same property the repo's own
`docs/examples/inputs/5o45_cropped.cif.zst` has (label == auth == 17-131), which is
presumably how it was made. Verified by spot-check:

| res_id in my target file | residue | res_id 39/98/106 would give |
|---|---|---|
| 56 | **TYR** | GLU39 (wrong) |
| 115 | **MET** | ALA98 (wrong) |
| 123 | **TYR** | LEU106 (wrong) |

So the spec uses **56 / 115 / 123**, the literature PD-L1 numbers, exactly like the
repo example. Against raw 4ZQK it would have to be 39 / 98 / 106.

Output numbering is a third scheme: `contig` renumbers each output chain from 1, so in
the generated/annotated CIF the target is 1-115 and the hotspots appear at 39/98/106.

### 3. Hotspots — PD-L1 residues contacting PD-1, 5 A heavy-atom cutoff
```bash
python -I work/interface.py downloads/4zqk/4zqk.cif 5.0
```
Method: every heavy atom (element != H) of author chain A vs every heavy atom of author
chain B, full pairwise distance matrix, cutoff <= 5.0 A. Waters and the Na ion excluded.

**22 PD-L1 interface residues.** `auth` is the literature/PDB number and the number to
use in the spec; `label` is raw-4ZQK `label_seq_id`.

| auth | label | aa | min dist (A) | PD-1 partners |
|---|---|---|---|---|
| 18 | 1 | ALA | 4.75 | GLU84 |
| 19 | 2 | PHE | 2.92 | GLU84, LYS78 |
| 20 | 3 | THR | 4.57 | LYS78 |
| 23 | 6 | VAL | 3.79 | GLN75 |
| 26 | 9 | ASP | 3.15 | GLN75, SER73 |
| 54 | 37 | ILE | 3.50 | ALA132, LEU128 |
| **56** | 39 | **TYR** | 3.55 | ALA132, GLN133, ILE134 |
| 58 | 41 | GLU | 3.88 | ILE134 |
| 63 | 46 | ASN | 4.92 | ALA132 |
| 66 | 49 | GLN | 2.91 | ALA132, LYS131, PRO130 |
| 76 | 59 | VAL | 4.17 | LYS131 |
| 113 | 96 | ARG | 2.65 | GLU136, ILE134 |
| **115** | 98 | **MET** | 3.79 | ALA132, ILE126, ILE134, LEU128, SER127 |
| 117 | 100 | SER | 3.83 | LEU128 |
| 119 | 102 | GLY | 3.73 | GLU84 |
| 120 | 103 | GLY | 3.73 | GLU84, LYS78 |
| 121 | 104 | ALA | 2.68 | ASN66, GLU84, ILE126, LEU128, LYS78, TYR68, VAL64 |
| 122 | 105 | ASP | 2.56 | ASN66, ILE126, LYS78, THR76, TYR68 |
| **123** | 106 | **TYR** | 2.70 | GLU136, GLY124, ILE126, ILE134, LEU122, THR76, TYR68 |
| 124 | 107 | LYS | 2.91 | ASP77, GLN75, LYS78, THR76 |
| 125 | 108 | ARG | 2.61 | ASN74, GLN75, THR76 |
| 126 | 109 | ILE | 4.87 | GLN75 |

auth_seq_id list: `18, 19, 20, 23, 26, 54, 56, 58, 63, 66, 76, 113, 115, 117, 119, 120,
121, 122, 123, 124, 125, 126`

18 of the 22 make the contact with a **sidechain** atom (the other 4 -- 18, 119, 120,
126 -- touch only via backbone, so they are poor hotspot choices).

**Independent cross-check:** the repo's own PD-L1 example (from 5O45) uses hotspots
TYR56, MET115, TYR123. Those are exactly three of the strongest sidechain contacts found
here, independently, from a different PDB entry. That validates both the contact
calculation and the numbering choice. Chose those same three for the spec.

### 4. Input format the repo expects
Read `docs/how-to/input_prep/yaml-json.md`, `docs/reference/yaml-json.md`,
`docs/how-to/binder-in-10-lines.md`, and `docs/how-to/input_prep/examples/condition_spec_ppi.yaml`.

Shape: a top-level key names the design; `input` / `contig` / `conditions` beneath it.
- `input` — `.cif`, `.cif.gz` or `.bcif`; **relative to the spec file's directory**, not cwd
- `contig` — comma-separated tokens. `/0` = chainbreak. `A18-132` = preserved segment by
  original chain + res_id. `75-85` = unnamed expandable segment, length sampled in range.
  Must contain at least one preserved segment.
- `conditions` — `{annotation: {value: [{select: ...}]}}`. Hotspots are **atom-level**:
  `C_HOT: {true: [{select: "sel('A/*/56/[CG,OH]')"}]}`.
- Selection path syntax is `sel('<chain>/<res_name>/<res_id>/<atom_name>')`; trailing
  fields default to `*`, and **omitting a field drops everything after it** — so
  `sel('B/*/N')` is NOT "chain B atom N", you need `sel('B/*/*/N')`.
- Repo default for protein binders (also stated in `AGENTS.md`): target backbone-only
  internal geometry `C_CRDGRP`, full target sequence `C_SEQ`, plus hotspots `C_HOT`.

### 5. Side-by-side: repo's example vs. mine
Repo, `docs/how-to/input_prep/examples/condition_spec_ppi.yaml` (PD-L1 from 5O45):
```yaml
pdl1_binder:
  input: ../../../examples/inputs/5o45_cropped.cif.zst   # PD-L1, chain A, res 17-131
  contig: "50-120, /0, A17-131"
  conditions:
    C_CRDGRP:
      1:
        - select: "sel('A/*/*/[N,CA,C,O]') and not has_nan_coord()"
    C_SEQ:
      true:
        - select: "sel('A')"
    C_HOT:
      true:
        - select: "sel('A/*/56/[CG,OH]')"    # TYR56
        - select: "sel('A/*/115/[CG,SD]')"   # MET115
        - select: "sel('A/*/123/[CD2,OH]')"  # TYR123
```
Mine, `inputs/binder_pdl1.yaml` (PD-L1 from 4ZQK, ~80 residues):
```yaml
pdl1_binder_80:
  input: 4zqk_pdl1_chainA.cif          # PD-L1, chain A, res 18-132
  contig: "75-85, /0, A18-132"         # ~80-residue binder, then the whole target
  conditions:
    C_CRDGRP:
      1:
        - select: "sel('A/*/*/[N,CA,C,O]') and not has_nan_coord()"
    C_SEQ:
      true:
        - select: "sel('A')"
    C_HOT:
      true:
        - select: "sel('A/*/56/[CG,OH]')"    # TYR56
        - select: "sel('A/*/115/[CG,SD]')"   # MET115
        - select: "sel('A/*/123/[CD2,OH]')"  # TYR123
```
Differences, all deliberate:
| | repo example | mine |
|---|---|---|
| target source | 5O45, res 17-131 (115 res) | 4ZQK, res 18-132 (115 res) |
| binder length | `50-120` | `75-85` (~80 as requested) |
| conditions | identical | identical |
| hotspot res_ids + atom sets | identical | identical |

The three condition blocks and all three hotspot selections are **character-for-character
the same**; only the target file, its residue range and the binder length differ.

### 6. Verification with the repo's own tool (not my own check)
```bash
python -I scripts/write_condition_spec_cifs.py \
    <PROJECT_ROOT>/inputs/binder_pdl1.yaml \
    --out-dir <PROJECT_ROOT>/work/cifs --verbose
# -> wrote .../work/cifs/pdl1_binder_80.cif     (exit 0, dry-run safeguards passed)
```
Then decoded the emitted `condition_*` columns (`work/check_annotated.py`):

| check | result |
|---|---|
| `condition_hotspot_1_atom` | exactly **6 True** atoms, all chain A: TYR CG/OH, MET CG/SD, TYR CD2/OH; binder False |
| hotspot residue identities | **TYR, MET, TYR** (at output res_id 39/98/106 = auth 56/115/123) |
| `condition_sequence_1_residue` | chain A = real residue names for all 115; binder = `<M>` (masked, free) |
| `condition_CoordinateGroup_1_atom` | **460 atoms in group 1** = 115 x 4; atom names exactly `{N, CA, C, O}`; everything else `-1` (unset) |
| `annotation_expsegmin/max` | binder chain: **min 75, max 85** |
| output chains | A = target (115 res), B = binder (collapsed expandable segment, res_name `75-85`) |

One benign verbose notice: `Expandable segment sentinel insertion copied annotation values
without explicit re-derivation for source atom_idx=1870: ['is_aromatic',
'is_backbone_atom', 'label_alt_id', 'stereo', 'transformation_id']`.

Note: with the default `input_as_annotated_cif: false` atomworks rebuilds full residues
(the annotated CIF has 1871 atoms for the target vs 874 heavy atoms in, i.e. it adds the
missing sidechain atoms listed in step 2 **and** hydrogens). That is the documented
behaviour for a raw input and what the repo's own example relies on; `not has_nan_coord()`
in `C_CRDGRP` keeps un-modelled coordinates out of the rigid group.

---

## PHASE 4 — End-to-end test run, 2 designs (2026-11-30, approved)

**Result: pipeline runs end to end. Both designs valid, all conditioning honoured.**

### Command
```bash
cd <PROJECT_ROOT>/RFD4-Proteina
export HF_HOME="$PWD/hf_home" DATA_PATH="$PWD/data_path" PATH="$HOME/.local/bin:$PATH"
source .venv/bin/activate                       # mandatory, see Phase 2 failure #3
cd <PROJECT_ROOT>

/usr/bin/time -v rfd4-generate \
    inputs=<PROJECT_ROOT>/inputs/binder_pdl1.yaml \
    num_replicates=2 \
    batch_size=1 \
    out_dir=<PROJECT_ROOT>/runs/pdl1_test \
    compile_lengths=null \
    '~metrics'
# exit 0
```
`batch_size=1` per `AGENTS.md` ("test its longest input at batch size 1").
`compile_lengths=null` skips the `torch.compile` warm-up. `'~metrics'` skips scoring
(no refolding oracle installed). Kept the real `75-85` binder length rather than
shrinking it, so this exercises the same code path as the real campaign.

### Performance
| Measure | Value |
|---|---|
| **Wall clock (2 designs, total)** | **44.08 s** |
| Of which: startup + model load to GPU | ~15 s (09:39:38 -> 09:39:53) |
| Of which: GPU compute | ~18 s, two bursts at 94-97% util |
| Per design (steady state) | **~9 s** at ~80 residues, batch 1, no `torch.compile` |
| **Peak GPU memory** | **2845 MiB = 2.78 GiB of 81920 MiB (3.5% of the A100)** |
| Peak GPU utilization | 97% |
| Max host RSS | 5.80 GB |
| CPU | 126% of one core |

GPU sampled every 2 s to `logs/gpu_phase4.csv` (29 samples) with:
```bash
nvidia-smi --query-gpu=timestamp,memory.used,utilization.gpu --format=csv,noheader -l 2
```
Memory profile: 4 MiB (process up) -> 2257 MiB (model resident) -> 2353 -> **2845 MiB**
plateau through both designs -> 521 -> 0.

**Headroom:** at 2.78 GiB for batch 1, the 80 GB A100 is nowhere near saturated.
Raising `batch_size` is the obvious lever for a real campaign.

### Output files
```
runs/pdl1_test/
├── inference_metrics/
│   └── per_example_metrics.csv                                    2,835 B   (2 rows, 43 cols)
└── inference_samples/
    ├── pdl1_binder_80_0/pdl1_binder_80_0_generated.cif          581,022 B
    └── pdl1_binder_80_1/pdl1_binder_80_1_generated.cif          556,910 B
```
Total 1.1 MB. One directory per design, named `<design_key>_<replicate_index>`.
Each CIF holds the **complete complex**: chain A = the 115-residue PD-L1 target,
chain B = the generated binder. Uncompressed because `compress_outputs: false` is the
default.

### Design validation (`work/check_design.py`)
| | design_0 | design_1 |
|---|---|---|
| binder length | **83** residues | **77** residues |
| within requested 75-85 | yes | yes |
| target preserved | 115 res, sequence identical to input | same |
| hotspot identities (out res_id 39/98/106) | TYR / MET / TYR OK | TYR / MET / TYR OK |
| min dist binder -> TYR56 | 3.40 A | 3.60 A |
| min dist binder -> MET115 | 3.38 A | 3.36 A |
| min dist binder -> TYR123 | 2.76 A | 2.83 A |
| **hotspots engaged (<=5 A)** | **3/3** | **3/3** |
| target residues within 5 A of binder | 32 | 22 |

Binder sequences:
```
design_0 (83): RTSAFTALDGVTQEEVELFNKAEDLRAKGNKLWNQGKFDEAKADFQEAQESFETLLSSSNTTLRKFAQVHLSALHKNLTALES
design_1 (77): SAEDVKWLLEVALSVAEKLQAPSELINNIQKALEAVEKEEFDTASSHLLEAISLAKENHFFSLAGILEKALEELESI
```
Both are helical-looking, Glu/Leu/Ala-rich de novo sequences, as expected for this model
class. Neither resembles PD-1 (which was never supplied).

**Epitope recapitulation** (designed interface vs the native PD-1 epitope from Phase 3,
same 5 A criterion):
- design_0: **18 of 22** native PD-L1 epitope residues contacted (82%), 14 novel contacts.
  Shared (auth numbering): 18, 19, 20, 54, 56, 58, 63, 66, 113, 115, 117, 119, 120, 121,
  122, 123, 124, 125
- design_1: **13 of 22** (59%), 9 novel contacts.
  Shared: 54, 56, 58, 66, 76, 113, 115, 117, 120, 121, 122, 123, 125

Both binders land on the real PD-1 binding face without ever seeing PD-1 — only the three
hotspot atoms pairs and the target backbone/sequence. This is the strongest evidence the
conditioning worked.

### Recycling: the default was already correct for PPI
`configs/inference.yaml` defaults to `recycle_strategy: thinking_medium`, and
`configs/recycle_strategy/thinking_medium.yaml` is nothing but an include of
`medium/front_loaded`, which is **exactly** the PPI "Medium" recommendation in the
[recycling schedules table](docs/how-to/run-the-model.md#recycling-schedules):
`n_recycle_schedule: [[5,6],[10,5],[5,4],[10,3],[20,2],[10,1]]`, 60 sampling steps,
180 total trunk passes. So this run used the right schedule by default.
For the real campaign still pass `recycle_strategy=medium/front_loaded` **explicitly**
(per `AGENTS.md`: keep recycle settings explicit), because `thinking_*` are documented as
plain front-loaded aliases, not task-aware selectors, and could change meaning.

### Three discrepancies worth knowing
1. **No `*_input.cif` was written.** `docs/how-to/binder-in-10-lines.md` states: "The
   conditioned input is saved next to each design as `*_input.cif`." It was not, and
   `configs/inference.yaml` has no option that produces it. To archive exactly what the
   model consumed, use `scripts/write_condition_spec_cifs.py` as in Phase 3.
2. **Both designs record the identical seed** `756859057.0` in
   `per_example_metrics.csv`, yet they differ (83 vs 77 residues, different sequences).
   The column is the run-level base seed, not a per-design seed, so **an individual design
   cannot be reproduced from this CSV alone**. Reproduce at the run level instead:
   same spec + same base seed + same `num_replicates` + same replicate order.
3. **The CSV does not record the recycle schedule.** Its only recycle columns are
   `generation.n_recycle = 0.0` and `generation.condition_on_recycle_remaining = 1.0`;
   `n_recycle_schedule` is absent. Taken at face value `n_recycle=0` reads as "no
   recycling", which is wrong — the schedule was active. Record `recycle_strategy`
   yourself alongside each run.

### Provenance recorded by the run
`ckpt_path=nvidia/RFD4-Proteina`, `ckpt_name=model.safetensors`,
`task=pdl1_binder_80`, `generation.args.nsteps=60`, `num_replicates=2`,
`dataset_name=<PROJECT_ROOT>/.../inputs/binder_pdl1.yaml`. `chain_of_interest` is empty;
set `save_chain_of_interest=true` if you later want foldseek clustering.

### Not done (deliberately)
No large batch launched. No refolding/designability scoring — that needs the OpenFold3
or AlphaFold2 environment skipped in Phase 2 (`--skip-search-envs`), about 5-17 GB.
Without it there is **no evidence these designs would fold or bind**; they are
unscored generative output.

---

## PHASE 5A — Refolding oracle survey (2026-11-30). NOTHING INSTALLED.

Docs read: `docs/how-to/refolding.md`, `docs/how-to/evaluate-with-metrics.md`,
`docs/reference/metrics.md`, `configs/metrics/pass_criteria/all_pass_criteria.yaml`,
`configs/metrics/refolding_oracles/of3.yaml`, `scripts/setup_search_envs.sh`,
`src/rfproteina/metrics/oracles/oracle_metric.py`, `src/rfproteina/utils/chain.py`.

### What `--skip-search-envs` actually skipped
Exactly one thing: the final `scripts/setup_search_envs.sh` step of `setup.sh`. That script
only (a) downloads oracle container images + weights into `DATA_PATH` and (b) appends an
`AF2_*`/`AF3_*` block to `.env.local` between
`# >>> rfd4 search environments >>>` markers. It installs **no Python packages**.
Separately, `download_assets.sh ... --skip-of3` skipped the OpenFold3 image and weights.
Nothing else was skipped; the model, benchmarks and `.venv` are complete.

### Does installing it break the CUDA 12 profile? NO.
The oracles run in **their own Apptainer containers**, entirely outside `.venv`:
> "Refolding needs a structure prediction **oracle**, which runs in a separate runtime from
> the model environment." -- `docs/how-to/refolding.md`
> "Refolding runs in its own container even when generation uses the native environment."
> -- `docs/installation.rst`

Consequences, all verified:
- No `uv pip install`, so `torch 2.14.1+cu126` and the 164-package env are untouched.
- The **glibc 2.28 problem cannot recur** — the container ships its own glibc. This is why
  the oracle is installable here even though `bionemo-ir` was not.
- The container's CUDA major is chosen independently of our Torch build.
  `detect_oracle_cuda()` parses `nvidia-smi` (CUDA 13.3) and picks the **cuda13** image.
  That is correct and unrelated to our cu126 Torch.
- Host prerequisites met: `apptainer 1.5.5-1.el8`, `allow setuid = yes`,
  `max_user_namespaces = 2059441`, `apptainer exec` available.
  AF2's note "Pallas requires GPU compute capability 8.0 or newer" — A100 is **8.0**, OK.
- `data_path/` is gitignored (`.gitignore:310`), so the repo tree stays clean.

### Three oracles available
| Oracle | Select with | Image | Weights | Total | Licence / catch |
|---|---|---|---|---|---|
| **AF3** | default | AF3 apptainer 3.50 GB | **not downloadable** | — | Weights gated by Google DeepMind. The repo's *configured* default but unusable without your own copy. |
| **OpenFold3** | `metrics/refolding_oracles=of3` | same AF3 apptainer, `of3_af3_refolding_env-cuda13.sif` **3.503 GB** | `of3_ported_weights.bin.zst` **1.369 GB** | **~4.87 GB** | Apache-2.0, free. Converted OF3 weights are an ordinary AF3 model dir; the worker reads the provenance file and enables OF3 branches itself. |
| **AlphaFold 2** | `metrics/refolding_oracles=af2` | `alphafold2-pallas-cuda13-amd64.sif` **6.05 GB** | DeepMind params tar **~5.3 GB** | **~11.4 GB** | CC BY 4.0. Protein only; does not replace the AF3/OF3 DNA or small-molecule oracles. |

**Which the repo prefers:** AF3 is the configured default
(`configs/metrics/all_metrics.yaml` registers the AF3 oracle group, 53 entries), but its
weights are gated. **OpenFold3 is the intended free path** — same runtime, no extra
container, Apache-licensed.

**Recommendation: OpenFold3.** Cheapest (4.87 GB vs 11.4 GB), free, the repo's default
code path, and — relevant to the research question — it is an **AF3-architecture** model,
so pairing it with your ColabFold **AF2-Multimer v3** gives two genuinely different
architectures. Installing the repo's AF2 oracle instead would duplicate what ColabFold
already does and weaken the comparison.

### Install cost
- **Disk:** ~4.87 GB download. `/cluster/pixstor` has 1.4 P free; PROJECT5 is at 9.8 G.
  Non-issue. Artifacts land in `RFD4-Proteina/data_path/openfold3/{runtime,weights,jax_cache}`.
- **Time:** Phase 2 pulled 1.82 GB from the same HF repo in 74 s (~24 MB/s), so
  **~3.5 min of download**, plus a SHA-256 check of the 3.5 GB `.sif`. Budget **5-10 min**.
- **Exact command** (verified by `--dry-run`, which downloaded nothing):
```bash
bash scripts/setup_search_envs.sh --af3 --of3-weights --no-af2 --arch amd64 --cuda 13
# or equivalently: ./scripts/download_assets.sh "$DATA_PATH"     (i.e. without --skip-of3)
```
Dry run confirmed it would fetch, from revision `598acab93d5d0aeacc4362f6e88dc20e7db85ef6`:
`openfold3/runtime/of3_af3_refolding_env-cuda13.sif` (sha256 `7bbd3547...`) and
`openfold3/weights/of3_ported_weights.{bin.zst,provenance.json}`, then write to `.env.local`:
```
AF3_IMAGE=".../data_path/openfold3/runtime/of3_af3_refolding_env-cuda13.sif"
AF3_JAX_CACHE_DIR=".../data_path/openfold3/jax_cache"
AF3_MODEL_DIR=".../data_path/openfold3/weights"
```
**Caution:** that script rewrites `.env.local`, stripping and re-appending its marker block.
My `DATA_PATH` / `HF_HOME` lines sit outside the markers and survive, but back the file up first.

### METRIC NAMES: what you asked for vs what the repo actually computes
Scoring is turned on with `metrics_tags='[ppi_refolding]'` (add `hotspot_conditioning`
for hotspot-obedience metrics). Source of truth:
`src/rfproteina/metrics/oracles/oracle_metric.py` lines 95-125.

| You asked for | Repo's actual name | What it really is |
|---|---|---|
| interface PAE | **`oracle_ppi.ipae_coi`** | `np.mean` of AF3's `chain_pair_pae` over the chain-of-interest's chain pairs. Scale factor **1.0** -> Angstroms. This is the conventional "interface PAE". |
| (repo also gives) | **`oracle_ppi.min_ipae_coi`** | `np.min` of `chain_pair_pae_min` over the COI's pairs — the *tightest* interface PAE, not the mean. **This is the one the repo's own filter uses.** |
| binder pLDDT | **`oracle_ppi.plddt_coi`** | Per-chain pLDDT of the chain of interest, **rescaled x100 to 0-100** (not 0-1). |
| design vs refold RMSD | **`refolded_backbone_rmsd.rmsd`** | Backbone self-consistency RMSD (scRMSD), whole complex. |
| " | `refolded_target_aligned_binder_rmsd.rmsd` | Binder all-atom RMSD after aligning on the fixed target. |
| " | **`refolded_target_backbone_aligned_binder_rmsd.rmsd`** | RMSD of non-coordinate-conditioned atoms after aligning on conditioned backbone. **The one the repo uses for PPI passing.** |

Also emitted: `overall_plddt`, `overall_ptm`, `overall_iptm`, `ptm_coi`, `pae_coi`,
`iptm_coi`, `ranking_score`, `fraction_disordered`, `has_clash`,
`frac_under_1`/`1.5`/`2`, and one `min_ipae_<chain_i>_<chain_j>` per chain pair.

Column prefix stays **`oracle_ppi.`** even with `metrics/refolding_oracles=of3`: `of3.yaml`
changes only `oracle_name` (the artifact namespace, so OF3 and AF3 results do not collide),
not the config key. Confirmed in `of3.yaml` and the header comment of `all_pass_criteria.yaml`.

### YOUR "interface PAE < 10" FILTER DOES NOT MATCH THE REPO'S
The repo's shipped PPI pass criterion (`configs/metrics/pass_criteria/all_pass_criteria.yaml`,
output column `ppi.pass`) ANDs **three** thresholds:
```yaml
ppi:
  oracle_ppi.ptm_coi:                                   min: 80.0     # 0-100 scale
  oracle_ppi.min_ipae_coi:                              max: 1.5      # Angstroms
  refolded_target_backbone_aligned_binder_rmsd.rmsd:    max: 2.5      # Angstroms
```
So: it thresholds **`min_ipae_coi` at 1.5**, not interface PAE at 10. Those are different
quantities on different reductions — `min_ipae_coi` is a minimum over residue pairs, which
runs far lower than a mean interface PAE, so 1.5 is not as brutal as it looks. In 5B I will
report `ipae_coi`, `min_ipae_coi` and the repo's `ppi.pass` **all three**, and separately
apply your `ipae_coi < 10` as an explicit extra filter, so your presentation can show both.

### Chain of interest resolves correctly (checked)
`plddt_coi` is only "binder pLDDT" if the COI is the binder. `get_chain_of_interest()`
(`src/rfproteina/utils/chain.py:29`) picks the chain with the **least sequence conditioning
relative to length**. Our binder is `C_SEQ`-masked and the target fully `C_SEQ`-conditioned,
so the binder wins unambiguously. (Phase 4's CSV showed `chain_of_interest` empty only
because `'~metrics'` disabled the metrics stack entirely.)

### Timing unknown, and I will not guess
No measured refolding cost exists yet. Two things will distort the first run:
- **JAX compilation cache cold start.** `AF3_JAX_CACHE_DIR` starts empty, so design #1 pays
  a JIT compile the rest do not. Per-design cost must be read from the *second* design on.
- **Pre-oracle filters.** `docs/how-to/refolding.md`: "leave pre-oracle filters on — they are
  your biggest lever on refolding cost". Six ship enabled; they skip the oracle when a cheap
  check fails. With only 2 designs this is irrelevant, but it dominates a 500-design campaign.

### Phase 5C prerequisite — your ColabFold path was slightly wrong
Stated: `<USER_SCRATCH>/envs/colabfold` with weights in `colabfold_weights/params`.
Found: the conda env is there and `bin/colabfold_batch`, `colabfold_search`, `colabfold_relax`,
`colabfold_split_msas` all exist (dated 2026-10-20). But `colabfold_weights/` is **not** inside
the env — it is one level up:
```
<COLABFOLD_WEIGHTS>/params
```
All five AF2-Multimer v3 parameter files are present
(`params_model_{1..5}_multimer_v3.npz`), plus the env sits beside `esmfold`, `boltz2` and others.

### PHASE 5A addendum — can the cluster's DeepMind AF3 weights drive the repo's AF3 oracle?
**Yes. Switching the plan to genuine AF3.** Time spent: ~12 min, inside the box.

What exists on the cluster (from `module show alphafold3/alphafold3_v301_deepmind`):
- Weights: **`<AF3_MODEL_DIR>/`** containing
  `af3.bin` (1.1 G) and `af3.bin.zst` (974 M), dated 2024-11-21. Mode `-rw-r--r--`,
  owner `a2_plmx7:nic-software-installer` -> **world-readable, confirmed readable as <user>**.
- Cluster AF3 container: `/cluster/software/src/SINGULARITY_IMAGES/alphafold3/ALPHAFOLD_3.0.1/alphafold3_301.sif` (5.0 G), AF3 **3.0.1**.
- `ALPHAFOLD_DIR=<AF3_DB_ROOT>`; DB at `alphafold3_database/`.
- Project 2 (`TBM_AGENT/SCRIPTS/run_af3_target.slurm`) passed exactly
  `--model_dir=<AF3_MODEL_DIR>`.

Why it fits the repo's oracle, verified in source:
1. **Layout matches.** `run_alphafold_batch.py:82 _is_of3_model_dir()` looks for
   `of3_ported_weights.provenance.json` in `AF3_MODEL_DIR`. Absent -> returns `False` ->
   the worker takes the **genuine AF3 code path**. A plain directory holding `af3.bin` is
   exactly what AF3's own `--model_dir` wants, which is how Project 2 used it.
2. **Documented and intended.** `docs/quickstart.rst:50`: "AlphaFold 3's own weights are
   gated by Google DeepMind, so **decline that download if you will point `AF3_MODEL_DIR`
   at your own copy.**" AF3's *code* is open source and ships inside the image; only the
   weights are gated and user-supplied.
3. **The bind mount is automatic.** `af3_apptainer.py:73 _af3_resource_bind_args()` binds
   `AF3_MODEL_DIR` and `AF3_JAX_CACHE_DIR` into the container as `path:path`. So
   `/cluster/VAST/...` is mounted without touching `APPTAINER_BIND_PATHS`.

### The container image is still required — the cluster's AF3 sif cannot substitute
`af3_apptainer.py:115` requires `AF3_IMAGE`, and the command it builds is
`apptainer run --nv <sif> python <repo>/src/rfproteina/af3/run_alphafold_batch.py ...`.
That script's imports (`run_alphafold_batch.py:30-34`) are:
```python
import af3_runtime as _runtime
import jax
from alphafold3.constants import chemical_components
from alphafold3.data import featurisation as _featurisation
```
**`af3_runtime` is the repo's own in-image shim.** The cluster's `alphafold3_301.sif` has
`/app/alphafold3/run_alphafold.py` but no `af3_runtime`, so pointing `AF3_IMAGE` at it
would fail on import. We must download `of3_af3_refolding_env-cuda13.sif` either way.

### Revised plan and cost
| | OpenFold3 (5A plan) | **AF3 (new plan)** |
|---|---|---|
| runtime image | `of3_af3_refolding_env-cuda13.sif` 3.503 GB | **same image, 3.503 GB** |
| weights | OF3 ported, 1.369 GB download | **0 bytes — reuse the cluster's `af3.bin`** |
| total download | 4.87 GB | **3.50 GB** |
| Hydra override | `metrics/refolding_oracles=of3` | **none — AF3 is the default** |
| CSV column prefix | `oracle_ppi.*` | `oracle_ppi.*` (unchanged) |

AF3 is both what you wanted and **cheaper**. Install command becomes:
```bash
bash scripts/setup_search_envs.sh --af3 --no-of3-weights --no-af2 --arch amd64 --cuda 13
```
(`--no-of3-weights` declines the OF3 download; the script then prints a note telling you to
set `AF3_MODEL_DIR` yourself and selects `metrics/refolding_oracles=af3`.)
Then edit `.env.local` so `AF3_MODEL_DIR="<AF3_MODEL_DIR>"`.

### One residual risk, and why trying AF3 first is free
No AF3 version is pinned anywhere in the repo (`apptainer/rfd4-proteina.def`, `Dockerfile`,
`pyproject.toml` contain no AF3 version); the refolding image is prebuilt and opaque. So I
**cannot** confirm from here that the AF3 build inside it loads a 2024-11-21 `af3.bin`
(the original 3.0.x release format). If the image carries a newer AF3 expecting a different
parameter layout, loading will fail.

That risk costs nothing to take: the 3.503 GB image is needed for either oracle, so if AF3
weights fail to load we download the OF3 weights (+1.369 GB, ~1 min) and add
`metrics/refolding_oracles=of3`. Fallback is one flag and one download, no re-install.

### Licensing note
The AF3 parameters are not redistributable: DeepMind's `WEIGHTS_TERMS_OF_USE.md` states they
may only be used if received directly from Google, and your own
`TBM_AGENT/ALPHAFOLD3_OUTPUT_NOTICE.txt` already records this. These were installed into a
shared cluster area by `a2_plmx7`. Project 2 already used them on this cluster, so this is
not new ground — but confirm the grant covers this project before publishing, and keep an
output-terms notice with any AF3-derived figures, as Project 2 did.

---

## PHASE 6A — Pre-oracle filters, batch-size tuning, campaign estimate (2026-11-30)

**Scope note / gap:** the brief says 6A.3 should use "the scoring cost measured in 5D".
**Phases 5B, 5C and 5D never ran.** 5A was reported, then Phase 6 arrived. Nothing is
installed; there is no AF3 refolding image, no `AF3_MODEL_DIR` wired, and no measured
per-design scoring cost anywhere on disk. Per the standing rule that every number must come
from a file the pipeline wrote, the scoring half of 6A.3 is left as an explicit formula with
its missing input named, not a guess.

### 6A.1 — The six pre-oracle filters

Source: `configs/metrics/pre_oracle_filters/all_pre_oracle_filters.yaml` (the whole file, 6
entries), `docs/reference/metrics.md#pre-oracle-filters`, tag logic in
`src/rfproteina/metrics/metric.py:397 applies_to_tags()`.

All six are `PassCriterionMetric` instances. Every one is **present** in the default config
(`configs/metrics/all_metrics.yaml` includes `pre_oracle_filters: all_pre_oracle_filters`),
so "on by default" really means "does its tag gate match the tags you pass".

| # | Filter | Metric key it thresholds | What that measures | Threshold | Tag gate | Active for OUR PPI run? |
|---|---|---|---|---|---|---|
| 1 | `unknown_residue_filter` | `amino_acid_composition.n_generated_unknown_residues` | Count of residues the model emitted as `UNK`, excluding UNK that came in via sequence conditioning (`amino_acid_composition.py:36`) | `max: 0` | none → always | **YES** |
| 2 | `sequence_adherence_filter` | `sequence_adherence.n_violations`, `sequence_probability_adherence.n_zero_violations`, `.n_one_violations` | Residues where the generated identity differs from the `C_SEQ` conditioning; plus violations of exact `C_SEQ_PROB_*` 0/1 constraints. Returns `n_violations=0` and `NaN` adherence when nothing was sequence-conditioned | `max: 0` (all three) | none → always | **YES** |
| 3 | `unindexed_insertion_mapping_filter` | `unindexed_insertion_mapping.n_unmapped_tokens`, `.n_sequence_mismatches` | Whether every residue of an *unindexed* motif was actually inserted, at the right identities | `max: 0` | `required_tags_all: [unindexed]` | no |
| 4 | `insertion_rmsd_filter` | `unindexed_metrics.insertion_rmsd` | Backbone RMSD of the inserted unindexed motif against its reference | `max: 1.0` Å | `all: [unindexed, insertion_rmsd_filter]` | no |
| 5 | `motif_rmsd_filter` | `motif_rmsd.rmsd` | Backbone RMSD of a conditioned motif against its reference | `max: 1.0` Å | `all: [motif_rmsd_filter]` | no |
| 6 | `ligand_clash_filter` | `clash_metrics.frac_atoms_clashing_inter_residue_polymer_ligand_1p5A` | Fraction of atoms in polymer↔ligand clashes at 1.5 Å | `max: 0` | `all: [ligand_clash_filter]`, `prohibited: [no_ligand]` | no |

Mechanics worth knowing:
- `pre_oracle_pass` is the recorded decision. Failing designs **skip the oracle but stay in
  the pass-rate denominator as zero-pass attempts** — so a funnel table built from these
  columns is honest by construction.
- `delete_failing_pre_oracle` defaults to **True** for `rfd4-generate` (`configs/inference.yaml:44`)
  and **False** for `rfd4-evaluate` (`configs/evaluate.yaml:25`). At campaign scale the
  `True` default silently deletes the CIFs of filter-failing designs. Set it to `false` if
  the funnel figure needs those structures.
- A filter reading a metric key that never got computed counts that as a **failure, not a
  skip**. So a filter's tag gate must be at least as strict as its metric's.

**Honest conclusion for this campaign: the "biggest lever" is nearly inert for us.** Only
filters 1 and 2 have gates we match, and both are cheap identity checks our Phase 4 designs
already satisfy (target sequence came through byte-identical; no `UNK` in either binder). The
four geometric/RMSD filters all need tags that a plain PPI binder run does not carry. So the
realistic planning assumption is that **close to 100 % of generated designs reach AF3**, and
the free geometric checks in 6C step 2 (hotspot contact, epitope overlap) are *my* additions,
not repo filters. That is the opposite of the docs' framing and it is the single biggest
driver of campaign cost.

**Doc vs. config discrepancy (following the config):** `docs/reference/metrics.md` lists
`sequence_adherence_filter`'s tag gate as `any: design`. The YAML has **no tag keys at all**,
and its own comment says "Run these checks for every design, regardless of metric tags."
The code (`applies_to_tags`) returns `True` when all three tag sets are empty, so the YAML
wins: this filter runs for every design, `design` tag or not. The docs are wrong here.

### 6A.2 — "Spread" hotspot set: the 7 residues I picked, and why

Method, in `work/pick_spread_hotspots.py` (uses the Phase 3 contact calculation, not new
assumptions): take the 22 PD-L1 interface residues from Phase 3, keep only the **18 that
touch PD-1 through a side-chain atom** (dropping 18, 119, 120, 126 — backbone-only contacts,
poor hotspots), then run **farthest-point sampling on side-chain centroids**, seeded at the
residue nearest the epitope centroid. That maximises the minimum spacing instead of letting
me eyeball it.

```bash
python -I work/pick_spread_hotspots.py downloads/4zqk/4zqk.cif 7
```

| auth res_id | aa | min dist to PD-1 | side-chain heavy atoms | contacting side-chain atoms |
|---|---|---|---|---|
| 20 | THR | 4.57 Å | 7/7 complete | CG2 |
| 26 | ASP | 3.15 Å | 8/8 complete | CB, CG, OD1, OD2 |
| 54 | ILE | 3.50 Å | 8/8 complete | CD1, CG1, CG2 |
| 76 | VAL | 4.17 Å | 7/7 complete | CB, CG1 |
| 113 | ARG | 2.65 Å | 11/11 complete | CB, CD, CG, CZ, NE, NH1, NH2 |
| 115 | MET | 3.79 Å | 8/8 complete | CB, CE, CG, SD |
| 124 | LYS | 2.91 Å | 9/9 complete | CB, CD, CE, CG, NZ |

Why these:
- **Genuinely spread.** Chosen set: min pairwise side-chain-centroid distance **6.7 Å**, mean
  **15.0 Å**, max 27.2 Å. The focused three (56/115/123): min 5.9 Å, mean **7.4 Å**, max 9.5 Å.
  So "spread" has ~2× the mean spacing — the variable actually varies.
- **All seven side chains are complete in the crystal.** Phase 3 found 13 PD-L1 residues
  missing side-chain heavy atoms, one of them an interface residue (ARG125). None of the
  seven is affected, so no hotspot sits on modelled-in atoms. ARG125 was not selected.
- **They span both sub-sites** of the epitope: the N-terminal strand region (20, 26), the
  central 54–76 patch, and the C-terminal 113–124 loop that carries most of the native
  contact area.
- **One deliberate overlap with "focused":** MET115. 7 residues chosen from an 18-residue
  epitope cannot avoid the strongest contacts without becoming a worse hotspot set. The
  overlap is 1/7.

Atom choice per hotspot — **this is my inference, not a documented rule.** The docs
(`docs/reference/yaml-json.md:133`) say only that `C_HOT` is an atom-level boolean; nothing
prescribes which atoms. The repo's one PPI example uses **two side-chain atoms per residue**,
a γ-position atom plus the distal functional atom (`TYR: CG,OH`, `MET: CG,SD`, `TYR: CD2,OH`).
I followed that pattern and kept it at **exactly two atoms per residue in both variants**:

| res | atoms | res | atoms |
|---|---|---|---|
| THR20 | `OG1, CG2` | ARG113 | `CG, CZ` |
| ASP26 | `CG, OD1` | MET115 | `CG, SD` |
| ILE54 | `CG1, CD1` | LYS124 | `CG, NZ` |
| VAL76 | `CG1, CG2` | | |

All 14 atoms verified present in `inputs/4zqk_pdl1_chainA.cif` with the expected residue
identities.

**Caveat that affects your comparison:** `hotspot_obedience`
(`configs/metrics/inline_metrics/design_metrics.yaml`, `max_hotspot_distance: 4.5`) is the
**fraction of hotspot *atoms*** with a binder atom within 4.5 Å. With 14 atoms instead of 6,
an identical-quality binder scores a coarser and generally lower obedience. Keeping two atoms
per residue in both variants keeps the per-atom definition constant, but `hotspot_obedience`
still is **not** comparable across the focused (6-atom) and spread (14-atom) cells. Compare
them on `oracle_ppi.*` and on the free epitope-overlap check instead, and report obedience
within a cell only.

### 6A.2b — Two findings that change how the campaign should be run

**1. Per-run seeds ARE recoverable — set `seed=` explicitly.** `src/rfproteina/generate.py:641-649`:
```python
if exists(cfg.seed): base_seed = cfg.seed
else:               base_seed = int(time.time() * 1000) % (2**31)
cfg.seed = base_seed + job_id   # Different seeds for different splits ids
```
So with `seed=<N>` passed explicitly, array task *k* runs on seed `N+k`, deterministically,
and that per-job value is what lands in the CSV. Each task writes its own
`results_<config>_<job_id>.csv` (`generate.py:653`). Phase 4 looked like "only a campaign-level
seed" because it was a single job (`job_id=0`) with `seed` unset. Per-**design** reproducibility
is still unavailable — replicates inside a job share the job seed.

**2. AF3 runs as a pre-spawned daemon, and single-sequence.** `scripts/launch_generate.sh:451-454`
emits an AF3 daemon pre-spawn block automatically when the resolved config contains an
`AF3Oracle`, one daemon per GPU; `af3_oracle.py:452 _prewarm_daemon()` warms it. So the
container start and the JAX compile are paid **once per array task**, not once per design.
And the oracle supplies AF3 with a structural **template** of the conditioned target
(`af3.yaml: oracle_ppi.template_query`) and an MSA only if you hand it one
(`_build_unpaired_msa_dict` reads `job.msa_paths_by_chain_id`, empty by default) — so there is
**no MSA database search** in the scoring path at all. Two consequences: scoring is pure GPU
inference, and generation + scoring should run in **one** `rfd4-generate` job rather than a
separate `rfd4-evaluate` pass, so the warm daemon is reused.

### 6A.2c — RISK: the repo's own `ppi.pass` may be unscoreable with `C_CRDGRP` conditioning

Found while tracing what the funnel's last stage reads. **Evidence, in order:**

1. Our spec conditions the target with `C_CRDGRP: {1: ...}` — coordinate **group 1**, exactly
   as the repo's `condition_spec_ppi.yaml` example does and as `AGENTS.md` instructs for PPI
   ("default to target backbone-only internal coordinates (`C_CRDGRP`)").
2. `src/rfproteina/conditions.py:261-272`: `InternalCoordinate` (`C_INTCRD`) is the
   "materialized internal-coordinate payload for atoms in **non-reserved** coordinate groups",
   with "`C_CRDGRP` is the source of truth for membership". Group 0 is
   `KNOWN_ABSOLUTE_COORDS`; our group 1 is non-reserved. `CoordinateGroup.default_annotation`
   (line 386) only ever infers groups **from** `C_CRD`, never the reverse.
3. Measured on the annotated CIF the repo's own writer produced in Phase 3
   (`work/cifs/pdl1_binder_80.cif`): the only coordinate-related column present is
   `condition_CoordinateGroup_1_atom` (460 atoms = 115 × 4 backbone, value `1`).
   **There is no `Coordinate` / `C_CRD` column at all.**

So for our inputs `sa_mask('C_CRD')` is empty and `sa_mask('C_INTCRD')` is what carries the
target. Cross-referencing that against the configs:

| Consumer | Query | Us |
|---|---|---|
| `af3.yaml` `oracle_ppi.template_query` | `(sa_mask('C_CRD') \| sa_mask('C_INTCRD')) & is_protein` | **fine** — handles both |
| `refolded_target_backbone_aligned_binder_rmsd.align_mask` | `~is_chain_of_interest & sa_mask('C_CRD') & is_protein_backbone` | **empty** |
| `refolded_target_aligned_binder_rmsd.align_mask` | `~is_chain_of_interest & (sa_mask('C_CRD') \| is_dna)` | **empty** |
| `refolded_backbone_rmsd.align_mask` | `is_protein_backbone` | **fine** — no coordinate-condition dependency |

And an empty align mask fails **silently, emitting no key at all**:
`gt_structure_comparison.py:60` → `align_structures_with_masks` returns `(None, None)` when the
alignment selection is empty; `structure_comparison_metric` line 240 → `return {}`. No
exception, no NaN — the column simply never appears.

`ppi.pass` thresholds `refolded_target_backbone_aligned_binder_rmsd.rmsd` at ≤ 2.5 Å, and the
docs state that a criterion reading an absent key **counts it as a failure, not a skip**. The
predicted symptom is therefore the one in `docs/how-to/run-the-model.md:254` — *"every design
silently fails, with no error"* — and a funnel whose last stage reports 0/9900 for reasons that
have nothing to do with design quality.

**Not yet proven, and here is the honest limit of the evidence:** I showed `C_CRD` is absent
from the *writer's* annotated CIF. The in-pipeline atom array at metric time is built by
atomworks during generation and could conceivably materialise `C_CRD` as well. Settling that
needs one real scored run, which needs the oracle — i.e. it is the first thing 6C stage 4
answers. It cannot be settled from the configs alone.

**Mitigations, all using repo mechanisms, none of them a change to your thresholds:**
- `refolded_backbone_rmsd.rmsd` (whole-complex backbone scRMSD) is immune and already runs
  under `ppi_refolding`; it is the natural stand-in for the RMSD leg.
- `configs/metrics/custom_metrics/` is an explicitly supported, git-ignored extension point
  (`all_metrics.yaml`: `optional custom_metrics: all_custom_metrics`). A copy of
  `refolded_target_backbone_aligned_binder_rmsd` with `sa_mask('C_INTCRD')` in place of
  `sa_mask('C_CRD')` restores the intended metric without touching shipped configs.
- Switching the spec to `C_CRDGRP: {0: ...}` would populate `C_CRD`, but it also pins the
  target's absolute pose instead of leaving it free — a change to the design problem, so not
  something I would do without you deciding it.

**I will not pick one of these.** Flagging it now because it decides whether 6C's stage-5 row
is meaningful, and because discovering it at 9,900 designs costs a great deal more than
discovering it at 450.

---

## PHASE 5B — AF3 oracle installed and the two Phase 4 designs scored (2026-11-30, approved)

**Outcome: works. AF3 with the cluster's DeepMind weights scores both designs.
Warm cost 30.8 s/design. The target-aligned RMSD metric comes back EMPTY, confirmed.**

### Install — commands that worked
```bash
cd <PROJECT_ROOT>/RFD4-Proteina
cp .env.local .env.local.bak.phase5b          # the script rewrites its marker block
export DATA_PATH="$PWD/data_path" HF_HOME="$PWD/hf_home" PATH="$HOME/.local/bin:$PATH"
source .venv/bin/activate

# dry run first (downloads nothing)
bash scripts/setup_search_envs.sh --af3 --no-of3-weights --no-af2 --no-af2-params \
     --arch amd64 --cuda 13 --dry-run
# the real thing
bash scripts/setup_search_envs.sh --af3 --no-of3-weights --no-af2 --no-af2-params \
     --arch amd64 --cuda 13                   # 35.5 s, sha256 verified OK
```
Then appended by hand (the script explicitly instructs this and will not do it for you):
```
AF3_MODEL_DIR="<AF3_MODEL_DIR>"
```

| | 5A predicted | measured |
|---|---|---|
| image | 3.503 GB | `of3_af3_refolding_env-cuda13.sif` **3,502,800,896 B**, sha256 `7bbd3547…` OK |
| weights download | 0 bytes (reuse cluster copy) | **0 bytes** — `af3.bin` bind-mounted from `<AF3_DB_ROOT>/` |
| install time | 5–10 min | **35.5 s** |
| `.env.local` | my `DATA_PATH`/`HF_HOME` survive | survived; marker block appended cleanly |
| Hydra override needed | none (AF3 is default) | none; passed `metrics/refolding_oracles=af3` explicitly anyway |

`data_path/` is now 3.3 G; `jax_cache/` 4.0 M after two designs.

### Two corrections to what Phase 5A told the user

**1. `af3_runtime` is a REPO file, not an in-image shim.** It lives at
`src/rfproteina/af3/af3_runtime.py` and reaches the container through
`af3_apptainer.py:138` → `--bind {batch_script.parent}:{batch_script.parent}`, so it is
importable because the script's own directory is on `sys.path`. Verified: `apptainer run
$AF3_IMAGE python -c "import af3_runtime"` fails *from inside the image alone*. So the 5A
claim that the cluster's `alphafold3_301.sif` "cannot substitute because it lacks
`af3_runtime`" was **wrong reasoning**. The image's real job is to supply the `alphafold3`
package + jax + the CUDA stack. Outcome unchanged (a container was needed either way, and
the supported one cost 35 s), but the justification was not sound.

**2. The image ships `alphafold3-open`, not DeepMind's `alphafold3`.**
`/app/alphafold/pyproject.toml` → `name = "alphafold3-open"`, module at
`/app/alphafold/src/alphafold3/__init__.py`, jax **0.10.2**, no installed version metadata.
So the real question was whether an *open reimplementation* reads DeepMind's 2024-11-21
`af3.bin`. **It does** — both designs folded, exit 0, no weight-loading warning. That closes
5A's one open risk, empirically. The OF3 fallback (+1.369 GB) was never needed.

### Scoring — command that worked
Phase 4 outputs were **copied first** (md5-verified) so the evaluator's refolds could not
touch them, per `AGENTS.md` "Preserve existing outputs":
```bash
cp -r runs/pdl1_test/inference_samples/* work/eval_inputs/

set -a; source RFD4-Proteina/scripts/load_local_env.sh; set +a   # exports AF3_*
/usr/bin/time -v rfd4-evaluate \
    inputs=$PWD/work/eval_inputs \
    metrics_tags='[ppi_refolding,hotspot_conditioning]' \
    metrics/refolding_oracles=af3 \
    out_dir=$PWD/runs/pdl1_eval_af3
# exit 0, wall 1:40.81
```
`rfd4-evaluate` (not `rfd4-generate`) is the right entry point here: it scores structures that
already exist on disk and regenerates nothing. Its `delete_failing_pre_oracle` default is
`False`, unlike generate's `True`.

### Timing — the number that decides campaign affordability
From the log's own timestamps (`logs/phase5b.log`):

| | wall | note |
|---|---|---|
| total process | **100.81 s** | includes interpreter + model + daemon spawn |
| design 1 (cold) | **55.35 s** | pays the JAX compile; `jax_cache` was empty |
| design 2 (warm) | **30.84 s** | **this is the per-design campaign number** |
| peak GPU (AF3) | **2,533 MiB** | of 81,920 — AF3 at 198 tokens is tiny |
| max host RSS | 2.93 GB | |

**Warm AF3 ≈ 30.8 s/design, ~3.8× the cost of generating one (8.0 s).** The daemon is spawned
once per process, so the 24.5 s cold-start premium amortizes to nothing over a cell of 1,100.
At only 2.5 GB, AF3 co-resides comfortably with generation on one A100.

### Results — both designs score well, both report `ppi.pass = 0`

| metric (repo's name) | design_0 | design_1 | repo threshold | verdict |
|---|---|---|---|---|
| `oracle_ppi.plddt_coi` (binder pLDDT, 0-100) | **89.60** | **94.47** | — | both strong |
| `oracle_ppi.ipae_coi` (interface PAE, Å) | **4.307** | **3.220** | — | — |
| `oracle_ppi.min_ipae_coi` | **1.105** | **0.955** | ≤ 1.5 | **both PASS** |
| `oracle_ppi.ptm_coi` | 84.0 | 90.0 | ≥ 80.0 | **both PASS** |
| `refolded_target_backbone_aligned_binder_rmsd.rmsd` | **ABSENT** | **ABSENT** | ≤ 2.5 | **no value** |
| `refolded_backbone_rmsd.rmsd` (whole-complex scRMSD) | **1.629** | **0.618** | (not in `ppi`) | would pass ≤ 2.5 |
| `oracle_ppi.overall_plddt` / `_ptm` / `_iptm` | 90.95 / 90 / 86 | 93.53 / 92 / 89 | — | — |
| `oracle_ppi.has_clash` / `fraction_disordered` | 0.0 / 0.0 | 0.0 / 0.0 | — | clean |
| `hotspot_obedience` | 0.8333 (5/6 atoms) | **1.0** (6/6) | — | — |
| `pre_oracle_pass` | 1.0 | 1.0 | — | both pass (as predicted in 6A.1) |
| **`ppi.pass`** | **0.0** | **0.0** | — | see below |
| **`ppi.all_metrics_present`** | **0.0** | **0.0** | — | the discriminator |

**User's own filter, `ipae_coi < 10`: both designs pass, comfortably (4.31 and 3.22).**
Note this is ~3× more permissive than the repo's `min_ipae_coi ≤ 1.5`, which they also pass.

### DEFINITIVE ANSWER: the RMSD metric comes back EMPTY, and 6A.2c was right about the cause
The repo logged it itself, once per design:
```
[rfproteina.metrics.oracles.pass_criterion_metric][WARNING] - Metric key(s)
['refolded_target_backbone_aligned_binder_rmsd.rmsd'] absent from metrics.
Treating as indeterminate (not a hard fail).
```
So the chain predicted in 6A.2c is confirmed end to end: `C_CRDGRP` group 1 materializes as
`C_INTCRD`, never `C_CRD` (the generated CIF carries `condition_InternalCoordinate_1_atom`
and `condition_CoordinateGroup_1_atom` and **no `C_CRD` column at all**) → that metric's
`align_mask` selects zero atoms → `structure_comparison_metric` returns `{}` → the column
never appears. `refolded_target_aligned_binder_rmsd` is absent for the same reason.
`refolded_backbone_rmsd` (`align_mask: is_protein_backbone`) computes fine.

**Correction to my own 6A.2c wording.** I wrote that the docs say an absent key "counts as a
failure, not a skip". The *code* is more careful than that: `pass_criterion_metric.py:131-136`
sets `all_present = False` **and** `passed = False`, and its docstring (line 122-124) says
`"pass"` is "always 0.0 but **should be treated as indeterminate**". There is a dedicated
second output, **`ppi.all_metrics_present`**, which is `0.0` exactly when this happened.

So the practical effect is the one I predicted — **`ppi.pass = 0.0` for every design,
regardless of quality** — but the funnel is *not* silently lying: `ppi.all_metrics_present=0`
marks those rows as unscoreable rather than failed. **Any funnel table must read both
columns**, or it will report 0/9,900 "failures" that are really 9,900 "not evaluated".
A row is a genuine fail only when `ppi.pass=0` **and** `ppi.all_metrics_present=1`.

### Output files
```
runs/pdl1_eval_af3/
├── evaluation_metrics/per_example_metrics.csv                      2 rows x 43 cols
└── evaluation_samples/
    ├── pdl1_binder_80_0_generated_6a243a11/
    │   ├── ..._af3_ppi_refolded.cif          591,670 B   (AF3's predicted complex)
    │   └── ..._af3_ppi_confidences.json      (the 16 confidence values above)
    ├── pdl1_binder_80_1_generated_2f53c422/  (same pair, 567,210 B)
    └── foldseek_input_chains/e1df5ade/all/   (binder-only chains, for clustering)
```
`chain_of_interest = B_1` in both rows — the binder, as Phase 5A predicted from
`get_chain_of_interest()`. So `plddt_coi` really is binder pLDDT.

### Interpretation (unscored → scored)
Phase 4 left two designs with no evidence they fold or bind. They now have it: binder pLDDT
89.6 / 94.5, interface PAE 4.3 / 3.2, min interface PAE 1.1 / 1.0, no clashes, nothing
disordered, and design-vs-refold whole-complex backbone RMSD **1.63 Å / 0.62 Å**. By every
computable criterion in the repo's own PPI definition, **both designs pass**; `design_1` is
the better of the two on every single metric. The only reason `ppi.pass` reads 0 is the
missing RMSD column, which is a config/conditioning mismatch, not a property of the designs.

---

## PHASE 5B-b — C_CRDGRP group 1 vs group 0 (C_CRD), 20 designs each (2026-11-30)

### FAILURE: the requested test is impossible as specified
`C_CRDGRP: {0: ...}` is rejected before any GPU work:
```
ValueError: C_CRDGRP requires an integer ID from 1 to 32767; reserved IDs are not editable.
```
`src/rfproteina/inference_utils/condition_spec.py:384` enforces `0 < int(value) <= C_CRDGRP.MAX_GROUP_ID`.
`docs/reference/yaml-json.md` agrees: `C_CRDGRP` takes a "positive integer ID ... or null".
Group 0 is `CoordinateGroup.KNOWN_ABSOLUTE_COORDS`, a reserved sentinel, not a settable group.
The invalid file is kept at `inputs/binder_pdl1_grp0.yaml` as evidence.

### Substitution made (flagged, not silent)
`docs/reference/yaml-json.md` condition table: `C_CRD | coordinate | true/false | atoms |
Boolean selection; stores the atom's real coordinate`, and "`C_CRD` and `C_SEQ` are the two
conditions that take boolean selections directly in the spec."
So `inputs/binder_pdl1_ccrd.yaml` replaces the `C_CRDGRP: {1: ...}` block with
`C_CRD: {true: ...}` over the **identical** atom selection; everything else byte-identical.

Verified with the repo's own `write_condition_spec_cifs.py` — **the C_CRD route sets
coordinate group 0 by itself**, which is exactly the requested state:

| annotated CIF column | group-1 spec | C_CRD spec |
|---|---|---|
| `condition_coordinate_1_atom` | absent | **present** |
| `condition_CoordinateGroup_1_atom` | `1`, 460 atoms | **`0`, same 460 atoms** |
| `condition_hotspot_1_atom` | 6 True | 6 True |
| `condition_sequence_1_residue` | 1872 set | 1872 set |

Semantic difference, not just bookkeeping: group 1 gives internal geometry with the target's
absolute pose **free**; `C_CRD` gives absolute coordinates, **fixing** target position and
orientation in the global frame.

### Command that worked (both runs, `work/grp_test.sh`)
```bash
rfd4-generate \
    inputs=$P5/inputs/binder_pdl1.yaml \          # or binder_pdl1_ccrd.yaml
    num_replicates=20 batch_size=20 seed=20261130 \
    recycle_strategy=medium/front_loaded \
    metrics_tags='[ppi_refolding,hotspot_conditioning]' \
    metrics/refolding_oracles=af3 \
    delete_failing_pre_oracle=false compress_outputs=false \
    out_dir=$P5/runs/grptest_grp1 compile_lengths=null
```
Both exit 0. Pairing is genuine: the same seed produced **identical binder lengths in all 20
pairs** (mean 79.3), and all 40 designs engage 3/3 hotspots.

### ANSWER 1 — yes, both columns appear and `ppi.pass` becomes meaningful

| column | group 1 | group 0 (C_CRD) |
|---|---|---|
| `refolded_target_backbone_aligned_binder_rmsd.rmsd` | **0/20** | **20/20** |
| `refolded_target_aligned_binder_rmsd.rmsd` | **0/20** | **20/20** |
| `refolded_backbone_rmsd.rmsd` | 20/20 | 20/20 |
| `ppi.all_metrics_present` | **0.0 in all 20** | **1.0 in all 20** |
| `ppi.pass` | 0/20 (all indeterminate) | **8/20 genuine passes**, 12 genuine fails |

6A.2c is fully confirmed, and group 0 fixes it completely.

**But the RMSD leg turns out not to discriminate.** Which `ppi.pass` leg binds, group 0:
`ptm_coi ≥ 80` 17/20 · `min_ipae_coi ≤ 1.5` **9/20** · `rmsd ≤ 2.5` 13/20 · all three 8/20.
Designs failing **only** on the RMSD leg: **0**. The two legs that group 1 can already compute
give 8/20 on their own — identical to the full three-leg result. So the missing column costs
**no filtering power**; `min_ipae_coi` is the real gate. (`rmsd` median 1.85 Å but mean 6.50 Å,
max 57.83 Å — a few blown-up outliers, all of which fail `min_ipae_coi` anyway.)

### ANSWER 2 — no detectable quality difference, except hotspot obedience, where group 0 is WORSE
Paired Wilcoxon over the 20 matched pairs:

| metric | better is | group 1 | group 0 | delta | p |
|---|---|---|---|---|---|
| `plddt_coi` | higher | 87.235 | 88.031 | +0.795 | 0.452 |
| `ipae_coi` | lower | 9.514 | 8.103 | −1.411 | 0.452 |
| `min_ipae_coi` | lower | 3.980 | 3.729 | −0.251 | 0.729 |
| `ptm_coi` | higher | 82.850 | 83.000 | +0.150 | 0.284 |
| `overall_iptm` | higher | 62.450 | 69.850 | +7.400 | 0.472 |
| **`hotspot_obedience`** | higher | **0.917** | **0.842** | **−0.075** | **0.026** |
| `refolded_backbone_rmsd` | lower | 3.477 | 2.763 | −0.714 | 0.475 |

Free geometric checks (recomputed from the CIFs, same 5 Å criterion and same 22-residue
Phase 3 epitope):

| check | group 1 | group 0 | delta | p |
|---|---|---|---|---|
| native-epitope residues contacted | 14.300 | 13.800 | −0.500 | 0.431 |
| epitope fraction | 0.650 | 0.627 | −0.023 | 0.392 |
| hotspots engaged (of 3) | 3.000 | 3.000 | 0 | — |
| total target contacts | 21.800 | 19.500 | −2.300 | 0.190 |
| binder length | 79.300 | 79.300 | 0 | identical in every pair |

User's `ipae_coi < 10` filter: group 1 **12/20**, group 0 **15/20**.

**Reading:** group 0 trends better on the AF3 confidences (all p > 0.28, so not established at
n=20) and is **significantly worse on hotspot obedience** (p = 0.026), the one metric that
measures whether the design did the thing we asked. Group 0 also shows much wider spread
(`ptm_coi` sd 12.2 vs 5.9; `plddt_coi` sd 9.5 vs 5.7) — more very-good and more very-bad
designs. With n=20 per arm this is a pilot, not a verdict: only the obedience difference
clears significance.

### AF3 COST CORRECTION — 5B's 30.8 s/design was an artifact of batch size 1
From the GPU traces (`logs/grptest_*.gpu.csv`), both runs split identically:

| phase | grp1 | grp0 |
|---|---|---|
| startup + model load | 28 s | 28 s |
| generation, 20 designs | 132 s → **6.6 s/design** | 132 s → 6.6 s/design |
| **AF3 scoring + write, 20 designs** | 134 s → **6.70 s/design** | 132 s → **6.60 s/design** |
| total | 294 s | 292 s |
| peak GPU, generation only | 11,301 MiB | 11,301 MiB |
| **peak GPU, generation + AF3 co-resident** | **13,843 MiB** | 13,843 MiB |

**Warm batched AF3 is ~6.6 s/design, not 30.8 s/design — about 4.6× cheaper than Phase 5B
measured.** 5B used `rfd4-evaluate`, which routed designs to the daemon **one at a time**
("routing 1 designs" in `logs/phase5b.log`); inline `rfd4-generate` routes the whole batch
("routing 20 designs"). This is the single most important number for 6A.3 and it vindicates
the 5B recommendation to do generation and scoring in one job.

Co-residency confirmed: 11.3 GB generation + ~2.5 GB AF3 = 13.8 GB total on one A100,
13 % more memory than generation alone. Scoring is roughly **as cheap as generating**
(6.6 s vs 6.6 s at this length), not 3.8× as I reported in 5B.

---

## PHASE 6B — the nine campaign specs (2026-11-30, approved)

**Decision recorded:** group 1 (`C_CRDGRP`) everywhere, unchanged. Campaign filter is the
user's, not the repo's `ppi`:
```
min_ipae_coi            <= 1.5
ptm_coi                 >= 80
refolded_backbone_rmsd  <= 2.5
```
`ppi.pass` and `ppi.all_metrics_present` are reported alongside for transparency but do not
decide anything. The 450-design pilot was skipped (40 designs already went end to end twice).

### Files
`inputs/campaign/pdl1_<bin>_<guidance>.yaml`, nine of them, **generated by
`work/make_specs.py`** from one template rather than hand-written, so the grid cannot drift:

|  | `nohot` | `focused` | `spread` |
|---|---|---|---|
| **50-70** | `pdl1_50_70_nohot.yaml` | `pdl1_50_70_focused.yaml` | `pdl1_50_70_spread.yaml` |
| **71-95** | `pdl1_71_95_nohot.yaml` | `pdl1_71_95_focused.yaml` | `pdl1_71_95_spread.yaml` |
| **96-120** | `pdl1_96_120_nohot.yaml` | `pdl1_96_120_focused.yaml` | `pdl1_96_120_spread.yaml` |

1100 designs per cell, 9900 total. Equal by construction (one `num_replicates=1100` per spec).

### Grid hygiene proved by hashing, not by eye
Strip comments and the `contig:` line from all nine and there are **exactly three distinct
hashes**, one per guidance setting, with the three length bins identical inside each:
```
10501c15a6c2ac41c34e41f506efffd2   *_spread.yaml    (all three bins)
c412c656e58c7bc6f090125eaedfadb9   *_nohot.yaml     (all three bins)
cefc99f020721e78655fbece26cca73b   *_focused.yaml   (all three bins)
```
So the only things that vary across the grid are `contig` and the `C_HOT` block — the two
intended variables, nothing else.

The `focused` C_HOT block is **character-for-character identical** to the repo's own
`docs/how-to/input_prep/examples/condition_spec_ppi.yaml`.

### Verification with the repo's own writer (not my own parser)
```bash
for f in inputs/campaign/*.yaml; do
    python -I scripts/write_condition_spec_cifs.py "$f" --out-dir work/cifs_campaign
done
python -I work/verify_specs.py work/cifs_campaign
```
All nine materialized (exit 0). Reading the emitted `condition_*` columns back:

| cell | atoms | hot atoms | hot res | target seq-cond | binder masked | group-1 atoms | len min | len max |
|---|---|---|---|---|---|---|---|---|
| `pdl1_50_70_nohot` | 1872 | **0** | 0 | 115 | 1 | 460 | **50** | **70** |
| `pdl1_50_70_focused` | 1872 | **6** | 3 | 115 | 1 | 460 | 50 | 70 |
| `pdl1_50_70_spread` | 1872 | **14** | 7 | 115 | 1 | 460 | 50 | 70 |
| `pdl1_71_95_nohot` | 1872 | 0 | 0 | 115 | 1 | 460 | **71** | **95** |
| `pdl1_71_95_focused` | 1872 | 6 | 3 | 115 | 1 | 460 | 71 | 95 |
| `pdl1_71_95_spread` | 1872 | 14 | 7 | 115 | 1 | 460 | 71 | 95 |
| `pdl1_96_120_nohot` | 1872 | 0 | 0 | 115 | 1 | 460 | **96** | **120** |
| `pdl1_96_120_focused` | 1872 | 6 | 3 | 115 | 1 | 460 | 96 | 120 |
| `pdl1_96_120_spread` | 1872 | 14 | 7 | 115 | 1 | 460 | 96 | 120 |

Every cell asserted, and every assertion passed:
- **hotspot residue identities** — focused resolves to TYR56/MET115/TYR123; spread to
  THR20/ASP26/ILE54/VAL76/ARG113/MET115/LYS124; `nohot` has no `condition_hotspot` True atoms.
- **hotspot atom names** — exactly the requested two per residue (e.g. ARG113 `{CG,CZ}`,
  LYS124 `{CG,NZ}`), checked set-equal, not just counted.
- **sequence conditioning** — 115 target residues carry their real `res_name`; exactly one
  masked `<M>` expandable segment (the binder).
- **coordinate group** — 460 atoms in group 1 = 115 x 4 backbone atoms, in all nine.
- **length bounds** — `annotation_expsegmin/max` equal the requested bin in all nine.

One benign notice per cell, the same one seen since Phase 3: `Expandable segment sentinel
insertion copied annotation values without explicit re-derivation for source atom_idx=1870`.

### Verification-script defect found and fixed (recorded because it mattered)
The first `work/verify_specs.py` contained a dead placeholder,
`if n_seq != TARGET_LEN * 0 + n_seq: pass`, so the **sequence-conditioning check asserted
nothing** while the table still printed a `seq_cond` column (atom counts, 1871). It was
replaced with a real per-chain residue-level check (target = 115 real `res_name`,
binder = 1 masked segment) and all nine re-verified. The original table was not wrong, but
one of its columns was decorative; it is now load-bearing.

---

## PHASE 6C — campaign launch BLOCKED by an upstream bug (2026-11-30)

**Status: the nine full cells were NOT released. The single validation task FAILED.
The one-task gate caught a bug that would have wasted all 36 array tasks.**

### Prerequisite created: `scripts/.user_info_local`
It did not exist (`ls scripts/.user_info_*` → none), and `load_user_info` aborts without it.
`scripts/user_info.example` says "Copy to `scripts/.user_info_local` and edit for your site's
SLURM settings", so that is what was done. Site facts measured, not assumed:
- `sinfo`: partition `gpu`, TIMELIMIT 2-00:00:00, nodes hold **A100/V100/H100/L40S**.
- **No `cpu` partition exists** on Hellbender (CPU partitions are `general`, `logical_cpu`,
  `logical_cpu2`), so `CPU_PARTITION=general` for the dependent concat job.
- `sacctmgr`: account `<slurm-account>` available, so `SKIP_ACCOUNT=false`.
- `GRES=gpu:A100:1` — **pinned deliberately.** Every timing number in this notebook was
  measured on an A100 80GB PCIe; an unpinned `gpu:1` could land on V100 and would confound
  the length/guidance comparison with hardware.

### Submission (worked)
```bash
./scripts/launch_generate.sh --njobs 1 --no-foldseek --time 00:40:00 \
    inputs=$P5/inputs/campaign/pdl1_71_95_focused.yaml \
    num_replicates=32 batch_size=16 seed=20261130 \
    recycle_strategy=medium/front_loaded \
    metrics_tags='[ppi_refolding,hotspot_conditioning]' \
    metrics/refolding_oracles=af3 \
    delete_failing_pre_oracle=false compress_outputs=false \
    out_dir=$P5/runs/campaign_smoke run_name_=campaign_smoke
# Submitted batch job 20032248  (+ concat 20032249)
```
Generated SBATCH directives were exactly right: `--account <slurm-account>`, `--partition gpu`,
`--gres=gpu:A100:1`, `--cpus-per-task 8`, `--mem 64G`, and
`AF3Oracle detected in resolved config — emitting AF3 daemon pre-spawn block` with
`AF3_MODEL_DIR=<AF3_MODEL_DIR>`.

### FAILURE: `/usr/bin/python3` on the compute nodes is Python 3.6.8
Job `20032248` ran 4:11 on g013, **generated all 32 designs**, then died at the scoring step:
```
File ".../af3_oracle.py", line 151, in _send_to_daemon
    sock.connect(daemon_sock)
FileNotFoundError: [Errno 2] No such file or directory
```
The socket was missing because the AF3 daemon never started. Its log — written to
`RFD4-Proteina/slurm_run_outputs/af3_daemons.log`, **not** the run directory, see bug #2 —
contains the real cause:
```
File ".../src/rfproteina/af3/af3_apptainer.py", line 36, in <module>
    def _deduped_bind_specs(*specs: str) -> list[str]:
TypeError: 'type' object is not subscriptable
srun: error: g013: task 0: Exited with exit code 1
```
`list[str]` in an annotation requires Python ≥ 3.9. Measured on the node:
`/usr/bin/python3 -V` → **Python 3.6.8** (AlmaLinux 8 system python), and
`/usr/bin/python3 -c "import rfproteina"` → `ModuleNotFoundError`.

**Upstream bug #1 (blocker).** `scripts/common.sh:240`, inside `emit_af3_daemon_block`,
hardcodes the interpreter:
```bash
srun --ntasks-per-node=1 --nodes=$SLURM_JOB_NUM_NODES --overlap --kill-on-bad-exit=0 \
  /usr/bin/python3 $code_dir/src/rfproteina/af3/af3_daemon.py launch \
```
There is **no override variable** — grep for `SKIP_AF3`/`RFD4_*DAEMON*` finds nothing, and the
gate is `[ "$AF3_NEEDED" == "true" ]` computed from the resolved config, so the block cannot be
suppressed from the CLI either. The same hardcoding is in `emit_af2_daemon_block`
(`common.sh:271`), so AF2 would fail identically. On any host whose system python predates 3.9
the AF3/AF2 daemon can never start. `--skip-if-no-env` does not help: the env vars *were* set,
so it proceeded and crashed on import.

**Upstream bug #2 (made #1 hard to find).** `AF3_OUT=${RUN_DIR:-.}/slurm_run_outputs`, but
`RUN_DIR` is not set at that point in the generated script, so the daemon log landed in
`RFD4-Proteina/slurm_run_outputs/` while every launcher message points at
`runs/campaign_smoke/slurm_run_outputs/`. The run directory's logs show only the
`FileNotFoundError` symptom, never the cause.

### Why this is fixable cheaply, and why the daemon is not actually needed
`af3_oracle.py:554 _dispatch_fold()` branches:
```python
sock_template = os.environ.get("AF3_LAUNCHER_SOCKET_TEMPLATE")
if sock_template:   ... route via daemon ...
# Direct path: no pinned daemon worker, so resolve our own GPU.
```
The pre-spawn block's *last* line exports `AF3_LAUNCHER_SOCKET_TEMPLATE`, which is what forces
the broken daemon path. **Both runs that succeeded today — Phase 5B and the group test — had
that variable unset and scored fine**, including the measured **6.6 s/design batched**. So the
launcher's pre-spawn is an optimization we have no evidence we need, and it is currently the
only thing broken.

Three candidate fixes, **none applied** (repo tree left clean; this is the user's call):
1. **Point the daemon at the venv interpreter** — one line in `scripts/common.sh:240`,
   `/usr/bin/python3` → `$code_dir/.venv/bin/python`. Fixes the root cause, keeps the daemon,
   and would also fix AF2 later if `emit_af2_daemon_block` is changed too.
2. **Suppress the pre-spawn block** so the oracle takes its own direct-apptainer path — the
   exact path already validated twice today. Needs a small launcher edit since no flag exists.
3. **Bypass `launch_generate.sh`** and submit our own sbatch array calling `rfd4-generate`
   directly, reproducing the validated local invocation. Avoids editing the repo but drops
   the launcher's dependent concat job and foldseek wiring.

Recommendation: **fix 1**, as a reported upstream bug with a one-line local patch, because it
repairs the launcher rather than routing around it and keeps `launch_generate.sh` (and its
automatic metric concatenation) in use — consistent with "use the repo's own scripts".

### What the validation task did prove
- `.user_info_local` and the generated SBATCH directives are correct.
- Generation works unattended under Slurm: **32/32 designs written** in ~4 min on an A100.
- The spec, `seed=20261130`, `batch_size=16`, `recycle_strategy=medium/front_loaded` and
  `delete_failing_pre_oracle=false` all pass through the launcher intact.
- Only the AF3 scoring hand-off is broken, and only in the Slurm path.

`runs/campaign_smoke/` holds the 32 designs and no `inference_metrics/`, consistent with the
above. Those 32 are **not** part of any cell, so the 1100-per-cell equality is unaffected.

### 6C fix 1 APPLIED (user-approved, 2026-11-30)
Local patch to `scripts/common.sh` inside `emit_af3_daemon_block` (8 insertions, 1 deletion,
`git diff --stat` = `scripts/common.sh | 9 ++++++++-`). Replaces the hardcoded interpreter:
```bash
AF3_DAEMON_PY="\${RFD4_DAEMON_PYTHON:-$code_dir/.venv/bin/python}"
[ -x "\$AF3_DAEMON_PY" ] || AF3_DAEMON_PY=/usr/bin/python3
srun ... "\$AF3_DAEMON_PY" $code_dir/src/rfproteina/af3/af3_daemon.py launch ...
```
Written defensively rather than as a bare substitution: it honours a new
`RFD4_DAEMON_PYTHON` override, and falls back to upstream's `/usr/bin/python3` when no venv
exists, so the patch is safe on container/docker clusters where `.venv` is absent.

Verified in the regenerated SBATCH script (`runs/campaign_smoke2/slurm_batch_script.sh:59-62`):
```
AF3_DAEMON_PY="${RFD4_DAEMON_PYTHON:-<PROJECT_ROOT>/.../RFD4-Proteina/.venv/bin/python}"
[ -x "$AF3_DAEMON_PY" ] || AF3_DAEMON_PY=/usr/bin/python3
  "$AF3_DAEMON_PY" <PROJECT_ROOT>/.../src/rfproteina/af3/af3_daemon.py launch \
```
`.venv/bin/python` → `cpython-3.12.10`; it lives under `$HOME`, which is shared to the compute
nodes, so the srun step can reach it.

**Scope held deliberately:** `emit_af2_daemon_block` (`scripts/common.sh`, AF2 equivalent) has
the identical `/usr/bin/python3` bug and was **left unpatched**, because the planned second
scorer is the user's own ColabFold AF2-Multimer install, not the repo's AF2 oracle. If the repo
AF2 oracle is ever used, that block needs the same one-line change.

**Upstream bug #2 (daemon log path, `AF3_OUT=${RUN_DIR:-.}/...`) was NOT fixed** — out of scope
for fix 1. Until it is, the AF3 daemon log lands in `RFD4-Proteina/slurm_run_outputs/af3_daemons.log`,
not the run directory. **Look there first when diagnosing any future AF3 Slurm failure.**

Revalidation: `launch_generate.sh` resubmitted identically →
**job 20032325** (+ concat 20032326), started RUNNING on g013 within seconds.
Both bugs are worth reporting upstream: they make `launch_generate.sh` unusable with any
refolding oracle on hosts whose system python predates 3.9.

### 6C validation task PASSED after fix 1 — job 20032325
```
sacct -j 20032325 --format=JobID,State,Elapsed,ExitCode
  20032325          COMPLETED   00:04:47      0:0    g013
  20032325.batch    COMPLETED   00:04:47      0:0
  20032325.0      CANCELLED b+   00:04:45      0:9     <- the AF3 daemon step, see below
  20032325.1        COMPLETED   00:04:44      0:0
```
**Step `.0` showing `CANCELLED` / exit `0:9` is normal teardown, not a failure.** That step is
the AF3 daemon, launched with `--overlap --kill-on-bad-exit=0`; the batch script SIGKILLs it
once the generation step finishes. `af3_daemons.log` ends with
`STEP 20032325.0 ON g013 CANCELLED AT 16:01:06` immediately after the last fold. The job's own
state is `COMPLETED 0:0`. Worth knowing so a healthy campaign task is not misread as broken.

`runs/campaign_smoke2/inference_metrics/per_example_metrics.csv` — **32 rows x 78 columns**
(the smoke1 failure wrote no `inference_metrics/` at all). AF3 columns all populated 32/32:

| metric | mean | median | min | max |
|---|---|---|---|---|
| `oracle_ppi.plddt_coi` | 89.831 | 90.620 | 81.300 | 94.760 |
| `oracle_ppi.ipae_coi` | 7.762 | 5.476 | 3.275 | 20.589 |
| `oracle_ppi.min_ipae_coi` | 3.249 | 1.732 | 0.840 | 12.435 |
| `oracle_ppi.ptm_coi` | 85.750 | 86.000 | 79.000 | 91.000 |
| `refolded_backbone_rmsd.rmsd` | 2.955 | 0.864 | 0.508 | 15.547 |
| `hotspot_obedience` | 0.885 | 0.833 | 0.500 | 1.000 |

- `seed` = **`20261130.0`** in all 32 rows = base `20261130` + `job_id` 0, exactly as
  `generate.py:641-649` predicts. Per-task reproducibility confirmed through the launcher.
- `chain_of_interest` = `B_1` (the binder) in all 32 — so `plddt_coi` is binder pLDDT.
- `task` = `pdl1_71_95_focused`, `nsteps` = 60 in all 32. Spec and recycle schedule passed through.
- `pre_oracle_pass` 32/32, as 6A.1 predicted (only the two always-on filters apply to us).
- `ppi.pass` 0/32 **and** `ppi.all_metrics_present` 0/32 — the known group-1 indeterminate,
  unchanged from 5B-b. Not a failure; those 32 rows are "not evaluated" on the repo criterion.

**User's filter on the validation batch: 14/32 = 43.8 %.**
Legs: `min_ipae_coi<=1.5` **14/32** · `ptm_coi>=80` 31/32 · `refolded_backbone_rmsd<=2.5` 26/32.
`min_ipae_coi` is the binding constraint, as in 5B-b. (`ipae_coi<10` would pass 25/32.)
This is one cell's 32 designs, not a campaign pass rate.

### Campaign RELEASED — nine cells, 36 array tasks (2026-11-30)
`num_replicates` is the **total** and is split across jobs by
`generate.py:113 split_replicates_by_job`, so `num_replicates=1100 --njobs 4` gives **275 per
task with zero remainder**. Cell equality is therefore structural, not something to verify after.

```bash
for cell in 50_70_nohot 50_70_focused 50_70_spread \
            71_95_nohot 71_95_focused 71_95_spread \
            96_120_nohot 96_120_focused 96_120_spread; do
  ./scripts/launch_generate.sh --njobs 4 --no-foldseek --time 04:00:00 \
      inputs=$P5/inputs/campaign/pdl1_$cell.yaml \
      num_replicates=1100 batch_size=16 seed=20261130 \
      recycle_strategy=medium/front_loaded \
      metrics_tags='[ppi_refolding,hotspot_conditioning]' \
      metrics/refolding_oracles=af3 \
      delete_failing_pre_oracle=false compress_outputs=false \
      out_dir=$P5/runs/campaign/$cell run_name_=camp_$cell
done
```
All nine exited 0. Job IDs (also in `logs/campaign/job_ids.txt`; per-launch logs in
`logs/campaign/launch_<cell>.log`):

| cell | generation array (4 tasks) | dependent concat |
|---|---|---|
| `50_70_nohot` | **20032541**`_[0-3]` | 20032542 |
| `50_70_focused` | **20032543**`_[0-3]` | 20032548 |
| `50_70_spread` | **20032550**`_[0-3]` | 20032551 |
| `71_95_nohot` | **20032552**`_[0-3]` | 20032553 |
| `71_95_focused` | **20032554**`_[0-3]` | 20032555 |
| `71_95_spread` | **20032556**`_[0-3]` | 20032557 |
| `96_120_nohot` | **20032558**`_[0-3]` | 20032559 |
| `96_120_focused` | **20032560**`_[0-3]` | 20032561 |
| `96_120_spread` | **20032562**`_[0-3]` | 20032563 |

Directives verified in every generated script (checked `96_120_spread`):
`--account <slurm-account>`, `--partition gpu`, `--gres=gpu:A100:1`, `--cpus-per-task 8`,
`--mem 64G`, `--time 04:00:00`, `--array=0-3`, `--signal SIGUSR1@600`, `--requeue`,
plus the fix-1 daemon lines resolving to `.venv/bin/python` and
`AF3_MODEL_DIR=<AF3_MODEL_DIR>`.

**Seed is `20261130` for all nine cells deliberately.** Task *k* of every cell runs on
`20261130+k`, so cells are seed-paired task-by-task and a length/guidance difference cannot be
a seed artifact. Per-design reproducibility remains unavailable (replicates share a task seed).

Expected per task: 275 designs. At the measured 71-95 rate (gen 8.03 s + AF3 6.6 s ~ 15 s/design)
that is ~70 min; the 96-120 bin is unmeasured and will be slower, hence `--time 04:00:00`.
**The 50-70 and 96-120 generation rates were never benchmarked** (those sweep runs were
cancelled to free the GPU in 6A), so only the middle bin's estimate is measured.

Check with:
```bash
squeue -u $USER -o "%.11i %.18j %.9T %.10M %R"
sacct -j 20032541,20032543,20032550,20032552,20032554,20032556,20032558,20032560,20032562 \
      --format=JobID%16,State%12,Elapsed,ExitCode
wc -l runs/campaign/*/inference_metrics/per_example_metrics.csv
```
If any task fails, read **`RFD4-Proteina/slurm_run_outputs/af3_daemons.log`** first (upstream
bug #2 misdirects it there), not `runs/campaign/<cell>/slurm_run_outputs/`.

---

## PHASE 6D — the table, the funnel, near-misses, and the interaction test (2026-11-30)

**Campaign completed cleanly: 36/36 generation tasks and 9/9 concat jobs `COMPLETED`, exit `0:0`.
No failures, no requeues. 9,900 designs, 9,900 AF3 refolds.** Per-task elapsed 26-40 min
(50-70: 26-28, 71-95: 33-35, 96-120: 39-40), against a 4 h limit — the unmeasured 96-120 bin
turned out only **1.45x** the 50-70 bin, not the ~3x that would have risked a timeout.

### Deliverables (all under `runs/campaign/analysis/`)
| file | what |
|---|---|
| `designs_long.csv` | **9,900 rows x 62 cols**, one row per design — the 6D table |
| `funnel.csv` | the funnel below, machine-readable |
| `near_misses.csv` | **618 rows**, the refinement set, sorted by margin within cell |
| `passes.csv` | 3,019 rows |
| `near_miss_rule.json`, `interaction_tests.json` | the derived bands and the LRT results |

Built by `work/6d/build_6d.py` (table) and `work/6d/analyze_6d.py` (funnel + tests), with the
geometric checks computed in parallel by `work/6d/geom_worker.py` + `geom_batch.py`.
Every column traces to `per_example_metrics.csv` or to a generated CIF; nothing typed by hand.

### A bug of mine, found and fixed (the reason this is worth recording)
The first geometry pass reported **159 failures, all in the 96-120 bin**. Cause was mine, not the
data: `geom_worker.py` identified the target chain **by length** (115 residues), and the 96-120
bin *spans 115*, so whenever the binder was itself exactly 115 residues both chains matched and
the check bailed out. Fixed by identifying the target by its **sequence** (the Phase 3 PD-L1
string) with a best-match fallback, and all 9,900 were recomputed. Result: **0 geometry failures,
and `target_seq_identical=1` for all 9,900** — i.e. the target came through byte-identical in
every design in the campaign. A length-based test would have silently dropped 1.6 % of the data,
non-randomly, from one bin only.

**Independent cross-check of binder length.** The pipeline's own
`amino_acid_composition.n_standard_residues` minus 115 reproduces the binder length without
touching a CIF. All 9,900 lie inside their requested bin (50-70, 71-95, 96-120), and the three
guidance settings have **identical** length distributions within a bin (means 59.8 / 82.8 / 107.8),
confirming the seed pairing worked and that guidance did not perturb length sampling.

### THE FUNNEL (sequential — each stage counts only survivors of the previous)
| cell | generated | geom ok | pre-oracle | AF3 scored | `min_ipae` | `+ptm` | `+rmsd` = **PASS** | pass % |
|---|---|---|---|---|---|---|---|---|
| `50_70_nohot` | 1100 | 1100 | 1100 | 1100 | 447 | 376 | **375** | 34.1 % |
| `50_70_focused` | 1100 | 1100 | 1100 | 1100 | 576 | 497 | **496** | **45.1 %** |
| `50_70_spread` | 1100 | 1100 | 1100 | 1100 | 689 | 315 | **309** | 28.1 % |
| `71_95_nohot` | 1100 | 1100 | 1100 | 1100 | 285 | 267 | **265** | 24.1 % |
| `71_95_focused` | 1100 | 1100 | 1100 | 1100 | 386 | 368 | **366** | 33.3 % |
| `71_95_spread` | 1100 | 1100 | 1100 | 1100 | 558 | 485 | **474** | 43.1 % |
| `96_120_nohot` | 1100 | 1100 | 1100 | 1100 | 174 | 165 | **164** | 14.9 % |
| `96_120_focused` | 1100 | 1100 | 1100 | 1100 | 242 | 228 | **223** | 20.3 % |
| `96_120_spread` | 1100 | 1100 | 1100 | 1100 | 385 | 359 | **347** | 31.5 % |
| **TOTAL** | **9900** | 9900 | 9900 | 9900 | 3742 | 3060 | **3019** | **30.5 %** |

Two things the funnel settles:
- **Nothing is lost before scoring.** `geom ok`, `pre_oracle_pass` and `AF3 scored` are 1100/1100
  in all nine cells. 6A.1's prediction that the pre-oracle filters are nearly inert for a plain
  PPI run is confirmed at scale: **100 % of 9,900 designs reached AF3**. The "biggest lever on
  refolding cost" in the docs did not apply to this campaign at all.
- **`min_ipae_coi` is the gate**, as in 5B-b. It removes 6,158 of 9,900. The `rmsd` leg removes
  only 41 further designs *among those that already passed the other two* (3060 -> 3019).

### The repo's `ppi` criterion: 9,900 INDETERMINATE, 0 genuine failures
Applying the user's definition — genuine failure only when `ppi.pass=0` **and**
`ppi.all_metrics_present=1`:

| | count |
|---|---|
| `ppi.pass = 1` | **0** |
| genuine failures | **0** |
| **indeterminate** (`all_metrics_present=0`) | **9,900 / 9,900** |

Exactly the group-1 consequence proven in 6A.2c and 5B-b:
`refolded_target_backbone_aligned_binder_rmsd.rmsd` is never emitted under `C_CRDGRP` group 1,
so every row is unscoreable on the repo criterion. **Not one of the 9,900 is a real `ppi` failure.**
Had the funnel reported `ppi.pass` alone it would have shown 0/9900 and looked like total failure.
5B-b also showed the missing leg costs no filtering power (0 designs failed on it alone).

### PASS / NEAR-MISS / FAIL
**Near-miss rule (mine, derived from the data as instructed):** a design is a near-miss if it
fails **exactly one** of the three criteria and the failing value lies in the **decile of that
leg's failures nearest the threshold**. Chosen over a fixed absolute or relative margin because
the three metrics have incompatible scales and shapes — and because **`ptm_coi` is integer-valued**
(confirmed: `np.allclose(ptm, round(ptm))`, distinct values 18,19,...,93), so any band narrower
than 1.0 catches literally zero designs. A decile-of-failures rule is scale-free, adapts to each
leg's own distribution, and on the discrete metric collapses to the tightest possible band.

| leg | threshold | near-miss if | margin | n failing that leg |
|---|---|---|---|---|
| `min_ipae_coi` | <= 1.5 | <= **1.755** | 0.255 A | 6158 |
| `ptm_coi` | >= 80 | >= **79.0** | 1.0 point (one quantisation step) | 2577 |
| `refolded_backbone_rmsd` | <= 2.5 | <= **3.663** | 1.163 A | 3510 |

| cell | PASS | NEAR-MISS | FAIL | near-miss by leg (`min_ipae`/`ptm`/`rmsd`) |
|---|---|---|---|---|
| `50_70_nohot` | 375 | **57** | 668 | 39 / 18 / 0 |
| `50_70_focused` | 496 | **64** | 540 | 46 / 18 / 0 |
| `50_70_spread` | 309 | **69** | 722 | 18 / 47 / 4 |
| `71_95_nohot` | 265 | **61** | 774 | 58 / 3 / 0 |
| `71_95_focused` | 366 | **94** | 640 | 88 / 5 / 1 |
| `71_95_spread` | 474 | **82** | 544 | 55 / 20 / 7 |
| `96_120_nohot` | 164 | **36** | 900 | 35 / 1 / 0 |
| `96_120_focused` | 223 | **74** | 803 | 71 / 1 / 2 |
| `96_120_spread` | 347 | **81** | 672 | 70 / 3 / 8 |
| **TOTAL** | **3019** | **618** | **6263** | 480 / 116 / 22 |

Criteria-failed distribution: 0 -> 3019 (30.5 %), 1 -> 2846 (28.7 %), 2 -> 2706 (27.3 %),
3 -> 1329 (13.4 %). Of the 2,846 single-criterion failures, 2,245 fail `min_ipae_coi`,
560 fail `ptm_coi`, and only **41** fail `rmsd` — of which 22 (53.7 %) are near-misses.

**Caveat on the rule:** 10 % is my choice, not a measurement. The band that actually matters for
refinement is "within run-to-run noise of the threshold", and **AF3 scorer noise has not been
measured** — no design has been re-scored. The band widths are therefore defensible but not
calibrated; re-scoring a sample would calibrate them.

### THE LENGTH x GUIDANCE INTERACTION IS REAL, AND ptm_coi EXPLAINS THE INVERSION
Logistic likelihood-ratio test, additive (5 params) vs saturated (9 cell probabilities), df = 4,
n = 9900, fitted in `analyze_6d.py`:

| outcome | LRT G | p | verdict |
|---|---|---|---|
| **full 3-leg pass (user filter)** | **158.87** | **2.55e-33** | interaction |
| leg `min_ipae_coi <= 1.5` | 4.69 | 0.321 | **no interaction** |
| leg **`ptm_coi >= 80`** | **101.26** | **5.30e-21** | interaction |
| leg `rmsd <= 2.5` | 31.41 | 2.53e-06 | interaction |
| **2-leg pass, `ptm` leg removed** | **21.66** | **2.34e-04** | interaction (much weaker) |

Pass rates, the table the test is about:

| | nohot | focused | spread |
|---|---|---|---|
| **50-70** | 34.1 % | **45.1 %** | 28.1 % |
| **71-95** | 24.1 % | 33.3 % | **43.1 %** |
| **96-120** | 14.9 % | 20.3 % | **31.5 %** |

`ptm_coi` leg pass rate — where the inversion lives:

| | nohot | focused | spread |
|---|---|---|---|
| **50-70** | 64.5 % | 71.5 % | **32.5 %** |
| **71-95** | 85.5 % | 90.0 % | 70.8 % |
| **96-120** | 84.6 % | 85.3 % | 81.2 % |

Mean `ptm_coi`: 50-70 spread **72.51** vs 77.70/79.09 for nohot/focused; the gap shrinks to
79.96 vs 82.26/83.60 at 71-95 and to 82.04 vs 82.67/82.72 at 96-120.

**The inversion tested directly** (2x2: bins 50-70 vs 71-95, guidance X vs spread, log-odds-ratio
difference with Haldane correction):

| contrast | log-OR 50-70 | log-OR 71-95 | difference | z | p |
|---|---|---|---|---|---|
| spread vs nohot | **-0.280** (OR 0.76) | **+0.869** (OR 2.38) | +1.149 +- 0.131 | +8.76 | 1.96e-18 |
| spread vs focused | **-0.742** (OR 0.48) | **+0.417** (OR 1.52) | +1.159 +- 0.126 | +9.18 | 4.36e-20 |

Both flip sign and both are overwhelmingly significant. **The inversion is real.**

**And `ptm_coi` is the mechanism.** Dropping the `ptm` leg and re-testing the same 2x2:

| contrast (2-leg pass) | log-OR 50-70 | log-OR 71-95 | difference | z | p | sign flip? |
|---|---|---|---|---|---|---|
| spread vs nohot | **+0.602** | **+1.015** | +0.413 | +3.28 | 1.04e-03 | **NO — same sign** |
| spread vs focused | **+0.120** | **+0.564** | +0.444 | +3.63 | 2.82e-04 | **NO — same sign** |

2-leg pass rates (`ptm` dropped):

| | nohot | focused | spread |
|---|---|---|---|
| **50-70** | 40.0 % | 51.9 % | **54.9 %** |
| **71-95** | 25.5 % | 34.9 % | **48.5 %** |
| **96-120** | 15.7 % | 21.1 % | **32.8 %** |

Without the `ptm` leg, **spread is the best guidance setting in all three bins** and the ordering
is stable. So:
- The **inversion** (the sign flip) is entirely a `ptm_coi` effect — it does not survive removing
  that leg, and `ptm_coi` is the only leg whose own interaction G (101.3) is of the same order as
  the full-pass G (158.9). The `min_ipae_coi` leg shows **no interaction at all** (p = 0.32).
- A **weaker interaction of magnitude** remains after removing `ptm` (G drops 158.9 -> 21.7, p still
  2.3e-4): spread's advantage grows with length. That is a change in size, not direction.

**Mechanism, consistent with 6A.2's geometry:** the seven spread hotspots have mean pairwise
side-chain-centroid spacing **15.0 A** (vs 7.4 A for focused). A 50-70-residue binder asked to
touch all seven is over-constrained — and it *does* touch them (6.86/7 engaged, below) but pays
for it in fold confidence: `ptm_coi` collapses to 32.5 % passing. By 71-95 there is enough chain
to span them and the same constraint becomes the best setting in the grid.

### Free geometric checks (my additions, not repo filters)
| cell | n hotspots | mean engaged (<=5 A) | frac engaged | epitope fraction | mean target contacts |
|---|---|---|---|---|---|
| `50_70_nohot` | 0 | — | — | 0.558 | 20.9 |
| `50_70_focused` | 3 | 3.00 | 0.999 | 0.654 | 21.3 |
| `50_70_spread` | 7 | 6.86 | 0.981 | **0.872** | 26.8 |
| `71_95_nohot` | 0 | — | — | 0.540 | 20.4 |
| `71_95_focused` | 3 | 3.00 | 0.999 | 0.660 | 20.8 |
| `71_95_spread` | 7 | 6.80 | 0.972 | **0.859** | 25.4 |
| `96_120_nohot` | 0 | — | — | 0.542 | 20.9 |
| `96_120_focused` | 3 | 3.00 | 1.000 | 0.663 | 21.2 |
| `96_120_spread` | 7 | 6.76 | 0.965 | **0.859** | 25.1 |

Hotspot conditioning is obeyed essentially perfectly everywhere — **focused 3.00/3 in every bin**,
spread 6.76-6.86/7 — so the pass-rate differences are *not* a failure to obey the conditioning.
Even the `nohot` cells land on the native PD-1 epitope unprompted (0.54 of the 22 Phase 3 epitope
residues), because `C_CRDGRP` + `C_SEQ` already make that face the binding site; hotspots raise
that to 0.65 (focused) and 0.86 (spread).

Note `hotspot_obedience` (the repo's own metric) is **blank in all three `nohot` cells** — correct,
there are no hotspot atoms to measure, not missing data — and remains **non-comparable between
focused (6 atoms) and spread (14 atoms)** per 6A.2. The free `frac engaged` column above *is*
comparable, being per-residue with its own denominator.

### Not done
No plots (explicitly deferred). Near-miss partial diffusion and the ColabFold AF2-Multimer second
scorer are the next steps and were not started. AF3 scorer noise is unmeasured, so the near-miss
band widths are uncalibrated.

---

## PHASE 7A — partial diffusion on the 618 near-misses + rescore (2026-11-30)

### How partial diffusion is driven (read from the docs, not guessed)
`docs/how-to/partial-diffusion.md` + `docs/concepts/partial-diffusion.md`. Two mutually exclusive
routes under `generation.args`; the docs say to prefer the first:
- `partial_trajectory_fraction_steps=<f>` — run the final fraction `f` of `nsteps`.
  **Larger f = MORE drift** ("0.3 ... stays closer to your input; 0.8 ... drifts further").
- `partial_t_backbone` / `partial_t_latent` in (0,1), with `couple_partial_t` to derive one from
  the other. **Inverse convention:** `partial_t` near 1 = *less* drift. Easy to get backwards.

### The conditioning survives without a condition spec — verified, not assumed
`inputs=<dir|cif>` routes to `DesignProblemDataset` (`generate.py:_extract_input_data`), whose
`_load_from_path` calls `parse(path, config=ANNOTATED_CIF)` (`inference_utils/datasets.py:388`).
And the campaign's generated CIFs **carry their own conditioning columns**:
`condition_CoordinateGroup_1_atom`, `condition_hotspot_1_atom`, `condition_sequence_1_residue`,
`annotation_expsegmin/max_1_residue`. So feeding a generated CIF straight back in preserves the
target coordinate group, the target sequence conditioning and the hotspots **with no spec file and
no `input_as_annotated_cif` key** (that key is a condition-spec field, not a CLI option).

### Mechanics test at batch 1 on the LONGEST near-miss (AGENTS.md requirement)
`pdl1_96_120_focused_187_job0`, 120-residue binder, f=0.3, 2 replicates, AF3 scoring inline.
Exit 0, wall 2:29, max RSS 6.22 GB. `runs/pd/test1/`.

| check | result |
|---|---|
| `generation.args.partial_trajectory_fraction_steps` in child CSV | **0.3** (recorded, so it took effect) |
| target sequence identical to input | **yes**, both children |
| target backbone RMSD parent->child | **0.047 / 0.046 A** (target held, as conditioned) |
| binder length | 120 -> 120, unchanged |
| binder sequence identity to parent | **90.0 % / 93.3 %** (8-12 mutations) |
| binder backbone RMSD parent->child | **0.091 / 0.097 A** (same fold) |
| `hotspot_obedience` | 1.000 parent -> 1.000 both children |
| `pre_oracle_pass` | 1 -> 1 |

So **f=0.3 resamples sequence while holding the fold almost exactly** — more conservative than the
word "diffusion" suggests. Both children of this parent **crossed over**:
`min_ipae_coi` 1.550 (parent, failing <=1.5 by 0.05) -> **1.400** and **1.155**, with ptm 89 and
rmsd 0.42/0.51, i.e. all three criteria met.

### Why a sweep over f rather than one value
The docs recommend no particular f, and f=0.3 moved the backbone only 0.09 A. Rather than guess,
all 618 parents run at **f in {0.3, 0.5, 0.7}** x **2 replicates** = **3,708 children**, so the
f-dependence of crossover is measured instead of assumed. Each parent is tried at every f.

### Launch (618 staged CIFs, originals untouched)
618 near-miss CIFs **copied** (not moved, not symlinked) to `work/pd/stage/` (44 MB) so the
campaign outputs cannot be touched, per AGENTS.md "Preserve existing outputs".
```bash
for f in 0.3 0.5 0.7; do
  ./scripts/launch_generate.sh --njobs 4 --no-foldseek --time 02:00:00 \
      inputs=$P5/work/pd/stage \
      generation.args.partial_trajectory_fraction_steps=$f \
      num_replicates=2 batch_size=16 seed=20261130 \
      recycle_strategy=medium/front_loaded \
      metrics_tags='[ppi_refolding,hotspot_conditioning]' \
      metrics/refolding_oracles=af3 \
      delete_failing_pre_oracle=false compress_outputs=false \
      out_dir=$P5/runs/pd/f${f/./} run_name_=pd_f${f/./}
done
```
| f | generation array | concat |
|---|---|---|
| 0.3 | **20033107**`_[0-3]` | 20033108 |
| 0.5 | **20033109**`_[0-3]` | 20033110 |
| 0.7 | **20033112**`_[0-3]` | 20033113 |

**Note on how `--njobs 4` splits this run.** `plan_job_split` (`generate.py:133`) divides
*replicates* only while `njobs <= num_replicates`. Here `njobs=4 > num_replicates=2`, so it takes
the other branch and **shards the 618 examples** across tasks instead, each task keeping both
replicates. 4 tasks x ~155 parents x 2 = 1,236 children per f. Different mechanism from the
campaign (where 1100 replicates of 1 example were split), same total.

Cost estimate from the campaign's measured per-task rates (275 designs in 26-40 min =
5.7-8.7 s/design including AF3): **3,708 children ~ 7.7 GPU-hours**, ~39 min per task over 12 tasks.

### Crossover analysis
`work/pd/crossover.py` matches each child to its parent by the parent `design_id` embedded in the
child `example_id`, applies the **same** user filter and reports: child pass rate and
parent-level crossover (parents with >=1 passing child) per f, by the leg the parent failed, by
cell, and the signed movement of the parent's failing metric.

### 7A RESULTS — all 12 tasks + 3 concat jobs `COMPLETED`, exit `0:0` (2026-12-01)
Per-task elapsed **23:40-29:30** (f=0.3 ~24 min, f=0.5 ~26 min, f=0.7 ~29 min), well inside the
2 h limit. 1,236 children per f, **3,708 total**, no failures, no requeues. Cost ~5.5 GPU-hours
(estimate was 7.7, so the estimate was conservative). Note f costs more as it rises, as expected:
larger f runs more of the trajectory.

### THE CROSSOVER NUMBER
| run | children | child pass | child pass % | parents with >=1 pass | parent % |
|---|---|---|---|---|---|
| f=0.3 | 1236 | 437 | 35.4 % | 331 | 53.6 % |
| f=0.5 | 1236 | 465 | 37.6 % | 340 | 55.0 % |
| f=0.7 | 1236 | 480 | 38.8 % | 347 | 56.1 % |
| **union over f** | **3708** | **1382** | **37.3 %** | **524 / 618** | **84.8 %** |

By the leg the parent failed:

| parent failed | parents | crossed over | rate |
|---|---|---|---|
| `min_ipae_coi` | 480 | 402 | 83.8 % |
| `ptm_coi` | 116 | 104 | 89.7 % |
| `rmsd` | 22 | 18 | 81.8 % |

By cell (union over f): 77.8 % (`96_120_nohot`) to 90.6 % (`50_70_focused`); no cell below 77 %.

### BUT: this is mostly RESAMPLING, not improvement. The evidence.
**The failing metric does not systematically improve.** Child minus parent on the parent's own
failing leg:

| run | leg | n | mean delta | median delta | % improved |
|---|---|---|---|---|---|
| f=0.3 | `min_ipae_coi` | 960 | **+0.432** (worse) | 0.000 | 49.8 % |
| f=0.5 | `min_ipae_coi` | 960 | **+0.902** (worse) | +0.055 | 46.6 % |
| f=0.7 | `min_ipae_coi` | 960 | **+1.340** (worse) | +0.093 | 44.7 % |
| f=0.3 | `ptm_coi` | 232 | **-0.560** (worse) | 0.000 | 41.8 % |
| f=0.5 | `ptm_coi` | 232 | **-1.004** (worse) | 0.000 | 40.9 % |
| f=0.7 | `ptm_coi` | 232 | **-1.703** (worse) | 0.000 | 46.6 % |
| f=0.3 | `rmsd` | 44 | +0.146 | -0.051 | 54.5 % |
| f=0.5 | `rmsd` | 44 | -0.259 | **-0.610** | 68.2 % |
| f=0.7 | `rmsd` | 44 | -0.209 | **-0.653** | **79.5 %** |

Median delta is **0.000** on both main legs and the improvement rate is a coin flip or worse.
Mean delta is in the **wrong direction** for both, and gets worse as f rises. So partial diffusion
is **not optimising** the quantity that failed; it resamples around the parent, and because a
near-miss sits by construction within 0.255 A (or one pTM point) of the line, a good fraction of
resamples land on the passing side. **The 84.8 % headline is the "max over 6 children" statistic,
not evidence that the model fixed anything.**

**The one real exception is the `rmsd` leg**, which genuinely improves and improves *more* with
drift (median -0.65 A, 79.5 % improved at f=0.7). n=22 parents only, so treat as suggestive.

### What IS genuinely better: near-miss parents beat fresh generation per GPU-hour
| | value |
|---|---|
| children generated | 3,708 |
| children passing | **1,382 (37.3 %)**, 95 % CI 35.7-38.9 % |
| campaign baseline pass rate | **30.5 %** (outside that CI) |
| expected passes if the same compute went to fresh designs | 1,131 |
| **surplus** | **+251 passes, +22.2 %** |

Per-f binomial tests against the 30.5 % baseline: f=0.3 p=1.4e-4, f=0.5 p=5.4e-8, f=0.7 p=2.7e-10.
So restarting from near-misses is a **real but modest** efficiency gain — about a fifth more
passes for the same GPU time — rather than the 2.8x the parent-level 84.8 % figure might suggest.

**Null check that rules out pure symmetric noise:** if resampling were symmetric about the parent,
a parent just inside the band would cross ~50 % of the time per child. Observed per-child rates are
**36.6 %** (`min_ipae` parents), 41.2 % (`ptm`), 31.8 % (`rmsd`) — all below 50 %, consistent with
the mean deltas: children are on average slightly *worse* than their parent, and the yield comes
from the spread, not the centre.

### Are the crossing children comfortable, or hugging the line?
Using the mirror image of each 6D near-miss band as "comfortable" (`min_ipae<=1.245`,
`ptm>=81`, `rmsd<=1.337`):

| leg | median of passing children | within one band of the line |
|---|---|---|
| `min_ipae_coi` | 1.205 | **599/1382 (43.3 %)** |
| `ptm_coi` | 85.000 | 137/1382 (9.9 %) |
| `rmsd` | 0.778 | 116/1382 (8.4 %) |

**616 of 1,382 passing children (44.6 %) clear all three legs comfortably**, from
**320 of 618 parents (51.8 %)**. The rest pass but sit close enough to the `min_ipae_coi`
threshold that a re-score could flip them — the same uncalibrated-noise caveat as the 6D bands.
Comfortable passes rise strongly with f: **125 (f=0.3) -> 215 (f=0.5) -> 276 (f=0.7)**.

### Does more drift help?
Child pass rate rises monotonically 35.4 -> 37.6 -> 38.8 %, but the three-way chi-square is
**not significant** (chi2=3.30, p=0.192; linear trend r=+0.985 but p=0.110). So the f-trend in
*pass rate* is suggestive, not established. The trend in **comfortable** passes (125/215/276) and
in `rmsd` improvement is much stronger, and both favour **f=0.7**. If one f must be chosen, pick
**f=0.7** — and note the sweep did not bracket the optimum from above, so f>0.7 was never tested.

### Totals after refinement
Campaign 3,019 passes + **1,382** passing children = **4,401** (of which 616 children are
comfortable on every leg). `runs/pd/crossover_children.csv` holds all 3,708 children with
their parent id, verdict and metrics.

---

## PHASE 7B — how noisy is AF3? (2026-12-01)

### AF3's diffusion seed was never pinned in this project
`AF3Oracle.seed` defaults to `None`, `configs/metrics/refolding_oracles/af3.yaml` sets no seed, and
the docstring says "leave ``None`` in production so each fold samples its own".
`af3/run_alphafold_batch.py:121`: *"from_mmcif samples a fresh random seed per call."*
So **all 9,900 campaign scores and all 3,708 child scores were produced with fresh random,
unrecorded AF3 seeds.** A plain re-score is already an independent repeat.

**TRAP: the top-level `seed=` does NOT reach AF3.** It is the generation seed. Passing
`seed=7777` to `rfd4-evaluate` would have produced a bit-identical re-score and a measured noise
of exactly zero — a convincing wrong answer. The real override is
```
+metrics.refolding_oracles.oracle_ppi.seed=7777
```
and it needs the leading `+` because `seed` is not in the config struct (plain override errors with
`Key 'seed' is not in struct`). Verified in `--cfg job` output (`seed: 7777` under `oracle_ppi`).

### Sampling (100 designs, stated because it matters)
Stratified by **cell x verdict = 27 strata**, every stratum >=36 members. 100 = 3x27 + 19, so each
stratum gets 3 and the 19 largest get a 4th — deterministic, no RNG. Within a stratum, rows sorted
by `min_ipae_coi` and sampled at **evenly spaced positions including both ends**, so extremes are
included by construction rather than by luck.
Result: 36 pass / 28 near-miss / 36 fail, all 9 cells. Range covered: `min_ipae_coi`
[0.785, 26.655] = the campaign's exact min and max; `rmsd` [0.431, 30.239] vs campaign
[0.355, 30.239]; `ptm_coi` [39, 93] vs campaign [18, 93] (worst pTM tail under-represented).

### FAILURE — the first re-score scored NOTHING, and exited 0
`runs/7b_rescore/` (kept as evidence): 100 rows, **no `oracle_ppi.*` columns at all**, 0 refolds,
`AF3 daemon error: 1/1 designs failed` x100. Wall 7:08 = 4.3 s/design.
**The tell I initially misread as good news:** 4.3 s/design vs 5B's 30.8 s. A 7x speed-up on
identical work is a red flag, not a win — nothing was folded.

Cause: this session's **interactive** allocation (`20034807`) landed on **g027, Tesla
V100-PCIE-32GB, compute capability 7.0, driver 580.196.07**. Every A100 node used so far is
cc **8.0**, driver **610.57.04**. Confirmed by running the oracle image directly instead of
inferring from missing output:
```
apptainer run --nv $AF3_IMAGE python -c "import jax; jax.devices(); import jax.numpy as jnp; jnp.ones((8,8))@jnp.ones((8,8))"
jax 0.10.2 — devices [CudaDevice(id=0)] — Tesla V100-PCIE-32GB cc 7.0
jax.errors.JaxRuntimeError: UNIMPLEMENTED: /alphafold3_venv/.../nvidia/cu13/bin/ptxas
  ptxas too old. Falling back to the driver to compile.
```
Two factors differ (GPU generation **and** driver), and the error names a ptxas/driver mismatch
rather than compute capability, so **which one is decisive cannot be settled from one node.**
Firm empirically: the image works on the A100 nodes, fails on this one.

Ruled out first: **not** my seed override (2 designs without it failed identically), and the
override demonstrably resolves.

**Why this never bit before:** `.user_info_local` pins `GRES=gpu:A100:1`, so every *Slurm* job in
this project got an A100. **Interactive allocations were never pinned**; Phases 4/5B/5B-b landed on
A100s by luck. Any interactive timing number in this notebook could have been confounded this way.
The daemon log holding the real error was in node-local `/tmp` on g027 and is deleted at process
exit — a cousin of upstream bug #2, hence testing the image directly.

Fixed by resubmitting through `scripts/launch_evaluate.sh` so it inherits the A100 pin:
**job 20034898** (+ concat 20034899), `--gres=gpu:A100:1` verified in the generated script,
seed override passed through. `COMPLETED 0:0`, 11:32 = **6.9 s/design** (matches the campaign's
6.6), 17 `oracle_ppi` columns, 100/100 rows, zero daemon errors. Output: `runs/7b_rescore_a100/`.

### 1) SPREAD OF REPEAT MINUS ORIGINAL
| metric | mean d | median d | SD d | IQR d | median \|d\| | p90 \|d\| | max \|d\| | identical |
|---|---|---|---|---|---|---|---|---|
| `min_ipae_coi` | -0.378 | **+0.005** | 2.052 | 0.144 | **0.070** | 1.401 | 11.015 | 1/100 |
| `ptm_coi` | -0.100 | **0.000** | 1.124 | 2.000 | **1.000** | 2.000 | 4.000 | 36/100 |
| `refolded_backbone_rmsd` | +0.148 | **-0.011** | 2.989 | 0.221 | **0.107** | 4.297 | 15.430 | 0/100 |

Spearman original-vs-repeat: **0.982** (`min_ipae`), **0.982** (`ptm`), **0.834** (`rmsd`).
No systematic bias — all three medians are ~0, so the repeat is an unbiased redraw.

**The noise is extremely heavy-tailed, and SD is the wrong summary.**
| metric | median \|d\| | p75 | p95 | max | \|d\|>1 |
|---|---|---|---|---|---|
| `min_ipae_coi` | 0.070 | 0.216 | **6.178** | 11.015 | 14/100 |
| `ptm_coi` | 1.000 | 1.000 | 2.000 | 4.000 | 11/100 |
| `rmsd` | 0.107 | 0.434 | **7.634** | 15.430 | 18/100 |

So ~75-85 % of designs reproduce to within a fraction of a unit, while ~15 % move enormously.
Quoting SD (2.05 / 1.12 / 2.99) overstates typical noise by ~30x; quoting the median understates
the tail. **Both must be reported.** `ptm_coi` is integer-valued, hence 36 exact repeats and a
median \|d\| of exactly one quantisation step.

### 2) VERDICT CHANGES — 21/100
confusion, rows = original, cols = repeat:

| | pass | near_miss | fail | total |
|---|---|---|---|---|
| **pass** | 33 | 2 | 1 | 36 |
| **near_miss** | **8** | 12 | **8** | 28 |
| **fail** | 0 | 2 | 34 | 36 |

- **21 % change verdict**; **11 % cross the pass / not-pass line** (3 pass->not, 8 not->pass).
- Stable classes: `pass` 33/36 (92 %) and `fail` 34/36 (94 %) are reproducible.
- **`near_miss` is not a stable class: 16 of 28 (57 %) changed**, splitting 8 pass / 12 near-miss
  / 8 fail. That is close to a coin toss between the three verdicts.
- Recomputed original verdicts matched the stored 6D verdicts 100/100, so the pipeline is consistent.

### 3) IS THE NOISE BIGGER NEAR THE THRESHOLDS? NO — IT IS BIGGER FAR FROM THEM
| metric | near (closest 1/3) | middle | far (furthest 1/3) | Spearman(dist, \|d\|) | p |
|---|---|---|---|---|---|
| `min_ipae_coi` | median \|d\| 0.110 | 0.025 | **0.525** | **+0.220** | **0.028** |
| `ptm_coi` | 1.000 | 1.000 | 1.000 | -0.047 | 0.644 |
| `rmsd` | 0.166 | 0.077 | 0.248 | +0.007 | 0.948 |

For `min_ipae_coi` the correlation is **positive and significant**: designs *far* from the threshold
are noisier, not closer ones. The mechanism is obvious once seen — "far" is mostly the bad tail
(`min_ipae` up to 26.7), and bad designs score erratically. Good designs near the line are
reproducible. `ptm_coi` is flat (quantisation dominates) and `rmsd` shows no trend.
**So the calibration worry was backwards**: borderline designs are among the *more* stable ones.

### 4) WERE THE 6D BANDS TOO WIDE, TOO NARROW, OR ABOUT RIGHT? ONE ANSWER PER LEG.
A band should contain the designs a re-score could plausibly flip. Empirical flip margins from the
measured one-sided delta distribution:

| metric | 6D band | margin for P(flip)=50 % | =25 % | =10 % | median \|d\| | P(\|d\|>band) | verdict |
|---|---|---|---|---|---|---|---|
| `min_ipae_coi` | **0.255** | -0.005 | 0.074 | **0.604** | 0.070 | 24 % | **TOO NARROW** — ~2.4x |
| `ptm_coi` | **1.000** | 0.000 | **1.000** | 1.000 | 1.000 | 11 % | **ABOUT RIGHT** |
| `rmsd` | **1.163** | 0.011 | 0.131 | **0.669** | 0.107 | 18 % | **TOO WIDE** — ~1.7x |

- **`min_ipae_coi`: too narrow.** To catch every design with >=10 % flip chance the band needs
  ~**0.60**, not 0.255. At the current edge the flip chance is ~10-25 %, so real near-misses out to
  0.60 were classed as plain fails. This matters most — 480 of 618 near-misses sit on this leg.
- **`ptm_coi`: about right, and cannot be improved.** 1.0 is both the 25 % flip margin and the
  minimum quantisation step; no narrower band exists and a wider one would be arbitrary.
- **`rmsd`: too wide by ~1.7x.** 0.669 would cover the 10 % flip level; 1.163 admits designs
  that essentially never flip. Only 22 parents, so low impact.

Band/SD ratios (0.12 / 0.89 / 0.39) would suggest all three are far too narrow, but that uses the
tail-inflated SD. The flip-margin analysis above is the defensible basis.

### THIS UNDERCUTS THE 7A HEADLINE — report it with 7A, not separately
**8 of the 28 sampled near-misses (28.6 %, 95 % CI 13.2-48.7 %) pass on a plain re-score with no
partial diffusion, no new structure, nothing changed but the AF3 seed.**

7A gave each parent 6 children and found 524/618 = **84.8 %** produced >=1 passing child. If
re-scoring alone flips a near-miss with probability p:

| p | P(>=1 of 6 draws) |
|---|---|
| 28.6 % (point estimate) | **86.7 %** |
| 13.2 % (CI low) | 57.3 % |
| 48.7 % (CI high) | 98.2 % |

**86.7 % predicted from pure scoring noise vs 84.8 % observed.** The 7A crossover headline is
fully consistent with doing nothing but re-scoring each parent six times.

Per-child comparison: partial-diffusion children pass at 1382/3708 = **37.3 %** (CI 35.7-38.9 %);
a plain re-score passes at **28.6 %** (CI 13.2-48.7 %). **Fisher exact p = 0.434 — not
distinguishable at n=28.** So 7A's apparent benefit over simply re-scoring is **not established**;
the 7A measurement lacked a re-score control, which is the control it needed.
What 7A *does* still establish, because it compares against a different baseline with tight CIs:
children pass at 37.3 % vs the campaign's 30.5 % fresh-generation rate (p<1e-4), i.e. starting from
a near-miss beats starting from noise. It does **not** establish that *diffusing* beat *re-scoring*.

**To settle it** would need the control 7A omitted: re-score each of the 618 near-misses ~6 times
with no partial diffusion and compare parent-level crossover directly. Cost ~6 x 618 x 6.9 s
~ 7 GPU-hours. Not run; flagging it as the honest next experiment.

### Files
`runs/7b_rescore_a100/paired.csv` (100 designs, both scorings, both verdicts),
`noise_summary.json`, `work/7b/sample.csv`, `work/7b/noise.py`.
`runs/7b_rescore/` is the **invalid V100 run**, retained as evidence — do not analyse it.

---

## PHASE 7C — fixing the two loose legs, and re-ranking on folds (2026-12-01)

CPU only, no GPU. Nothing generated: every number comes from the 9,900 campaign CIF pairs
already on disk, the campaign CSVs, or the 7B paired re-score.

**HEADLINE: the 6D length x guidance interaction is real under every *per-design* filter and
VANISHES on unique folds (p=0.115). On folds, `spread` is the best guidance in all three bins.
And the 3,019 passes are only 259 distinct folds.**

### New tooling
| file | what |
|---|---|
| `work/7c/rmsd_worker.py` | binder-only RMSD from CIF pairs + repo-convention self-check |
| `work/7c/extract_binder.py` | binder-only single-chain files (campaign ran `--no-foldseek`, so none were saved) |
| `work/7c/cluster.py` | calls the **repo's own** `diversity_foldseek`, not a reimplementation |
| `work/7c/final_7c.py` | fold table, clustered pass rate, interaction tests |
| `work/7c/binder_rmsd.csv` | 9,900 rows x 4 RMSD flavours |
| `work/7c/cluster_results.json`, `global_clusters.json` | 27 per-cell clusterings + one global |
| `runs/campaign/analysis/near_misses_7c.csv` | **1,028** rows (item 8) |
| `tools/foldseek/bin/foldseek` | foldseek **9-427df8a**, static avx2 build, 50.6 MB |

### Foldseek had to be installed, and biotite CIFs do not feed it
`FOLDSEEK_EXEC` unset, no module (`module avail foldseek` empty), no binary anywhere on the
cluster. Installed the static release build. The repo's `diversity_foldseek` requires it and the
campaign's `--no-foldseek` meant no chain-of-interest files were ever written.

**FAILURE worth recording:** my biotite-written single-chain CIFs made foldseek's `createdb` say
`No structures found in given input` / `Error: query createdb died`, and
`diversity_foldseek` swallows that into a bare `None` (it catches every exception and logs), so the
first clustering attempt failed with no usable message. Cause: `set_structure()` writes a bare
`_atom_site` loop with no entry/entity blocks, which foldseek's mmCIF reader rejects. Fixed by
writing **PDB** instead; the repo's own stager infers the type, so the same function then worked.
Verified on 20 structures before re-running all 3,833.

### 1) BINDER-ONLY RMSD — the repo's intended leg, computed by hand
Definition: superimpose on the **target** backbone (N,CA,C,O of the 115-residue PD-L1 chain),
apply that transform, then RMSD over the **binder** backbone only. Design and AF3 refold are
atom-for-atom corresponding (same chains, counts, numbering), so no sequence alignment is needed.
Target chain identified by **sequence**, never length (the 6D bug).

**Self-check first.** My whole-complex recomputation (`align_mask: is_protein_backbone`, the repo's
convention) against the pipeline's `refolded_backbone_rmsd.rmsd`, n=9,900:
`median|d| 0.0000`, `max|d| 0.0001`, Pearson `1.000000`, within 0.01 A for 9,900/9,900.
So the alignment convention is the repo's and the binder-only number is on the same footing.

| cell | whole median | binder median | ratio | binder > 2.5 |
|---|---|---|---|---|
| `50_70_nohot` | 0.985 | 1.987 | 2.02 | 43.8 % |
| `50_70_focused` | 0.841 | 1.574 | 1.87 | 29.5 % |
| `50_70_spread` | 1.078 | 1.956 | 1.82 | 41.0 % |
| `71_95_nohot` | 1.390 | 3.308 | 2.38 | 54.7 % |
| `71_95_focused` | 0.909 | 1.869 | 2.06 | 37.3 % |
| `71_95_spread` | 1.054 | 2.008 | 1.91 | 41.1 % |
| `96_120_nohot` | 5.860 | 12.976 | 2.21 | 69.1 % |
| `96_120_focused` | 1.590 | 3.595 | 2.26 | 58.3 % |
| `96_120_spread` | 1.385 | 2.684 | 1.94 | 51.9 % |
| **ALL 9900** | **1.115** | **2.305** | **2.07** | **47.4 %** |

Binder-only exceeds whole-complex in **98.8 %** of designs; Spearman between them 0.975.
Target residual after target-alignment: median **0.664 A** — the conditioning held.

**The decomposition that shows what the whole-complex number hides.** A third flavour,
binder superimposed on *itself*, separates fold error from docking error:
| quantity | median | <= 2.5 A |
|---|---|---|
| binder self-aligned (**fold** only) | 0.512 | **88.9 %** |
| binder target-aligned (**fold + dock**) | 2.305 | 52.6 % |

**3,593 designs (36.3 % of all 9,900) fold well (<=2.5 A) but dock wrong.** The fixed 115-residue
target dominates a whole-complex superposition, so the binder can be placed on the wrong face and
still score ~1 A. This is the single clearest argument for the binder-only leg.

**Cost to the 3,019 passes: 241 dropped (8.0 %), 2,778 survive.** Far less than the 47.4 % overall
rate, because passes are already good designs. Dropped designs' binder-only median 3.017, max 7.747;
their whole-complex median was 0.754.
Per cell: 5.0-5.2 % (50-70), 6.8-12.2 % (71-95), 10.1-12.2 % (96-120).

**THE REPO'S REAL `ppi` CRITERION, COMPUTABLE FOR THE FIRST TIME.** 6A.2c/5B-b proved
`refolded_target_backbone_aligned_binder_rmsd` is never emitted under `C_CRDGRP` group 1; the
binder-only number above *is* that quantity. Confirmed from the shipped config
(`configs/metrics/pass_criteria/all_pass_criteria.yaml`, `ppi` block) that the leg is indeed
target-aligned binder-only, not whole-complex:
| criterion | passes | rate |
|---|---|---|
| repo `ppi` (min_ipae<=1.5 & ptm>=80 & **binder-only** rmsd<=2.5) | **2,778** | **28.06 %** |
| my filter (min_ipae<=1.5 & ptm>=80 & **whole-complex** rmsd<=2.5) | 3,019 | 30.49 % |

The RMSD-leg substitution alone inflated the pass count by **241 designs (8.7 %)**.

### 2) MEAN INTERFACE ERROR vs BEST SPOT — a clean negative result
| metric | median | IQR | range |
|---|---|---|---|
| `min_ipae_coi` (best spot) | 2.120 | [1.165, 6.740] | [0.785, 26.655] |
| `ipae_coi` (mean) | 6.519 | [4.386, 15.599] | [2.342, 30.207] |

Spearman **+0.965**, Pearson +0.955, median ratio **2.95x**.

**The "lucky contact" worry does not materialise.** Designs passing the best-spot test but with a
bad mean interface (`min_ipae<=1.5` AND `ipae_coi>10`): **11 of 3,742 = 0.3 %**. And **0 of the
3,019 passes** have `ipae_coi > 10` (their median is 3.937). The two legs do not disagree in the
direction that would matter. Note `ipae_coi<=10` is far *more* permissive (6,103 vs 3,742), so
2,372 designs have a decent mean interface without any single tight contact.

### 3) BOTH TIERS SIDE BY SIDE
```
ORIGINAL (yours, 6D):  min_ipae_coi<=1.5  ptm_coi>=80  WHOLE-COMPLEX rmsd<=2.5
STRICT (7C):           ipae_coi<=10       ptm_coi>=80  BINDER-ONLY   rmsd<=2.5  plddt_coi>=90
REPO ppi (reference):  min_ipae_coi<=1.5  ptm_coi>=80  BINDER-ONLY   rmsd<=2.5
```
**The pLDDT floor is 90, and 80 would have been decorative.** Inside the strict tier's own
candidate pool (4,148 designs) a floor of 80 removes **0** and 85 removes **8**, because
`ptm_coi>=80` already implies `plddt_coi>82.7` here — both are AF3 confidence heads on the same
prediction. 90 removes 787 (19.0 %), sits at the **10th percentile of the passing population**
(p10=90.1, pass median 92.46), and from the 7B paired data flips only **7/100** designs on a
re-score (a floor of 80 would flip 1/100), so it is outside the measured noise
(`plddt_coi` median |d| 0.430, p90 1.713). The literature convention is 80; I am departing from it
*because it provably does no work on this population*, and saying so rather than shipping an inert leg.

| cell | n | ORIGINAL | % | STRICT | % | repo `ppi` | % |
|---|---|---|---|---|---|---|---|
| `50_70_nohot` | 1100 | 375 | 34.1 % | 419 | 38.1 % | 356 | 32.4 % |
| `50_70_focused` | 1100 | 496 | **45.1 %** | 554 | **50.4 %** | 471 | 42.8 % |
| `50_70_spread` | 1100 | 309 | 28.1 % | 271 | 24.6 % | 293 | 26.6 % |
| `71_95_nohot` | 1100 | 265 | 24.1 % | 337 | 30.6 % | 247 | 22.5 % |
| `71_95_focused` | 1100 | 366 | 33.3 % | 494 | 44.9 % | 341 | 31.0 % |
| `71_95_spread` | 1100 | 474 | **43.1 %** | 385 | 35.0 % | 416 | 37.8 % |
| `96_120_nohot` | 1100 | 164 | 14.9 % | 221 | 20.1 % | 144 | 13.1 % |
| `96_120_focused` | 1100 | 223 | 20.3 % | 318 | 28.9 % | 198 | 18.0 % |
| `96_120_spread` | 1100 | 347 | 31.5 % | 362 | **32.9 %** | 312 | 28.4 % |
| **TOTAL** | **9900** | **3019** | **30.5 %** | **3361** | **33.9 %** | **2778** | **28.1 %** |

**Two honest caveats about the strict tier.**
1. It is **not stricter**: 33.9 % > 30.5 %, because `ipae_coi<=10` is much more permissive than
   `min_ipae_coi<=1.5`. The name is wrong; it is a *different* tier, not a tighter one. The leg to
   tighten if you want genuine strictness is `ipae_coi`, not the RMSD or pLDDT legs.
2. It is **not a subset**: **814** designs pass strict but fail yours (good mean interface, no
   single tight contact), and **472** pass yours but fail strict.

### 4) UNIQUE FOLDS — the number that actually matters
Repo's own `diversity_foldseek`, `easy-cluster --alignment-type 1 --cov-mode 0 --min-seq-id 0.0
--tmscore-threshold 0.5` (the repo's defaults; TM 0.5 is also the paper's threshold).
Clustered **per cell**, which is what the paper does ("separately within each model, protocol and target").

| cell | ORIG pass | folds | uniq % | designs/fold | STRICT pass | folds | uniq % | designs/fold |
|---|---|---|---|---|---|---|---|---|
| `50_70_nohot` | 375 | 48 | 12.8 % | 7.8 | 419 | 46 | 11.0 % | 9.1 |
| `50_70_focused` | 496 | 48 | 9.7 % | **10.3** | 554 | 51 | 9.2 % | 10.9 |
| `50_70_spread` | 309 | **69** | **22.3 %** | 4.5 | 271 | 66 | 24.4 % | 4.1 |
| `71_95_nohot` | 265 | 37 | 14.0 % | 7.2 | 337 | 36 | 10.7 % | 9.4 |
| `71_95_focused` | 366 | 49 | 13.4 % | 7.5 | 494 | 49 | 9.9 % | 10.1 |
| `71_95_spread` | 474 | **83** | 17.5 % | 5.7 | 385 | **85** | 22.1 % | 4.5 |
| `96_120_nohot` | 164 | 26 | 15.9 % | 6.3 | 221 | 31 | 14.0 % | 7.1 |
| `96_120_focused` | 223 | 45 | 20.2 % | 5.0 | 318 | 43 | 13.5 % | 7.4 |
| `96_120_spread` | 347 | **80** | 23.1 % | 4.3 | 362 | 70 | 19.3 % | 5.2 |
| **TOTAL** | **3019** | **485** | | **6.2** | **3361** | **477** | | **7.0** |

**GLOBAL clustering (all 3,019 passes in one pool, not per cell) — the answer to "3,019 different
proteins or 60 repeated":**
| | |
|---|---|
| distinct folds across the whole campaign | **259** |
| designs per fold | **11.7** |
| largest single cluster | **216 designs** |
| top-10 cluster sizes | 216, 157, 133, 107, 81, 78, 76, 74, 65, 63 |
| folds covering 50 % of all passes | **21** |
| singletons (fold seen once) | 77 |

So it is much closer to the pessimistic end of your framing: **259 distinct folds, and 21 folds
account for half the passes.** Per-cell fold counts (485) sum across cells and therefore
double-count folds shared between cells; 259 is the honest campaign-wide figure.

**Folds by guidance setting** (union over all three bins, global cluster ids):
| guidance | distinct folds | folds unique to it |
|---|---|---|
| `nohot` | 154 | 14 |
| `focused` | 167 | 14 |
| **`spread`** | **215** | **67** |

`spread` explores substantially more fold space and is the only setting contributing a large
private set. `focused`'s high per-design pass rate comes with the heaviest fold reuse (10.3
designs/fold at 50-70).

### 5) DOES THE HEADLINE SURVIVE? PER-DESIGN YES, ON FOLDS NO.
Logistic LRT, additive (5 params) vs saturated (9 cell probabilities), df=4, n=9900:

| outcome | G | p | verdict |
|---|---|---|---|
| ORIGINAL filter (the 6D headline) | 158.87 | 2.55e-33 | interaction |
| STRICT tier | 133.92 | 5.66e-28 | interaction |
| repo `ppi` criterion | 136.06 | 1.97e-28 | interaction |
| **ORIGINAL, UNIQUE FOLDS** | **7.42** | **0.115** | **NO interaction** |
| **STRICT, UNIQUE FOLDS** | **4.37** | **0.358** | **NO interaction** |

The inversion, tested directly (2x2 log-odds-ratio difference, bins 50-70 vs 71-95, Haldane):

| tier | contrast | logOR 50-70 | logOR 71-95 | diff | z | p | sign flip? |
|---|---|---|---|---|---|---|---|
| ORIGINAL | spread vs nohot | -0.280 | +0.869 | +1.149 | +8.76 | 2.0e-18 | **YES** |
| ORIGINAL | spread vs focused | -0.742 | +0.417 | +1.159 | +9.18 | 4.4e-20 | **YES** |
| STRICT | spread vs nohot | -0.632 | +0.198 | +0.830 | +6.36 | 2.0e-10 | **YES** |
| STRICT | spread vs focused | -1.131 | -0.414 | +0.717 | +5.64 | 1.7e-08 | no (magnitude only) |
| repo `ppi` | spread vs nohot | -0.276 | +0.741 | +1.017 | +7.61 | 2.8e-14 | **YES** |
| repo `ppi` | spread vs focused | -0.723 | +0.303 | +1.026 | +7.99 | 1.3e-15 | **YES** |
| **FOLDS, ORIG** | spread vs nohot | **+0.380** | **+0.845** | +0.465 | +1.67 | 0.095 | **no** |
| **FOLDS, ORIG** | spread vs focused | **+0.380** | **+0.556** | +0.176 | +0.66 | 0.509 | **no** |
| **FOLDS, STRICT** | spread vs nohot | +0.377 | +0.898 | +0.521 | +1.85 | 0.064 | **no** |
| **FOLDS, STRICT** | spread vs focused | +0.270 | +0.581 | +0.311 | +1.18 | 0.240 | **no** |

Unique folds per 1100 attempts (ORIGINAL filter):

| | nohot | focused | spread |
|---|---|---|---|
| **50-70** | 48 | 48 | **69** |
| **71-95** | 37 | 49 | **83** |
| **96-120** | 26 | 45 | **80** |

**`spread` is the best guidance setting in all three bins, every log-OR is positive, and no
interaction is detectable.** So the 6D inversion is an artifact of counting *designs*: at 50-70,
`focused` wins on designs (45.1 % vs 28.1 %) but ties on folds (48 vs 69 — spread actually wins),
because focused's passes collapse onto 10.3 designs per fold against spread's 4.5. The finding to
present is **"spread explores more fold space at every length, and more so as length grows"**, not
"guidance order inverts with length".
The magnitude trend (spread's advantage growing with length) survives in the same direction on
folds but is **not significant** at these counts (p=0.095-0.24).

**CAVEAT on the fold LRT:** cluster counts are not independent Bernoulli trials, so these
p-values are approximate and likely anti-conservative. They are reported because the clustered
rate is the quantity the field uses. The direction (all log-ORs positive, no sign flip) does not
depend on the p-value.

### 6) SANITY CHECK AGAINST THE PAPER — I am BELOW it, not above
Paper (bioRxiv 10.64898/2026.11.12.766037, main text + project site):
- clustered pass rate, protein binding: **7.7 % (low) / 9.7 % (medium) / 10.6 % (high) thinking**;
  10.6 % vs 5.9 % for BindCraft, at 42x throughput.
- definition, quoted from the Fig. 2 caption: *"Clustered pass rate is distinct passing structural
  clusters divided by 200 original attempts per target, including failures, averaged across targets;
  passing structures are clustered using Foldseek (TM-score threshold 0.5)."*
- **24 targets**, 200 attempts each, AF3 refolding.

I ran `recycle_strategy=medium/front_loaded`, so **the comparable number is MEDIUM = 9.7 %.**

| | unclustered | **clustered** |
|---|---|---|
| my mean over 9 cells | 30.5 % | **4.9 %** |
| my best single cell (`71_95_spread`) | 43.1 % | **7.5 %** |
| paper, medium thinking | — | **9.7 %** |

**My 30.5 % was never comparable to their 10.6 %** — mine counted designs, theirs counts folds.
On the paper's own definition I land at **4.9 % mean / 7.5 % best cell against their 9.7 %**, i.e.
*below* the published rate, which is the reassuring direction. Three reasons mine should differ:
1. **Clustering** is the dominant factor: 30.5 % -> 4.9 % is a 6.2x reduction.
2. **Criteria almost certainly differ.** The paper defers thresholds to Supplementary S8, which I
   **could not retrieve** (bioRxiv returned HTTP 429 repeatedly). So I cannot assert my filter
   matches theirs. What I do have is the repo's *shipped* `ppi` config, which is the code's
   criterion and not verified to be the paper's.
3. **One easy target vs 24.** They average over 24 targets; I ran a single well-studied one.
   PD-L1 may itself be in their 24-target set (a `rfd3_pdl1` label appears in their benchmark
   data) — **unverified**, and it matters, because PD-L1 is also the repo's own documented
   example and so likely in-distribution.

Given (2) and (3) the right statement for the presentation is "same order as the published
clustered rate, slightly below it, on one target with criteria that are probably not identical",
not a head-to-head claim.

### 7) IS THE MEAN MORE REPRODUCIBLE THAN THE BEST SPOT? NO — THEY ARE EQUAL.
From the 100 twice-scored designs (7B, no new compute):

| metric | median \|d\| | p90 \|d\| | SD | Spearman | median \|d\| as % of own value | verdict flips /100 |
|---|---|---|---|---|---|---|
| `min_ipae_coi` | 0.070 | 1.401 | 2.052 | +0.982 | **4.4 %** | 4 |
| `ipae_coi` | 0.245 | 2.279 | 1.939 | +0.959 | **4.5 %** | 3 |
| `ptm_coi` | 1.000 | 2.000 | 1.124 | +0.982 | 1.2 % | — |

Relative noise is the fair comparison because the legs live on different scales. **4.4 % vs 4.5 %
is a tie**, and verdict flips are 4 vs 3 of 100 — within sampling noise of each other.
**So the reproducibility argument for switching legs does NOT hold.** The arguments for `ipae_coi`
that do survive are that it is the literature standard and that it is a mean rather than an
extremum; stability is not one of them.

### 8) NEAR-MISS SET REBUILT ON THE CALIBRATED BANDS — 1,028, up from 618
Bands = the 7B **10 %-flip margins**: `min_ipae_coi` +0.604 (was 0.255), `ptm_coi` -1.0
(unchanged, already minimal), `rmsd` +0.669 (was 1.163).

| cell | 6D | 7C | change |
|---|---|---|---|
| `50_70_nohot` | 57 | 94 | +37 |
| `50_70_focused` | 64 | 117 | +53 |
| `50_70_spread` | 69 | 73 | +4 |
| `71_95_nohot` | 61 | 109 | +48 |
| `71_95_focused` | 94 | 165 | +71 |
| `71_95_spread` | 82 | 116 | +34 |
| `96_120_nohot` | 36 | 86 | +50 |
| `96_120_focused` | 74 | 133 | +59 |
| `96_120_spread` | 81 | 135 | +54 |
| **TOTAL** | **618** | **1028** | **+410** |

By leg: `min_ipae_coi` 480 -> **903** (6D's band was 2.4x too narrow), `ptm_coi` 116 -> 116,
`rmsd` 22 -> **9** (6D's band was 1.7x too wide).
Written to `runs/campaign/analysis/near_misses_7c.csv`, sorted by margin within cell.
**Partial diffusion NOT re-run**, as instructed.

### Not done
No plots. No GPU work. Paper Supplementary S8 thresholds not retrieved (bioRxiv rate-limited);
PD-L1's membership in the 24-target benchmark unverified. The fold-level interaction test uses a
binomial LRT on cluster counts, which is approximate.

---

## PHASE 8A — AF2-Multimer cost on my own ColabFold install (2026-12-01)

**Cost measured and it is affordable. But the run also proved that single-sequence mode
CANNOT support the 8C comparison: AF2 fails to fold the TARGET. Evidence below. 8B not launched.**

### The install, as measured (not assumed)
| thing | value |
|---|---|
| env | `<COLABFOLD_ENV>` |
| colabfold | **1.5.5** |
| alphafold-colabfold | **2.3.6** |
| jax / jaxlib | **0.4.34** (`jax-cuda12-plugin`, so CUDA 12 — unrelated to the repo's `.venv`) |
| weights | `<COLABFOLD_WEIGHTS>` (5.3 G), all 5 `params_model_*_multimer_v3.npz` present |
| node | **g017, A100 80GB PCIe, cc 8.0, driver 610.57.04** — same hardware as the campaign |

**Ran through Slurm with `--gres=gpu:A100:1`, deliberately**, per the 7B lesson that interactive
allocations are unpinned and can land on a V100. Script: `work/8a/run_8a.sbatch`. Job **20035267**,
`COMPLETED 0:0`, elapsed **00:05:54**.

### The exact command
```bash
colabfold_batch \
    --msa-mode single_sequence \
    --model-type alphafold2_multimer_v3 \
    --num-models 5 \
    --num-recycle 3 \
    --data <COLABFOLD_WEIGHTS> \
    --sort-queries-by length \
    --overwrite-existing-results \
    work/8a/designs.fasta  runs/8a_af2_cost
```
Flag justification, all read from `--help` / `batch.py`, none invented:
- **`--msa-mode single_sequence`** — the three options are
  `{mmseqs2_uniref_env, mmseqs2_uniref, single_sequence}`; `single_sequence` is the only one that
  performs **no MSA search**, as instructed. It also means **nothing is uploaded** to the public
  ColabFold MMseqs2 server (`api.colabfold.com`) — relevant because the binder sequences are
  unpublished designs. Either MSA mode would transmit them to a third party.
- **`--model-type alphafold2_multimer_v3`** — matches the installed weights exactly. Default is
  `auto`; pinned so the record is unambiguous.
- **`--num-recycle 3`** — ColabFold's own default is **unset**, which resolves to 20 recycles with
  early stopping. Pinned to 3 (DeepMind's AF2-Multimer value) to keep recycling explicit, per the
  standing rule, and because 20 is far more expensive. Cost of the default is quantified below.
- **`--num-models 5`** — the default; all five v3 models, ranked by ColabFold's `multimer` metric.
- **`--sort-queries-by length`** — the default, and it matters: see the recompile finding.
- MSA/template flags deliberately **absent** (`--templates` not set), so no template was supplied.

### The 5 designs
`work/8a/designs.fasta`, one record per design, `TARGET:BINDER` (the `:` is ColabFold's chain
separator). Selection in `work/8a/selection.csv`.

| design | binder L | total L | 6D verdict |
|---|---|---|---|
| `pdl1_96_120_nohot_150_job0` | **120 — the campaign maximum** | 235 | pass |
| `pdl1_50_70_nohot_41_job3` | 50 — the campaign minimum | 165 | pass |
| `pdl1_50_70_nohot_166_job3` | 70 | 185 | pass |
| `pdl1_71_95_nohot_50_job2` | 85 | 200 | pass |
| `pdl1_96_120_nohot_36_job0` | 100 | 215 | pass |

Lengths span 50-120, i.e. the whole campaign range including the longest, as required. All five
happen to be `nohot` cells; that does not affect a cost measurement, which is length-driven.

### COST — and the cost is nearly all JIT compilation
| measure | value |
|---|---|
| wall clock, 5 designs x 5 models | **354 s (00:05:54)** |
| **naive per design (wall / 5)** | **70.8 s** |
| **marginal per design (5 models, no compile)** | **11.5-20.0 s** (median 14.6 s) |
| per **model** prediction | 2.3 s @ L=165 -> 4.0 s @ L=235 |
| **JIT compile, first model of each new length** | **40.9-54.2 s, mean 49.8 s** |
| **peak GPU memory** | **2,649 MiB = 2.59 GiB of 81,920** |
| peak GPU utilisation | 100 % |

The structure is stark — per query, model_1 takes ~50 s and models 2-5 take ~2-4 s each, because
the first model of a new length pays the JAX compile and the other four reuse the graph:
```
Query 1/5 (length 165): model_1 54.2s | model_2..5  2.3s each
Query 5/5 (length 235): model_1 52.1s | model_2..5  4.0s each
```
Per-model time is linear in length: **24.1 ms per residue − 1.79 s** (r = 0.977).

**So the 70.8 s/design figure is an artifact of 5 designs each having a distinct length.** With
`--sort-queries-by length` (default) and `--recompile-padding 10` (default, meaning
`pad_len = seq_len + 10`), a large batch pays the compile only once per length bucket. The 8B set
spans total lengths 165-235 = **8 buckets**, so compilation is ~0.11 GPU-h total, not per design.

**Job B (`20035310`) = ColabFold's default recycling, measured.** `COMPLETED 0:0`, elapsed
**00:11:01**, same node, same 25 predictions, peak GPU **2,651 MiB** (identical to job A).

| | A: `--num-recycle 3` | B: default (unset) |
|---|---|---|
| recycles actually run | 3 (all 25) | **20 for 24/25**; early stop fired once, at 9 |
| per-model prediction | 2.3-4.0 s | **12.2-14.9 s** (~4.3x) |
| JIT compile, first model per length | 40.9-54.2 s | 52.6-64.5 s |
| wall, 5 designs x 5 models | **354 s** | **661 s (1.87x)** |

Early stopping at tolerance 0.5 almost never triggers (1 of 25), so "default" really means 20
recycles. Projected over the 8B set that is ~**27 GPU-hours** against 6.4 h at 3 recycles — far
outside the budget. **3 recycles is the setting to use**, and now for a measured reason.

*Correction to an earlier note in this section:* I first recorded that job B "had not logged its
first query after 10 minutes" and inferred a compile stall. That was wrong — it was **stdout block
buffering** on the shared filesystem; the log's own timestamps show Query 1/5 at 10:24:27, the same
second as job A. Job B was never stalled, only slower per model. A buffered log is not evidence of
a hang.

### 8B projection, from the measured numbers
8B set as specified (top-200 AF3 shortlist + 50 pass + 50 fail + 50 near-miss per cell),
after de-duplication (the top-200 overlaps the random passes):

| set | designs |
|---|---|
| using the **7C** recalibrated near-miss set (all 9 cells have >=73) | **1,524** |
| using the 6D near-miss set (`96_120_nohot` has only 36) | 1,511 |

| scenario | GPU-hours |
|---|---|
| **8B, 5 models, 3 recycles** | **6.37** |
| 8B, 1 model | 1.36 |
| the 1,382 passing children, 5 models | 5.60 |
| **8B + children together** | **11.98 — over the 10 GPU-h budget** |

So **8B alone fits the budget (6.4 h)**; adding the children does not (12.0 h). Splitting them into
two submissions keeps each inside the limit.

### BLOCKER FOR 8C — single-sequence AF2 does not fold PD-L1, so the comparison would be meaningless
The five designs are all AF3 passes (AF3 binder pLDDT mean **93.8**, min_ipae mean **1.03**).
AF2-Multimer single-sequence returned, for the best-ranked model of each:

| design | **target** pLDDT | binder pLDDT | **target backbone RMSD to its own crystal geometry** |
|---|---|---|---|
| `96_120_nohot_150` | 36.1 | 85.9 | **11.77 A** |
| `50_70_nohot_41` | 36.9 | 72.9 | **15.06 A** |
| `50_70_nohot_166` | 34.3 | 60.8 | **13.24 A** |
| `71_95_nohot_50` | 33.8 | 85.9 | **13.24 A** |
| `96_120_nohot_36` | 32.8 | 84.2 | **13.56 A** |
| **mean** | **34.8** | 77.9 | **13.37 A** |

Best-model ipTM across the five: **0.126, 0.131, 0.135, 0.141, 0.179** — all far below the ~0.5
that indicates any real interface, and overall pLDDT 44-62.

**PD-L1 is a real, well-characterised immunoglobulin-fold domain whose structure I supplied from
4ZQK. AF2 placed it 13.4 A from its own crystal conformation at pLDDT 35.** The target is simply
not folding without an MSA. Therefore the near-zero ipTM says nothing about the binders: it is a
consequence of docking against a badly mis-folded target. Note the *binder* chains fold fine
(pLDDT 61-86) — designed helical bundles are easy single-sequence; it is the natural protein that
needs the MSA.

**Why the 8A premise needs amending.** "The binder has no MSA anyway" is correct, but the *target*
does, and the binder-design literature never runs both chains bare: Bennett et al.'s AF2
**initial-guess** templates the designed complex, and BindCraft supplies target information too.
There is also an asymmetry with AF3 as run here: 6A.2b records that the AF3 oracle supplies
**a structural template of the conditioned target** (`af3.yaml: oracle_ppi.template_query`). So AF3
got the target's structure and AF2 got nothing — the two scorers were never matched.

### Three ways forward; NOT choosing one without your decision
1. **Target structure as a custom template, binder still single-sequence** (recommended).
   `--templates --custom-template-path <dir with the 4ZQK target>`. Fully **local**, nothing
   uploaded, still no MSA search, and it **matches what the AF3 oracle did**, making 8C a fairer
   comparison rather than a weaker one. Cost should be close to the measured 14.6 s/design.
2. **Target MSA only.** One `--msa-mode mmseqs2_uniref` search for the single 115-residue target
   (identical in all 9,900 designs), its `.a3m` reused, binder left unpaired/single-sequence.
   Scientifically standard, but it **uploads sequence data to `api.colabfold.com`**, a third party —
   and if run naively through `colabfold_batch` it would upload the unpublished binder sequences
   too. I will not send your designs off-cluster without explicit approval.
3. **Proceed as originally specified** and report AF2 single-sequence as a null result. Honest, but
   8C's five questions would all answer "AF2 says nothing", and the length/guidance replication
   test — the real test of the 6D headline — would be uninformative.

My recommendation is **1**. It is local, keeps "no MSA search" literally true, fixes the target
fold, and removes the template asymmetry between the two scorers.

### Files
`work/8a/run_8a.sbatch`, `run_8a_default.sbatch`, `designs.fasta`, `selection.csv`,
`set8b_7c.json` / `set8b_6d.json` (the 8B design lists), `cost.json`;
`runs/8a_af2_cost/` (25 PDBs + per-model JSONs), `logs/8a/af2_8a_20035267.{out,err}`,
`logs/8a/gpu_8a.csv` (GPU samples).

---

## PHASE 8B PRE-CHECK — ABORTED. One design's sequences were sent off-cluster. (2026-12-01)

**I must report this first: the template verification job contacted `api.colabfold.com` and
uploaded one design's sequences, including the unpublished binder, despite
`--msa-mode single_sequence`. I cancelled the job 74 s in. 8B was NOT launched.**

### What happened
Job **20035377**, the 5-design template check, was submitted with
`--msa-mode single_sequence --templates --custom-template-path <dir>`. I expected that to be
fully local. The job log shows the remote MMseqs2 progress bar
(`SUBMIT -> PENDING -> RUNNING -> COMPLETE: 300/300`) and the result directory contains a returned
`uniref.a3m` with **4,370 sequences** — so the round trip completed.

Scope, measured rather than assumed:
| | |
|---|---|
| designs whose sequences were uploaded | **1 of 5** — `pdl1_50_70_nohot_41_job3` |
| target (PD-L1, a public PDB sequence) in the returned MSA | yes |
| **binder (unpublished design) in the returned MSA** | **yes** |
| designs 2-5 | **not reached** — cancelled first |
| elapsed before `scancel` | 74 s |

The binder sequence is `RTSAFTALDGVTQEEVELFNKAEDLRAKG...`-class de novo material, i.e. project IP.
It went to a third-party public server (the ColabFold MMseqs2 API, run by the Steinegger/Söding
groups). It is one 50-residue binder, not the campaign, and PD-L1 itself is public — but it is
still a disclosure I did not have permission for, against an explicit instruction that nothing
leaves the cluster.

### Root cause, located in the source
`colabfold/batch.py`. The template block runs **before** the MSA block, and does not consult
`msa_mode`:
```python
# lines 746-763, template block
if use_templates:
    if custom_template_path is not None:
        if a3m_lines is None:
            a3m_lines_mmseqs2 = run_mmseqs2(          # <-- REMOTE CALL
                query_seqs_unique, ..., use_templates=False, host_url=host_url, ...)
        ...
# lines 806-815, MSA block - this one DOES honour single_sequence
if pair_mode in ("none","unpaired","unpaired_paired"):
    if msa_mode == "single_sequence":
        a3m_lines = [f">{101+i}\n{seq}" for i, seq in enumerate(query_seqs_unique)]
    else:
        a3m_lines = run_mmseqs2(...)
```
`mk_template()` needs an a3m to drive `hhsearch`, and with `--custom-template-path` ColabFold
fetches one from the server regardless of `--msa-mode`. At the time of the check `a3m_lines` is
still the function argument, which is `None` unless the **input file itself is an `.a3m`**.

**So in ColabFold 1.5.5, `--templates --custom-template-path` ALWAYS performs a remote MSA search,
even under `--msa-mode single_sequence`.** `single_sequence` suppresses the MSA used for
*prediction*, not the one fetched for the *template search*. This is not documented in `--help`,
which says only that `single_sequence` means "None" for "Databases to use to create the MSA".

### The local fix, identified but NOT yet run
`--help` states: *"Using an A3M file as input overwrites this option."* If the **input** is an
`.a3m` rather than a `.fasta`, `a3m_lines` is populated from the file, the
`if a3m_lines is None` branch is skipped, and no server call is made. So the fix is to hand
colabfold a hand-written single-sequence A3M per design instead of a FASTA.
I will also pass an unroutable `--host-url` so that any residual attempt **fails loudly instead of
uploading silently**, and verify the absence of the MMseqs2 progress bar in the log before
trusting it.

Not yet validated. Doing so needs another run, and given that the first attempt leaked, I am
stopping for a decision rather than iterating on my own.

### What the pre-check DID establish (CPU-only, no network)
The template itself is correct and the binder cannot be meaningfully templated.

`work/8b/templates/4zqk.cif`, built with gemmi 0.7.5 from `downloads/4zqk/4zqk.cif`:
**author chain A only, 115 residues, 874 heavy atoms, sequence byte-identical to the PD-L1
target, `label_asym_id` = {A} only.** PD-1 (chain B) is absent, per the standing constraint that
it must never be reused. It passes ColabFold's own `validate_and_fix_mmcif()`.

Independent hhsearch control, run locally against the `pdb70` that ColabFold's own
`mk_hhsearch_db()` builds from that template dir:

| query | Prob | E-value | columns aligned | span |
|---|---|---|---|---|
| **target PD-L1** | **100.0** | 2.5e-87 | **115 / 115** | 1-115 -> 1-115 |
| binder, `50_70_nohot_166` | 0.1 | 0.48 | 8 | 53-60 -> 32-39 |
| binder, `50_70_nohot_41` | 0.1 | 0.51 | 9 | 18-26 -> 75-83 |
| binder, `71_95_nohot_50` | 0.3 | 0.22 | 10 | 62-71 -> 16-25 |
| binder, `96_120_nohot_150` | 0.1 | 0.74 | 9 | 65-73 -> 24-32 |
| binder, `96_120_nohot_36` | — | — | **0 hits** | — |

The target self-hits perfectly. The binders get **0.1-0.3 % probability junk over 8-10 of their
50-120 residues**. So the mechanism is sound — a template DB containing only PD-L1 cannot template
a de novo binder — but it is **not exactly zero**, and AF2's `HhsearchHitFeaturizer` has no
probability cutoff, so 8-10 binder residues could in principle pick up template coordinates.
That residual has **not** been measured yet, because the run that would have measured it is the
one I cancelled. It must be settled before any 8C self-consistency RMSD is trusted.

### Tooling installed for this (no change to the user's colabfold env)
`--custom-template-path` needs `hhsearch` and `kalign`, and **neither existed anywhere** on the
cluster (not in the env, not on PATH, no module). Installed into the project tree, leaving
`envs/colabfold` untouched:
| tool | version | path | provenance |
|---|---|---|---|
| HHsearch | **3.3.0** (static AVX2) | `tools/hhsuite/bin/hhsearch` | hh-suite v3.3.0 release tarball, sha256 `dade5d20…` |
| Kalign | **3.4.0** | `tools/kalign/bin/kalign` | source tag v3.4.0, sha256 `67d1a562…`, built with gcc 8.5.0 + cmake |

Kalign 3.4.0 accepts AlphaFold's exact CLI (`-i in.fasta -o out.a3m -format fasta`), verified on a
two-sequence test. Use needs
`PATH=tools/hhsuite/bin:tools/kalign/bin:$PATH` and `LD_LIBRARY_PATH=tools/kalign/lib64`.

### Status
- 8A cost numbers stand (measured, no network involved).
- 8B **not launched**. The 1,524-design set and the 6.4 GPU-h estimate are unchanged.
- `runs/8b_verify_template/` holds the partial output of the cancelled job, including the
  server-returned `uniref.a3m`. Retained as evidence of what was disclosed; **do not reuse it**.

---

## PHASE 8B PRE-CHECK, attempt 2 — the A3M fix works, and the binder WAS contaminated (2026-12-01)

**8B still NOT launched.** The residual I flagged is now settled with a measurement, and the
answer is the bad one: with the method as specified, **AF2 picks up 8-10 residues of template
on the binder chain.** A fix is built and verified at the feature level, but it changes the
method, so it is recorded here for your decision rather than launched.

### 1. The A3M-input fix works — no network, confirmed twice
`.a3m` input makes `a3m_lines` non-None, so the leaking `if a3m_lines is None: run_mmseqs2(...)`
branch in the template block is unreachable. Verified by colabfold's own parser:
```
queries 5  is_complex True
a3m_lines is None: False   <-- must be False to avoid the server
```
No MMseqs2 progress bar and no returned `uniref.a3m` in any run since. `--host-url
http://127.0.0.1:1` is passed as the loud-failure safeguard.

**The A3M format, read from the source, not invented.** `unserialize_msa` derives the chains by
slicing **line index 2** by the header's lengths, and a row spanning both chains needs a
tab-joined header. My first hand-rolled 3-line file crashed with
`IndexError: list index out of range` at `header_no_faster_split[j]`. Canonical layout:
```
#115,70	1,1
>101	102
<target><binder>        <- concatenated, paired row
>101
<target>----------      <- unpaired, chain 1
>102
-------<binder>         <- unpaired, chain 2
```
All 5 round-trip through `unserialize_msa` with chains recovered exactly, cardinality `[1,1]`.
Written by `work/8b/make_pickles.py`'s sibling generator; files in `work/8b/a3m_verify/`.

### 2. FAILURE then fix: the template was silently inert, and it carried PD-1's sequence
First feature dump returned `domain ['none']`, mask sum 0, for **both** chains — the template
was not applied at all. Cause, from AF2's own log:
```
Skipped invalid hit 4zqk_A, error: None, warning: feature extracting errors:
No chains in PDB: 4zqk_A, mmCIF parsing errors: 'No protein chains found in this file.'
```
`alphafold/data/mmcif_parsing.py:_get_protein_chains` requires
`'peptide' in _chem_comp.type`; **gemmi had written `_chem_comp.type` as `.` for all 20
residues**. ColabFold's own `validate_and_fix_mmcif()` passed the file anyway — it checks only
that the fields exist, not their values. Two validators, only one of which catches this.

**Worse, found while fixing it: PD-1's sequence was still in the template.** Entity 2's
`_entity_poly.pdbx_seq_one_letter_code` held `NPPTFSPALLVVTEGDNATFTCSFSNTSESF...` = PD-1.
No PD-1 *coordinates* (atom_site was chain A only, 874 atoms) and AF2 could not have used it
(`_struct_asym` maps no chain to entity 2), but it was present, against the standing rule.
**My earlier "PD-1 absent" check was a false negative** — I grepped a segment starting
`LDSPDRPWNPPTFSPALL...`, further upstream than the file's copy begins.

Template rebuilt by hand-writing the mmCIF (`_entry`, `_chem_comp` with real
`L-peptide linking` types, `_entity`, `_entity_poly`, `_entity_poly_seq`, `_struct_asym`,
`_atom_site`) so nothing from the source file survives. 115 residues, 874 atoms, one entity,
one chain. Both parsers accept it:
```
validate_and_fix_mmcif: PASSED
alphafold mmcif_parsing: errors {}  chains ['A']  chain A: 115 res, starts AFTVTVPKDLYVVEYGSNMT
```
PD-1 segment `NPPTFSPALL`: **0 occurrences**.

### 3. THE RESIDUAL, SETTLED: the binder IS templated. 8-10 residues, 4 of 5 designs.
With the working template and the method as specified (`--templates --custom-template-path`):

| design | TARGET tmpl res | mask sum | BINDER tmpl res | mask sum | binder domain |
|---|---|---|---|---|---|
| `50_70_nohot_41` | 115/115 | 874 | **9** | 61 | `4zqk_A` |
| `50_70_nohot_166` | 115/115 | 874 | **8** | 61 | `4zqk_A` |
| `71_95_nohot_50` | 115/115 | 874 | **10** | 76 | `4zqk_A` |
| `96_120_nohot_36` | 115/115 | 874 | 0 | 0 | `none` |
| `96_120_nohot_150` | 115/115 | 874 | **9** | 69 | `4zqk_A` |

The target is templated perfectly (115/115, all 874 atoms). But the binder is templated on
**4 of 5**, at exactly the 8-10 residues the local hhsearch control predicted (Prob 0.1-0.3).
`HhsearchHitFeaturizer` has no probability cutoff, so junk hits become real coordinates.
Root cause, `batch.py:get_msa_and_templates`: `template_paths[index] = custom_template_path`
for **every** index. There is no per-chain template flag in ColabFold 1.5.5.

**So the 8C self-consistency RMSD would have been contaminated, exactly as feared** — and it is
the one design (`96_120_nohot_36`, 0 hits) that shows it is luck, not safety.

### 4. Fix built and verified at the feature level — but it is a METHOD CHANGE
`batch.py:1444-1448` loads a precomputed `{jobname}.pickle` of
`(unpaired_msa, paired_msa, query_seqs_unique, cardinality, template_features)` and then skips
`get_msa_and_templates` entirely. This is ColabFold's own caching path (the `num_models=0`
feature), not a patch to the repo. `work/8b/make_pickles.py` writes one per design with
**target = real `4zqk_A` template, binder = explicit `mk_mock_template`**, asserting the binder
mask is zero before writing:
```
TARGET  115 tmpl res  mask 874  ['4zqk_A']        (all 5)
BINDER    0 tmpl res  mask   0  ['none']          (all 5)
wrote 5 pickles; binder mask asserted == 0 for every design
```
Side benefit: nothing is computed at run time, so a network call is impossible by construction.

**Why I stopped here.** This swaps the specified `--custom-template-path` route for a
precomputed-features route. It is a documented ColabFold mechanism and it provably removes the
contamination, but it is not what you asked for, and the rule is that a deviation is reported,
not taken. The GPU verification (target pLDDT in the 90s, target RMSD < 1 A) has **not** been
run, so the two acceptance numbers you set are still unmeasured.

### Files
`work/8b/a3m_verify/*.a3m` (5, round-trip verified), `work/8b/make_pickles.py`,
`work/8b/pickles/*.pickle` (5), `work/8b/templates/4zqk.cif` (hand-built, PD-1-free),
`work/8b/hhctl/` (local hhsearch control), `logs/8b/featdump.log`.
8A cost numbers and the 1,524-design set are unchanged.

### 5. VERIFICATION PASSED on both criteria — job 20036328, A100 g014, 7:12
Run through the precomputed-features route, with `--templates` / `--custom-template-path`
**deliberately omitted** so no hhsearch and no network call is reachable at run time, and so a
missed pickle would fail loudly (target pLDDT would collapse to ~35 as in 8A) rather than
silently succeed with no template.

Safeguards, checked before trusting anything:
- **no MMseqs2 progress bar** and no `api.colabfold.com` reference in `.out` or `.err`
- **0** `uniref.a3m` files anywhere in the output
- `Loaded .../<jobname>.pickle` x **5** — it used my features, not computed ones

| design | binder L | tgt pLDDT | bnd pLDDT | tgt RMSD to crystal | ipTM |
|---|---|---|---|---|---|
| `50_70_nohot_166` | 70 | 94.14 | 94.03 | **0.390 A** | 0.860 |
| `50_70_nohot_41` | 50 | 95.95 | 96.59 | **0.351 A** | 0.900 |
| `71_95_nohot_50` | 85 | 94.22 | 96.48 | **0.475 A** | 0.870 |
| `96_120_nohot_150` | 120 | 95.84 | 96.74 | **0.488 A** | 0.900 |
| `96_120_nohot_36` | 100 | 95.52 | 97.33 | **0.383 A** | 0.900 |
| **mean** | | **95.14** | **96.23** | **0.417 A** | **0.886** |

| criterion | required | result |
|---|---|---|
| target pLDDT in the 90s | 90+ | **5/5**, 94.14-95.95 |
| target RMSD to crystal | < ~1 A | **5/5**, 0.351-0.488 A |

Against 8A (no template): target pLDDT **34.8 -> 95.14**, RMSD **13.37 -> 0.417 A**,
ipTM **0.126-0.179 -> 0.86-0.90**. The template fixes the target completely.

**A bug of mine, caught by the numbers being too uniform.** My first RMSD pass reported
14.373-14.398 A on all five — a spread of 0.025 A across five different complexes, which is
not what a real mis-fold looks like, and is incompatible with pLDDT 95 / ipTM 0.89. Cause: I
matched backbone atoms by `(residue_number, atom_name)`, but ColabFold renumbers output chains
**1-115** while my template CIF carries the crystal's auth numbering **18-132**. Only 392 of
460 atoms matched (98 residues = the 18-115 overlap), and every matched pair was offset by 17
residues. Fixed by matching on **positional index within the chain** (both are the same
115-residue sequence in order); all **460/460** backbone atoms now match. Same class of error
as the Phase 3 numbering trap and the 6D length-based chain bug.

### 6. 8B LAUNCHED — array job 20036575, 4 tasks x 381 designs
Target template computed **once** (identical 115-residue chain and identical single-sequence
a3m in all 1,524 designs), reused everywhere; binder mask asserted 0 for all 1,524 at build
time. Inputs: `work/8b/a3m_8b/` (1,524), `work/8b/pickles_8b/` (1,524, 32 MB),
sharded into `work/8b/shards/{0..3}`.

**Sharded by total length**, not randomly, so each task spans few JIT length buckets:
shard 0 = 165-178, shard 1 = 178-195, shard 2 = 195-214, shard 3 = 215-235 residues.
This matters because 8A measured the JIT compile at ~50 s per new length versus 2-4 s per
model prediction, so compile cost is driven by how many distinct lengths a task sees.

```bash
sbatch work/8b/run_8b.sbatch          # --array=0-3, --gres=gpu:A100:1, --time 03:00:00
# 5 models, 3 recycles, --sort-queries-by length, --host-url http://127.0.0.1:1
```
Expected ~6.5 GPU-hours total (8A measured 14.6 s/design marginal + compile per bucket),
inside the 10 GPU-h budget. The 1,382 passing children are held for a separate submission, as
instructed, since together they exceed the budget.

Check with:
```bash
sacct -j 20036575 --format=JobID%16,State%12,Elapsed,ExitCode
ls runs/8b/shard*/ | grep -c unrelaxed_rank_001      # expect 1524 when complete
grep -lE "SUBMIT|COMPLETE:" logs/8b/8b_*.out         # must stay EMPTY (no network)
```

### Files added
`work/8b/extract_seqs.py`, `build_8b_inputs.py`, `make_pickles.py`, `run_verify2.sbatch`,
`run_8b.sbatch`, `seqs8b.json`, `verify2_results.json`, `a3m_8b/`, `pickles_8b/`, `shards/`;
`runs/8b_verify2/` (25 PDBs + scores), `logs/8b/verify2_20036328.{out,err}`, `gpu_verify2.csv`.

### 7. COST OVERRUN — my 6.4 GPU-h estimate for 8B was wrong by ~2.2x
Measured from file mtimes (the logs are **block-buffered** on the shared filesystem and show
nothing, the same trap as 8A job B — a silent log is not evidence of a stall):

| shard | total length | measured | projected for 381 designs |
|---|---|---|---|
| 0 | 165-178 | 23.8 s/design | 2.51 GPU-h |
| 1 | 178-195 | 30.6 s/design | 3.23 GPU-h |
| 2 | 195-214 | 38.4 s/design | 4.06 GPU-h |
| 3 | 215-235 | not started | ~4.3 GPU-h (est.) |
| **total** | | | **~14.1 GPU-h** vs estimate **6.37**, ceiling **10** |

**Cause: my estimate came from a measurement on a dedicated node.** 8A measured 11.5-20.0 s
marginal per design with ONE job on the node. 8B runs 4 array tasks, and Slurm placed three of
them on the same node (g014) — each with its own A100, but sharing CPU and memory bandwidth.
Per-design cost rose ~1.9x at matched length (shard 0 is 23.8 s at L=165-178 against 8A's
~11.5 s at L=165). Lesson for any future estimate: a per-design cost measured on a dedicated
node does not transfer to a concurrent array.

**Second problem: `--time 03:00:00` is too short for shards 1-3.** `scontrol update
TimeLimit=06:00:00` succeeded on the **pending** task 3 but was **denied for running jobs**
(`Access/permission denied`), so shards 1 (3.2 h) and 2 (4.1 h) will likely hit the wall.

Resume is clean and prepared as `work/8b/resume_8b.sbatch`:
`keep_existing_results = not args.overwrite_existing_results` (`batch.py:2049`) and each
finished design writes `<jobname>.done.txt` (`batch.py:1650`), so a resume that **omits**
`--overwrite-existing-results` skips everything already done. **That flag must not be reused on
a resume** — it was correct on the first launch and would redo the whole shard here.

Not cancelled, because shard 3 holds the **longest** designs (binder 100-120, i.e. the whole
96-120 bin); dropping it would remove one length bin entirely and destroy the length comparison
that 8C exists to test.

---

## PHASE 8B/8C — AF2 extended to all 9,900, and 1 model not 5 (2026-12-01)

### dl_binder_design uses ONE model — checked in the code, not inferred
`af2_initial_guess/predict.py` on branch `main`:
```python
self.model_name = "model_1_ptm"     # Other models may be run but their weights ... downloaded
...
prediction_result = self.model_runner.apply(
    self.model_runner.params, jax.random.PRNGKey(0), feature_dict, initial_guess)
```
**One named model, one forward pass, no loop, and no `num_models`/`model_preset` anywhere.**
So the literature thresholds (pAE_interaction < 10, pLDDT > 80, RMSD < 1 A) were calibrated on
a **single** model, not a best-of-5 ranking. Switched the remaining run to `--num-models 1`.

Three more things that file settles:
- `-recycle` default **3** — the value I had already pinned, now for a sourced reason.
- Complexes: `residue_mask = [int(i) > feat_holder.binderlen ...]` with the comment
  `# For interfaces fix the target and predict the binder`. **The target is templated and the
  binder is not** — independent confirmation that the precomputed-pickle fix reproduces the
  literature setup, arrived at from a different direction.
- `pae_interaction_total = (pae_interaction1 + pae_interaction2) / 2` — the mean over **both**
  inter-chain blocks, which is exactly what `work/8c/af2_metrics.py` computes.
- Its score columns are `plddt_binder`, `plddt_target`, `plddt_total`, `pae_binder`,
  `pae_target`, `pae_interaction`, `binder_aligned_rmsd`, `target_aligned_rmsd`.

**Difference worth stating in the writeup:** dl_binder_design uses the AF2 **monomer** net
`model_1_ptm` **with an initial guess** (the design's own coordinates seed the pair
representation). I run AF2-**Multimer** v3 with the target templated and **no initial guess**,
so the binder is predicted from sequence alone. Mine is the harder test; the 1 A RMSD
threshold was calibrated on the easier one.

### model_1 is used for all 9,900, and it is NOT the same as best-of-5
The 1,524 of 8B ran with `--num-models 5`; all five per-model outputs are saved, so model_1 is
recoverable for those. Checked on 20 designs: **model_1 is present 20/20**, and it is ranked
`rank_001` in only **6 of 20** (ranks 1/2/3/4/5 = 6/1/2/4/7). So analysing model_1 everywhere is
a real methodological choice, not a relabelling — and the 1,524 give a **free model_1 vs
best-of-5 sensitivity check** that the other 8,376 cannot.

### Real cost, measured, not extrapolated
Cost model fit on 8B shards 0-2 from file mtimes (**the logs are block-buffered and empty** —
same trap as 8A job B): `s/design = 0.4421 x total_length - 51.97`, 5 models.

| bin | n remaining | mean total L | s/design | GPU-h |
|---|---|---|---|---|
| 50-70 | 2732 | 174.9 | 25.4 | 19.2 |
| 71-95 | 2808 | 197.9 | 35.5 | 27.7 |
| 96-120 | 2836 | 222.8 | 46.6 | 36.7 |
| **total** | **8376** | 198.8 | 35.9 | **83.6** |

**So the real number was ~84 GPU-h at 5 models, not the ~35 h expected** — that 35 was my own
6.37 h estimate scaled up, and that estimate was itself ~2x optimistic because 8A measured a
single job on a **dedicated** node while 8B runs 3 tasks per node. At `--num-models 1` the
expected cost is roughly a fifth of the per-model work, so ~17-25 GPU-h; unmeasured, and it
does not matter because `--time` now carries 2-4x margin.

### Launch — array job 20036814, 12 tasks x 698 designs
`work/8c/a3m_rest/` + `work/8c/pickles_rest/` (8,376 each, 577 MB), target template computed
**once** and reused, binder mask asserted 0 for all 8,376. Sharded by **total length** into 12,
each spanning only ~6 residues (165-170, 170-175, ... 229-235), so each task sees very few JIT
length buckets.

```bash
sbatch work/8c/run_rest.sbatch      # --array=0-11 --gres=gpu:A100:1 --time=06:00:00 --requeue
# --num-models 1 --num-recycle 3 --model-type alphafold2_multimer_v3
# --host-url http://127.0.0.1:1, and NO --overwrite-existing-results (so it resumes)
```

**`--time` is 6 h, NOT the 2-day partition limit, and deliberately so.** There is a maintenance
reservation **`Dec_Maint`, 2026-12-02 08:00 -> 12-03 08:00, covering every GPU node**
(`g001-g041`). A 24 h request is unschedulable before it: the first submission (20036813) sat
at `ReqNodeNotAvail, Reserved for maintenance` and would have idled until Dec 3, wasting the
~17.5 h of GPU time available now. 6 h starts immediately (`PENDING (Priority)`) and carries
2-4x margin on the expected ~1.5-3 h per shard. **Nothing is lost to a kill either way**,
because the run resumes: `keep_existing_results = not --overwrite-existing-results`
(`batch.py:2049`) and each finished design writes `<jobname>.done.txt` (`batch.py:1650`).

### Auto-resume for 8B shards 1-2
`scontrol update TimeLimit` is **denied for running jobs** (allowed for pending ones — shard 3
got 6 h), so 8B shards 1 (3.2 h projected) and 2 (4.1 h) will likely hit their 3 h wall.
`work/8b/auto_resume.sh` runs detached: waits for the array to leave the queue, counts
`.done.txt` per shard, and resubmits `resume_8b.sbatch` for any incomplete shard with a 6 h
limit. **`--overwrite-existing-results` must never be reused on a resume** — correct on the
first launch, it would redo the whole shard here.

### Change of headline unit: folds first, designs second
All **9,900** binder chains now extracted to `work/7c/chains_pdb/` (was 3,833 — only the
passes), so folds can be counted at the *generated* stage too, not just at the passes.
Funnel stages to report, fold count first at each: generated -> AF3 pass -> AF2 pass -> both
pass, clustered exactly as 7C (the repo's own `diversity_foldseek`, `easy-cluster
--alignment-type 1 --cov-mode 0 --min-seq-id 0.0 --tmscore-threshold 0.5`). The length x
guidance test is then rerun on **both-pass folds** over the full 9,900.

### THE PENDING WAS A PARTITION MISTAKE, NOT A BUSY CLUSTER (2026-12-01 15:1x)
Everything sat `PENDING` because I had pinned `--partition=gpu`, which is **12 nodes**
(`g012-g014,g017,g027,g032-g035,g038-g040`). The cluster had **19 free A100s at that moment**
and none of them were in it:

| node | type | cfg | alloc | **free** |
|---|---|---|---|---|
| g008 | A100 | 9 | 0 | **9** |
| g016 | A100 | 4 | 0 | **4** |
| g015 | A100 | 4 | 1 | **3** |
| g005 | A100 | 4 | 2 | **2** |
| g002 | A100 | 4 | 3 | **1** |

(plus H100 3, H200 2, V100 7, L40S 1, and 28 free `1g.10gb` MIG slices on g003 — a MIG slice
would actually fit, since AF2 here peaks at 2.6 GB, but full A100s were plentiful so they were
not used.)

**Note on how to read free GPUs here: there is no `GresUsed` field on these nodes.** `scontrol
show node` exposes `Gres=gpu:A100:4(S:0-1)` for the total and the count only in
`AllocTRES=...,gres/gpu=4`. Parsing `Gres` alone reports every node as fully free — my first
pass claimed "63 free A100s" while g014 was running three of my own jobs. Use
`CfgTRES gres/gpu` minus `AllocTRES gres/gpu`.

`gpu_requeue` is a **superset**: 41 nodes, `MaxTime=2-00:00:00`, `AllowAccounts=ALL`,
**`PreemptMode=REQUEUE`**. Preemption is harmless for this workload precisely because the run
is already resumable (`.done.txt` + no `--overwrite-existing-results`) and `--requeue` is set,
so a preempted task restarts and skips everything finished.

```bash
scontrol update jobid=20036575_3 Partition=gpu_requeue     # worked: pending jobs are editable
sed -i 's/--partition=gpu$/--partition=gpu_requeue/' work/8c/run_rest.sbatch
sbatch work/8c/run_rest.sbatch                             # -> 20038100
```
Result: **all 12 tasks RUNNING within 17 s**, on g002/g005/g008/g015/g016, and 8B shard 3
started at the same moment on g005. `work/8b/resume_8b.sbatch` was switched to the same
partition so the auto-resume does not pend either.

| job | what | state |
|---|---|---|
| 20036575_0,1,2 | 8B shards 0-2, 5 models | RUNNING on g014, 3 h limit, 1-2 will need resume |
| 20036575_3 | 8B shard 3, 5 models | RUNNING on g005 (gpu_requeue), 6 h |
| **20038100_[0-11]** | **8C, the remaining 8,376, 1 model** | **all 12 RUNNING** |

---

## PHASE 8C-pre — AF3 filter switched to the BINDER-ONLY RMSD leg (2026-12-01)

**Decision recorded: the headline AF3 filter is now the repo's own `ppi` criterion as
reconstructed in 7C item 1.** CPU only; the 17 running AF2 jobs were not touched.
```
min_ipae_coi                          <= 1.5
ptm_coi                               >= 80
target-aligned BINDER-ONLY bb RMSD    <= 2.5     <- was whole-complex
```

### The set: 2,778, and it is a strict SUBSET of the old 3,019
Reproduced 7C's number exactly from `designs_long.csv` (`af3_min_ipae_coi`, `af3_ptm_coi`) +
`work/7c/binder_rmsd.csv` (`binder_only_bb_rmsd`):

| | count |
|---|---|
| NEW (binder-only leg) | **2778** |
| OLD (whole-complex leg) | 3019 |
| overlap | **2778** |
| new-only | **0** |
| old-only | 241 |

So the stricter leg removes 241 and admits nothing — the new pass set is nested inside the old,
which is the cleanest possible relationship between the two tiers.
Per cell the loss is 16-58 designs, heaviest in `71_95_spread` (-58).

### UNIQUE FOLDS — pooled 255, against 259 for the 3,019
`diversity_foldseek`, TM 0.5, `--alignment-type 1 --cov-mode 0 --min-seq-id 0.0`, identical to 7C.

| | 7C (3,019) | now (2,778) |
|---|---|---|
| **pooled distinct folds** | **259** | **255** |
| designs per fold | 11.7 | 10.9 |
| largest cluster | 216 | 237 |
| folds covering 50 % of passes | 21 | **20** |
| singletons | 77 | 76 |

**Dropping 241 designs (8 %) cost 4 folds (1.5 %).** The 241 designs the stricter leg removes
were almost entirely redundant in fold space — exactly what you would hope a real criterion
would discard.

### Unique folds per 1100 attempts, per cell

| | nohot | focused | spread |
|---|---|---|---|
| **50-70** | 36 | 50 | **70** |
| **71-95** | 39 | 48 | **89** |
| **96-120** | 23 | 35 | **72** |

**`spread` is best in all three bins**, as in 7C. Per-cell vs 7C: mostly +-3 folds, with two
real drops (`50_70_nohot` 48->36, `96_120_focused` 45->35) and one rise (`71_95_spread` 83->89).

**A rise is not an error, and is worth knowing:** foldseek `easy-cluster` is a greedy
set-cover, not single-linkage, so removing members can *split* clusters and increase the count.
Fold counts are therefore not monotone under filtering, and two clusterings of nested sets are
not nested. This is a property of the method, not of the designs.

### Does the length x guidance picture change? NO — it gets WEAKER, same direction
Logistic LRT, additive (5 params) vs saturated (9 cell probabilities), df=4, folds out of 1100:

| outcome | G | p | verdict |
|---|---|---|---|
| 7C folds (whole-complex leg, 3,019) | 7.42 | 0.115 | no interaction |
| **now, folds (binder-only leg, 2,778)** | **3.665** | **0.453** | **no interaction** |

Inversion tested directly (2x2 log-OR difference, Haldane):

| contrast | logOR 50-70 | logOR 71-95 | diff | z | p | sign flip? |
|---|---|---|---|---|---|---|
| spread vs nohot | **+0.691** | **+0.866** | +0.175 | +0.61 | 0.54 | **no** |
| spread vs focused | **+0.353** | **+0.652** | +0.300 | +1.14 | 0.256 | **no** |
| spread vs nohot (50-70 vs 96-120) | +0.691 | **+1.173** | +0.482 | +1.51 | 0.13 | no |
| spread vs focused (50-70 vs 96-120) | +0.353 | **+0.749** | +0.397 | +1.40 | 0.16 | no |

**Every log-OR is positive, nothing flips sign, and no contrast is significant.** So the 7C
conclusion survives the stricter leg intact and is if anything cleaner: on folds there is no
length x guidance interaction (p=0.45 now vs 0.115 in 7C), and `spread` simply wins everywhere.
The magnitude trend (spread's advantage growing with length) is still visible in the log-ORs
(+0.69 -> +0.87 -> +1.17 vs nohot) but is **not significant** at these counts.

### Folds by guidance, from the pooled (global) clustering
| guidance | distinct folds | private to it |
|---|---|---|
| `nohot` | 147 | 12 |
| `focused` | 155 | 12 |
| **`spread`** | **214** | **73** |

Unchanged in substance from 7C (154/167/215 with 14/14/67 private): **`spread` explores
substantially more fold space and is the only setting with a large private set.**
Folds by length bin: 50-70 = 137, 71-95 = 145, 96-120 = 106.

Caveat carried forward from 7C: cluster counts are not independent Bernoulli trials, so the
LRT and z p-values here are approximate and likely anti-conservative. The direction (all
log-ORs positive, no sign flip) does not depend on them.

### Files
`work/8c/set_ppi2778.json`, `clu_ppi2778.json`, `clusters_ppi2778.json`, `fold_stats.py`,
`logs/8c/cluster_ppi2778.log`.

### Side finding: `diversity_foldseek` FAILS at 9,900 structures
The generated-stage clustering (all 9,900 binders, for the folds-first funnel) died with
`RuntimeError: Foldseek output mismatch: missing=['1','10','100',...]` — the repo's wrapper
found far fewer entries in foldseek's output than it put in. It works at 2,778 and at 3,019.
Not diagnosed yet; the generated-stage fold count is therefore still missing, and will need
either chunked clustering or a direct foldseek call instead of the repo wrapper.

---

## PHASE 8D — EPITOPE DISCOVERY SCORE (2026-12-01). CPU only; AF2 jobs untouched.

**This is a RELEVANCE measure, not a quality filter, and it is NOT a leg of the main filter.**

### Definition
For each design: of the Phase 3 epitope **minus the hotspot residues that cell was given**,
what fraction does the binder contact in the **AF3 predicted (refolded) complex**?

- Epitope = the **22** PD-L1 residues within 5.0 A (heavy atom) of PD-1 in 4ZQK
  (auth 18,19,20,23,26,54,56,58,63,66,76,113,115,117,119,120,121,122,123,124,125,126).
- **Cutoff 5.0 A, heavy atoms, minimum over atom pairs.** Chosen because it is the *same*
  criterion that defined the 22-residue epitope in Phase 3 — numerator and denominator then
  rest on one definition. Any other cutoff would score designs against an epitope list built
  with a different rule.
- Scored on the **refolded** structure (`*_af3_ppi_refolded.cif`), i.e. what AF3 predicts the
  complex to be, not the generated model. Verified the refolded target chain is res_id
  **1-115**, so Phase 3's `auth = out + 17` mapping holds.
- Target chain identified by **sequence** (the 6D length bug). 9,900/9,900 parsed, 0 failures.

Denominators: **nohot 22, focused 19 (minus 39/98/106), spread 15 (minus 3/9/37/59/96/98/107)**.
All 3 focused and all 7 spread hotspots lie inside the 22, so the subtraction is exact.

### ALL 9,900 DESIGNS
| cell | n | denom | mean | median | mean residues | >=0.7 | % |
|---|---|---|---|---|---|---|---|
| `50_70_nohot` | 1100 | 22 | 0.619 | 0.636 | 13.62 | 187 | 17.0 % |
| `50_70_focused` | 1100 | 19 | 0.589 | 0.579 | 11.19 | 91 | 8.3 % |
| `50_70_spread` | 1100 | 15 | **0.779** | 0.800 | 11.69 | 852 | **77.5 %** |
| `71_95_nohot` | 1100 | 22 | 0.606 | 0.636 | 13.34 | 175 | 15.9 % |
| `71_95_focused` | 1100 | 19 | 0.581 | 0.579 | 11.05 | 104 | 9.5 % |
| `71_95_spread` | 1100 | 15 | **0.758** | 0.800 | 11.36 | 804 | **73.1 %** |
| `96_120_nohot` | 1100 | 22 | 0.610 | 0.636 | 13.43 | 231 | 21.0 % |
| `96_120_focused` | 1100 | 19 | 0.583 | 0.579 | 11.08 | 132 | 12.0 % |
| `96_120_spread` | 1100 | 15 | **0.735** | 0.733 | 11.03 | 691 | **62.8 %** |

### RESTRICTED TO THE 2,778 AF3 PASSES (binder-only RMSD leg)
| cell | n | denom | mean | median | mean residues | >=0.7 | % |
|---|---|---|---|---|---|---|---|
| `50_70_nohot` | 356 | 22 | 0.650 | 0.636 | 14.29 | 73 | 20.5 % |
| `50_70_focused` | 471 | 19 | 0.606 | 0.632 | 11.52 | 42 | 8.9 % |
| `50_70_spread` | 293 | 15 | **0.836** | 0.867 | 12.55 | 271 | **92.5 %** |
| `71_95_nohot` | 247 | 22 | 0.651 | 0.636 | 14.31 | 57 | 23.1 % |
| `71_95_focused` | 341 | 19 | 0.613 | 0.632 | 11.64 | 43 | 12.6 % |
| `71_95_spread` | 416 | 15 | **0.823** | 0.800 | 12.34 | 382 | **91.8 %** |
| `96_120_nohot` | 144 | 22 | 0.666 | 0.682 | 14.65 | 50 | 34.7 % |
| `96_120_focused` | 198 | 19 | 0.628 | 0.632 | 11.94 | 36 | 18.2 % |
| `96_120_spread` | 312 | 15 | **0.815** | 0.800 | 12.23 | 266 | **85.3 %** |

**Passing designs discover more epitope than the full population in every one of the nine
cells** (+0.03 to +0.08 mean). The relevance measure and the quality filter agree in direction,
which is reassuring given they share no inputs beyond the structure.

### DENOMINATORS DIFFER (22 / 19 / 15) -- CROSS-GUIDANCE COMPARISON IS NOT VALID
Only compare **within** a guidance setting. Stated plainly because the numbers invite exactly
the wrong reading, and here is the concrete proof that the wrong reading is wrong:

| | mean FRACTION | mean RESIDUES contacted |
|---|---|---|
| `50_70_nohot` | 0.619 (of 22) | **13.62** |
| `50_70_spread` | **0.779** (of 15) | 11.69 |

**`spread` scores the higher fraction while contacting ~2 FEWER non-hotspot epitope residues
than `nohot`.** The fraction ranks them one way and the absolute count ranks them the other,
purely because spread is asked about 15 residues and nohot about 22. So "spread discovers 78 %
of the epitope" and "nohot discovers 62 %" are not commensurable claims.

Worth knowing, because it is *not* the explanation: the `>=0.7` bar lands at almost the same
effective fraction in all three settings, since numerators are integers --
nohot `>=16/22 = 0.727`, focused `>=14/19 = 0.737`, spread `>=11/15 = 0.733`. So the large
`>=0.7` differences are not a quantisation artifact; they come from the denominator being an
easier ask (11 residues vs 16), which is the same issue stated in counts.

### Within-guidance across length — the only valid direction
| guidance | denom | 50-70 | 71-95 | 96-120 | trend |
|---|---|---|---|---|---|
| `nohot` | 22 | 0.619 | 0.606 | 0.610 | flat |
| `focused` | 19 | 0.589 | 0.581 | 0.583 | flat |
| `spread` | 15 | 0.779 | 0.758 | 0.735 | **declines with length** |
| `nohot` (passes) | 22 | 0.650 | 0.651 | 0.666 | flat/slightly up |
| `focused` (passes) | 19 | 0.606 | 0.613 | 0.628 | flat/slightly up |
| `spread` (passes) | 15 | 0.836 | 0.823 | 0.815 | declines slightly |

So within `spread`, longer binders discover *less* of the remaining epitope (0.779 -> 0.735
over all designs), even though longer binders have more chain to reach with. Within `nohot` and
`focused` length makes no difference at all. Among passes the decline nearly vanishes
(0.836 -> 0.815), so it is mostly carried by the designs that fail the quality filter.

### Files
`work/8d/epitope_worker.py`, `work/8d/epitope_discovery.csv` (9,900 rows),
`work/8d/epitope_summary.json`, `logs/8d_epitope.log`.

### 8D-b — the 2,778 passes ranked by epitope residue COUNT (2026-12-01)
Counts, not fractions. Ranked on `n_discovered` (non-hotspot epitope residues contacted),
descending; ties broken by the count out of all 22, then `design_id`, so the order is
deterministic. Full ranking in `work/8d/ranked_epitope_counts.csv`; top 50 in `top50_epitope.json`.

**Top of the ranking:** 19 non-hotspot residues is the maximum achieved (4 designs:
`71_95_nohot_201_job0`, `96_120_nohot_33_job3`, `96_120_nohot_42_job1`, `96_120_nohot_77_job1`),
then 20 designs at 18, then 17 at the top-50 cutoff. Binder lengths 50-119.

| top-50 property | value |
|---|---|
| **distinct folds** | **35 of 50** (1.4 designs/fold) |
| fold sizes | 5, 4, 3, then 2x6, then 26 singletons |
| cells | `50_70_nohot` 26, `71_95_nohot` 11, `96_120_nohot` 11, `96_120_focused` 2 |
| guidance | **nohot 48, focused 2, spread 0** |
| non-hotspot count range | 17-19 |

**The top 50 is 48/50 `nohot` for a STRUCTURAL reason, not a biological one.** Max attainable
count is the cell's denominator: nohot **22**, focused **19**, spread **15**. The top-50 cutoff
was 17, so **`spread` cannot enter the top 50 at all** -- its ceiling is 15 -- and `focused`
can only enter via its top three possible values. Ranking by raw count therefore *orders the
guidance settings by how many residues they were left to find*, which is the same denominator
problem as the fraction, running the other way. Within `nohot` the ranking is meaningful;
across guidance it is not.

**35 folds in 50 designs is a much better ratio than the campaign at large** (10.9 designs per
fold over the 2,778, 1.4 here), i.e. the best epitope-coverers are not one fold found 50 times.
Cluster ids are from the existing pooled 2,778 clustering, not a new foldseek run.

### Distribution of the count, per cell (the spread, not just the mean)
`den` = maximum attainable for that cell.

| cell | n | den | min | p25 | med | p75 | max | mean | sd |
|---|---|---|---|---|---|---|---|---|---|
| `50_70_nohot` | 356 | 22 | 0 | 13 | 14 | 15 | 18 | 14.29 | 1.93 |
| `71_95_nohot` | 247 | 22 | 0 | 13 | 14 | 15 | **19** | 14.31 | 1.98 |
| `96_120_nohot` | 144 | 22 | 0 | 14 | 15 | 16 | **19** | 14.65 | 2.36 |
| `50_70_focused` | 471 | 19 | 6 | 11 | 12 | 12 | 16 | 11.52 | 1.46 |
| `71_95_focused` | 341 | 19 | 6 | 11 | 12 | 13 | 15 | 11.64 | 1.60 |
| `96_120_focused` | 198 | 19 | 8 | 11 | 12 | 13 | **17** | 11.94 | 1.76 |
| `50_70_spread` | 293 | 15 | 9 | 12 | 13 | 13 | **15** | 12.55 | 1.29 |
| `71_95_spread` | 416 | 15 | 8 | 11 | 12 | 13 | **15** | 12.34 | 1.37 |
| `96_120_spread` | 312 | 15 | 7 | 11 | 12 | 13 | **15** | 12.23 | 1.54 |

Shape, from the full histograms (in the session log):
- **`nohot` is unimodal around 14-15 with a long LOW tail** and, notably, **6 designs at 0**
  (3 in `50_70_nohot`, 2 in `71_95_nohot`, 1 in `96_120_nohot`) -- designs that pass all three
  AF3 legs while touching **none** of the 22 native epitope residues. They bind somewhere else
  entirely. That is only possible in `nohot`, which was given no hotspots, and it is the
  clearest demonstration that the quality filter does not constrain *where* a binder binds.
- **`focused`** peaks at 11-12, never reaches its ceiling of 19 (max observed 17), and its
  distribution is the widest at the low end (6-8).
- **`spread`** is the tightest (sd 1.29-1.54) and **saturates**: 13-18 designs per cell hit the
  ceiling of 15/15, i.e. they contact every remaining epitope residue. No `nohot` or `focused`
  cell gets within 3 of its own ceiling.

So the three settings differ in *shape* as well as level: spread is squeezed against its
ceiling, nohot is centred mid-range with outliers in both directions including total misses,
focused sits lowest relative to what it could reach.

### Files
`work/8d/ranked_epitope_counts.csv` (all 2,778, ranked), `work/8d/top50_epitope.json`.

---

## PHASE 8B/8C AF2 RUN STATUS (2026-12-01 17:55)

### 8C — the 8,376 remaining designs: COMPLETE, 1 model, and clean
`20038100_[0-11]` all **`COMPLETED 0:0`**, per-task elapsed **1:10:16 – 1:48:48**, spread over
g002/g005/g008/g015/g016 (the `gpu_requeue` partition). Nothing preempted, nothing requeued.

| check | result |
|---|---|
| `.done.txt` | **8,376 / 8,376** |
| `rank_001` PDBs | 8,376 |
| **`model_1` PDBs** | **8,376** (the model the literature filter was calibrated on) |
| `scores_*model_1*.json` | 8,376 |
| **`Loaded <jobname>.pickle`** log lines | **8,376** — my precomputed features were used, never recomputed |
| MMseqs2 contact (`SUBMIT`/`COMPLETE:`/`api.colabfold`) in any log | **0 matches** |
| server-returned `uniref.a3m` anywhere in `runs/8b`, `runs/8c` | **0 files** |

**Nothing left the cluster.** The A3M-input + precomputed-pickle route held across 8,376 designs,
and the unroutable `--host-url http://127.0.0.1:1` was never exercised.

**Measured cost: 17.68 GPU-hours, 7.60 s/design** at `--num-models 1 --num-recycle 3`.
My cost model (fit on 8B shards 0–2) projected 83.6 GPU-h at 5 models, i.e. **~16.7 h expected at
1 model — so for once the estimate was right**, within 6 %. The earlier 2.2x overrun was specific
to 8B's 5-model runs sharing a node; 8C's 12 tasks were spread over 5 nodes.

### 8B — the 1,524-design 5-model set: 1,226/1,524, two shards timed out and were resumed
| shard | total L | designs | state | elapsed |
|---|---|---|---|---|
| 0 | 165–178 | **381 / 381** | `COMPLETED 0:0` | 2:56:25 |
| 1 | 178–195 | 341 / 381 | **`TIMEOUT`** at the 3 h wall | 3:00:24 |
| 2 | 195–214 | 294 / 381 | **`TIMEOUT`** at the 3 h wall | 3:00:24 |
| 3 | 215–235 | 217 / 381 | `RUNNING` on g005, 6 h limit | 2:28:10 |

Shards 1–2 hit the 3 h wall exactly as predicted (`scontrol update TimeLimit` is denied for
**running** jobs; only shard 3 got 6 h because it was still pending when I asked).

**FAILURE: `work/8b/auto_resume.sh` never fired.** It was launched as a detached background shell
from the previous Claude session and **died when that session ended** — `logs/8b/auto_resume.log`
is **0 bytes**, dated 14:16, and no resume job was ever submitted. Shards 1 and 2 therefore sat
finished-but-incomplete for ~1.5 h (16:21 → 17:52) doing nothing.
Second design flaw even had it survived: it waits for the **whole array** to leave the queue, and
shard 3 is still running, so it would not have fired until ~19:47 regardless.
**Lesson: a detached helper process is not durable infrastructure on this setup. Either submit a
Slurm job with `--dependency=afterany:<arrayjob>` or check by hand.**

Resubmitted by hand instead:
```bash
sbatch --array=1,2 work/8b/resume_8b.sbatch        # -> 20039248_[1,2]
```
Both **RUNNING on g002 within 20 s**. The resume log confirms it is skipping, not redoing:
```
g002.mgmt.hellbender
NVIDIA A100 80GB PCIe, 8.0
=== shard 1: 381 designs, 341 already done ===
```
`--overwrite-existing-results` is absent, so `keep_existing_results` is True and the 341/294
finished designs are skipped. 40 + 87 = **127 designs left** in 8B.

ETA: shard 3 at 41.0 s/design finishes ~**19:47** (2.47 h of its 6 h used); shards 1–2 have far
less to do. **8B complete tonight; 8C already done.**

### Totals
**9,900 / 9,900 AF2 predictions will exist, of which 9,900 have `model_1`** (8,376 from the
1-model run, 1,524 from the 5-model run where model_1 is one of the five saved). The 1,524 also
give the free **model_1 vs best-of-5** sensitivity check.

---

## PHASE 8C — AF2 filter, the 2x2, the folds-first funnel, and three exports (2026-12-01)

### THE FOLDSEEK "9,900 FAILURE" WAS MY BUG, NOT A SCALE LIMIT
8C-pre recorded `diversity_foldseek` failing with `RuntimeError: Foldseek output mismatch:
missing=['1','10','100',...]` at 9,900 structures while working at 2,778 and 3,019, and left it
"not diagnosed". **That diagnosis was wrong on the cause.** It reproduces at **200** structures,
so it was never about scale.

Reproduced with a direct foldseek call instead of the repo wrapper (which swallows the detail):
```
foldseek easy-cluster <200 staged files> ... --tmscore-threshold 0.5
exit 0   members in res_cluster.tsv: 80 / 200
Ignore 120 out of 80.
Database size: 80 type: Aminoacid
```
`createdb` ingested **80 of 200** and exited 0. The dropped files begin `data_structure` —
they are **mmCIF content carrying a `.pdb` filename**.

Cause, in my own code: `work/7c/extract_binder.py` writes with
```python
f = CIFFile(); set_structure(f, arr); f.write(dst)
```
which emits mmCIF whatever `dst` is called. The 3,833 files written during 7C went through a PDB
writer; the **6,067 added when the set was extended to all 9,900 reused this CIF writer with a
`.pdb` destination**. Audit of the directory: **6,067 mmCIF-content, 3,833 real PDB.**
`infer_pdb_file_type` in the repo wrapper then trusts the extension and stages them as `.pdb`.

**No earlier result is invalidated.** Every previous clustering (7C's 3,019 -> 259 folds and
485 per-cell; 8C-pre's 2,778 -> 255) drew only on the 3,833 real-PDB files, because those sets
are AF3 passes and the pass CIFs were the ones extracted in 7C. Confirmed empirically after the
fix: re-clustering the same 2,778 reproduces **255 pooled folds** and the same per-cell counts
(`71_95_spread` 89, `96_120_focused` 35, `71_95_nohot` 39).

Fixed in `work/export/fix_chains_pdb.py` (`PDBFile().set_structure(...)`), which also asserts the
first 5 bytes of each output are `ATOM`/`CRYST`/`HEADE`. All **9,900 force-rewritten** with the
one writer so no format difference can bias clustering; 0 failures. Verification: the 200-file
diagnostic now reports `members: 200 / 200`, `Database size: 200`.
**Pooled clustering of all 9,900 then succeeds for the first time: 561 distinct folds.**

Two lessons, both recurrences: (1) a tool that exits 0 while silently ingesting a third of its
input is the same failure mode as ColabFold's inert template and `validate_and_fix_mmcif`
passing a broken `_chem_comp.type`; (2) the repo wrapper's bare `except: return None` hid the
real message, so **diagnose foldseek by calling the binary directly**, as with the AF3 image on
the V100.

### The AF2 filter, and where the thresholds come from
Three legs, taken verbatim from **Watson et al. 2023, Nature 620:1089-1100, Extended Data
Fig. 8F**: *"AF2 pLDDT of the monomer > 80, AF2 interaction pAE < 10, AF2 r.m.s.d. monomer vs
design < 1 A."* `pae_interaction` is defined by **Bennett et al. 2023, Nat Commun 14:2625** as the
mean pAE over interchain residue pairs; `work/8c/af2_metrics.py` averages **both** inter-chain
blocks, matching `dl_binder_design`'s `pae_interaction_total = (pae_interaction1+pae_interaction2)/2`.
RMSDs are Ca (Bennett specifies Ca). Target chain identified by **sequence**, never length.

**model_1 for all 9,900**, matched on `_model_1_seed_` and never on rank, because
`af2_initial_guess/predict.py` pins `self.model_name = "model_1_ptm"` and does one forward pass —
so these thresholds were calibrated on one model, not a best-of-5 ranking. For the 8C run
(`--num-models 1`) model_1 is rank_001; for the 8B run (`--num-models 5`) it is any rank.

| leg | median | passes |
|---|---|---|
| binder pLDDT > 80 | 84.81 | 5,912 / 9,696 = 61.0 % |
| `pae_interaction` < 10 | 11.25 | 4,643 / 9,696 = 47.9 % |
| binder RMSD vs design < 1.0 A | 0.693 | 5,627 / 9,696 = 58.0 % |
| **all three** | | **3,804 / 9,696 = 39.2 %** |

`pae_interaction` is the binding leg, exactly as `min_ipae_coi` is for AF3.

### Extraction
`work/export/af2_extract.py` over 16 run dirs: **9,696 of 9,900 parsed, 0 failures**; the 204
missing are the still-running 8B shards (ids in `work/export/af2_missing.json`). Runtime 68 s.
Re-running the same command after 8B finishes refreshes all three exports.

### The 2x2, the fold funnel and the fold-level interaction test
Full numbers are in the READ-ME-FIRST block at the top of this file. Headlines:
- 2x2: both 1,931 · AF3-only 773 · AF2-only 1,873 · neither 5,119. Agreement 72.7 %,
  **kappa 0.397**, Fisher OR 6.83. AF2 is the more permissive scorer here.
- folds: generated **561**, AF3 pass **255**, AF2 pass **297**, both pass **177**.
- length x guidance on folds: **no interaction at any stage** (generated p=0.486, AF3 p=0.453,
  AF2 p=0.396, both p=0.360), all log-ORs positive, `spread` best in all three bins at every
  stage. The 6D inversion was a design-counting artifact, and that now survives a second scorer.

### Exports written (plain, no nested columns)
| path | bytes | rows | cols |
|---|---|---|---|
| `work/export/af2_metrics_all.csv` | 638,050 | 9,696 | 7 |
| `work/export/funnel_folds.csv` | 1,482 | 40 | 5 |
| `work/export/epitope_counts.csv` | 505,950 | 9,900 | 6 |

`epitope_counts.csv` leaves `af2_pass` **empty** for the 204 designs without AF2 yet — blank, not
0, so they cannot be miscounted as failures. `count_of_22` = `n_discovered + hotspots_contacted`
from `work/8d/epitope_discovery.csv`; max observed 22, as it must be.
`funnel_folds.csv` carries a `POOLED` row per stage alongside the nine cells; per-cell fold counts
sum across cells and so double-count folds shared between them, which is why the pooled row exists.

Intermediates: `work/export/_af2_raw.csv` (all 11 AF2 metrics), `_funnel_spec.json`,
`_funnel_clusters.json` (40 clusterings with full design->fold maps), `_2x2_overall.json`,
`_2x2_percell.json`, `set_af2_pass.json`, `set_both_pass.json`, `logs/export/funnel_cluster.log`.

---

## PHASE 9 PART 1 — fold counts for the refinement candidate sets (2026-12-01). CPU only.

Clustering: the repo's own `diversity_foldseek`, `easy-cluster --alignment-type 1 --cov-mode 0
--min-seq-id 0.0 --tmscore-threshold 0.5` — identical to 7C, 8C-pre and the 8C funnel.
Launched via `work/7c/cluster.py` with `FOLDSEEK_EXEC` set; log `logs/export/part1_cluster.log`,
all cluster maps in `work/export/_part1_clusters.json`.

### The extract was rerun first, and the counts DID change
8B shards 1 and 2 finished (the hand-submitted resume `20039248_[1,2]` worked); shard 3 is at
310/381 with ~71 designs left, ETA ~19:50. AF2 coverage **9,696 -> 9,829**.

| 2x2 cell | at 9,696 | now, 9,829 | delta |
|---|---|---|---|
| n scored | 9,696 | **9,829** | +133 |
| both pass | 1,931 | **1,970** | +39 |
| AF3 pass, AF2 fail | 773 | **787** | +14 |
| AF2 pass, AF3 fail | 1,873 | **1,895** | +22 |
| neither | 5,119 | **5,177** | +58 |

The remaining 71 are all in the 96-120 bin, so sets (c), (d) and (e) will move once more.
`af2_metrics_all.csv` and `epitope_counts.csv` are already refreshed to 9,829; the `af2_pass`
and `both_pass` rows of `funnel_folds.csv` are still the 9,696 snapshot and are labelled as such.

### (a) CONFIRMED: the 1,931 both-pass set gives exactly 177 folds
Re-clustered the identical 1,931 design ids from the 9,696 snapshot: **177 unique folds**,
reproducing the 8C number bit for bit. With the 39 designs added by the resume the set is now
**1,970 designs / 186 folds**.

### Folds per set
"Folds" = that set clustered **on its own**, which is what every other fold count in this
notebook means. Set sizes differ, so `designs/fold` is the comparable column.

| | set | designs | folds | designs/fold |
|---|---|---|---|---|
| a | both-pass (AF3 & AF2) | 1,970 | **186** | 10.59 |
| a' | both-pass, 1,931 snapshot (confirmation) | 1,931 | **177** | 10.91 |
| b | AF3 near-misses, recalibrated 7C set | 1,028 | **130** | 7.91 |
| c | AF3 pass, AF2 fail | 787 | **149** | **5.28** |
| d | AF2 pass, AF3 fail | 1,895 | **214** | 8.86 |
| e | c + d pooled (full disagreement) | 2,682 | **288** | 9.31 |

### Private vs shared — measured in ONE common frame, because separate clusterings are not comparable
Cluster ids from separate `easy-cluster` runs mean nothing to each other, and foldseek's greedy
set-cover makes counts non-monotone under filtering (8C-pre). So the private/shared split comes
from a **single clustering of the union of all five sets**, 5,115 distinct designs -> **358 folds**;
both-pass occupies **248** of them.

| | set | folds in frame | shared with both-pass | **private** | % private |
|---|---|---|---|---|---|
| a | both-pass | 248 | 248 | **0** | 0 % |
| b | AF3 near-miss 7C | 201 | 173 | **28** | 14 % |
| c | AF3 pass, AF2 fail | 212 | 169 | **43** | 20 % |
| d | AF2 pass, AF3 fail | 265 | 195 | **70** | 26 % |
| e | c + d pooled | 312 | 210 | **102** | 33 % |

Coverage the other way — how much of the 248 both-pass folds each set already contains:
near-miss **70 %**, (c) 68 %, (d) 79 %, (e) **85 %**.

### What these numbers say about where refinement is worth spending
- **(c) AF3 pass / AF2 fail is the most fold-dense set in the campaign: 5.28 designs per fold**,
  against 10.59 for both-pass. 787 designs carry 149 folds. Cheapest fold-per-design of anything
  here.
- **(d) contributes the most private fold space, 70 folds**, and (e) pooled contributes **102** —
  i.e. a third of the disagreement set's folds are backbones the both-pass shortlist does not
  contain at all. If the goal is fold diversity rather than confirmed quality, the disagreement
  set is where the new material is.
- **(b) the near-miss set is the most redundant with both-pass**: only 28 private folds from 1,028
  designs, and 70 % of its folds already appear among the passes. Refining near-misses mostly
  revisits fold space already held.
- Representative-per-fold refinement of (b)+(e) would be **130 + 288 = 418** parents instead of
  1,028 + 2,682 = 3,710 designs, a **8.9x** reduction in refinement cost.

### Overlaps worth knowing before Part 2
- **near-miss ∩ AF3 pass = 0** (as it must be: a near-miss fails exactly one AF3 leg), and
  **near-miss ∩ both-pass = 0**.
- **near-miss ∩ AF2 pass = 565**, i.e. 55 % of the AF3 near-misses already pass the AF2 filter
  outright. They are a large sub-population of set (d), not a disjoint group.
- 19 of the 1,028 near-misses have no AF2 score yet.
- `af3_pass_af2_fail ∩ af2_pass_af3_fail = 0`, as required.

**Leg mismatch to keep in view:** `near_misses_7c.csv` was built on the 7B-calibrated bands applied
to the **whole-complex** RMSD leg, whereas the headline AF3 filter is now the **binder-only** leg.
The set is used as specified and unchanged; none of the 1,028 is an AF3 pass under either leg, so
the mismatch does not contaminate the pass/near-miss boundary, but the band widths were calibrated
against a leg that is no longer the headline one.

### Files
`work/export/part1_{both_pass,near_miss_7c,af3_pass_af2_fail,af2_pass_af3_fail,disagreement_pooled}.json`,
`part1_fold_summary.json`, `_part1_spec.json`, `_part1_clusters.json`, `logs/export/part1_cluster.log`.
**Part 2 not started**, as instructed.

---

## PHASE 9 — THREE GPU JOBS SUBMITTED before the Dec 2 08:00 maintenance (2026-12-01 19:2x)

All three are submitted, `gpu_requeue`, A100-pinned, `--requeue`, and resumable.
`Dec_Maint` runs **2026-12-02 08:00 -> 12-03 08:00** over `g[001-041]`, so GPU work must land
tonight; the CPU fold counts were deferred to the maintenance window on instruction.

| job | what | id | tasks | state at 19:25 |
|---|---|---|---|---|
| 1 | AF2 on the **1,382 passing 7A children** | **20041091**`_[0-3]` | 4 x ~346 | 2 RUNNING on g008, 2 pending |
| 2 | AF3 **re-score control**: 1,028 near-misses x 6 seeds, no diffusion | **20041095/97/99/101/103/105**`_[0-3]` | 24 x ~257 | pending |
| 3 | noise + shortlist stability: 100 both-pass designs, **both** scorers, new seeds | **20041122** (AF2), **20041123** (AF3) | 1 + 1 | pending |

### JOB 1 — inputs built and the network safeguard is clean
`work/job1/extract_child_seqs.py`: all **1,382 passing children** resolved from
`runs/pd/{f03,f05,f07}/inference_samples/<child_id>/<child_id>_generated.cif`, 0 missing,
0 extraction failures, and **every child still carries the exact PD-L1 target sequence**
(asserted). Jobnames are `<run>__<child_id>` because a child_id is unique only within its f.
Binder lengths 50-120, total lengths 165-235 — the full campaign range.

Same route as the 8,376: `work/8b/build_8b_inputs.py` reused unchanged, target template computed
**once** (`domain ['4zqk_A'], templated 115/115 res, maskSum 874`) and reused, binder always
`mk_mock_template`. Independently re-verified after writing, by reloading every pickle:
```
files checked 1382   binder-mask violations: 0   (target maskSum 874, binder maskSum 0, domain 'none')
```
`hhsearch`/`kalign` must be on PATH for the builder (`tools/hhsuite/bin`, `tools/kalign/bin` +
`LD_LIBRARY_PATH=tools/kalign/lib64`) — it failed first with `FileNotFoundError: 'hhsearch'`.

Sharded by **total length** into 4 (165-180 / 180-194 / 194-212 / 212-235) so each task sees few
JIT buckets. `--num-models 1 --num-recycle 3 --host-url http://127.0.0.1:1`, no
`--overwrite-existing-results` so a requeue resumes.

**Network safeguard, checked while running:** no `SUBMIT`/`COMPLETE:`/`api.colabfold` in any
`logs/job1/*` file, **0** `uniref.a3m` anywhere under `runs/job1/`, and the unroutable host-url
present in the script. **Measured rate 7.6 s/design** (shard 0, 67 designs in 509 s) — identical
to 8C's 7.60, so ~44 min per shard, ~2.9 GPU-h total.

### JOB 2 — the control 7A omitted
1,028 near-miss CIFs **copied** (not moved) to `work/job2/stage` (17 MB), originals untouched.
Six independent `rfd4-evaluate` runs, seeds **70001-70006**, **no partial diffusion**, via
`scripts/launch_evaluate.sh` so the A100 pin and the AF3 daemon pre-spawn are inherited.
The seed override is the 7B one and it **resolves** (verified in `--cfg job`: `seed: 70001`
under `oracle_ppi`):
```
+metrics.refolding_oracles.oracle_ppi.seed=$S
```
Directives confirmed in the generated script: `--partition gpu_requeue`, `--gres=gpu:A100:1`,
`--array=0-3`, `--requeue`. 6,168 refolds at the 7B-measured 6.9 s/design = **~11.8 GPU-h**.

### JOB 3 — sample is deterministic and spans the full margin range
`work/job3/sample.py`. Margin = each leg's distance to its own threshold **as a fraction of that
threshold** (so the six legs are commensurable), then the **minimum over all six** = how close the
design is to failing anything. Stratified cell x margin-tertile = **27 strata**, 100 = 3x27 + 19,
evenly spaced within stratum **including both ends**. No RNG.
Sampled from the **1,931** both-pass set (the one that gave the 177 folds), not the newer 1,970.
Result: 9-12 per cell, 34 near / 34 mid / 32 far, margin range **0.0000-0.1625 = exactly the
population's own min and max**.
AF3 re-score seed **90001**; AF2 re-score `--random-seed 1` (the original run used ColabFold's
default 0, so this is an independent draw) on the **same pickles**, binder mask re-asserted 0 for
all 100.

### TWO SCHEDULING FINDINGS, both corrections of my own errors
**1. My free-GPU parse was wrong again, differently.** `scontrol show node g008` reads
`Gres=gpu:2g.20gb:1,gpu:1g.10gb:5,gpu:A100:3(S:0-1)` — my regex took the **first** gpu type, so
g008 (3 A100s) was filed as a MIG node and vanished from the A100 tally. A hardware probe landed
on g008 and reported `NVIDIA A100 80GB PCIe, 8.0`. Lesson on top of the earlier one: on these
nodes a single node can advertise **several** gpu types, so neither `Gres` alone nor the first
match is usable; and `CfgTRES gres/gpu` is a **sum over types**, so it cannot attribute free GPUs
to a type either. Corrected count at 19:22: **0 full A100s free**, 12 V100, 1 L40S, 28 MIG slices
— the pending really was contention, not a partition mistake this time.

**2. An over-generous `--time` is harmful near a maintenance reservation.** `Dec_Maint` stops new
jobs from starting (8C already hit `ReqNodeNotAvail, Reserved for maintenance`), so a job whose
limit reaches past 08:00 stops being schedulable early. Job 1 was submitted at `--time 08:00:00`
when its measured need is **44 min**. Pending tasks were re-sized (allowed while PENDING, denied
while RUNNING — the 8B lesson): Job 1 -> **2 h**, Job 2 -> **1 h 30**, Job 3 -> **1 h**. Those
limits keep every task schedulable until ~06:30 instead of ~00:00, with 2-3x margin on measured
rates.

A probe excluding every A100 and V100 node (to qualify H100/H200/L40S as "A100 or better") was
**cancelled while pending**: the free L40S g039 had 1 GPU free but **all 64 CPUs allocated**, and
1,840 jobs were running cluster-wide, so broadening the gres type would not have helped. The AF3
image is therefore still verified on A100 only.

---

## PHASE 9 PART 2 — refinement on the DISAGREEMENT folds (set e) launched (2026-12-01 19:35)

Approved scope: **set (e) only**. Near-miss folds skipped on instruction. The 186 both-pass folds
are a separate decision and the cost comparison it needs is below.

### Representative choice: one per fold, ranked on WORST-LEG FRACTIONAL MARGIN
`work/job4/representatives.csv`. For each design, each of the six legs is expressed as its
distance to its own threshold **divided by that threshold**, signed so positive = passing:
```
af3_min_ipae (1.5-x)/1.5   af3_ptm (x-80)/80   af3_rmsd (2.5-x)/2.5      <- binder-only leg
af2_plddt    (x-80)/80     af2_pae (10-x)/10   af2_rmsd (1.0-x)/1.0
```
The design's score is the **minimum over all six**, and the representative is the design that
**maximises** it — i.e. the one in that fold whose worst leg is least bad, the closest to being
both-pass.

Why this and not "best AF3" or "best AF2": every design in set (e) passes one scorer and fails the
other, so any single-scorer ranking would systematically pick the designs that are furthest from
fixable on the *other* scorer. The six legs live on incompatible scales (Angstroms, pTM points,
pLDDT points), so they are divided by their own thresholds to be commensurable — the same
normalisation used for the Job 3 margin. Ties broken by `design_id`, so the choice is deterministic.

| | |
|---|---|
| set (e) designs / folds | 2,682 / **288** |
| representatives | **288** |
| by side | `af2_pass_af3_fail` **227**, `af3_pass_af2_fail` **61** |
| by cell | spread 140, nohot 73, focused 75 |
| worst leg of the chosen reps | `af3_min_ipae` 97, `af3_ptm` 87, `af3_rmsd` 43, `af2_rmsd` 39, `af2_pae` 20, `af2_plddt` 2 |
| worst-margin of reps | min -12.095, **median -0.100**, max -0.0004 |
| worst-margin of all 2,682 | min -27.811, median -0.580, max -0.0004 |

So representative selection moves the median failing leg from **-58 % to -10 %** of its threshold:
the parents being refined are, by construction, the most nearly-both-pass design in each shape.
The AF3 legs dominate the failing side (227 of 288 reps fail an AF3 leg), which follows from
AF2 being the more permissive scorer.

### JOB 4 — partial diffusion f=0.7, 288 parents x 6 replicates = 1,728 children
`20042235_[0-5]` + concat `20042236`. f=0.7 per 7A (best of the three on comfortable passes and
on the RMSD leg). 6 replicates so per-parent crossover is a max-over-6, directly comparable with
7A's 6 children and with Job 2's / Job 5's 6 re-scores.
```
./scripts/launch_generate.sh --njobs 6 --no-foldseek --time 02:00:00 \
    --partition gpu_requeue --gres gpu:A100:1 \
    inputs=$P5/work/job4/stage \
    generation.args.partial_trajectory_fraction_steps=0.7 \
    num_replicates=6 batch_size=16 seed=20261201 \
    recycle_strategy=medium/front_loaded \
    metrics_tags='[ppi_refolding,hotspot_conditioning]' metrics/refolding_oracles=af3 \
    delete_failing_pre_oracle=false compress_outputs=false \
    out_dir=$P5/runs/job4/pd07 run_name_=j4pd07
```
Verified in the generated script: `--array=0-5`, `--gres=gpu:A100:1`, `--partition gpu_requeue`,
`--requeue`, f=0.7 and `num_replicates=6` passed through, `AF3_MODEL_DIR` set, and the fix-1
daemon lines resolving to `.venv/bin/python`. `--njobs 6` with `num_replicates=6` splits
**replicates** (1 per task, all 288 examples each), not examples.
288 representative CIFs **copied** to `work/job4/stage` (157 MB), originals untouched.

### JOB 5 — the re-score control for set (e), launched in parallel
`20042240/42/44/51/53/55`, seeds **80001-80006**, `rfd4-evaluate` on the same 288 representative
CIFs, **no partial diffusion**. 1,728 refolds, ~3.3 GPU-h. This is the control that makes Job 4
interpretable: without it a "crossover" rate cannot be separated from AF3 reroll noise, which is
exactly the hole 7B found in 7A.

### WHAT WILL NOT FIT TONIGHT, and why — stated before it bites
Queued GPU work remaining at 19:35, from measured rates only:

| job | work | rate used | GPU-h |
|---|---|---|---|
| 1 | 1,116 children left of 1,382 | 7.6 s/design (measured tonight) | 2.4 |
| 2 | 6,168 AF3 refolds | 6.9 s/design (7B) | 11.8 |
| 3 | 100 AF3 + 100 AF2 | 6.9 / 7.6 s | 0.4 |
| 4 | 1,728 children, gen + inline AF3 | ~15 s/design (5B-b) | 7.2 |
| 5 | 1,728 AF3 refolds | 6.9 s/design | 3.3 |
| | | **total** | **~25 GPU-h** |

Wall left before `Dec_Maint` at 08:00: **12.4 h**. That needs **>= 2 of my tasks running
continuously**; at 19:35 the cluster had **49 of my tasks pending and only 4 running** (1,840 jobs
cluster-wide). So some of this will not land tonight. Every job is `--requeue`, resumable, and
re-sized to a <= 2 h limit so it stays schedulable until ~06:00 rather than being frozen out by
the reservation early.

**Deliberately deferred to after maintenance (Dec 3 08:00; 8 days before the Dec 11 deadline):**
1. **AF2 on Job 4's 1,728 children** (~3.6 GPU-h). *Cannot* run tonight — the children do not
   exist until Job 4 finishes. Per the standing requirement that a child scored by only one model
   is useless, Job 4's crossover numbers are **not reportable** until this runs.
2. **The AF2 6-seed re-score control on the 288 representatives** (~3.6 GPU-h), held back to run
   in the same batch as (1) so both AF2 numbers come from identical conditions.

### THE BOTH-PASS 186: ProteinMPNN IS NOT INSTALLED ANYWHERE, which reframes the choice
Checked before costing it: **no ProteinMPNN on this cluster and no reference to it in the repo.**
`module avail` has nothing, nothing on PATH, no env under `<USER_SCRATCH>/envs`, and
`grep -ril mpnn` over `RFD4-Proteina/{src,configs,docs}` returns **zero files**. So the
ProteinMPNN option is not "run a tool we have", it is "install and validate a second design
method", against the standing rule to use the repo's own scripts.

**And the repo already does fixed-backbone sequence resampling** — 7A measured it. At f=0.3,
partial diffusion moved the binder backbone **0.091 / 0.097 A** while changing **8-12 residues**
(90.0 % / 93.3 % sequence identity to the parent) and holding `hotspot_obedience` at 1.000.
That is sequence redesign on an essentially fixed backbone, by the model already installed.

Cost comparison for 186 representatives x 6 variants = 1,116 variants. **Scoring dominates both
options and is identical between them**, so the generator is nearly irrelevant to cost:

| | partial diffusion f=0.3 | partial diffusion f=0.7 | ProteinMPNN |
|---|---|---|---|
| generation | ~8 s/design (5B-b, measured) = **2.5 GPU-h** | ~+21 % wall per 7A's f-trend = **3.0 GPU-h** | **unmeasured** - nothing installed; MPNN inference is cheap but the number would be invented |
| AF3 scoring | 1,116 x 6.9 s = **2.1 GPU-h** | same | same |
| AF2 scoring | 1,116 x 7.6 s = **2.4 GPU-h** | same | same |
| **total GPU** | **~7.0 GPU-h** | **~7.5 GPU-h** | **>= 4.5 GPU-h scoring + install/validation effort** |
| install cost | none | none | repo clone + weights, plus a validation run; a new unvetted dependency |
| backbone | held to ~0.09 A | drifts further (7A: more comfortable passes, better RMSD leg) | held exactly |
| conditioning | hotspots / target `C_SEQ` / `C_CRDGRP` carried in the CIF automatically (7A, verified) | same | would have to be re-imposed by hand; MPNN knows nothing about `C_HOT` |

**I am not choosing.** The trade-off, stated: f=0.3 is the near-equivalent of ProteinMPNN inside
the installed pipeline and costs ~7 GPU-h with no new software; f=0.7 explores more and is what
7A's evidence actually favoured, at ~7.5 GPU-h; ProteinMPNN is the only option that holds the
backbone *exactly*, which is the right tool if the question is purely "can a better sequence be
found for this fold", but it needs an install, a validation run, and hand-re-imposed hotspot
conditioning, and its scoring cost is the same as the others.

### Files
`work/job4/representatives.csv` (288, with all six margins), `work/job4/set_e_margins.csv`
(all 2,682), `work/job4/rep_ids.json`, `work/job4/stage/` (288 CIFs),
`logs/job5/job_ids.txt`, `logs/job5/launch_*.log`.

### JOB 6 — f=0.3 on the 186 both-pass fold representatives (approved 2026-12-01 19:4x)
**First submission `20042266` was CANCELLED while still PENDING and replaced by `20042598`
(+ concat `20042599`) after re-picking the representatives — see the spread-normalisation
section below. Nothing had started, so no compute was wasted.**
Superseded first attempt: `20042266_[0-5]` + concat `20042267`. Same launcher pattern as Job 4, only
`partial_trajectory_fraction_steps=0.3`. 186 parents x 6 replicates = **1,116 children**,
inline AF3. Verified in the generated script: `--array=0-5`, `--gres=gpu:A100:1`,
`--partition gpu_requeue`, f=0.3 and `num_replicates=6` passed through.
186 CIFs **copied** to `work/job6/stage`, originals untouched.
Projected ~4.7 GPU-h (gen ~8 s + AF3 ~6.6 s per design, both 5B-b-measured).

**The re-score control for this set already exists: Job 3.** Job 3 re-scores 100 both-pass designs
with **both** scorers at new seeds, stratified across cells and margin — exactly the "what does
doing nothing look like" baseline this arm needs. No extra control job was submitted.

### Representative choice for the both-pass set, and an artifact in it I should flag
Same criterion as set (e): maximise the **minimum fractional margin** across the six legs, i.e.
the most robustly both-pass design in each fold. Deterministic, ties by `design_id`.

| | |
|---|---|
| both-pass designs / folds / reps | 1,970 / **186** / **186** |
| by cell | `96_120_spread` 40, `71_95_nohot` 23, then 12-21 each |
| worst-margin of reps | min 0.0000, median **0.1000**, max **0.1625** |
| worst-margin of all 1,970 | min 0.0000, median 0.0625, max 0.1625 |

**Two things to be honest about.**
1. **`af3_ptm` is the weakest leg for 173 of 186 representatives**, and that is largely an artifact
   of the normalisation, not biology. `ptm_coi` is integer-valued and tops out at **93** in this
   population, so its fractional headroom above threshold is capped at `(93-80)/80 = 0.1625`,
   whereas `min_ipae_coi` can reach `(1.5-0.78)/1.5 = 0.48`. Dividing each leg by its own
   threshold therefore makes pTM structurally the minimum almost always, so for this set the
   representative choice is **effectively a pTM ranking** (7 of 186 were chosen on another leg).
   Reported rather than silently swapped, since the criterion was stated in advance; if the
   presentation needs a leg-balanced ranking, normalising by each leg's observed spread instead of
   its threshold would be the fix.
2. **104 of the 1,970 both-pass designs sit exactly on a threshold** (margin 0.0000) — all
   `ptm_coi == 80`, the integer boundary. The filter legs are `>=`/`<=`, so these are legitimate
   passes, and my first pass asserted `margin > 0` and crashed on them. The assertion is now
   `>= 0`. Relevant to Job 3: 7B measured `ptm_coi` median |delta| of exactly 1 quantisation step,
   so **every one of those 104 is a coin flip away from failing on a re-score**, which is a large
   part of what Job 3 will quantify about how solid the 186 folds are.

### Running total of tonight's queued GPU work
Job 1 2.4 + Job 2 11.8 + Job 3 0.4 + Job 4 7.2 + Job 5 3.3 + **Job 6 4.7 = ~30 GPU-h**
against 12.3 h of wall before `Dec_Maint`. Needs ~2.4 of my tasks running continuously.
Deferred to Dec 3 regardless (sequentially dependent or deliberately batched):
AF2 on Job 4's 1,728 children, AF2 on Job 6's 1,116 children, and the AF2 6-seed control on the
288 set-(e) representatives — ~9.5 GPU-h, all after maintenance, 8 days before the deadline.

### JOB 6 REPS RE-PICKED — normalise each leg by its OBSERVED SPREAD, not by its threshold
Requested after I flagged the artifact. `work/job6/pick_reps_spread.py`. Spread = the
**interquartile range of that leg's native values across the 1,970 both-pass designs**, not the
SD: 7B showed these metrics are heavy-tailed, and `ptm_coi` has only **14 distinct values** in
this population, so an SD is distorted by both. Margin is then read in "IQRs of how much this
metric actually varies among passing designs".

| leg | threshold | IQR | SD | median margin (native) | **median margin in IQRs** |
|---|---|---|---|---|---|
| `af3_min_ipae` | <= 1.5 | 0.2537 | 0.1752 | 0.470 | **1.85** |
| `af3_ptm` | >= 80 | 5.0000 | 3.0040 | 6.000 | **1.20** |
| `af3_rmsd` (binder-only) | <= 2.5 | 0.7082 | 0.4757 | 1.274 | **1.80** |
| `af2_plddt` | >= 80 | 2.5307 | 2.3814 | 14.775 | **5.84** |
| `af2_pae` | <= 10 | 0.8660 | 1.0086 | 5.743 | **6.63** |
| `af2_rmsd` | <= 1.0 | 0.1857 | 0.1750 | 0.663 | **3.57** |

**The artifact is fixed, and the fix exposes a real result.** Weakest leg of the 186 reps:

| normaliser | `af3_ptm` | `af3_rmsd` | `af3_min_ipae` | `af2_*` |
|---|---|---|---|---|
| threshold (first attempt) | **173** | 3 | 7 | 3 |
| **observed spread (IQR)** | **122** | **35** | **28** | **1** |

pTM is still the most common weakest leg, but now because it genuinely is the tightest
(1.20 IQRs of headroom vs 1.80-1.85 for the other AF3 legs), not because its normaliser was
capped. Over all 1,970: `af3_ptm` 1144, `af3_min_ipae` 386, `af3_rmsd` 362, `af2_*` only **78**.

**Substantive finding that only the spread normalisation makes visible: the AF3 legs are what
bind the both-pass population, and the AF2 legs are passed with enormous room.** AF2's legs sit
at **3.6-6.6 IQRs** of margin against **1.2-1.9** for AF3's. So for a design that already passes
both scorers, it is the AF3 criteria that are close to failing, and an AF2 leg is the weakest leg
for just 1 of the 186 representatives (78 of 1,970). That is the opposite of the 2x2's
population-level story, where AF2 is the *more permissive* scorer overall (39.3 % vs 28.0 %) —
permissive in aggregate, yet comfortably satisfied on exactly the designs that pass both.

| | threshold-normalised | spread-normalised |
|---|---|---|
| worst-margin of reps | median 0.100 (max possible 0.1625) | median **1.400 IQRs** (max 2.400) |
| worst-margin of all 1,970 | median 0.0625 | median **0.800 IQRs** |
| representatives kept | — | **130 of 186 unchanged, 56 changed** |

So the normaliser changed **30 %** of the representatives — enough to matter, which is why
re-picking before the job started was worth doing.

Resubmitted: **`20042598_[0-5]`** + concat **`20042599`**, identical command, `--overwrite-rundir`,
`--array=0-5`, `--gres=gpu:A100:1`, f=0.3, `num_replicates=6`. 186 re-staged CIFs in
`work/job6/stage`. Scale factors recorded in `work/job6/leg_iqr.json` so the ranking is
reproducible; per-design IQR margins in `work/job6/representatives.csv`.

**Set (e)'s 288 representatives were NOT re-picked.** They are already generating under
`20042235`, and the artifact is specific to the both-pass set: in set (e) the margins are
*negative* and spread over min -27.8 to max -0.0004, so the weakest leg is set by how badly a
design fails, not by a capped headroom — the failing-leg distribution there was already varied
(`af3_min_ipae` 97, `af3_ptm` 87, `af3_rmsd` 43, `af2_rmsd` 39, `af2_pae` 20, `af2_plddt` 2).
Re-picking would have thrown away running compute for no clear gain. Flagged as an asymmetry
between the two arms rather than silently left alone.

---

## 8B COMPLETE — the final extract, and what moved (2026-12-01 20:15)

`20036575_3` (8B shard 3) finished; 8B is **1,524/1,524** and AF2 now covers **9,900/9,900**
(`af2_extract.py` re-run: `model_1 AF2 output found: 9900, still missing: 0, parsed 9900, failed 0`).

### The 2x2 moved slightly and the conclusions did not
| cell | 9,696 | 9,829 | **FINAL 9,900** |
|---|---|---|---|
| both pass | 1,931 | 1,970 | **1,981** |
| AF3 pass, AF2 fail | 773 | 787 | **797** |
| AF2 pass, AF3 fail | 1,873 | 1,895 | **1,909** |
| neither | 5,119 | 5,177 | **5,213** |
| agreement / kappa | 72.7 % / 0.397 | — | **72.7 % / 0.397** |

Agreement, kappa and all three Spearmans are **unchanged to three digits**. The 204 missing
designs were all long (96-120 bin) and split between the cells in nearly the population ratio,
so nothing shifted. All nine cells are now exactly 1,100.

### FOLD COUNTS: the AF3 and generated stages are unchanged; AF2 and both-pass moved
| stage | 9,696 snapshot | **FINAL 9,900** | change |
|---|---|---|---|
| generated | 561 folds / 9,900 | **561 / 9,900** | unchanged (never depended on AF2) |
| AF3 pass | 255 / 2,778 | **255 / 2,778** | unchanged (never depended on AF2) |
| AF2 pass | 297 / 3,804 | **308 / 3,890** | **+11 folds**, +86 designs |
| both pass | 177 / 1,931 | **193 / 1,981** | **+16 folds**, +50 designs |

**The headline shortlist is 193 folds, not 177.** The 50 designs added by finishing 8B brought
16 new folds — a fold-per-design rate of 0.32, far above the set's average of 1/10.3, because
the late designs are the long ones and the 96-120 bin is the most fold-diverse per pass.

Final per-cell both-pass folds (per 1,100 attempts):

| | nohot | focused | spread |
|---|---|---|---|
| **50-70** | 32 | 44 | **51** |
| **71-95** | 34 | 35 | **67** |
| **96-120** | 20 | 29 | **55** |

Length x guidance on the final counts, logistic LRT additive vs saturated, df=4:
**AF2-pass folds G=2.601 p=0.627; both-pass folds G=5.366 p=0.252 — still NO interaction**,
every log-OR positive, `spread` best in all three bins. Strongest single contrast is
spread-vs-focused on both-pass folds at 71-95 vs 50-70: z=+1.75, p=0.081. The 8C conclusion
survives the full 9,900 on both scorers.

### A non-monotone fold count, and what it means for the two refinement jobs
The **disagreement** set went from **288 folds / 2,682 designs** (9,829) to
**269 folds / 2,706 designs** (9,900) — **more designs, FEWER folds**. Not an error: foldseek
`easy-cluster` is a greedy set-cover, so adding members can merge clusters, exactly as recorded
in 8C-pre for the other direction. Consequences, stated rather than discovered later:
- **Job 4** refines **288** representatives chosen on the 2,682/288 clustering, against a final
  269 folds. A handful of folds therefore get two representatives. Harmless over-sampling, not
  a gap.
- **Job 6** refines **186** representatives chosen on the 1,970/186 clustering, against a final
  **193** both-pass folds, so **7 folds have no representative**. Those 7 come entirely from the
  11 designs added at the very end.
Neither job was re-picked a third time: both were already submitted, the gaps are small and
one-sided, and churn costs more than it buys. Flagged for the writeup: refinement coverage is
**288/269 folds for set (e)** and **186/193 folds for both-pass**.

### Exports, all refreshed to the final 9,900
| path | bytes | rows | cols |
|---|---|---|---|
| `work/export/af2_metrics_all.csv` | 651,805 | **9,900** | 7 |
| `work/export/funnel_folds.csv` | 1,482 | 40 | 5 |
| `work/export/epitope_counts.csv` | 506,154 | 9,900 | 6 |

`epitope_counts.csv`'s `af2_pass` column is now complete — **no blanks**.

## Scheduling: what actually freed the queue (2026-12-01 20:0x)
At 19:50 I had 4 tasks running and 51 pending for over an hour. Three things were checked, in
order, and only the third was real:
1. **Not a job/QOS cap.** `sacctmgr show assoc where user=<user>` has no `MaxJobs`/`GrpTRES`, and
   QOS `normal` has no `MaxJobsPU`. So the 4 was not a limit.
2. **Not a usable free-hardware problem.** Correct per-type census (parsing **every** `gpu:<type>:<n>`
   on a node, not the first): the only genuinely free capacity was **27-28 `1g.10gb` MIG slices on
   g003**; the one free L40S (g039) had **0 free CPUs**, and the V100s are unusable for the AF3 image.
3. **It was my own resource request.** Every task asked for **`--mem 64G`**, so only
   `502 GB / 64 GB = 7` could fit on g003 at once, against its 28 free slices. Measured need is
   ~3 GB (`rfd4-evaluate` max RSS 2.93 GB in 5B; colabfold peak GPU 2.6 GB).

Actions taken, all on PENDING jobs (`scontrol update` is refused once RUNNING):
```bash
scontrol update jobid=<id> TresPerNode=gres:gpu:1g.10gb:1 CpusPerTask=2   # 17 of 33 tasks
scontrol update jobid=<id> MinMemoryNode=16384                            # all 33 tasks
```
Half the AF3-only / AF2-only tasks were repointed to the free MIG type and half left on A100, so
whichever frees first is used. **Generation jobs (4 and 6) were deliberately left on full A100s**:
they peak at **13.8 GiB** co-resident with AF3 (5B-b), which would OOM a 10 GB slice, whereas
AF3-refold-only (2.5 GiB) and AF2 (2.6 GiB) fit with room.

Verified before repointing, not assumed — a `--gres=gpu:1g.10gb:1` probe job (`20043434`):
```
AF3_IMAGE: PASS   (jax 0.10.2, CudaDevice, matmul ok)
COLABFOLD: PASS   (1 pdb via the pickle route)
```
Within minutes `rs70001_0` started and Job 1 went to 3 shards running; 8B shard 3 finished.
An earlier probe excluding all A100/V100 nodes (to qualify H100/H200/L40S) was **cancelled while
pending** — nothing non-A100 was schedulable, so that route is still unverified.

---

## JOB 1 LANDED — AF2 on the 1,382 passing 7A children (2026-12-01 21:06)

`20041091_[0-3]` all **`COMPLETED 0:0`**, elapsed 43:43 / 46:50 / 54:30 / 1:03:53 on g008 and
g005. **1,382 / 1,382** `.done.txt`, 1,382 `model_1` PDBs, 1,382 `Loaded <jobname>.pickle` lines.
~3.2 GPU-h, close to the 2.9 projected from the measured 7.6 s/design.

**Network safeguard, final check:** no `SUBMIT`/`COMPLETE:`/`api.colabfold` in any `logs/job1/*`
file, and **0** `uniref.a3m` under `runs/job1/`. The unroutable `--host-url` was never exercised,
and binder template masks were asserted 0 for all 1,382 before launch. Nothing left the cluster.

### The result: AF2 agrees with AF3 on 67.4 % of the children, SLIGHTLY WORSE than the campaign
These 1,382 all pass the AF3 filter by construction (they are 7A's passing children). Scored on
the literature AF2 filter, with each child's RMSD leg measured against **its own** generated CIF:

| leg | median | passes |
|---|---|---|
| binder pLDDT > 80 | 93.07 | 1,138 / 1,382 = 82.3 % |
| `pae_interaction` < 10 | 4.838 | 1,070 / 1,382 = 77.4 % |
| binder RMSD vs design < 1.0 A | 0.433 | 1,052 / 1,382 = 76.1 % |
| **all three** | | **932 / 1,382 = 67.4 %** (95 % CI 65.0-69.9) |

**Campaign baseline: of the 2,778 AF3 passes, 1,981 = 71.3 % also pass AF2.** The children land
at **67.4 %**, i.e. **slightly but significantly WORSE** (Fisher OR 0.833, **p = 0.011**).
So partial-diffusion children that satisfy AF3 are *less* likely to also satisfy AF2 than a
campaign design that satisfies AF3 — a small effect, but in the unflattering direction, and
consistent with 7B's finding that the 7A crossover was largely AF3 reroll noise: a child selected
on one noisy scorer carries that selection bias, and the second scorer does not share it.

**AF2 agreement rises monotonically with drift**, which is new and is the one thing favouring
more diffusion:
| f | AF2-pass among AF3-passing children |
|---|---|
| 0.3 | 280/437 = **64.1 %** |
| 0.5 | 310/465 = **66.7 %** |
| 0.7 | 342/480 = **71.2 %** |
Only f=0.7 reaches the campaign baseline (71.2 % vs 71.3 %). This is the third independent
measure favouring f=0.7 (after comfortable passes 125/215/276 and the RMSD-leg improvement in 7A).

### Two-scorer crossover for the 618 near-miss parents
| | count | rate |
|---|---|---|
| parents with >=1 AF3-passing child (7A headline) | 524 / 618 | 84.8 % |
| **parents with >=1 child passing BOTH scorers** | **400 / 618** | **64.7 %** |
| children passing both, of the 3,708 generated | **932** | **25.1 %** |

So requiring both scorers removes **124 of the 524** parents that looked refined on AF3 alone,
and the per-child yield falls from 37.3 % to **25.1 %**. Per design generated, refining a near-miss yields a
both-pass design at **25.1 %** against the campaign's fresh-generation both-pass rate of
1,981/9,900 = **20.0 %** — a real but modest gain of about a quarter, far short of the 2.8x that
7A's 84.8 % headline suggested.
**Still missing the control**, which is Job 2: whether a plain AF3 re-score plus this AF2 pass
would reach the same 64.7 %. Until Job 2 lands, "refinement" and "reroll" remain unseparated.

### Files
`work/job1/children_af2.csv` (1,382 rows: child, run, parent, binder_length, 4 AF2 metrics,
`af2_pass`, and the 3 AF3 metrics from `crossover_children.csv`), `work/job1/children_summary.json`,
`work/job1/extract_child_af2.py`, `logs/job1/kids_20041091_*.{out,err}`.

### MEASURED: a `1g.10gb` MIG slice is 2.3x slower than a full A100 for AF3 refolding
Isolated cleanly, because task `20041095_0` (on a slice) ran **alone** for its first 40.6 min
before any sibling started. Counting its refolded CIFs by mtime over that window:

| | s/design | source |
|---|---|---|
| full A100 | **6.9** | 7B, `launch_evaluate.sh`, 100 designs |
| **`1g.10gb` MIG slice** | **15.7** | 155 refolds in 40.6 min, this run |
| ratio | **2.3x slower** | |

A slice is 1/7 of the A100's SMs but gets more than 1/7 of the throughput, so the slices are
**worth using** — 2.3x slower on hardware that was otherwise idle is a clear win over pending.
But it invalidates the time limits I set from A100 rates: 257 designs x 15.7 s = **67 min**
against the **1:30** limit I had applied, only 23 min of margin, and two slice tasks share g008.
`TimeLimit` raised to **02:30** on the **15 pending** slice-pointed tasks (allowed while PENDING,
denied while RUNNING — the 8B lesson again). 2:30 still keeps them schedulable until ~05:30,
before the 08:00 reservation. The two already-running slice tasks keep 1:30 and should finish at
~67 min; if either is killed, `rfd4-evaluate` is not resumable and that seed-task must be re-run.

**Rule for the notebook: a rate measured on a full A100 does not transfer to a MIG slice, just as
8B showed a rate measured on a dedicated node does not transfer to a concurrent array.** Both
times the error was in the same direction — the optimistic one.

---

## JOB 2 — THE CONTROL 7A OMITTED. ANSWER: PARTIAL DIFFUSION DOES BEAT PLAIN RE-SCORING.
(2026-12-02 07:30)

**This reverses the inference 7B drew from n=28.** 7B found 8 of 28 sampled near-misses passed on
a plain re-score, predicted 86.7 % for >=1 of 6 draws, compared that with 7A's observed 84.8 %,
and concluded the 7A crossover headline was "fully consistent with doing nothing but re-scoring
each parent six times". With the actual control run at n=449 paired parents, it is not.

### Both arms put on the SAME pass definition first
`work/job2/control.py`, `control2.py`. Pass = the headline AF3 filter with the **binder-only**
RMSD leg (the repo's own `ppi` criterion, 7C item 1):
```
min_ipae_coi <= 1.5   AND   ptm_coi >= 80   AND   target-aligned binder-only bb RMSD <= 2.5
```
The RMSD leg is **never emitted** under `C_CRDGRP` group 1 (6A.2c), so it was recomputed from CIF
pairs for **every draw in both arms** with the same `work/7c/rmsd_worker.py` used for the campaign:
- Arm B (control): **6,126 / 6,126** refolds, 0 failures (`work/job2/rmsd/all.jsonl`)
- Arm A (7A children): **3,708 / 3,708** refolds, 0 failures (`work/job2/krmsd/all.jsonl`)

This matters: 7A's 84.8 % and 7B's comparison both used the **whole-complex** RMSD leg. On the
binder-only leg 7A's own crossover is **490/618 = 79.3 %**, not 84.8 %. Same data, stricter leg.

### THE PAIRED HEAD-TO-HEAD — same 449 parents, same definition, 6 draws each
449 = the 618 7A parents (6D bands) intersected with the 1,028 Job 2 parents (7C bands).
Pairing on the parent removes every difference in parent set, cell, length and failing leg.

| | diffusion (6 children) | plain re-score (6 seeds) |
|---|---|---|
| **P(>=1 of 6 passes)** | **361/449 = 80.4 %** | **228/449 = 50.8 %** |
| per-draw pass rate | **896/2694 = 33.3 %** | **592/2694 = 22.0 %** |

| discordance | n |
|---|---|
| both arms cross over | 200 |
| **diffusion only** | **161** |
| **re-score only** | **28** |
| neither | 60 |

**McNemar chi2 = 92.19 (df 1), exact two-sided p = 6.8e-24.** 161 parents are rescued by diffusion
and not by re-scoring, against 28 the other way — a 5.75:1 ratio on the discordant pairs.
**The answer is unambiguous: partial diffusion beats plain re-scoring.**

Unpaired, for completeness (each arm on all its own parents with 6 draws):

| arm | parents | P(>=1 of 6) | 95 % CI | per-draw |
|---|---|---|---|---|
| A, partial diffusion | 618 | **79.3 %** | 75.9-82.3 | 33.3 % (31.8-34.8) |
| B, plain re-score | 771 | **33.9 %** | 30.6-37.3 | 13.7 % (12.9-14.6) |

(Arm B is 771 not 1,028 because one task died — see the failure below. The paired test is the
headline because the two arms' parent sets are not the same population.)

### It holds on every leg
| parent failed | n | diffusion | re-score | diff-only | resc-only | per-draw ratio |
|---|---|---|---|---|---|---|
| `min_ipae_coi` | 350 | 78.6 % | 48.9 % | 128 | 24 | **1.61x** |
| `ptm_coi` | 94 | **88.3 %** | 58.5 % | 31 | 3 | 1.26x |
| `rmsd` | 5 | 60.0 % | 40.0 % | 2 | 1 | 1.33x |

### WHY 7B GOT IT WRONG — and it is not just sample size
7B's extrapolation assumed the six re-score draws of one parent are **independent**. They are not.
Measured on Arm B's 771 parents with all 6 draws:

| | |
|---|---|
| per-draw pass rate `p` | **13.9 %** |
| P(>=1 of 6) predicted if draws were independent | **59.3 %** |
| P(>=1 of 6) **observed** | **33.9 %** |

Observed is far **below** the independent prediction, so the draws are strongly positively
correlated within a parent: a design's score is mostly a property of the design, not six free coin
flips. The passing-draw distribution shows it directly (paired parents):

| passes out of 6 | 0 | 1 | 2 | 3 | 4 | 5 | 6 |
|---|---|---|---|---|---|---|---|
| diffusion | 88 | 107 | 108 | 60 | 46 | 31 | 9 |
| **re-score** | **221** | 74 | 53 | 45 | 20 | 19 | **17** |

Re-scoring is bimodal — a parent is mostly either always-fail (221) or reliably-pass (17+19) —
while diffusion spreads parents across the middle, which is what a process that actually *changes
the design* looks like. 7B's `(1-p)^6` arithmetic was the wrong model, and with n=28 there was no
way to see it. Two independent errors pointing the same way: too small a sample, and an
independence assumption the data contradicts.

So the standing caveat on 7A should now read: **7A's 84.8 % headline overstates the benefit (it is
79.3 % on the correct RMSD leg, and it is a max-over-6 statistic), but the benefit is real and
large — roughly 1.6x the per-draw yield of doing nothing, and +29.6 points on per-parent
crossover.**

### FAILURE — one of the 24 control tasks died, and `rfd4-evaluate` is not resumable
`20041095_2` (seed 70001, task 2) **FAILED, exit 10:0**, after 1:19:51 on a MIG slice. The other 23
tasks are `COMPLETED 0:0`. Consequence: seed 70001 has **771 of 1,028** parents scored (3 of 4
tasks), so 257 parents have 5 draws instead of 6 and are excluded from the `len(v)==6` statistics.
986 refolded CIFs exist for seed 70001 but only 771 have metrics rows — the per-task CSV is written
at the end, so a task that dies loses the metrics for work it had already done.
**Not re-run**: the paired test already has n=449 and p=6.8e-24, so 257 more parents on one seed
would not move the conclusion, and GPU time before the maintenance window was better spent
elsewhere. Flagged rather than silently dropped.

### Files
`work/job2/control.py`, `control2.py`, `control_summary.json`,
`work/job2/rmsd/all.jsonl` (6,126 refolds), `work/job2/krmsd/all.jsonl` (3,708 children).

## JOB 6 FAILED, JOB 3's AF2 OOM'd, JOB 5 WAS NEVER RESUBMITTED (2026-12-02 07:4x)
Three failures from the overnight batch, all mine or upstream, none silent.

### JOB 6 — all 6 tasks FAILED on ONE bad input CIF. The generator wrote a file it cannot read.
`20042598_[0-5]`, all `FAILED 1:0` after 1:24-2:27. Cause, from `runs/job6/pd03/slurm_run_outputs/slurm_0.err`:
```
ValueError: Transforms failed at stage `ValidateBatchInvariants`: Batch invariant violation(s)
for example 'pdl1_71_95_focused_117_job2':
  [bond_length] 1 bond(s) exceed the polymerization limit of 2.0 A ...; maximum length is 2.31 A.
  First 1: A_1:TYR101:C -- A_1:GLY102:N = 2.31 A (limit 2.0 A).
```
**This is an upstream round-trip inconsistency: `rfd4-generate` emitted a CIF that `rfd4-generate`
refuses to read back.** The offending bond is in the *target* chain (output res 101->102 =
auth 118->119, which is contiguous in the crystal, so it is not a missing-residue gap), i.e. the
generator's own reconstruction of the conditioned target stretched one peptide bond past the
validator's limit. `C_CRDGRP` conditions *internal* geometry, not absolute coordinates, so the
target is reproduced approximately rather than exactly — this is the first time that approximation
has been large enough to matter.

One bad example killed **all six tasks**, because `--njobs 6` with `num_replicates=6` splits
replicates and gives every task all 186 examples, and the validator aborts the whole run.

**Scanned all 186 rather than fixing the one named in the traceback**, so a resubmit does not simply
hit the next: `work/job6/scan_bonds.py` reproduces the validator's own C(i)--N(i+1) <= 2.0 A check.
Result: **exactly 1 of 186 violates it** (2.315 A at `A:101C--102N`), no others.

**Fix applied (CPU only, no resubmission yet): the SAME selection rule, one rank down.** The bad
design is the fold-170 representative. Re-applying the stated rule (maximise the minimum
spread-normalised leg margin) among that fold's other 4 members gives:
```
  +1.4000  pdl1_71_95_focused_117_job2    <-- bad bond, unusable
  +1.2000  pdl1_71_95_focused_237_job3    <-- new representative
  +1.0000  pdl1_50_70_focused_15_job1
  +0.6000  pdl1_50_70_focused_99_job1
  +0.2000  pdl1_71_95_nohot_237_job3
```
So **fold coverage is preserved at 186 folds**, not reduced to 185 — the runner-up is what the rule
itself returns once the top choice is unusable. Bad file moved to `work/job6/quarantine/` (not
deleted). Re-scan of the new stage: **186 files, 0 violations.** Job 6 is ready to resubmit
unchanged after maintenance.

### JOB 3 — the AF2 half was OOM-killed because I had lowered its memory
`20041122`: **`OUT_OF_MEMORY`, exit 0:125, MaxRSS 16,326,972K against ReqMem 16G.** The sbatch
script asks for **64G**; I lowered it to 16G with `scontrol update MinMemoryNode=16384` at 20:0x
while clearing the queue stall, on the basis that measured need was ~3 GB.
**That 3 GB was GPU memory (ColabFold peak 2.6 GiB) and `rfd4-evaluate`'s host RSS (2.93 GB).
ColabFold's own host RSS is ~16 GB** — it OOM'd within 0.3 GB of the cap. 8B/8C/Job 1 were never
affected because they kept the script's 64G.
**Rule: GPU memory is not host memory, and the two scorers do not have the same host footprint.
Never size a ColabFold job from an AF3 measurement.**

Resumed at 64G as **job 20054455** (`--time 00:40:00` so it is schedulable before the 08:00
reservation). ColabFold resumes cleanly: 53 of 100 designs already had `.done.txt`, so only 47 were
left. The AF3 half (`20041123`) `COMPLETED 0:0` in 10:49 and is intact.

### JOB 5 — never resubmitted after the Job 4 re-pick, so set (e) has no re-score control yet
`ctl80001`-`ctl80006` (`20042240/42/44/51/53/55`) are all `CANCELLED` with **00:00:00 elapsed**.
They were cancelled together with Job 4's first submission when the representatives were re-picked
on the spread normalisation; **Job 4 was resubmitted as `20043435` and Job 5 was not.** My
oversight, caught only on this morning's `sacct` sweep.
Consequence: Job 4's 1,728 children exist and are AF3-scored, but set (e) has **no plain-re-score
control**, which after the Job 2 result is exactly the comparison that makes a crossover number
mean something. Must be resubmitted after maintenance (1,728 refolds, ~3.3 GPU-h on A100).

### JOB 4 — COMPLETE on the AF3 side, and NOT yet reportable
`20043435_[0-5]` all `COMPLETED 0:0`, 26:48-27:48 each; concat `20043436` `COMPLETED`.
`runs/job4/pd07/inference_metrics/per_example_metrics.csv` = **1,728 children covering all 288
representatives**, inline AF3 scored. Per the standing rule that a child scored by only one model
is useless, **no crossover number is reported for Job 4 until its AF2 pass runs** (deferred to
after maintenance, ~3.6 GPU-h).

## JOB 3 — AF3 HALF: the shortlist is 95 % reproducible, and 7B's near-threshold
## conclusion REVERSES once you look only at passing designs (2026-12-02 07:3x)

AF3 half (`20041123`, seed **90001**) `COMPLETED 0:0` in 10:49, **100/100 scored**. AF2 half
OOM'd and is being resumed (above), so the two-scorer questions are answered in the next section
once it lands. The binder-only RMSD leg was recomputed from CIF pairs on **both** sides
(100/100, 0 failures), so every leg is compared like for like.

### AF3 NOISE on the 100 sampled both-pass designs (7B's table format)
| metric | mean d | med d | SD d | IQR d | med \|d\| | p90 \|d\| | max \|d\| | identical | Spearman |
|---|---|---|---|---|---|---|---|---|---|
| `min_ipae_coi` | +0.005 | 0.000 | 0.061 | 0.051 | **0.025** | 0.081 | 0.280 | 7/100 | 0.964 |
| `ptm_coi` | -0.100 | 0.000 | 0.628 | 0.000 | **0.000** | 1.000 | 2.000 | **66/100** | 0.983 |
| binder-only RMSD | +0.056 | +0.105 | 0.301 | 0.395 | **0.222** | 0.498 | 0.780 | 0/100 | 0.847 |
| `plddt_coi` | +0.036 | +0.055 | 0.358 | 0.328 | 0.195 | 0.561 | 1.370 | 2/100 | 0.980 |
| `ipae_coi` | +0.001 | -0.006 | 0.180 | 0.197 | 0.103 | 0.245 | 0.803 | 0/100 | 0.942 |

**AF3 is far quieter on good designs than 7B's figures suggest.** Against 7B (which sampled
pass/near-miss/fail alike): `min_ipae_coi` med \|d\| **0.025 vs 0.070**, max \|d\| **0.280 vs
11.015**; `ptm_coi` identical in **66/100 vs 36/100**. 7B's heavy tail was contributed almost
entirely by *bad* designs, which score erratically. Restricted to the shortlist there is no tail.
All five medians are ~0, so the repeat is an unbiased redraw, as in 7B.

### AF3 LEG STABILITY — 95/100
All 100 were AF3-pass originally (they are drawn from the both-pass set). On the repeat
**95 of 100 are still AF3-pass**; 5 verdicts changed. So the AF3 side of the shortlist is solid.

### THE NEAR-THRESHOLD QUESTION FLIPS SIGN — and both answers are right
| metric | near 1/3 | mid | far 1/3 | Spearman(dist,\|d\|) | p |
|---|---|---|---|---|---|
| `min_ipae_coi` | **0.055** | 0.025 | **0.015** | **-0.563** | **<0.001** |
| `ptm_coi` | 0.000 | 0.000 | 0.000 | -0.187 | 0.062 |
| binder-only RMSD | 0.287 | 0.198 | 0.195 | -0.153 | 0.129 |

7B reported `min_ipae_coi` Spearman **+0.220, p=0.028** — noise *bigger far* from the threshold —
and I concluded there that "the calibration worry was backwards: borderline designs are among the
more stable ones." **On the shortlist the correlation is -0.563, p<0.001: noise IS worse near the
threshold.**

Not a contradiction — a confound in 7B that this sample removes. 7B sampled across all three
verdicts, so its "far from threshold" third was dominated by the bad tail (`min_ipae_coi` out to
26.7), and bad designs are noisy for reasons that have nothing to do with distance from a cutoff.
Job 3 samples **only both-pass designs**, so every member is good and `min_ipae_coi <= 1.5`; with
the bad-design confound gone, the real within-population relationship shows up, and it is the
intuitive one. **Correct statement: across the whole campaign, noise tracks design quality, not
proximity to a threshold; within the passing population, proximity to the threshold is what
predicts noise.** The second is the one that matters for how solid a shortlist is.

Practical consequence for the shortlist: the designs most at risk of dropping out on a re-score
are exactly the ones sitting closest to a cutoff, so the 104 both-pass designs with `ptm_coi == 80`
(margin exactly 0, recorded at Job 6's representative selection) are the most fragile members —
`ptm_coi` moves by a full quantisation step in 34 % of repeats.

### Files
`work/job3/noise_af3.py`, `noise_af3.json`, `work/job3/rmsd/all.jsonl` (100 refolds).

## POST-MAINTENANCE QUEUE, staged and ready (2026-12-02 07:5x)
GPUs return **2026-12-03 08:00**; deadline Dec 11, so there is ample slack. Everything below is
already built and verified on CPU; each is one command. `work/postmaint/submit_all.sh {job6|job5|af2-job4}`.

| # | work | GPU-h | blocker |
|---|---|---|---|
| 1 | **Job 6 resubmit** — f=0.3, 186 both-pass reps, bond-clean stage | ~4.7 | none |
| 2 | **Job 5** — AF3 re-score control, 288 set-(e) reps x 6 seeds | ~3.3 | none; **not optional** after the Job 2 result |
| 3 | **AF2 on Job 4's 1,728 children** | ~3.6 | none |
| 4 | AF2 on Job 6's 1,116 children | ~2.4 | needs (1) |
| 5 | AF2 6-seed control on the 288 set-(e) reps | ~3.6 | none |
| | **total** | **~17.6** | |

New tooling, all syntax-checked, none run yet:
`work/postmaint/submit_all.sh` (the driver), `build_child_af2.sh` (a3m + pickle + length-shard),
`extract_child_seqs.py` (asserts the PD-L1 target is byte-identical in every child),
`shard_by_length.py`, `run_child_af2.sbatch` (generic, `TAG=` selects the set).
`build_8b_inputs.py` takes **positional** args (`seqs_json tmpl_cif a3m_dir pkl_dir`) — read from
its source, after I had first written invented `--seqs/--a3m-dir` flags into the driver.

## JOB 3 — AF2 HALF AND THE ANSWER: THE SHORTLIST IS 87 % REPRODUCIBLE (2026-12-02 07:5x)

AF2 re-score resumed at 64G as **20054455**, `COMPLETED 0:0`, **29:06**, **100/100**.
Safeguard: **0** logs containing `SUBMIT`/`COMPLETE:`/`api.colabfold`, **0** `uniref.a3m` under
`runs/job3/`. Nothing left the cluster. Metrics from `work/8c/af2_metrics.py`'s own `one()`,
unmodified; 100/100 parsed, 0 failures.

### AF2 NOISE on the same 100 both-pass designs (7B's table format)
| metric | mean d | med d | SD d | IQR d | med \|d\| | p90 \|d\| | max \|d\| | identical | Spearman |
|---|---|---|---|---|---|---|---|---|---|
| binder pLDDT | -2.307 | -0.048 | 9.364 | 0.378 | **0.175** | 1.556 | **58.074** | 0/100 | 0.847 |
| `pae_interaction` | +0.888 | -0.000 | 3.392 | 0.169 | **0.085** | 0.702 | **18.410** | 0/100 | 0.789 |
| binder RMSD vs design | +0.286 | +0.001 | 1.460 | 0.026 | **0.013** | 0.186 | **8.710** | 0/100 | 0.826 |

**AF2's noise is the most extreme-tailed quantity measured in this project.** The typical design
reproduces to **0.175 pLDDT points / 0.085 Å of pAE / 0.013 A of RMSD** — essentially exact — yet
the worst moves **58 pLDDT points**. Median \|d\| understates the tail by ~300x and SD overstates
the typical case by ~50x; both must be quoted, as in 7B.

This shape has a cause worth stating: with single-sequence input and **precomputed features**, the
only thing the re-score changed was `--random-seed` (0 -> 1), and with no MSA there are no MSA
clusters to resample. So almost all designs are reproduced to GPU numerical tolerance, and the few
large movers are genuinely **bistable** — a design where a numerical nudge flips which fold AF2
commits to. AF2's uncertainty here is concentrated in a handful of designs rather than spread
across all of them, which is the opposite of AF3's behaviour on bad designs (7B).

### THE ANSWER: HOW SOLID IS THE SHORTLIST
All 100 were both-pass originally. With **both** scorers independently re-drawn:

| | n |
|---|---|
| **still both-pass** | **87 / 100 = 87 %** |
| lost the AF2 leg only (still AF3-pass) | 8 |
| lost the AF3 leg only (still AF2-pass) | 5 |
| lost both | **0** |

So **~13 % of the shortlist is a coin-flip away from dropping out, and none of it collapses
completely.** Scaled to the final both-pass set, 1,981 designs / 193 folds implies roughly
**1,720 designs reproducibly both-pass**; the fold count is more robust than the design count,
because a fold survives if any of its members does and the median fold holds 10.3 designs.

### WHICH SCORER IS NOISIER? AF2, slightly — but only in verdicts, not in values
| | verdict flips / 100 | relative noise (med \|d\| as % of own median) |
|---|---|---|
| AF3 | **5 %** | `min_ipae` 1.2 %, `ptm` 0.0 %, binder RMSD 17.6 % |
| AF2 | **8 %** | pLDDT **0.18 %**, `pae_interaction` 1.98 %, binder RMSD 4.00 % |

AF2's *values* are 5-10x more reproducible than AF3's, yet AF2 flips **more** verdicts (8 vs 5).
Both facts come from the same tail: AF2 is near-exact on most designs and wildly bistable on a few,
and it is the few that cross thresholds. **Reporting "AF2 is noisier" without that decomposition
would be misleading** — on any given design AF2 is the steadier scorer.

### NEAR-THRESHOLD NOISE: AF2 AGREES WITH AF3 — worse near the cutoffs
| metric | near 1/3 | mid | far 1/3 | Spearman(dist,\|d\|) | p |
|---|---|---|---|---|---|
| binder pLDDT | 0.208 | 0.226 | **0.097** | **-0.311** | **0.002** |
| `pae_interaction` | 0.153 | 0.101 | **0.035** | **-0.311** | **0.002** |
| binder RMSD vs design | 0.033 | 0.011 | **0.006** | **-0.495** | **<0.001** |

All three negative and all significant, matching the AF3 half (`min_ipae_coi` -0.563). **Within the
passing population, both scorers are noisier near their own thresholds**, on every leg tested.
That is the opposite sign from 7B's single positive correlation, and the reconciliation is the one
given in the AF3 section: 7B's "far" third was the bad tail, not the comfortable interior.

### Files
`work/job3/noise_af2.py`, `noise_af2.json`, `noise_af3.py`, `noise_af3.json`,
`work/job3/rmsd/all.jsonl`, `runs/job3/af2_reseed/` (100 model_1 PDBs + scores).

---

## PHASE 10 — PHYSICS CHECK + PER-GROUP EPITOPE FILTER on the 1,981 both-pass designs
## (2026-12-05). CPU ONLY. No GPU job submitted, nothing generated.

**Status of the post-maintenance queue first, because it explains why this is a CPU-only phase:
NONE of Job 6, Job 5 or AF2-on-Job-4 was ever submitted.** GPUs came back 2026-12-03 08:00;
`sacct -S 2026-12-03` shows no PROJECT5 GPU job since **20054455** (Job 3's AF2 half, Dec 2
07:47). `work/postmaint/submit_all.sh` was staged on Dec 2 and never run — the previous session
ended before the window opened and nothing fires it automatically, the same class of failure as
`work/8b/auto_resume.sh` dying with its parent shell. Two days of GPU availability were lost.
Also still queued and unschedulable: **4 orphan concat jobs** (`20041096`, `20041100`,
`20041104`, `20041124`) sitting at `PENDING (BadConstraints)` since Dec 1 — dependents of arrays
that failed or were cancelled. They will never run and should be `scancel`-ed.

### SET and STRUCTURES
All **1,981** both-pass designs (every member of the 193 folds, not one per fold).
The set file `work/export/set_both_pass.json` was **not trusted on its own**: all six legs were
re-derived from `designs_long.csv` + `work/7c/binder_rmsd.csv` + `af2_metrics_all.csv`, and
**0 of 1,981 violate** `min_ipae_coi<=1.5 & ptm_coi>=80 & binder-only RMSD<=2.5 & binder
pLDDT>80 & pae_interaction<10 & binder RMSD<1.0`. Fold ids from
`_final_clusters.json['both_pass|POOLED']` (n=1981, 193 clusters), asserted.

Structures: `*_af3_ppi_refolded.cif`, the same coordinates the 8D epitope count used.
**These carry heavy atoms only — no hydrogens** (verified by element census), which is what
forces the heavy-atom H-bond surrogate below.

**Spot-check, 5 designs, refolded vs designed CIF** (`work/physics/spotcheck.py`; 5 picked
deterministically at evenly spaced count-of-22 ranks over the 1,981, both ends included):

| design | guidance | refolded | designed | d |
|---|---|---|---|---|
| `pdl1_71_95_focused_83_job3` | focused | 9 | 12 | **-3** |
| `pdl1_50_70_nohot_49_job2` | nohot | 14 | 15 | -1 |
| `pdl1_96_120_focused_258_job2` | focused | 15 | 15 | 0 |
| `pdl1_50_70_spread_92_job2` | spread | 18 | 18 | 0 |
| `pdl1_96_120_spread_68_job2` | spread | 22 | 21 | +1 |

**The numbers do not differ much: mean -0.6, max |d| 3, and 4 of 5 are within +-1.** The one
-3 is the worst-scoring design of the five (9/22), i.e. the designs where the two structures
disagree are the ones that were barely engaging the epitope anyway. Atom counts are identical
in both files for all five. The refolded count reproduced `epitope_counts.csv` exactly 5/5.

---

### PART A — epitope coverage out of all 22, hotspots INCLUDED

`count_of_22` from `work/export/epitope_counts.csv` = binder contacts (5.0 A heavy-atom, the
Phase 3 criterion) among the 22 PD-L1 residues PD-1 touches in 4ZQK, hotspots counted.

**Distribution over the 1,981:** min **9**, Q1 **14**, median **15**, Q3 **18**, max **22**,
mean 15.91, sd 2.52.

| value | 9 | 10 | 11 | 12 | 13 | 14 | 15 | 16 | 17 | 18 | 19 | 20 | 21 | 22 |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| designs | 1 | 3 | 18 | 90 | 219 | 341 | 348 | 238 | 183 | 161 | 137 | 153 | 75 | **14** |

**How many reach each value (>= v), and how many distinct folds those cover:**

| >= v | designs | % | folds | nohot d/f | focused d/f | spread d/f |
|---|---|---|---|---|---|---|
| 15 | 1309 | 66.1 % | 183 | 266 / 82 | 411 / 104 | 632 / 158 |
| 16 | 961 | 48.5 % | 175 | 132 / 59 | 214 / 79 | 615 / 158 |
| 17 | 723 | 36.5 % | 164 | 54 / 34 | 93 / 54 | 576 / 156 |
| 18 | 540 | 27.3 % | 149 | 17 / 11 | 28 / 19 | 495 / 146 |
| 19 | 379 | 19.1 % | 135 | **3 / 1** | 7 / 6 | 369 / 134 |
| 20 | 242 | 12.2 % | 108 | **0 / 0** | **1 / 1** | 241 / 108 |
| 21 | 89 | 4.5 % | 61 | 0 / 0 | 0 / 0 | 89 / 61 |
| 22 | 14 | 0.7 % | 13 | 0 / 0 | 0 / 0 | 14 / 13 |

**By guidance, all 1,981:**

| guidance | n | folds | min | Q1 | med | Q3 | max | mean |
|---|---|---|---|---|---|---|---|---|
| `nohot` | 561 | 114 | 10 | 13 | 14 | 15 | **19** | 14.47 |
| `focused` | 773 | 122 | 9 | 14 | 15 | 16 | **20** | 14.65 |
| `spread` | 647 | 158 | 12 | 18 | **19** | 20 | **22** | 18.67 |

### THE PER-GROUP BAR, and the reasoning behind it (recorded as instructed)

```
  nohot   >= 19       focused >= 20       spread  >= 21
```
**Reasoning, as specified by the user:** the three groups were not told the same amount, so a
single bar on a count out of 22 would reward the group that was handed the most answers.
Subtracting the clues each group was given — 0 hotspot residues for `nohot`, 3 (TYR56, MET115,
TYR123) for `focused`, 7 (THR20, ASP26, ILE54, VAL76, ARG113, MET115, LYS124) for `spread` —
the three bars require **19, 17 and 14** epitope residues found **unaided**. The bars are set so
that each group has to discover a comparable number of the epitope on its own, rather than be
credited for residues it was pointed at. (All 3 focused and all 7 spread hotspots lie inside the
22, so the subtraction is exact.)

| guidance | bar | hotspots given | unaided required | designs | of | % | folds | of |
|---|---|---|---|---|---|---|---|---|
| `nohot` | 19 | 0 | 19 | **3** | 561 | 0.5 % | **1** | 114 |
| `focused` | 20 | 3 | 17 | **1** | 773 | 0.1 % | **1** | 122 |
| `spread` | 21 | 7 | 14 | **89** | 647 | 13.8 % | **61** | 158 |
| **TOTAL** | | | | **93** | 1981 | **4.7 %** | **62** | 193 |

**No group has zero survivors**, so nothing was dropped. 93 >= 20, so Part B proceeded.

**BUT THE BAR DOES NOT EQUALISE THE GROUPS, AND THAT IS A RESULT, NOT A BUG.** It passes
`spread` at 13.8 %, `nohot` at 0.5 % and `focused` at 0.1 % — a 28-to-140-fold spread in pass
rate. The reason is visible in the by-guidance table: `spread` does not merely get credit for 7
given residues, it contacts **more of the whole epitope** (median 19/22 against 14 and 15). Its
median already sits 2 above the top of `nohot`'s interquartile range. So subtracting the clues
removes the bookkeeping advantage but not the real one — directing a binder at 7 widely spaced
anchors (mean side-chain spacing 15.0 A, 6A.2) makes it cover the face, and that coverage extends
past the anchors themselves. **Two further consequences, both of which must be stated with the
shortlist:**
- The 93 survivors are **89 spread / 3 nohot / 1 focused**, so any statement about them is mostly
  a statement about `spread`. Hence the confound-controlled second test in Part B.
- All **3 `nohot` survivors are the SAME fold (fold 80)**, and the single `focused` survivor is
  fold 71. So the filter leaves exactly **two** non-spread shapes in the whole campaign, and a
  final selection that must include a no-hotspot design has no choice of fold for it.

Files: `work/physics/build_master.py`, `master_bothpass.csv`, `partA.py`, `partA_summary.json`,
`partA_survivors.json`, `spotcheck.py`.

---

### PART B — interface physics

`work/physics/physics_worker.py`, freesasa **2.2.1** (built from source into a **separate**
venv `work/physics/.venv`, so the validated 164-package repo env is untouched), biotite 1.6.0.
Run on **all 1,981** rather than only the 93+200, because it costs nothing (**1,981/1,981
succeeded, 0 failures, 63 s wall on 8 cores, 180 MB peak RSS**) and it removes blanks from the
deliverable. Log `logs/physics/physics_run.log`.

**CONVENTIONS — every one stated so it can be checked:**

| # | measure | convention |
|---|---|---|
| — | SASA | freesasa defaults: **Lee & Richards** algorithm, probe **1.4 A**, 20 slices, 100 points; freesasa's own default **ProtOr** atomic radii (Tsai et al. 1999 JMB 290:253). No hydrogens added. |
| 1 | **buried surface area** | `dSASA = SASA(binder alone) + SASA(target alone) - SASA(complex)` — the **total** area buried on **both** partners (the quantity Rosetta InterfaceAnalyzer calls `dSASA`), **not** the one-sided patch. The binder-side share is reported separately as `bsa_binder` (it is close to half). |
| 2 | **interface H-bonds** | **heavy-atom surrogate.** Donor heavy atom D and acceptor A on **opposite** chains, `d(D,A) <= 3.5 A` AND `angle(antecedent(A)-A-D) >= 90 deg`. Donors = backbone N + ARG NE/NH1/NH2, LYS NZ, ASN ND2, GLN NE2, HIS ND1/NE2, TRP NE1, SER OG, THR OG1, TYR OH. Acceptors = backbone O + ASP OD1/OD2, GLU OE1/OE2, ASN OD1, GLN OE1, SER OG, THR OG1, TYR OH, HIS ND1/NE2. CYS SG and MET SD excluded as weak. |
| 3 | **salt bridges** | carboxylate O (ASP OD1/OD2, GLU OE1/OE2) to cationic N (ARG NE/NH1/NH2, LYS NZ, HIS ND1/NE2) across the interface, any atom pair **<= 4.0 A**, counted as unique **residue** pairs. |
| 4 | **hydrophobic fraction of buried binder area** | `sum(dSASA over binder C and S atoms) / sum(dSASA over all binder atoms)`. Polar/apolar by **element**: N,O polar; C,S apolar. |
| 5 | **buried unsatisfied polar atoms** | polar atom (N or O, **either** chain) with `dSASA > 0.1 A^2` AND `SASA in complex < 1.0 A^2` (interface-buried), having **no** H-bond partner within 3.5 A anywhere in the complex — intra-chain partners count, so a polar atom satisfied by its own chain is not flagged. Pairs <=2 covalent bonds apart (same residue; N(i)/O(i-1); O(i)/N(i+1)) excluded. Reported total and binder-side. |
| 6 | **make-ability** | binder only. net charge = `(#K+#R) - (#D+#E)`, **HIS excluded** (pKa ~6.0, largely neutral at pH 7) — stated rather than assumed. exposed hydrophobic fraction = of the binder's SASA **remaining** in the complex, the share from C and S (element-based, consistent with #4); a second column `exposed_hydrophobic_frac_sc` gives the share from **side-chain** atoms of A,V,L,I,M,F,W,Y,C, the more usual aggregation reading. free cysteines = binder CYS whose SG has no other SG within 2.5 A. longest run = longest run of one identical residue in the binder sequence. |

**Where the criteria come from, and what is mine**

STANDARD in the binder-design literature:
- **Buried / interface dSASA** — Cao, Coventry, Goreshnik et al. 2022, *Nature* **605**:551-560
  ("Design of protein-binding proteins from the target structure alone"); Rosetta
  InterfaceAnalyzer's `dSASA`.
- **Buried unsatisfied polar atoms** — a named, routine binder filter (`buns`) in the same
  Cao et al. 2022 pipeline.
- **Interface H-bond count** — routine (Rosetta `hbonds_int`). The **3.5 A** heavy-atom N/O...N/O
  cutoff is the conventional one (Baker & Hubbard 1984, *Prog Biophys Mol Biol* **44**:97-179);
  the acceptor-antecedent angle constraint follows McDonald & Thornton 1994, *JMB* **238**:777-793.
- **Salt bridges / ion pairs at 4.0 A** — Barlow & Thornton 1983, *JMB* **168**:867-885.
- **Apolar fraction of the buried interface** — routine as "apolar dSASA fraction"; interface
  hydrophobicity is a standard design criterion, though the exact denominator varies by author.
- **Shape complementarity** — Lawrence & Colman 1993, *JMB* **234**:946-950. **Not computed** (Part D).
- SASA machinery itself: Lee & Richards 1971 *JMB* **55**:379-400; freesasa, Mitternacht 2016
  *F1000Research* **5**:189.

MY OWN CONSTRUCTION, not taken from any paper:
- **The heavy-atom H-bond surrogate.** The refolded CIFs have no hydrogens, so the D-H...A angle
  cannot be applied. My count is therefore **permissive** relative to a full H-bond definition,
  and the absolute numbers are not comparable with a Rosetta `hbonds_int` on a protonated model.
  It is applied identically to every design, so the **comparison** between sets is sound.
- **The epitope coverage score** (`count_of_22`) and **the per-group bar** 19/20/21 with the
  clue-subtraction rationale. Entirely this project's; no paper grades binders this way.
- **The four make-ability flags as a panel.** Net charge is plain biochemistry and free
  cysteines are a standard practical worry, but my specific definitions (His excluded;
  element-based exposed hydrophobic fraction) and **longest same-residue run** are mine.
  A homopolymer run matters for gene synthesis, not as a published binder filter.
- **The spread-normalised worst-leg margin** used for ranking (Job 6).

**I have not converted any of these into a predicted binding strength, a ddG or a Kd, and they
do not support one.** They are geometry and composition on a *predicted* complex.

### SURVIVORS vs 200 RANDOM CONTROLS
Controls: 200 of the 1,888 designs that failed their group's bar, drawn with
`numpy.random.default_rng(20261205)` — seed recorded, sample in `partB_controls.json`.
Control mix 57 nohot / 81 focused / 62 spread; their `count_of_22` spans 10-20.
Test: Mann-Whitney U, two-sided. Medians shown, IQRs in `partB_stats.json`.

**TEST 1 — all 93 survivors vs the 200 controls**

| column | surv med | ctl med | diff | p |
|---|---|---|---|---|
| **bsa_total (A^2)** | **2137.9** | 1657.9 | **+480.0** | **9.9e-29** |
| **bsa_binder (A^2)** | **1089.1** | 848.4 | **+240.7** | **4.9e-30** |
| **n_hbonds_interface** | **15** | 11 | **+4** | **2.7e-14** |
| n_saltbridges_interface | 4 | 4 | 0 | 0.103 |
| **binder_buried_hydrophobic_frac** | **0.605** | 0.646 | **-0.040** | **4.0e-07** |
| **n_buried_unsat_polar** | **6** | 4 | **+2** | **5.5e-14** |
| **n_buried_unsat_polar_binder** | **2** | 1 | **+1** | **3.3e-07** |
| net_charge_pH7 | -10 | -8 | -2 | 4.7e-04 |
| exposed_hydrophobic_frac | 0.509 | 0.506 | +0.003 | 0.230 |
| exposed_hydrophobic_frac_sc | 0.128 | 0.130 | -0.002 | 0.785 |
| free_cysteines | 0 | 0 | 0 | 0.155 |
| longest_same_residue_run | 2 | 2 | 0 | 0.598 |

**TEST 2 — the confound control: `spread` only, 89 survivors vs 62 controls.**
Needed because 89/93 survivors are `spread`, so Test 1 is partly a comparison of guidance
settings rather than of the filter.

| column | surv med | ctl med | diff | p |
|---|---|---|---|---|
| **bsa_total** | **2144.8** | 1862.4 | **+282.4** | **4.6e-09** |
| **bsa_binder** | **1091.9** | 947.4 | **+144.4** | **2.3e-10** |
| **n_hbonds_interface** | **15** | 13.5 | **+1.5** | **5.5e-03** |
| n_saltbridges_interface | 4 | 4 | 0 | 0.331 |
| binder_buried_hydrophobic_frac | 0.606 | 0.617 | -0.011 | 0.050 |
| **n_buried_unsat_polar** | **6** | 4 | **+2** | **1.6e-05** |
| **n_buried_unsat_polar_binder** | **2** | 1 | **+1** | **4.0e-03** |
| net_charge_pH7 | -10 | -9 | -1 | 0.421 |
| exposed_hydrophobic_frac | 0.507 | 0.512 | -0.004 | 0.554 |
| free_cysteines | 0 | 0 | 0 | 0.358 |
| longest_same_residue_run | 2 | 2 | 0 | 0.698 |

Flag counts (Fisher exact): `>=1 free Cys` surv **18/93** vs ctl 26/200, p=0.163;
`longest run >=4` surv 2/93 vs 10/200, p=0.350; **`|net charge| >= 8` surv 66/93 (71 %) vs
107/200 (54 %), p=0.005.**

### ANSWER: THE SURVIVORS ARE BIGGER AND BETTER AIMED, NOT CLEANLY BETTER PROTEINS
Three columns move and keep moving after the guidance confound is removed, and **one of them is
in the wrong direction**:
- **Interface size is genuinely larger.** +480 A^2 total (+282 within `spread` alone), +4
  interface H-bonds (+1.5 within `spread`). Both at p<1e-8 in both tests. The survivors bury
  about **29 % more area** than a random both-pass design.
- **But they carry MORE buried unsatisfied polar atoms** — median 6 vs 4 overall and 6 vs 4
  within `spread`, p=1.6e-05 — and a **less hydrophobic** buried interface (0.605 vs 0.646,
  p=4e-07, though this one weakens to p=0.050 inside `spread`). `buns` is a filter designs are
  meant to *minimise*; on it the survivors are worse. The pattern is coherent: a binder told to
  reach seven widely spaced anchors builds a **larger, more polar** interface, which brings more
  H-bonds and more polar atoms it fails to satisfy.
- **Nothing distinguishes them on the make-ability panel** except net charge, where survivors are
  more acidic (median -10, and 71 % carry |q| >= 8). Salt bridges, exposed hydrophobicity, free
  cysteines and homopolymer runs are indistinguishable (p >= 0.155).

So the honest answer to "better proteins or only better aimed" is: **better aimed, and bigger,
with a measurably less well satisfied interface.** On the one physics column that is a standard
pass/fail design filter in its own right (`buns`), the epitope filter selects *against* quality.
The epitope bar and the physics do **not** agree, and the shortlist below is chosen on both
rather than on epitope coverage alone.

Caveat on the interface-size result: part of it is length. Survivors skew long (the `spread`
96-120 cell dominates), and BSA grows with binder length. Within `spread` the effect halves
(+480 -> +282) but does not vanish, so it is not purely a length artifact. It was not regressed
out; that is the remaining confound.

Files: `work/physics/physics_worker.py`, `physics_all1981.csv`, `partB_stats.py`,
`partB_stats.json`, `partB_controls.json`, `logs/physics/physics_run.log`.

---

### PART C — the deliverable

**`<PROJECT_ROOT>/work/physics/bothpass_physics.csv`
— 476,695 bytes read off disk with `stat -c %s`, 1,982 lines = header + 1,981 rows, 29 columns,
sorted by `bsa_total` descending.**

One row per design for **all 1,981** both-pass designs; because the physics ran on every one of
them the 200 controls are a **labelled subset** (`in_control_200`) rather than extra rows, and
no cell is blank. Columns: `design_id, cell, guidance, length_bin, binder_length, fold_id,
count_of_22, group_bar, passed_group_bar, in_control_200, bsa_total, bsa_binder,
n_hbonds_interface, n_saltbridges_interface, binder_buried_hydrophobic_frac,
n_buried_unsat_polar, n_buried_unsat_polar_binder, net_charge_pH7, exposed_hydrophobic_frac,
exposed_hydrophobic_frac_sc, free_cysteines, longest_same_residue_run, af3_min_ipae_coi,
af3_ptm_coi, af3_binder_only_rmsd, af2_binder_plddt, af2_pae_interaction, af2_binder_rmsd,
binder_seq`.
Also written: `work/physics/survivors_ranked.csv` (the 93, with the worst-leg margin appended).

The top 30 survivors by buried area are **30/30 `spread`, covering 29 of 62 folds**, with
`count_of_22` 21-22 and `bsa_total` 2187-2613 A^2 — the table is in the session transcript and
reproducible by filtering the CSV on `passed_group_bar==1`.

### A DEFENSIBLE FINAL 3 — three folds, one with no hotspots
Ranked on robustness (the spread-normalised worst-leg margin, which Job 3 showed is what
predicts surviving a re-score: within the passing population both scorers are noisiest near
their own thresholds) **and** on the physics, not on epitope coverage alone.

| | design | fold | guid | L | c22 | BSA tot | HB | SB | buns (binder) | q | margin |
|---|---|---|---|---|---|---|---|---|---|---|---|
| 1 | **`pdl1_71_95_spread_105_job2`** | 102 | spread | 87 | 21 | **2396.5** | 19 | 7 | 8 (2) | -8 | **2.20** |
| 2 | **`pdl1_50_70_spread_11_job2`** | 147 | spread | 68 | 21 | 2311.6 | 19 | 4 | **3 (2)** | -9 | 1.20 |
| 3 | **`pdl1_71_95_nohot_201_job0`** | 80 | **nohot** | 90 | 19 | 2070.1 | 11 | 3 | 8 (4) | **-5** | 1.00 |

1. **`pdl1_71_95_spread_105_job2`** — the largest buried area of all 93 (2,396 A^2) and the best
   AF2 numbers in the entire shortlist (binder pLDDT **97.10**, pae_interaction **3.38**, binder
   RMSD **0.30 A**), AF3 ptm 91, min_ipae 0.83, binder-only RMSD 0.56 A. Robustness margin
   **2.20 IQRs, 2nd of 93**. No free cysteine, longest run 2, net charge -8. 19 interface H-bonds
   and 7 salt bridges. Weakness: 8 buried unsatisfied polars (2 of them on the binder).
2. **`pdl1_50_70_spread_11_job2`** — a different fold and a different length class: **68
   residues**, the shortest of the three, which matters for synthesis and expression. It has the
   **cleanest interface of any high-BSA survivor**: 2,312 A^2 buried, 19 H-bonds, and only **3**
   buried unsatisfied polar atoms against the survivor median of 6. Margin 1.20 IQRs, no free Cys.
3. **`pdl1_71_95_nohot_201_job0`** — the no-hotspot requirement, and the strongest possible one:
   it reaches 19/22 of the epitope with **no clues at all**, which is the single best unaided
   epitope discovery in the campaign (it also topped the 8D non-hotspot ranking at 19). Net charge
   **-5**, the mildest of every non-spread survivor and well clear of the |q|>=8 flag that 71 % of
   survivors trip. Weaknesses, stated: only 11 interface H-bonds, 8 buried unsatisfied polars
   (4 on the binder), and **fold 80 is the only fold in which any `nohot` design survives**, so
   there is no alternative shape for this slot.

Why these three rather than the top three by any single column:
- **Three distinct folds (102, 147, 80)**, so one bad shape cannot sink all three — which is the
  real risk here, given that 21 folds carry half the campaign's passes (7C).
- **Three length classes** (87, 68, 90 residues; two length bins) and both guidance regimes.
- Every one has a worst-leg margin **>= 1.0 IQR**, so none is a `ptm_coi == 80` boundary case —
  and 104 of the 1,981 both-pass designs *are* exactly on that boundary, where Job 3 measured
  `ptm_coi` moving a full quantisation step in 34 % of repeats.

Alternates, with the trade-off named rather than hidden:
- **`pdl1_96_120_spread_226_job1`** (fold 92, L=119) is the **most robust design of all 93**
  (margin **2.53**), has AF3 `ptm_coi` **93** — the campaign maximum — and is the only candidate
  with **zero binder-side** buried unsatisfied polars. It would also complete all three length
  bins. It was not chosen only because it carries **1 free cysteine**, a real expression liability;
  if a C->S substitution is acceptable it is arguably the better lead than #1.
- **`pdl1_96_120_nohot_42_job1`** is the alternative no-hotspot pick: better margin (1.16 vs 1.00)
  and half the unsatisfied polars (4 vs 8), but 424 A^2 less buried area, 117 residues, and the
  same fold 80 — so it is a swap, not an addition.
- **`pdl1_50_70_spread_88_job2`** has the only **zero** buried-unsatisfied-polar interface among
  high-BSA survivors (2,208 A^2, 23 H-bonds) but sits at `ptm_coi` exactly 80, margin **0.00**,
  i.e. a coin flip away from leaving the set. Excluded for that reason alone.

**No Kd, affinity or binding-strength estimate is offered for any of these**, and none of the
numbers above supports one.

---

### PART D — SHAPE COMPLEMENTARITY: STOPPED, as instructed. PyRosetta is not here.

Checked before spending anything:

| check | result |
|---|---|
| `module avail` / `module spider pyrosetta` | only `rosettafold/v1.1.0`; **no pyrosetta module** |
| `pyrosetta`, `InterfaceAnalyzer`, `rosetta_scripts`, `sc` on PATH | **none** |
| `import pyrosetta` in `/usr/bin/python3`, the repo `.venv`, the physics venv | **ModuleNotFoundError** in all three |
| `/cluster/software/conda-envs-global/rosetta_1_2025` | it is a **RoseTTAFold** env (`miniconda3` + envs `folding`, `RoseTTAFold`); `import pyrosetta` fails from its base python and no `site-packages/pyrosetta*` exists anywhere under it. The `run_pyrosetta_ver.sh` in it is RoseTTAFold's PyRosetta-refinement *wrapper*, not an install. |
| user conda envs (`<USER_SCRATCH>/envs/*`) | 12 envs, none with pyrosetta |
| licence on this account | **none found** — no `~/.pyrosetta*`, no credentials anywhere in the project |
| `pypi.org/simple/pyrosetta/` | **HTTP 404** — PyRosetta is not on PyPI |
| `graylab.jhu.edu` release archive | reachable (200) but the wheels sit behind **licensed credentials** (academic licence, username/password issued by the Rosetta Commons) |

**So PyRosetta is not trivially installable: it needs a licence this account does not hold, and
the download is credentialed. I stopped rather than pursue it.** `sc` was therefore not computed,
and no substitute was silently swapped in.

**What is already available instead, one command away, if you want a complementarity number:**
the repo itself ships a **Contact Molecular Surface** implementation at
`RFD4-Proteina/src/rfproteina/metrics/physics/contact_ms/` — a Python port of Longxing Cao's
C++ CMS, with a **NumPy CPU backend by default** (`calculate_contact_ms(...)`, `device=None`),
Lawrence & Colman 1993 radii, already inside the validated venv. CMS is the measure the
binder-design field now uses **in place of** shape complementarity (Cao et al. 2022; Coventry
thesis 2021 §6.2, which is exactly the SASA-vs-SC-vs-CMS comparison), and it gives per-atom
contributions that `sc` does not. **Not run** — substituting a different measure for the one
asked for is your call, not mine.

### Files added this phase
`work/physics/.venv/` (separate: freesasa 2.2.1, biopython 1.88, biotite 1.6.0, scipy 1.18.1,
numpy 2.5.5 — the repo's own env was NOT modified), `build_master.py`, `master_bothpass.csv`,
`spotcheck.py`, `partA.py`, `partA_summary.json`, `partA_survivors.json`,
`physics_worker.py`, `physics_all1981.csv`, `partB_stats.py`, `partB_stats.json`,
`partB_controls.json`, `partC_csv.py`, **`bothpass_physics.csv`**, `final3.py`,
`survivors_ranked.csv`; `logs/physics/physics_run.log`. Backup `CLAUDE.md.bak.1205`.

---

## PHASE 10 ADDITIONS — IN PROGRESS, STOPPED MID-WAY ON A USAGE LIMIT (2026-12-05 ~13:5x)
Everything below is finished and on disk. The analysis/report step was NOT reached.

### GPU QUEUE FINALLY SUBMITTED (the Dec-3 miss, closed)
`scancel 20041096 20041100 20041104 20041124` — the four orphan `BadConstraints` concats, gone.

| what | job ids | state at stop |
|---|---|---|
| **Job 6** f=0.3, 186 both-pass reps | **20084681**`_[0-5]` + concat **20084682** | 3 RUNNING, 3 pending |
| **Job 5** AF3 re-score control, 288 set-(e) reps x 6 seeds | **20084683 / 85 / 87 / 89 / 91 / 93**`_[0-3]` (+ concats `…84/86/88/90/92/94`) | pending |
| **AF2 on Job 4's 1,728 children** | **20084746**`_[0-3]` | pending |

**BUG FOUND AND FIXED in the staged driver.** `work/postmaint/build_child_af2.sh` set
`PY=$P5/RFD4-Proteina/.venv/bin/python` and used it for all three steps, but
`work/8b/build_8b_inputs.py` imports `colabfold.batch`, which exists **only** in
`<USER_SCRATCH>/envs/colabfold` — so step 2 died with `ModuleNotFoundError: No module named
'colabfold'`. Patched to use `CFPY=<PROJECT_ROOT>/.../envs/colabfold/bin/python` for that step
only, with an up-front `import colabfold.batch` guard. Rebuild then succeeded:
1,728 a3m + 1,728 pickles, target template computed once (`domain ['4zqk_A']`, 115/115,
maskSum 874), **binder mask asserted 0 for all 1,728**, sharded by total length into 4
(165-174 / 174-189 / 190-210 / 211-235).

### ALL THREE GPU JOBS COMPLETED (2026-12-05, same evening) — the Dec-3 miss is closed
| job | result |
|---|---|
| **Job 6** `20084681_[0-5]` + concat | all `COMPLETED 0:0`, 14:30-17:22 per task. **1,116 children** in `runs/job6/pd03/inference_metrics/per_example_metrics.csv` — 186 reps x 6, f=0.3, inline AF3. The bond-violation fix held: no `ValidateBatchInvariants` failure. |
| **Job 5** `20084683/85/87/89/91/93_[0-3]` | all `COMPLETED 0:0`, 6:49-11:23 per task. **288 rows x 6 seeds = 1,728 refolds**, one CSV per seed under `runs/job5/seed8000X/evaluation_metrics/`. Set (e) now HAS its re-score control. |
| **AF2 on Job 4's children** `20084746_[0-3]` | all `COMPLETED 0:0`, 49:17-1:07:23. **1,728 / 1,728** `.done.txt` and **1,728 model_1 PDBs**. Network safeguard clean: **0** logs containing `SUBMIT`/`COMPLETE:`/`api.colabfold`, **0** `uniref.a3m` under `runs/job4af2/`. Nothing left the cluster. Job 4's crossover is now reportable. |

None of these three is analysed yet — that is the next piece of work, separate from the
Phase 10 additions below.

### 1. THE 4ZQK REFERENCE ROW — DONE (`work/physics/ref4zqk.json`)
4ZQK chain A (PD-L1) as target, chain B (PD-1) as binder, through `physics_worker2.one()`,
identical cutoffs and conventions. Chain A is byte-identical to the project's target
sequence (asserted); PD-1 is 106 modelled residues. **PD-1 binds PD-L1 at Kd = 8.2 uM
(Cheng et al., J Biol Chem 2013, 288:11771-11785, SPR).** Recorded for context only — no
design is converted to an affinity anywhere in this project.

| column | 4ZQK natural | set A survivors (median) | set A all 1,981 (median) |
|---|---|---|---|
| binder length | 106 | — | — |
| **count_of_22** | **22 (by construction)** | 21 | 15 |
| **bsa_total (A^2)** | **1570.6** | 2137.9 | 1657.9* |
| bsa_binder | 804.1 | 1089.1 | 848.4* |
| **n_hbonds_interface** | **14** | 15 | 11* |
| n_saltbridges_interface | 2 | 4 | 4* |
| binder_buried_hydrophobic_frac | 0.561 | 0.605 | 0.646* |
| **n_buried_unsat_polar** | **2** | 6 | 4* |
| n_buried_unsat_polar_binder | 2 | 2 | 1* |
| **net_charge_pH7** | **+2** | **-10** | -8* |
| exposed_hydrophobic_frac | 0.604 | 0.509 | 0.506* |
| free_cysteines | 0 | 0 | 0 |

\* the 200-control medians, which stand in for "a random both-pass design" here.

Three things this row settles immediately:
- **The designs bury MORE area than the natural complex** (2,138 vs 1,571 A^2 for the
  survivors, +36 %). Unsurprising for a 8.2 uM natural pair, and it means interface size is
  not what separates the designs from nature.
- **Nature is cleaner on the one standard pass/fail column.** `n_buried_unsat_polar` is
  **2** in the crystal against a survivor median of **6** and a both-pass median of 4. So
  the Part B finding — the epitope filter selects designs with *more* unsatisfied buried
  polars — is not an artifact of my cutoffs: the natural interface scores better than every
  quartile of the designed population on it.
- **Charge is the clearest make-ability gap.** PD-1 is **+2**; the survivors median **-10**
  and 71 % of them carry |q| >= 8.

Caveats recorded with the row: it is a **crystal**, not a prediction, so not strictly
commensurable with predicted complexes; 4ZQK chain A is **missing side-chain heavy atoms for
13 residues**, one of them the interface residue ARG125 (7/11 atoms present), so every
contact-based column is a slight **under**-estimate; and `count_of_22 = 22` is the
definition's fixed point (the 22 were *defined* as PD-L1 residues within 5.0 A of PD-1 in
this structure), asserted as a self-consistency check, not reported as a result.

### 2. CMS — RUNNING, not yet collected
`work/physics/cms_worker.py` + `run_cms.sbatch`, **job 20084871**`_[0-7]`, partition
`general`, 16 CPUs x 8 tasks, no GPU. Measured cost **8.2 s per complex** on one core
(NumPy/Connolly backend; the torch CPU backend is the same speed, 7.5 s), so 6,648
complexes = ~15 core-hours = ~7 min per task on 128 cores. Writes
`work/physics/cms_shards/cms_{0..7}.csv`.
Uses the repo's own port at `src/rfproteina/metrics/physics/contact_ms/`, Lawrence & Colman
1993 radii, **nothing installed**. Two values per complex because they are not equal:
`cms_binder_side` (dots on the binder weighted by proximity to the target — the orientation
the field uses) and `cms_target_side`. Spot value on
`pdl1_96_120_spread_226_job1`: binder-side **747.4 A^2**, target-side **750.1 A^2**.
**CMS IS NOT SHAPE COMPLEMENTARITY** — `sc` (Lawrence & Colman 1993, JMB 234:946-950) is a
dimensionless 0-1 correlation of surface normals; CMS is a distance-weighted **area** in
A^2, `sum_i area_i * exp(-w d_i^2)`. The field moved to CMS because `sc` returns one number
with no per-atom attribution and is insensitive to interface **size** (Cao et al. 2022,
Nature 605:551-560; Coventry thesis 2021 §6.2). They do not convert into one another.

### 3. THE FIVE SETS — DEFINED AND MEASURED (`work/physics/sets.csv`, 6,647 rows)
Sizes reproduce the brief exactly, asserted: **A 1,981 · B 797 · C 1,909 · D 1,028 ·
E 932**. Coordinate rule applied as instructed — each set measured on a scorer that
**accepted** it: A, B, D, E on **AF3 refolded**; **C on the AF2 model_1 predictions**
(`runs/8b/shard*`, `runs/8c/shard*`, matched on `_model_1_seed_`, 9,900 indexed).
E = the 932 of Job 1's 1,382 children with `af2_pass=1`, measured on their own child
refolded CIFs under `runs/pd/{f03,f05,f07}/`.

**Overlap, stated rather than hidden: C and D share 574 designs** (55 % of the AF3
near-misses pass the AF2 filter outright). A, B and D are mutually disjoint by construction;
E is children, so disjoint from all of them. The sets are **not merged**.

**Fold identity is scorer-independent here, and that is deliberate:** every fold count in
this project comes from `work/7c/chains_pdb/`, which `work/7c/extract_binder.py` builds from
the **DESIGNED** complex, not the refold ("which is what the repo clusters"). So the
coordinate rule governs the *measurement* and not fold identity, and fold ids stay
comparable with the campaign's 193 / 149 / 214 / 130.

Done so far:
- `physics_worker2.py` — the Part B panel generalised to read `.pdb` as well as `.cif`,
  plus the crystal's author numbering. **Proved identical** to `physics_worker.py` on CIF
  input: 40 set-A designs x 17 columns, **0 differences** (`verify_worker2.py`).
- `physics_BCDE.csv` — physics on sets B, C, D, E: **4,666 / 4,666, 0 failures**, 2:19 wall.
  (Set A's is already `physics_all1981.csv`.)
- `epitope_sets.csv` — epitope count out of 22 on each set's own coordinates:
  **6,647 / 6,647, 0 failures**. Free consistency check passed: for the AF3-measured sets
  (A+B+D = 3,806 designs) the recomputed `count_of_22` equals
  `work/export/epitope_counts.csv` with **0 differences**.

### NOT DONE — the remaining work, in order  **[ALL SIX ITEMS NOW DONE — see the next
### section, PHASE 10 ADDITIONS COMPLETE. The list is left as written, for the record.]**
1. **Collect CMS** from `work/physics/cms_shards/` (job 20084871) and correlate with
   buried area, as asked.
2. **`a_on_af2.py`** — set A recomputed on AF2 coordinates, 100 designs (script written and
   was running when the limit hit; it writes `a_on_af2.csv` / `.json`).
3. **Clustering**: designed binder chains for the 932 set-E children (must use `PDBFile`,
   not `CIFFile` — the Phase 8C writer bug), then per-set clusterings for fold counts and
   **one union clustering of all ~6,073 distinct designs** for a common frame, which is the
   only valid way to say which folds are private to a set versus already in A's 193
   (separate `easy-cluster` runs produce incomparable ids, and its greedy set-cover makes
   counts non-monotone under filtering — 8C-pre).
4. **Per-set reporting**: epitope distribution, how many clear 19/20/21 by guidance, physics
   medians against set A and against the 4ZQK row, private vs shared folds.
5. **The question that matters** — which designs in B/C/D/E beat A's survivors on physics
   while also covering the epitope well, named.
6. **The CSV.** Plan: a **second** file `work/physics/sets_physics.csv` covering all five
   sets with `set` and `measure_source` columns plus the REF row, leaving
   `bothpass_physics.csv` as the set-A-only deliverable already reported. Nothing is to be
   ranked across sets without the set label attached.

---

## PHASE 10 ADDITIONS COMPLETE — CMS, the 4ZQK reference row, and the five sets
## (2026-12-05). CPU only.

All six items of the preceding "NOT DONE" list are done. Deliverable is a **SECOND CSV**,
not an extension of `bothpass_physics.csv` — reason below.

### CMS: collected, and it is NOT shape complementarity
`work/physics/cms_worker.py`, 32 array tasks (`20086255_[0-31]`, all `COMPLETED`),
**6,647/6,647 complexes + 1 REF row = 6,648 rows**, 0 failures. Repo's own port at
`src/rfproteina/metrics/physics/contact_ms/`, Lawrence & Colman 1993 radii, NumPy CPU
backend — **nothing installed**.

**CMS is not `sc`.** `sc` (Lawrence & Colman 1993, JMB 234:946-950) is a dimensionless
0-1 correlation of surface normals; CMS is a distance-weighted **area**,
`sum_i area_i * exp(-w d_i^2)`, in A^2. They do not convert into one another. The field
moved to CMS because `sc` collapses an interface to one number with no per-atom
attribution and is insensitive to interface **size** (Cao, Coventry, Goreshnik et al.
2022, Nature 605:551-560; Coventry thesis 2021 §6.2). Two values per complex, because
they are not equal: `cms_binder_side` (dots on the binder weighted by proximity to the
target — the orientation the field uses) and `cms_target_side`.

**CMS vs buried area, Spearman, within each set:**

| set | vs `bsa_total` | vs `bsa_binder` |
|---|---|---|
| A (1,981) | **+0.964** | +0.958 |
| B (797) | +0.968 | +0.962 |
| C (1,909) | +0.952 | +0.948 |
| D (1,028) | +0.962 | +0.956 |
| E (932) | +0.969 | +0.966 |

**rho +0.95 to +0.97 in every set: on this population CMS is very nearly a restatement of
buried area and adds almost no independent information.** That is worth saying plainly —
it was run because it was asked for and because it is the field's current measure, but it
did not separate any design that BSA did not already separate. 4ZQK natural:
`cms_binder_side` **443.5**, `cms_target_side` 466.3, against a set-A median of 486.9 and
an A-survivor median of **633.9**.

### FAILURE: the first CMS array died three ways at once
`20084871_[0-7]`, 16 CPUs x 8 tasks, **TIMEOUT at 2 h with zero output.** Three separate
faults, all diagnosed from the logs:
1. **`nproc` printed 1.** On this cluster the batch step is confined to one CPU even with
   `--cpus-per-task=16`, so `Pool(16)` oversubscribed a single core. (`nproc` is 8 in an
   interactive allocation, which is where every earlier CPU phase was measured — the same
   class of error as "a rate measured on a dedicated node does not transfer to a concurrent
   array" and "an A100 rate does not transfer to a MIG slice". Third time, same direction.)
2. **322 oom-kill events**, MaxRSS 24,707,568K against `--mem=24G` — 16 surface
   calculators do not fit.
3. **The CSV was written only at the end**, so the timeout lost every completed result —
   the same failure mode as the Job 2 task that died and lost metrics for work it had done.
Fixed by one process per task, 32 tasks, `--mem=12G`, `--time=04:00:00`, and incremental
`writerow` + `flush` + skip-already-written resume. The rewritten worker is resumable.

### THE 4ZQK REFERENCE ROW (`work/physics/ref4zqk.json`)
4ZQK chain A (PD-L1) as target, chain B (PD-1, 106 modelled residues) as binder, through
the identical panel, cutoffs and conventions. Chain A asserted byte-identical to the
project's target sequence; `count_of_22 = 22` asserted as the definition's fixed point.
**PD-1 binds PD-L1 at Kd = 8.2 uM (Cheng et al., J Biol Chem 2013, 288:11771-11785, SPR)
— recorded for context only. No design in this project is converted to an affinity.**

Caveats recorded with the row: it is a **crystal**, not a prediction, so not strictly
commensurable with predicted complexes; chain A is **missing side-chain heavy atoms for 13
residues**, one of them the interface residue ARG125 (7/11 atoms present), so every
contact-based column is a slight **under**-estimate.

### COORDINATE RULE (stated, as instructed)
Each set is measured on the coordinates of **a scorer that accepted it**:
**A, B, D, E on the AF3 refolded complexes; C on the AF2 `model_1` predictions.**
Set E is measured on its own children's AF3 refolds under `runs/pd/{f03,f05,f07}/`.

**Fold identity is deliberately NOT governed by that rule.** Every fold count in this
project comes from `work/7c/chains_pdb/`, which is built from the **DESIGNED** complex,
because that is what the repo clusters. So the coordinate rule governs the *measurement*
only, and fold ids stay comparable with the campaign's 193/149/214/130.

### Does set A shift when measured on AF2 coordinates? NO (100 designs)
`work/physics/a_on_af2.{csv,json}`, 100 set-A designs at evenly spaced `bsa_total` ranks
including both ends.

| column | AF3 med | AF2 med | med d | med \|d\| | Spearman | Wilcoxon p |
|---|---|---|---|---|---|---|
| bsa_total | 1644.45 | 1674.47 | +29.82 | 56.84 | **0.954** | 4.65e-04 |
| bsa_binder | 840.10 | 854.92 | +17.28 | 29.12 | 0.936 | 4.71e-04 |
| n_hbonds_interface | 11 | 11 | 0.000 | 2.000 | 0.661 | 0.968 |
| n_saltbridges_interface | 3 | 3.5 | 0.000 | 1.000 | 0.697 | 0.946 |
| binder_buried_hydrophobic_frac | 0.645 | 0.644 | -0.000 | 0.019 | 0.876 | 0.744 |
| n_buried_unsat_polar | 4 | 4 | 0.000 | 2.000 | 0.437 | 0.669 |
| exposed_hydrophobic_frac | 0.507 | 0.502 | -0.003 | 0.008 | 0.941 | 3.25e-03 |
| count_of_22 | 16 | 16 | 0.000 | 1.000 | 0.874 | 0.304 |

**No column changes its median by anything that matters.** The two area columns are
significantly but tinily larger on AF2 coordinates (+30 A^2 = +1.8 %, p=5e-4 only because
the shift is consistent), and `exposed_hydrophobic_frac` moves 0.003. Spearman 0.87-0.95
on the continuous columns. The discrete counts shift by **exactly 0** in median, with
med |d| of one or two units — i.e. the choice of scorer's coordinates is a smaller source
of variation than the within-scorer reroll noise Job 3 measured. **So set C's numbers
being on AF2 coordinates does not make it incomparable with the rest.**

### THE FIVE SETS
`work/physics/sets.csv`, 6,647 rows. Sizes asserted against the brief:
**A 1,981 · B 797 · C 1,909 · D 1,028 · E 932.** Physics on B/C/D/E: **4,666/4,666, 0
failures** (A's was already `physics_all1981.csv`). Epitope on all five: **6,647/6,647, 0
failures**, with a free cross-check — for the AF3-measured sets (A+B+D = 3,806 designs) the
recomputed `count_of_22` equals `work/export/epitope_counts.csv` with **0 differences**.

**Overlap stated rather than hidden: C and D share 574 designs** (55 % of the AF3
near-misses pass the AF2 filter outright). A, B and D are mutually disjoint by
construction; E is children, so disjoint from all of them. **The sets are not merged.**

#### Epitope distribution, each set on its own coordinates
| set | n | source | folds | min | Q1 | med | Q3 | max | mean |
|---|---|---|---|---|---|---|---|---|---|
| **REF** | 1 | crystal | — | — | — | **22** | — | — | — |
| A | 1981 | AF3 refolded | 193 | 9 | 14 | 15 | 18 | 22 | 15.91 |
| B | 797 | AF3 refolded | 157 | **0** | 14 | **16** | **19** | 22 | **16.44** |
| C | 1909 | AF2 model_1 | 222 | 9 | 14 | 15 | 18 | 22 | 15.69 |
| D | 1028 | AF3 refolded | 130 | **0** | 14 | 15 | 17 | 22 | 15.56 |
| E | 932 | AF3 refolded | **99** | 10 | 14 | 15 | 18 | 22 | 15.92 |

**Set B — AF3 pass, AF2 fail — has the BEST epitope coverage of any set, better than the
both-pass set A** (median 16 vs 15, mean 16.44 vs 15.91). The designs AF2 rejected are not
worse-aimed; if anything they are better-aimed.

#### Designs clearing their GROUP'S bar (nohot>=19 / focused>=20 / spread>=21)
| set | nohot pass/n (folds) | focused pass/n (folds) | spread pass/n (folds) | TOTAL designs (folds) |
|---|---|---|---|---|
| A | 3/561 (1) | 1/773 (1) | 89/647 (61) | **93 (62)** |
| B | 1/186 (1) | 1/237 (1) | 66/374 (48) | **68 (49)** |
| C | 6/537 (6) | 0/733 (0) | 64/639 (49) | **70 (53)** |
| D | 4/289 (4) | 0/415 (0) | 32/324 (27) | **36 (29)** |
| E | 6/243 (2) | 0/364 (0) | 32/325 (18) | **38 (20)** |

The Part A pattern repeats in every set: survivors are overwhelmingly `spread`, and
`focused` essentially never clears 20 (1, 1, 0, 0, 0 across the five sets).

#### Physics medians, against set A and against the natural complex
p = Mann-Whitney two-sided, whole set vs whole set A. \* <0.05 \*\* <0.01 \*\*\* <0.001

| column | **4ZQK** | A all | A surv | B | C | D | E |
|---|---|---|---|---|---|---|---|
| bsa_total | **1570.59** | 1644.51 | 2137.87 | 1716.23\*\*\* | 1619.72\*\* | 1592.14\*\*\* | 1618.59 |
| bsa_binder | 804.08 | 837.07 | 1089.06 | 871.38\*\*\* | 826.78\*\*\* | 807.75\*\*\* | 821.99\* |
| n_hbonds_interface | **14** | 11 | 15 | 12\*\*\* | 10\*\*\* | 11\*\*\* | 11 |
| n_saltbridges_interface | **2** | 4 | 4 | 3\*\*\* | 3\*\*\* | 3\*\*\* | 3\* |
| binder_buried_hydrophobic_frac | **0.561** | 0.637 | 0.605 | 0.628\*\*\* | 0.624\*\*\* | 0.625\*\*\* | 0.627\*\* |
| **n_buried_unsat_polar** | **2** | 3 | **6** | 4\*\*\* | 4\*\*\* | 4\*\*\* | 4\*\*\* |
| n_buried_unsat_polar_binder | 2 | 1 | 2 | 1\*\*\* | 1\*\*\* | 2\*\*\* | 1\*\*\* |
| **net_charge_pH7** | **+2** | -8 | **-10** | -7\*\*\* | -7 | -6\*\*\* | -7\*\* |
| exposed_hydrophobic_frac | **0.604** | 0.504 | 0.509 | 0.510\*\*\* | 0.501\*\*\* | 0.510\*\*\* | 0.505\* |
| free_cysteines | 0 | 0 | 0 | 0 | 0\*\* | 0\* | 0 |
| longest_same_residue_run | 2 | 2 | 2 | 2\* | 2\*\* | 2\*\*\* | 2 |
| cms_binder_side | **443.54** | 486.95 | 633.91 | 507.84\*\*\* | 457.84\*\*\* | 462.32\*\*\* | 474.50\*\* |
| cms_target_side | 466.31 | 492.27 | 633.74 | 510.63\*\*\* | 463.82\*\*\* | 467.10\*\*\* | 480.59\*\* |

Three things the reference row settles:
- **Every set buries MORE area than the natural complex** (1,593-1,716 A^2 against 1,571,
  and the A survivors 2,138 = **+36 %**). For a 8.2 uM natural pair that is unsurprising,
  and it means interface size is not what separates these designs from nature.
- **Nature is cleaner on the one standard pass/fail column.** `n_buried_unsat_polar` is
  **2** in the crystal, 3-4 across the sets, and **6** among the A survivors. So the
  Part B finding — the epitope bar selects designs with *more* unsatisfied buried polars —
  is not an artifact of my cutoffs: the natural interface beats every quartile of the
  designed population on it.
- **Charge is the clearest make-ability gap.** PD-1 is **+2**; every designed set is
  -6 to -8 and the A survivors -10, with |q| >= 8 in 71 % of them.
- `b` is the strongest set on physics as well as on epitope: it leads every set on
  `bsa_total`, `bsa_binder`, `n_hbonds_interface` and both CMS columns, all p<0.001 vs A.

#### Folds private to each set, measured in ONE common frame
Separate `easy-cluster` runs produce incomparable ids, and the greedy set-cover makes
counts non-monotone under filtering (8C-pre), so private/shared comes from a **single
clustering of the union of all five sets**: **6,073 distinct designs -> 359 folds.**
Set A occupies **246** of them (its own clustering gives 193 — a set clustered alone and
clustered inside a larger pool does not give the same count, for the same set-cover reason).

| set | folds, own run | folds in union frame | shared with A | **PRIVATE** | % private |
|---|---|---|---|---|---|
| A | 193 | 246 | 246 | **0** | 0.0 % |
| B | 157 | 197 | 161 | **36** | 18.3 % |
| **C** | 222 | 263 | 193 | **70** | **26.6 %** |
| D | 130 | 192 | 162 | **30** | 15.6 % |
| E | 99 | 142 | 125 | **17** | 12.0 % |

**C — AF2 pass, AF3 fail — carries the most fold space set A does not have (70 private
folds).** E carries the least (17 from 932 designs), which is expected: children are
partial-diffusion descendants of campaign designs and 7A measured the backbone moving
0.09 A at f=0.3, so they mostly reproduce their parents' shapes.

### THE QUESTION THAT MATTERS: YES. SET A DID THROW AWAY BETTER PROTEINS.
Rule, **stated in advance of looking**. A design "beats set A's survivors on physics" if
**all** of:
```
bsa_total            >= 2137.9   (the A-survivor median)
n_hbonds_interface   >= 15       (the A-survivor median)
n_buried_unsat_polar <= 4        (strictly better than the A-survivor median of 6;
                                  the 4ZQK natural complex is 2)
```
and "covers the epitope well" if it clears its **own** group's bar (19/20/21). The first
two reward a big, well-H-bonded interface; the third is the one standard pass/fail physics
filter the epitope bar was shown to select **against**.

| set | beat the physics rule | **and clear their bar** | folds | of those, private to the set |
|---|---|---|---|---|
| A | 36 / 1981 | **8** | 8 | 0 |
| B | 12 / 797 | **5** | 5 | **1** |
| C | 29 / 1909 | **11** | 9 | 0 |
| D | 7 / 1028 | **3** | 3 | **1** |
| E | 16 / 932 | **4** | 4 | 0 |

**23 designs outside set A beat the both-pass survivors' own physics medians while also
clearing their group's epitope bar — nearly three times the 8 that set A itself contains.**
Named in full:

| set | design | guid | L | c22 | BSA tot | HB | SB | buns | CMS_b | q | foldU | new shape? |
|---|---|---|---|---|---|---|---|---|---|---|---|---|
| A | `pdl1_50_70_spread_106_job0` | spread | 56 | 21 | 2180.3 | 18 | 6 | 3 | 670.5 | -6 | 8 | in A |
| A | `pdl1_50_70_spread_11_job2` | spread | 68 | 21 | 2311.6 | 19 | 4 | 3 | 709.3 | -9 | 35 | in A |
| A | `pdl1_50_70_spread_199_job3` | spread | 66 | 21 | 2137.9 | 15 | 3 | 3 | 659.7 | -12 | 346 | in A |
| A | `pdl1_50_70_spread_59_job1` | spread | 63 | 21 | 2216.1 | 15 | 6 | **2** | 676.6 | -12 | 219 | in A |
| A | `pdl1_50_70_spread_71_job3` | spread | 59 | 21 | 2163.6 | **24** | 5 | 3 | 651.1 | **-4** | 98 | in A |
| A | `pdl1_50_70_spread_88_job2` | spread | 60 | 21 | 2207.6 | 23 | 7 | **0** | 676.1 | -12 | 6 | in A |
| A | `pdl1_96_120_spread_140_job3` | spread | 117 | 21 | 2184.2 | 18 | 2 | 4 | 648.2 | -47 | 284 | in A |
| A | `pdl1_96_120_spread_179_job2` | spread | 97 | 21 | 2223.8 | 17 | 7 | 4 | 650.6 | -11 | 217 | in A |
| **B** | `pdl1_50_70_spread_160_job2` | spread | 68 | **22** | 2284.0 | 15 | 8 | 3 | 660.3 | -7 | 98 | in A |
| **B** | `pdl1_71_95_spread_124_job0` | spread | 87 | 21 | 2277.7 | **25** | 8 | **2** | 683.1 | **-5** | 161 | **NEW** |
| **B** | `pdl1_71_95_spread_38_job0` | spread | 94 | **22** | **2393.1** | 23 | 5 | 4 | **714.9** | -16 | 253 | in A |
| **B** | `pdl1_71_95_spread_68_job2` | spread | 82 | 21 | 2138.9 | 20 | 8 | 3 | 637.9 | -8 | 114 | in A |
| **B** | `pdl1_96_120_nohot_33_job3` | **nohot** | 111 | 19 | 2286.0 | **25** | 8 | 4 | 684.8 | -17 | 112 | in A |
| **C** | `pdl1_50_70_spread_0_job2` | spread | 51 | 21 | 2187.8 | 19 | 5 | **2** | 654.7 | -13 | 349 | in A |
| **C** | `pdl1_50_70_spread_108_job0` | spread | 58 | 21 | 2171.0 | 20 | 3 | 3 | 649.7 | -9 | 50 | in A |
| **C** | `pdl1_50_70_spread_137_job1` | spread | 55 | 21 | 2175.9 | 19 | 5 | **2** | 658.8 | **-5** | 341 | in A |
| **C** | `pdl1_50_70_spread_159_job1` | spread | 53 | 21 | 2142.3 | 19 | 8 | 4 | 659.4 | -6 | 47 | in A |
| **C** | `pdl1_50_70_spread_250_job0` | spread | 59 | 21 | 2336.6 | 22 | 6 | 4 | 694.4 | -6 | 50 | in A |
| **C** | `pdl1_50_70_spread_65_job1` | spread | 51 | 21 | 2177.1 | 18 | 1 | 3 | 639.0 | -11 | 91 | in A |
| **C** | `pdl1_50_70_spread_68_job0` | spread | 51 | 21 | **2463.8** | 19 | 5 | 3 | **720.6** | -10 | 47 | in A |
| **C** | `pdl1_50_70_spread_85_job0` | spread | 68 | 21 | 2283.9 | 17 | 5 | **2** | 614.7 | -8 | 303 | in A |
| **C** | `pdl1_50_70_spread_89_job2` | spread | 51 | 21 | **2449.8** | 21 | 3 | 4 | **735.1** | -7 | 340 | in A |
| **C** | `pdl1_71_95_spread_132_job0` | spread | 78 | **22** | 2277.8 | 20 | 6 | 4 | 680.5 | **-3** | 284 | in A |
| **C** | `pdl1_96_120_spread_76_job2` | spread | 115 | **22** | 2176.9 | 20 | 3 | 3 | 646.6 | -16 | 231 | in A |
| **D** | `pdl1_50_70_spread_0_job2` | spread | 51 | 21 | 2201.2 | 19 | 6 | 4 | 702.0 | -13 | 349 | in A |
| **D** | `pdl1_96_120_spread_153_job3` | spread | 99 | 21 | **2442.6** | 18 | 5 | 3 | 706.1 | -17 | 216 | in A |
| **D** | `pdl1_96_120_spread_181_job1` | spread | 108 | 21 | 2257.2 | 15 | 5 | 4 | 681.2 | -39 | 306 | **NEW** |
| **E** | `f03__pdl1_96_120_spread_10_job3_generated_rep0_job1` | spread | 96 | 21 | 2174.5 | 16 | 6 | 3 | 607.7 | -17 | 324 | in A |
| **E** | `f05__pdl1_50_70_spread_0_job2_generated_rep0_job3` | spread | 51 | 21 | 2267.8 | **24** | 6 | 3 | 716.7 | **-4** | 349 | in A |
| **E** | `f05__pdl1_71_95_spread_218_job3_generated_rep0_job0` | spread | 75 | 21 | 2172.8 | 20 | 3 | 4 | 700.1 | -10 | 130 | in A |
| **E** | `f07__pdl1_71_95_spread_149_job2_generated_rep0_job0` | spread | 73 | **22** | 2175.0 | **27** | 7 | 4 | 635.4 | -15 | 50 | in A |

**How to read this, with the caveats that matter.**
- The strongest single design on this rule anywhere is **`pdl1_50_70_spread_68_job0` (set
  C)**: 2,463.8 A^2 buried, 19 H-bonds, 3 buried unsats, CMS 720.6, at only **51
  residues**. It is in set C, i.e. **AF2 accepted it and AF3 rejected it.**
  `pdl1_50_70_spread_89_job2` (C) is nearly as strong at 2,449.8 A^2 / 21 H-bonds / 51 aa.
- **`pdl1_71_95_spread_124_job0` (set B) is the one I would actually add to a shortlist.**
  25 interface H-bonds, only **2** buried unsats (the A-survivor median is 6, nature is 2),
  net charge **-5** (clear of the |q|>=8 flag that 71 % of A survivors trip), and it sits in
  a **fold set A does not contain**. It fails only the AF2 leg.
- `pdl1_96_120_nohot_33_job3` (B) is the best **no-hotspot** design on this rule in any set:
  19/22 epitope residues found with no clues, 2,286 A^2, 25 H-bonds.
- **26 of the 31 are the same shapes set A already holds**, so this is mostly a statement
  about *which design within a fold* the two scorers pick, not about missing fold space.
  Only **2** of the 23 non-A winners bring a new fold (`spread_124_job0` in B,
  `spread_181_job1` in D).
- **The decisive caveat: a design in B, C or D was rejected by one of the two scorers, and a
  design in E is a child.** The physics panel is geometry and composition on a *predicted*
  complex; it is not a scorer and it does not overrule one. The honest conclusion is that
  **the both-pass filter is not selecting the best interfaces available** — not that these
  23 are better designs. Advancing any of them means accepting a design one scorer failed.
- Set A's own 8 winners include **`pdl1_50_70_spread_88_job2`** (0 buried unsats, 23
  H-bonds, 2,207 A^2) and **`pdl1_50_70_spread_11_job2`**, both already named in the Phase
  10 final 3 / alternates — so the Part C selection was not missing the best of set A.

### Deliverable: a SECOND CSV, and why
**`<PROJECT_ROOT>/work/physics/sets_physics.csv`
— 1,723,391 bytes read off disk with `stat -c %s`, 6,649 lines = header + 1 REF row +
6,647 design rows, 29 columns.**

A second file rather than an extension of `bothpass_physics.csv`, deliberately:
`bothpass_physics.csv` (476,695 B, 1,981 rows) is the set-A-only deliverable already
reported, sorted by buried area across one homogeneous set; extending it in place would
have changed a file already handed over and would have put rows from five differently
accepted sets into one buried-area ranking. **`sets_physics.csv` is grouped by `set` first
and buried area second, so nothing is ranked across sets**, and it carries `set` and
`measure_source` on every row plus the REF row first. Columns: `set, design_id,
measure_source, cell, guidance, binder_length, parent, fold_set, fold_union, count_of_22,
nonhotspot_count, group_bar, passed_group_bar, in_A_survivors, bsa_total, bsa_binder,
n_hbonds_interface, n_saltbridges_interface, binder_buried_hydrophobic_frac,
n_buried_unsat_polar, n_buried_unsat_polar_binder, net_charge_pH7,
exposed_hydrophobic_frac, exposed_hydrophobic_frac_sc, free_cysteines,
longest_same_residue_run, cms_binder_side, cms_target_side, binder_seq`.

### Files added
`work/physics/sets_define.py`, `sets.csv`, `physics_worker2.py`, `verify_worker2.py`
(40 designs x 17 cols, 0 differences vs `physics_worker.py` on CIF input), `physics_BCDE.csv`,
`epitope_sets.py`, `epitope_sets.csv`, `ref4zqk.py`, `ref4zqk.json`, `a_on_af2.py`,
`a_on_af2.csv`, `a_on_af2.json`, `cms_worker.py`, `run_cms.sbatch`, `cms_shards/` (32),
`extract_E_chains.py`, `chains_E/` (932, written with `PDBFile` and the first-4-bytes
assertion, per the Phase 8C writer bug), `cluster_spec.py`, `_cluster_spec.json`,
`_cluster_out.json`, `analyse_sets.py`, **`sets_physics.csv`**, `sets_analysis.json`;
`logs/physics/cluster_sets.log`, `logs/physics/a_on_af2.log`. Backup `CLAUDE.md.bak.1205b`.

---

## PHASE 11 — BLOCKING TEST: does a design actually prevent PD-1 from binding?
## (2026-12-05). CPU only, no GPU job, nothing generated.

**HEADLINE: blocking and the epitope spot count AGREE strongly (Spearman +0.792 pooled,
+0.876 on the residue-level leg), and the agreement is ONE-SIDED. Of the 304 designs that
clear their group's bar, 297 (97.7 %) block — the spot filter has almost no false
positives. But of the 2,159 designs that block, only 297 (13.8 %) clear a bar — the filter
discards 1,862 blocking designs, 478 of them in the top decile of occlusion. The spot
filter is right about what it keeps and far too strict about what it throws away.**

### METHOD
`work/blocking/blocking_worker.py`, **6,647/6,647 succeeded, 0 failures**, all five sets
on each set's own coordinates (the Phase 10 coordinate rule).

1. **Superimpose** the design's PD-L1 chain onto 4ZQK author chain A on backbone N,CA,C,O,
   matched **positionally** within the chain — never by residue number, since the design
   target is renumbered 1-115 while the crystal carries author 18-132 (the Phase 8B / 6D
   bug class). 460 backbone atoms matched in every design.
2. **Apply the same rigid transform to the binder.** The binder and 4ZQK chain B (PD-1) are
   then in one frame.
3. **Everything is measured against ONE reference PD-L1 — the crystal's chain A** — so the
   native and the designed burial of each epitope residue are computed on identical atoms
   and are directly comparable. SASA conventions identical to Phase 10 (freesasa 2.2.1
   defaults: Lee & Richards, probe 1.4 A, 20 slices, ProtOr radii; no hydrogens anywhere).

### CONTROLS — checked against cases whose answer is known in advance
| control | expected | measured |
|---|---|---|
| **POSITIVE: PD-L1 itself as the blocker** | occlusion exactly 1.0, since the native burial was *defined* as burial by PD-L1 | **1.000000** (asserted) |
| **POSITIVE: PD-1 as the blocker, epitope leg** | all epitope residues blocked | **21/21** |
| **NEGATIVE: the 8 designs that touch NONE of the 22 epitope residues** | occlusion ~0, no clashes | occl median **0.0000**, max 0.0000; clashes median **0**, max **0** |

The occlusion leg of the PD-1 self-control returns **NaN**, not 1.0, and that is why PD-L1
is used as the positive control instead: a bit-identical copy of PD-1 sits at distance 0
from itself and Lee & Richards is undefined there. Recorded rather than papered over.

**The epitope denominator is 21, not 22.** ILE126 is inside the 5 A epitope (min distance
4.87 A, Phase 3) but buries **<= 1.0 A^2** of area against PD-1, so there is nothing there
for a binder to take. PD-1's total native buried area on PD-L1 is **804.1 A^2 over 71
atoms**.

### 1. THE ALIGNMENT IS SOUND
| set | source | n | min | med | p90 | p99 | max | >1.0 A | % |
|---|---|---|---|---|---|---|---|---|---|
| A | AF3 refolded | 1981 | 0.290 | 0.665 | 0.796 | 0.903 | 1.304 | 2 | 0.1 % |
| B | AF3 refolded | 797 | 0.302 | 0.667 | 0.799 | 0.895 | 1.367 | 5 | 0.6 % |
| C | AF2 model_1 | 1909 | 0.285 | **0.410** | 0.493 | 0.589 | **0.720** | **0** | 0.0 % |
| D | AF3 refolded | 1028 | 0.297 | 0.656 | 0.787 | 0.886 | 1.274 | 2 | 0.2 % |
| E | AF3 refolded | 932 | 0.283 | 0.662 | 0.808 | 0.961 | 1.572 | 6 | 0.6 % |
| **ALL** | | **6647** | 0.283 | **0.601** | 0.774 | 0.893 | 1.572 | **15** | **0.2 %** |

`C_CRDGRP` held the target as expected: median **0.601 A**, p99 0.893 A. **15 designs of
6,647 (0.2 %) align worse than 1.0 A and are FLAGGED** — 2 in A, 5 in B, 2 in D, 6 in E,
none in C. They are kept in the CSV with `alignment_ok=0` and **excluded from every
statistic below**; the exclusion is reported, not silent. Their occlusion median (0.480)
is indistinguishable from the kept designs' (0.455), Mann-Whitney p=0.32, so excluding them
changes nothing. **Kept: 6,632. All 93 set-A survivors are kept.**
Note set C (AF2 coordinates) aligns ~1.6x better than the AF3 refolds and has no outlier
at all — consistent with the 8B verification, where AF2 reproduced the crystal target to
0.351-0.488 A.

### 2. CLASHES AND CONTACTS — steric exclusion is near-universal
Heavy-atom binder-PD-1 pairs after the transform. 2.5 A is below any acceptable
heavy-atom contact (a C-C van der Waals minimum is ~3.4 A, the shortest real H-bond
~2.6 A), so a pair under it is a steric impossibility, not a close contact. 4.0 A is the
conventional contact shell.

| set | n | clashes <2.5 A med [Q1,Q3] | contacts <4.0 A med | min dist med | >=1 clash |
|---|---|---|---|---|---|
| A | 1979 | 1036 [816, 1310] | 4038 | 0.21 | **100.0 %** |
| B | 792 | 1114 [844, 1450] | 4329 | 0.20 | 99.2 % |
| C | 1909 | 1017 [816, 1264] | 3941 | 0.21 | **100.0 %** |
| D | 1026 | 1089 [864, 1366] | 4247 | 0.21 | 99.8 % |
| E | 926 | 1076 [839, 1317] | 4156 | 0.21 | **100.0 %** |
| **93 survivors** | 93 | **1430** [1184, 1667] | **5553** | 0.19 | **100.0 %** |

**99.88 % of all kept designs have at least one heavy-atom pair under 2.5 A with PD-1, and
the median design has ~1,050 such pairs.** So at the level of hard steric overlap
essentially every design in this campaign excludes PD-1 — which is what conditioning on
the PD-1 epitope is *for*, and it means a clash-only call cannot discriminate between
designs. The graded quantity has to carry the call.

### 3. OCCLUSION — the blocking number
Of PD-1's own 804.1 A^2 binding surface, how much does the design bury instead?
Per PD-1 atom i: `bnat[i]` = native burial by PD-L1, `bbind[i]` = burial by the
transformed binder; `occl_frac = sum min(bbind, bnat) / sum bnat` over atoms with
bnat > 0, bounded [0,1]. `occl_frac_raw` drops the `min` and so exceeds 1 when the binder
buries that same surface *more deeply* than PD-L1 did.

| set | n | min | Q1 | med | Q3 | max | mean | raw med | >=0.3 | >=0.5 | >=0.7 |
|---|---|---|---|---|---|---|---|---|---|---|---|
| A | 1979 | 0.259 | 0.411 | 0.457 | 0.527 | 0.743 | 0.471 | 0.652 | 99.2 % | 32.3 % | 0.2 % |
| B | 792 | 0.000 | 0.412 | **0.477** | **0.551** | 0.735 | **0.479** | **0.681** | 98.5 % | **41.5 %** | 0.1 % |
| C | 1909 | 0.247 | 0.409 | 0.457 | 0.535 | **0.757** | 0.474 | 0.653 | 99.5 % | 32.5 % | 0.5 % |
| D | 1026 | 0.000 | 0.389 | 0.436 | 0.504 | 0.727 | 0.448 | 0.626 | 98.5 % | 26.2 % | 0.2 % |
| E | 926 | 0.283 | 0.405 | 0.450 | 0.528 | 0.726 | 0.467 | 0.650 | 99.2 % | 32.6 % | 0.1 % |
| **93 survivors** | 93 | 0.396 | **0.573** | **0.611** | **0.638** | 0.731 | **0.603** | **0.890** | 100 % | **96.8 %** | 1.1 % |

Two findings that only this measure gives:
- **No design anywhere exceeds occl_frac 0.757, against PD-L1's own 1.000.** Every design
  in the campaign leaves at least a quarter of PD-1's binding surface free. The `raw`
  median of 0.65 (0.89 for the survivors) shows they bury the part they do cover *deeply* —
  they are not shading it, they are occupying it — but the footprints never fully match.
- **Set B again leads** (median 0.477 vs A's 0.457, 41.5 % over 0.5 vs 32.3 %). The designs
  AF2 rejected block better than the designs both scorers accepted. Set D is the worst
  (0.436), which is as expected — it is the AF3 near-miss set.

### 4. EPITOPE RESIDUES BURIED BEYOND PD-1's REACH
Residue r is blocked if `anat[r] > 1.0 A^2` and `abind[r] >= 0.5 * anat[r]` — the binder
takes at least half the surface PD-1 used. Denominator 21.

| set | n | min | Q1 | med | Q3 | max | mean |
|---|---|---|---|---|---|---|---|
| A | 1979 | 8 | 13 | 14 | 17 | 21 | 14.96 |
| B | 792 | 0 | 13 | **15** | **18** | 21 | **15.46** |
| C | 1909 | 7 | 13 | 14 | 17 | 21 | 14.68 |
| D | 1026 | 0 | 13 | 14 | 16 | 21 | 14.57 |
| E | 926 | 9 | 13 | 14 | 17 | 21 | 14.98 |
| **93 survivors** | 93 | **16** | **19** | **20** | 20 | 21 | **19.53** |

### 5. THE BLOCKING CALL
```
BLOCKS  <=>  occl_frac >= 0.50  AND  at least one heavy-atom pair < 2.5 A
```
Justification, in order, with what it rests on stated:
- **(a)** 0.50 is the point at which the binder covers more of PD-1's binding surface than
  it leaves free, so PD-1's residual accessible footprint is smaller than its occluded one.
- **(b)** It is **not** read off a gap in the data. The occl_frac histogram is unimodal,
  peaking at 0.40-0.45 (1,703 designs) and falling smoothly to 17 designs in 0.70-0.75 and
  one above 0.75. **No threshold is natural here and any cut is a convention** — reported
  as a convention, not as a discovered boundary.
- **(c)** The clash conjunct makes the call mechanistic rather than purely area-based: a
  design could in principle shade PD-1's surface without occupying its space. In practice
  it is nearly free (99.88 % satisfy it), so the call is effectively the occlusion cut.
- **(d)** Sensitivity at 0.3 / 0.5 / 0.7 is tabulated in section 3 so the call can be
  re-read at any cut without re-running anything.

| set | BLOCKS | of | % |
|---|---|---|---|
| A | 639 | 1979 | 32.3 % |
| **B** | **329** | 792 | **41.5 %** |
| C | 620 | 1909 | 32.5 % |
| D | 269 | 1026 | 26.2 % |
| E | 302 | 926 | 32.6 % |
| **93 survivors** | **90** | **93** | **96.8 %** |

By guidance, pooled over all sets — the sharpest single split in the whole blocking test:

| guidance | n | occl med [Q1, Q3] | **blocks** |
|---|---|---|---|
| `nohot` | 1811 | 0.417 [0.381, 0.452] | **5.5 %** |
| `focused` | 2518 | 0.426 [0.393, 0.461] | **7.1 %** |
| **`spread`** | 2303 | **0.560** [0.515, 0.602] | **81.6 %** |

**Spread blocks at 81.6 %, focused at 7.1 %, nohot at 5.5 %.** Seven widely spaced anchors
(mean side-chain spacing 15.0 A, 6A.2) produce binders that cover the PD-1 footprint;
three clustered anchors and no anchors produce binders that bind the right face without
covering it. This is the strongest practical result in the phase and it is a 12-fold
difference, not a marginal one.

### 6. DOES BLOCKING AGREE WITH THE EPITOPE SPOT COUNT? YES — STRONGLY, AND ONE-SIDEDLY
| set | n | Spearman(occl_frac, count_of_22) | p | Spearman(epitope_blocked, count_of_22) | p |
|---|---|---|---|---|---|
| A | 1979 | **+0.781** | <1e-300 | **+0.852** | <1e-300 |
| B | 792 | +0.827 | 7.2e-200 | +0.904 | 6.3e-293 |
| C | 1909 | +0.807 | <1e-300 | +0.883 | <1e-300 |
| D | 1026 | +0.756 | 8.3e-191 | +0.876 | <1e-300 |
| E | 926 | +0.792 | 3.0e-200 | +0.874 | 7.1e-292 |
| **POOLED** | **6632** | **+0.792** | <1e-300 | **+0.876** | <1e-300 |
| *93 survivors* | 93 | *+0.137* | *0.191* | *+0.295* | *0.004* |

Pooled Pearson(occl, count_of_22) **+0.822**; Spearman(occl, epitope_blocked) **+0.803**,
so the two blocking legs agree with each other as well.

**The correlation collapses inside the 93 survivors (+0.137, p=0.19).** That is a range
restriction, not a contradiction: the survivors span count_of_22 19-22 and occl 0.40-0.73,
so there is almost no spread left in the predictor. It means the spot count orders the
*population* well and cannot rank designs *within* the shortlist — for that, occlusion has
to be read directly.

**The 2x2.** "clears bar" = clears its own group's 19/20/21; "blocks" = the call above.

| | blocks | does not | total |
|---|---|---|---|
| **clears bar** | **297** | **7** | 304 |
| **fails bar** | **1862** | 4466 | 6328 |
| total | 2159 | 4473 | 6632 |

- of bar-clearers, blocking: **297/304 = 97.7 %** — the spot filter almost never keeps a
  non-blocker.
- of blockers, bar-clearing: **297/2159 = 13.8 %** — the spot filter misses 86 % of blockers.

### 7. THE DISAGREEMENTS, NAMED
Bands from the kept population: occl_frac p90 = 0.596, p10 = 0.367.

**(i) HIGH SPOTS, LOW BLOCKING — clears its bar yet in the bottom occlusion decile:
n = 0.** There is no design the spot filter keeps that the blocking test clearly rejects.
The only 7 bar-clearers that fail the call are mild, sitting just under 0.5 rather than
in the bottom decile:

| set | design | guid | L | c22 | occl | epi |
|---|---|---|---|---|---|---|
| A | `pdl1_71_95_spread_240_job1` | spread | 80 | 21 | 0.487 | 18 |
| A | `pdl1_96_120_nohot_42_job1` | nohot | 117 | 19 | 0.449 | 16 |
| A | `pdl1_50_70_spread_9_job2` | spread | 63 | 21 | **0.396** | 16 |
| C | `pdl1_96_120_nohot_201_job1` | nohot | 103 | 19 | 0.478 | 17 |
| D | `pdl1_96_120_nohot_201_job1` | nohot | 103 | 19 | 0.439 | 17 |
| E | `f05__pdl1_50_70_spread_114_job1_generated_rep0_job0` | spread | 63 | 21 | 0.489 | 19 |
| E | `f07__pdl1_71_95_nohot_97_job2_generated_rep0_job3` | nohot | 73 | 19 | 0.460 | 17 |

`pdl1_50_70_spread_9_job2` is the clearest single disagreement in the project: **21 of 22
epitope residues contacted, yet it occludes only 0.396 of PD-1's surface** and blocks just
16 of 21 epitope residues. It touches nearly the whole epitope and covers less of it than
the median design — a 63-residue binder spread thin over the face.
**Note this design was already excluded from the Phase 10 final 3 for an unrelated reason
(`ptm_coi` exactly 80, margin 0.00), and `pdl1_96_120_nohot_42_job1` was the named
alternate no-hotspot pick that was NOT chosen. Blocking independently agrees with both
of those calls.**

**(ii) LOW SPOTS, HIGH BLOCKING — fails its bar yet in the top occlusion decile:
n = 478.** This is where the disagreement lives, and it is entirely one-sided. The top of
it (all `spread`, all failing a bar of 21 at count_of_22 18-20):

| set | design | L | c22 | bar | occl | epi | clash | BSA |
|---|---|---|---|---|---|---|---|---|
| A | `pdl1_71_95_spread_208_job3` | 95 | 20 | 21 | **0.743** | 20 | 1572 | 2259 |
| C | `pdl1_71_95_spread_172_job0` | 71 | 20 | 21 | **0.743** | 20 | 1324 | 2255 |
| A | `pdl1_50_70_spread_90_job1` | 58 | 20 | 21 | 0.719 | 19 | 1092 | 2228 |
| C | `pdl1_50_70_spread_151_job3` | 57 | 19 | 21 | 0.709 | 17 | 1098 | 2225 |
| C | `pdl1_96_120_spread_94_job1` | 117 | 20 | 21 | 0.709 | 20 | 1981 | 2175 |
| A | `pdl1_50_70_spread_176_job0` | 61 | 20 | 21 | 0.707 | 19 | 1099 | 1974 |
| C | `pdl1_96_120_spread_264_job2` | 100 | 20 | 21 | 0.706 | 20 | 1070 | 2147 |
| C | `pdl1_50_70_spread_27_job0` | 53 | 19 | 21 | 0.701 | **20** | 966 | 1912 |
| C | `pdl1_50_70_spread_61_job0` | 61 | 20 | 21 | 0.699 | **21** | 1010 | 2446 |
| A | `pdl1_71_95_spread_53_job2` | 74 | 19 | 21 | 0.693 | **21** | 1541 | 2119 |
| A | `pdl1_50_70_spread_70_job2` | 62 | 20 | 21 | 0.690 | **21** | 1111 | 2178 |

**The single best blocker in the campaign is `pdl1_96_120_spread_8_job1`: occl **0.757** —
the maximum anywhere — 21/21 epitope residues blocked, 1,581 clashes, 101 residues. It
DOES clear its group's bar (count_of_22 = 21 against a spread bar of 21), so it is not a
disagreement; it is the clearest case of the two measures agreeing at the very top. What
it is not is a both-pass design: it appears in sets **C and D only**, i.e. **AF3 rejected
it** (AF2 accepted it, and it is also an AF3 near-miss). The best blocker in the campaign
is a design the headline filter discarded, and it reaches occl 0.757 in set C's AF2
coordinates and 0.671 in set D's AF3 coordinates — blocking on either.** The next four
highest blockers are
`pdl1_71_95_spread_208_job3` (A, 0.743), `pdl1_71_95_spread_172_job0` (C, 0.743),
`pdl1_96_120_spread_15_job3` (B, 0.735, c22=22) and `pdl1_96_120_spread_199_job1`
(A, 0.731, c22=22).

### 8. SO THE SPOT FILTER DOES NEED REVISING — AND HERE IS THE REVISION, MEASURED
The instruction was that if the two disagree, blocking is right and the spot filter needs
revisiting. They agree on *direction* and the filter's error is one-sided: it is too
strict. The occlusion-vs-count_of_22 table shows exactly where the spot count becomes a
reliable blocking predictor:

| count_of_22 | n | occl median | blocks |
|---|---|---|---|
| <= 13 | 1190 | 0.400 or less | <= 0.7 % |
| 14 | 1137 | 0.417 | 2.0 % |
| 15 | 1109 | 0.434 | 6.3 % |
| 16 | 714 | 0.459 | 21.4 % |
| 17 | 647 | 0.494 | 45.9 % |
| **18** | 559 | 0.535 | **72.6 %** |
| **19** | 521 | 0.571 | **89.4 %** |
| **20** | 468 | 0.595 | **97.0 %** |
| **21** | 221 | 0.615 | **98.6 %** |
| **22** | 66 | 0.628 | **100.0 %** |

Candidate bars judged against the blocking call (precision = of what a bar keeps, the
share that blocks; recall = of all 2,159 blockers, the share a bar keeps):

| bar | kept | block | precision | recall | folds |
|---|---|---|---|---|---|
| **per-group 19/20/21 (Phase 10)** | 304 | 297 | **97.7 %** | **13.8 %** | 133 |
| uniform `count_of_22 >= 17` | 2482 | 1907 | 76.8 % | 88.3 % | — |
| uniform `count_of_22 >= 18` | 1835 | 1610 | 87.7 % | 74.6 % | — |
| **uniform `count_of_22 >= 19`** | **1276** | **1204** | **94.4 %** | **55.8 %** | **256** |
| **uniform `count_of_22 >= 20`** | **755** | **738** | **97.7 %** | **34.2 %** | **207** |
| uniform `count_of_22 >= 21` | 287 | 284 | 99.0 % | 13.2 % | 130 |
| nohot>=17 / focused>=18 / spread>=19 | 1541 | 1291 | 83.8 % | 59.8 % | — |

**The revision, and it is a clean one: replace the per-group 19/20/21 bar with a UNIFORM
`count_of_22 >= 20`.** It has *identical* precision against blocking (97.7 %, the same
number to one decimal), yet keeps **755 designs in 207 folds instead of 304 in 133** —
2.5x the designs and 1.6x the folds at no cost in blocking reliability. Dropping to a
uniform **>= 19** keeps 1,276 designs in 256 folds at 94.4 % precision, which is the bar to
use if fold coverage matters more than a 3-point precision loss.

**Why the clue-subtraction reasoning was wrong, stated plainly.** The per-group bar was
built to make each group discover a comparable number of epitope residues *unaided*. The
blocking test says PD-1 does not care whether a residue was found unaided — it cares only
whether the residue is covered. And at a uniform bar the three groups are nowhere near
equally able to clear it: at `count_of_22 >= 19` the kept designs are **1,236 spread, 19
nohot, 21 focused**, blocking at **95.1 % / 78.9 % / 61.9 %**. So raising the spread bar to
21 to "compensate" for its 7 clues removed the designs that block best, and the nohot and
focused designs it protected are the ones least likely to block even when they do clear a
bar (5 of the 7 bar-clearing non-blockers above are `nohot`). **The handicap corrected for
a bookkeeping advantage that blocking shows was never an advantage in the thing that
matters.**

### 9. THE PHASE 10 FINAL 3 ALL BLOCK
| design | occl | raw | epitope blocked | clashes | sup RMSD | blocks |
|---|---|---|---|---|---|---|
| `pdl1_71_95_spread_105_job2` | **0.662** | 0.936 | **21/21** | 1550 | 0.575 | **YES** |
| `pdl1_50_70_spread_11_job2` | **0.651** | 0.940 | **21/21** | 1134 | 0.548 | **YES** |
| `pdl1_71_95_nohot_201_job0` | **0.635** | 0.877 | 16/21 | 1296 | 0.598 | **YES** |
| *alt* `pdl1_96_120_spread_226_job1` | 0.642 | **0.981** | 20/21 | 1918 | 0.549 | YES |
| *alt* `pdl1_50_70_spread_88_job2` | 0.625 | 0.902 | **21/21** | 1017 | 0.508 | YES |
| *alt* `pdl1_96_120_nohot_42_job1` | **0.449** | 0.673 | 16/21 | 1685 | 0.766 | **NO** |

All three of the chosen final 3 block, and two of them block **every one of the 21
epitope residues**. The no-hotspot pick `nohot_201_job0` (occl 0.635) blocks while its
named alternate `nohot_42_job1` (occl 0.449) does **not** — so blocking independently
confirms the Part C choice between them, which was made on buried area and unsatisfied
polars without any knowledge of PD-1's position.

### Blocking vs the other measures (pooled, kept designs)
| Spearman(occl_frac, X) | rho | p |
|---|---|---|
| epitope residues blocked | **+0.803** | <1e-300 |
| buried area (`bsa_total`) | **+0.655** | <1e-300 |
| contacts < 4 A | +0.516 | <1e-300 |
| interface H-bonds | +0.412 | 1.1e-270 |
| buried unsatisfied polars | +0.305 | 7.8e-143 |
| binder length | **+0.065** | 1.3e-07 |

**Blocking is almost independent of binder length (rho +0.065).** A 51-residue binder
blocks as well as a 120-residue one; what matters is where the chain goes, not how much of
it there is. And occlusion correlates only +0.655 with buried area, so it is **not** a
restatement of interface size the way CMS turned out to be (+0.96) — it carries real
independent information, which is the case for having run it.

### Caveats, in full
- **Rigid-body, no relaxation.** The design and PD-1 are placed in one frame and measured;
  neither is allowed to move. A real competition experiment allows both to adjust. This
  test answers "can they occupy the same space as modelled", not "what is the Ki".
- **Predicted complexes.** Sets A/B/D/E are AF3 refolds and set C AF2 predictions; only
  the 4ZQK reference is experimental.
- **4ZQK chain A is missing side-chain heavy atoms for 13 residues**, one of them the
  interface residue ARG125. Both the native and the designed burial are computed on those
  same incomplete atoms, so each is a slight **under**-estimate and their ratio is fair;
  the absolute areas are not.
- **The 0.50 threshold is a convention**, not a boundary in the data (section 5b).
- **No affinity, Ki, IC50 or binding strength is computed or implied anywhere**, and none
  of these numbers supports one.

### Files
`work/blocking/blocking_worker.py`, `analyse.py`,
**`work/blocking/blocking_sets.csv` (1,324,680 bytes, 6,648 lines = header + 6,647 designs,
26 columns, grouped by set then occlusion descending, carrying `measure_source`,
`alignment_ok` and `blocks` on every row)**, `blocking_all.csv` (929,834 B, the raw worker
output), `blocking_summary.json`; `logs/blocking/blocking_run.log`, `analyse.log`.

---

## PHASE 11B — MOLECULAR DYNAMICS. Setup (Dec 5) + throughput and 9 production
## replicates launched (2026-12-06). First GPU MD in this project.

**This section records a setup built on 2026-12-05 after the 17:29 CLAUDE.md write and
therefore absent from every earlier section.** Nothing below was rebuilt today; the Dec-5
artefacts were audited in place and only the missing pieces were run.

### Software and protocol, as measured
| thing | value |
|---|---|
| engine | **GROMACS 2022.5**, module `gromacs/2022.5_gcc_9.5.0_openmpi_4.1.5_cuda` |
| launcher | `mpirun -np 1 gmx_mpi` — every `gmx` tool in this build calls `MPI_Init`, so a direct `srun` launch fails |
| force field / water | **AMBER99SB-ILDN / TIP3P** (`pdb2gmx -ff amber99sb-ildn -water tip3p -ignh`) |
| box | **dodecahedron, 1.2 nm** solute-to-wall (`editconf -c -d 1.2 -bt dodecahedron`) |
| ions | neutralised + **0.15 M NaCl** (`genion -neutral -conc 0.15`) |
| EM | steepest descent, `emtol 1000` kJ mol^-1 nm^-1, 50,000 steps max |
| NVT | **100 ps**, V-rescale 300 K, protein heavy atoms position-restrained (`-DPOSRES`), `gen-vel=yes` |
| NPT | **100 ps**, C-rescale isotropic 1 bar `tau-p 2.0`, same restraints, `refcoord-scaling=com` |
| production | `dt` 2 fs, `constraints=h-bonds` LINCS, Verlet, PME `rcoulomb=rvdw=1.0`, `fourierspacing 0.12`, `DispCorr=EnerPres`, V-rescale 300 K + C-rescale 1 bar `tau-p 5.0`, frames every **10 ps** |
| GPU offload | `-nb gpu -pme gpu -bonded gpu -update gpu`, 8 OpenMP threads |
| missing atoms | **MODELLER 10.8**, licensed install at `<USER_SCRATCH>/envs/tbm_tools` |

Protonation and disulfides are `pdb2gmx`'s automatic choices (H-bond-based HIS, SG-SG distance
for disulfides), recorded rather than hand-set — see the disulfide failure below, which is
exactly where that automation bites.

### The 4ZQK reference complex was REBUILT, not used as deposited
`work/md/prep/{make_template.py,build_4zqk.py,verify_model.py}`, log `logs/md/modeller_4zqk.log`.
MODELLER 10.8 built, into the crystal:
- **all 26 incomplete side chains** (13 in PD-L1 chain A = 47 atoms, 13 in PD-1 chain B = 54),
  including **ARG125**, the one PD-L1 interface residue with a missing side chain (Phase 3);
- **PD-1's 8-residue unmodelled internal loop, auth 85-92.**
Both disulfides were patched **explicitly** (`special_patches`, `DISU`) rather than left to a
distance guess: PD-L1 CYS40-CYS114 and PD-1 CYS54-CYS123 in author numbering, which are
MODELLER's continuous positions 23/97 and 137/206 — the numbering trap again, and the reason
the patch residue ids do not look like the author ids.
**Deliberately NOT built:** PD-1's auth 147-150, a disordered C-terminal tail. Extending a
disordered terminus adds a flapping 4-residue tail with nothing to restrain it.
5 models, best DOPE kept: `4zqk_full.B99990004.pdb`, **DOPE -24896.85, GA341 1.0000**
(the five span -24632.70 to -24896.85).

### THE FOUR SYSTEMS, and the state each is actually in
`work/md/sys/<SYS>/`, built by `work/md/prep_system.sbatch` (one job per system).
Atom counts and ion counts are read from each system's own `prep_summary.txt`.

| # | system dir | design it is | binder L | atoms | SOL | NA/CL | EM | NVT | NPT | 1-ns throughput |
|---|---|---|---|---|---|---|---|---|---|---|
| 1 | `4zqk` | MODELLER-completed 4ZQK complex (PD-L1 + PD-1) | 114 (PD-1) | **46,386** | 14,230 | 43/43 | OK | OK | OK | **226.94 ns/day** |
| 2 | `spread11` | `pdl1_50_70_spread_11_job2`, AF3 refold | 68 | **31,320** | 9,449 | 39/29 | OK | OK | OK | **327.25 ns/day** |
| 3 | `c8_rep10` | `pdl1_96_120_spread_8_job1_generated_rep10_job0` (f=0.7 child) | 101 | **51,309** | 15,922 | 61/48 | OK | OK | OK | **221.41 ns/day** |
| 4 | `c124_rep1` | `..._spread_124_job0_generated_rep1_job0` **from `pd03_s124` (f=0.3)** | 87 | **38,166** | 11,617 | 46/35 | OK | OK | OK | not run — **superseded, and defective (below)** |

EM converged on all four (`Fmax` 836-976 against `emtol` 1000; potential -4.95e5 to -8.30e5
kJ/mol). All four reached NPT; `4zqk` and `spread11` also carry a completed 1-ns production run
in `sys/<SYS>/md.*` — **that is the throughput test, not a production replicate.** The 9
production replicates live in `work/md/prod/<SYS>/r<N>/` and cannot collide with it.

### FAILURE 1 (Dec 5, fixed then) — two prep jobs died before any of this worked
- **`20087671` / `20087672` FAILED 1:0.** `mdrun -deffnm em -noappend` renames the output to
  `em.part0001.gro`, so the next `grompp -c em.gro` had no input. Fixed by dropping `-cpi`/
  `-noappend` from EM only (EM takes ~1 min; there is nothing worth checkpointing) and keeping
  `-cpi` from NVT onwards, where a requeue actually matters.
- **`20087896` FAILED 13:0 with `npt.gro` already on disk.** The reporting block at the end uses
  `grep ... | head -N`; `grep` takes SIGPIPE when `head` closes the pipe, and under the script's
  `set -o pipefail` that aborted the job **after every mdrun had succeeded**. Fixed with
  `set +o pipefail` around the reporting block only.
Both are recorded because each wasted a GPU allocation for a reason that had nothing to do
with the simulation.

### FAILURE 2 (found today, and it BLOCKS system 4) — PD-L1's disulfide
The request was to replace system 4 with the **PARENT** `pdl1_71_95_spread_124_job0` (2 stranded
polars, charge -5, AF2 miss only +0.045 A), and to verify PD-L1's CYS23-CYS97 is bonded under
2.5 A **first**, stopping if not. Measured with gemmi on the structures themselves
(design output numbering, where PD-L1 auth = out + 17, so out CYS23/CYS97 = auth CYS40/CYS114,
PD-L1's native IgV disulfide — confirmed against the target sequence, which has C at
positions 23 and 97 and nowhere else):

| structure | SG-SG | under 2.5 A? |
|---|---|---|
| 4ZQK crystal, chain A (MODELLER-completed) | **2.036 A** | yes |
| 4ZQK crystal, chain B (PD-1, CYS54-CYS123) | 2.044 A | yes |
| **parent `..._spread_124_job0`, AF3 refold** | **3.248 A** | **NO** |
| **parent `..._spread_124_job0`, designed CIF** | **3.548 A** | **NO** |
| `spread11` staged PDB | 1.912 A | yes |
| `c8_rep10` staged PDB | 1.827 A | yes |
| `c124_rep1` staged PDB (f=0.3 child) | **1.784 A** | yes |
| the f=0.7 rep1 child, for contrast | 1.805 A | yes |

**So system 4 was NOT prepared and NOT submitted.** The gate the user set is failed by the
requested structure, on both its designed and its refolded coordinates.

**And the same check exposed a defect in the system that already exists.** `pdb2gmx` links a
disulfide only when SG-SG falls within +-10 % of `specbond.dat`'s 0.2 nm, i.e. **1.80-2.20 A**.
`c124_rep1` at **1.784 A is 0.016 A below the floor**, so `pdb2gmx` silently declined to link
it: its `pdb2gmx.log` has **no `Linking CYS-23 ... CYS-97` line**, and its
`topol_Protein_chain_A.itp` gives CYS23 and CYS97 an **HG** hydrogen (reduced free thiols)
where `spread11` and `c8_rep10` have the oxidised CYS2 SG (charge -0.1081, no HG).
**`c124_rep1` was built with PD-L1's structural disulfide missing.** It was going to be replaced
anyway, so nothing is lost, but the failure mode is general and worth stating: an AF3 refold
reproduces PD-L1's own disulfide at anywhere from 1.78 A to 3.55 A across designs, against
2.04 A in the crystal, and `pdb2gmx` turns that into a silent topology difference with no
warning. **Any future system must have its `pdb2gmx.log` checked for the `Linking` line.**

**RESOLVED 2026-12-07: system 4 is DROPPED (option 4 below), on instruction.** Three
systems are reported. The reason stands as measured -- PD-L1's own CYS23-CYS97 is 3.248 A
in this design's AF3 refold against 2.036 A in the crystal -- and it is **a
prediction-quality observation about that design, not a defect in the protocol**: the same
protocol linked the disulfide at 1.912 A (`spread11`), 1.827 A (`c8_rep10`) and
2.036/2.044 A (the two crystal disulfides). See PHASE 11C.

Options for system 4, not chosen — this is the user's call:
1. **Use a different structure of the same design.** The parent's own coordinates fail on both
   the designed and refolded CIF, so this means taking another member of its fold (fold 161),
   as was already done for Job 6's bond-violating representative.
2. **Force the bond** (`pdb2gmx -ss interactive`, or a local `specbond.dat` with a wider
   window) and let EM + restrained NVT/NPT pull 3.25 A down to ~2.05 A. That is a **1.2 A
   move on a buried pair** — a real perturbation to the target's core, and it must be reported
   as such, not hidden.
3. **Simulate it reduced**, as `c124_rep1` accidentally was. PD-L1's IgV disulfide is
   structural, so on a 50 ns timescale this is a different protein, not a detail.
4. **Drop system 4** and report three systems.

### Throughput, measured not extrapolated
1 ns of the production mdp from each system's NPT endpoint, 8 OpenMP threads, single GPU.

| system | atoms | GPU | ns/day | hour/ns | job |
|---|---|---|---|---|---|
| `spread11` | 31,320 | A100 80GB PCIe | **327.25** | 0.073 | 20088024 |
| `4zqk` | 46,386 | A100 80GB PCIe | **226.94** | 0.106 | 20088023 |
| **`c8_rep10`** | **51,309** | A100 80GB PCIe | **221.41** | 0.108 | **20093893** (today) |
| `spread11` | 31,320 | **H100 NVL** | **432.99** | 0.055 | 20093898 (today) |

**GATE: the largest system is `c8_rep10` at 51,309 atoms and it runs at 221.41 ns/day, which
is 1.85x the 120 ns/day floor, so production was released.** Arithmetic:
`50 ns / 221.41 ns/day x 24 = 5.42 h` per replicate for the largest system;
`4zqk` 5.29 h; `spread11` 3.67 h. Nine replicates = **43.2 A100-GPU-hours for 450 ns**.
Had it come in under 120 ns/day the largest system would have needed >10 h per replicate and
the submission would have stopped.

**H100 is 1.32x an A100 on the same system and the module runs on it** (H100 NVL, compute
capability 9.0 — a real risk, since GROMACS 2022.5 built against a pre-11.8 CUDA would have
failed with no kernel image; probed rather than assumed, per the V100/AF3 lesson). Six of the
nine replicates therefore run on H100.
Both throughput logs carry GROMACS's own note that **41-43 % of wall time went to pair search**
and suggest raising `nstlist` above 20. That would likely buy a large speed-up at no cost to
accuracy, and it was **deliberately not changed**: the mdp is the one the Dec-5 equilibrations
used, throughput is already 1.85x the floor, and changing it now would make the replicates
incomparable with the two 1-ns runs already on disk. Recorded as the obvious lever if more MD
is wanted later.

### THE 9 PRODUCTION REPLICATES — submitted and all RUNNING (2026-12-06 11:5x)
`work/md/prod.sbatch`, 50 ns each, `nsteps = 25,000,000` at `dt = 2 fs`.
**The three replicates of a system are independent trajectories, not continuations:** the
production mdp is written from `mdp/md.mdp` with exactly four overrides — `nsteps`,
`continuation = no`, `gen-vel = yes`, and a distinct `gen-seed` — and `grompp` takes the NPT
**coordinates without `-t npt.cpt`**, so velocities are drawn fresh at 300 K per replicate.

| job | system | rep | GPU asked | gen_seed |
|---|---|---|---|---|
| **20093913** | `4zqk` | r1 | A100 | 1217 |
| **20093914** | `4zqk` | r2 | H100 | 1218 |
| **20093915** | `4zqk` | r3 | H100 | 1219 |
| **20093923** | `spread11` | r1 | H100 (moved) | 1227 |
| **20093917** | `spread11` | r2 | H100 | 1228 |
| **20093918** | `spread11` | r3 | H100 | 1229 |
| **20093924** | `c8_rep10` | r1 | H100 (moved) | 1237 |
| **20093920** | `c8_rep10` | r2 | H100 | 1238 |
| **20093921** | `c8_rep10` | r3 | H100 | 1239 |

Ids also in `logs/md/prod_job_ids.txt`. Each is `gpu_requeue`, `--requeue`, `--time 04:00:00`,
`mdrun -cpi md.cpt -cpt 5 -maxh 3.85`, so a preemption or a wall-clock stop resumes from the
last checkpoint instead of restarting. **A short limit is deliberate** (the Dec-1 lesson that an
over-generous `--time` stops a job being schedulable); 50 ns needs 1 attempt for `spread11` and
2 for the other two, and the script **resubmits itself from inside the Slurm job**, capped at 8
attempts — not a detached helper shell, which is what `work/8b/auto_resume.sh` was when it died
with its parent session on Dec 1.

### Free-GPU census, run before queueing (and it changed the submission)
`CfgTRES gres/gpu` minus `AllocTRES gres/gpu` per node, with **every** `gpu:<type>:<n>` on a
node parsed, not the first — both errors recorded on Dec 1. At 11:40:
configured cluster-wide **A100 63, H100 28, H200 8, L40S 12, V100 16, MIG 1g.10gb 33**;
free and *schedulable* were **3 A100** (g008, 24 free CPU) and **11 H100** (g019 4, g018 3,
g020 2, g029 1, g031 1).
**A third trap, new:** `g002` and `g017` each advertised **3 free A100 with 0 free CPUs**, so
six A100s were counted free and were unusable by any job wanting 8 cores. The census now prints
free CPU and free memory beside free GPUs, because free GPU count alone is not capacity.
`md_spread11_r1` and `md_c8_rep10_r1` both pended for A100 while H100 sat idle, so both were
moved to H100 — cancelled and resubmitted rather than `scontrol update`-ed, because the resume
chain carries the gres in its own `--export` and would otherwise have gone back to asking for
an A100 on attempt 2.
**Reported rather than glossed: `20093916` (`md_spread11_r1`) had flipped from PENDING to
RUNNING in the seconds between the census and the `scancel`, so it was cancelled 4 s into its
run, not while pending.** Nothing was lost — it had written only `md.tpr`, `prod.mdp` and a few
frames, no checkpoint; the replacement job reuses the identical `md.tpr` and `gen-seed 1227`,
and GROMACS backed up the stub `md.log`/`md.xtc`/`md.edr` rather than appending to them.

### Not done, deliberately
**No trajectory analysis and no movie** — explicitly out of scope for this phase. The
production runs are the deliverable; they finish in roughly 4-8 h of wall clock.

### Files added
`work/md/prod.sbatch`, `work/md/probe_gpu.sbatch`, `work/md/prod/<sys>/r<1..3>/`,
`logs/md/prod_job_ids.txt`, `logs/md/prod_*.{out,err}`, `logs/md/thru_thr_c8_rep10_20093893.out`,
`logs/md/probe_probe_h100_spread11_20093898.out`, `work/md/probe/spread11_h100/`.
Dec-5 files, now documented: `work/md/{mdp/*,prep_system.sbatch,throughput.sbatch,prep/*,sys/*}`,
`logs/md/{modeller_4zqk.log,prep_*,thru_*}`.

---

## PHASE 12 — THE REFINEMENT QUESTION, ANSWERED. Jobs 4, 6 and 7 together.
## (2026-12-06). CPU analysis of GPU work that finished Dec 5.

**ONE STATEMENT: partial diffusion helps in proportion to how badly the parent fails, it
fixes geometry legs and not confidence legs, and the drift fraction `f` must be matched to
the parent -- f=0.7 rescues a failing design and mildly damages its interface, f=0.3 on an
already-passing design does nothing measurable at all.**

Job 5 (the AF3 re-score control for set (e), 6 seeds x 288 reps, `20084683/85/87/89/91/93`,
all `COMPLETED 0:0`, 1,728 refolds on disk under `runs/job5/seed8000X/`) was **deliberately
NOT analysed**, on instruction. It is the control that would separate "diffusion" from
"reroll" for set (e), exactly as Job 2 did for the near-misses; until it is read, Job 4's
numbers below are compared against **fresh generation** and against **Job 3's measured
re-score noise**, not against a matched re-score of the same parents.

### Scoring, identical to the headline filter
`work/j46/score.py`, reusing the project's own workers unchanged:
`work/7c/rmsd_worker.py` for the **binder-only** AF3 RMSD leg (recomputed from each child's
CIF pair, because it is never emitted under `C_CRDGRP` group 1 -- 6A.2c) and
`work/8c/af2_metrics.py` for the three AF2 legs on `model_1`. `min_ipae_coi` and `ptm_coi`
come from each run's own `per_example_metrics.csv`.
```
AF3: min_ipae_coi <= 1.5   ptm_coi >= 80   target-aligned binder-only bb RMSD <= 2.5
AF2: binder pLDDT > 80     pae_interaction < 10   binder RMSD vs its own design < 1.0
```
Coverage: **Job 4 1,728/1,728 children scored, 0 RMSD failures, 0 AF2 missing.
Job 6 1,116/1,116 children scored, 0 RMSD failures.**

### (a) JOB 4 — f=0.7 on the 288 set-(e) fold representatives, 1,728 children
Every one of these 288 parents **fails at least one leg** by construction: set (e) is the
disagreement set, so each parent passes one scorer and fails the other.

| | children | AF3 pass | AF2 pass | **BOTH** | rate |
|---|---|---|---|---|---|
| all 1,728 | 1728 | 611 | 1021 | **427** | **24.7 %** (95 % CI 22.7-26.8) |
| campaign fresh generation, for reference | 9900 | 2778 | 3890 | 1981 | **20.0 %** |

**Children pass both at 24.7 % against 20.0 % for fresh generation** -- Fisher OR **1.312,
p = 1.2e-05**, binomial vs 0.2001 p = 2.0e-06. Real, and modest: about a quarter more
both-pass designs per GPU-hour than starting from noise. **184 of 288 parents = 63.9 %**
yield at least one both-pass child, and because the 288 are one-per-fold that is **184 folds
converted from "one scorer rejected it" to "both scorers accept a descendant"**.
It is still a max-over-6 statistic, as 7A's was: of the 184 converted parents, **71 produced
exactly one** both-pass child of six and only **3 produced all six**.

**By the parent's failing leg** (`worst_leg` from `work/job4/representatives.csv`):

| parent's worst leg | parents | children | AF3 | AF2 | BOTH | child both % | parents w/ >=1 | parent % |
|---|---|---|---|---|---|---|---|---|
| `af3_min_ipae` | 108 | 648 | 212 | 411 | 158 | 24.4 % | 75 | 69.4 % |
| `af3_ptm` | 79 | 474 | 113 | 315 | 95 | **20.0 %** | 38 | **48.1 %** |
| `af3_rmsd` | 45 | 270 | 126 | 155 | 86 | **31.9 %** | 33 | **73.3 %** |
| `af2_rmsd` | 35 | 210 | 109 | 90 | 56 | 26.7 % | 23 | 65.7 % |
| `af2_pae` | 19 | 114 | 49 | 47 | 31 | 27.2 % | 14 | 73.7 % |
| `af2_plddt` | 2 | 12 | 2 | 3 | 1 | 8.3 % | 1 | 50.0 % |

| grouping | parents | children | BOTH | child both % | parents w/ >=1 |
|---|---|---|---|---|---|
| parent failed **AF3** (`af2_pass_af3_fail`) | 232 | 1392 | 339 | 24.4 % | 62.9 % |
| parent failed **AF2** (`af3_pass_af2_fail`) | 56 | 336 | 88 | 26.2 % | 67.9 % |
| parent failed **1** leg | 216 | 1296 | 358 | **27.6 %** | 68.1 % |
| parent failed **2** legs | 40 | 240 | 34 | **14.2 %** | 55.0 % |
| parent failed **3** legs | 32 | 192 | 35 | 18.2 % | 46.9 % |
| guidance `focused` | 83 | 498 | 133 | 26.7 % | 69.9 % |
| guidance `nohot` | 75 | 450 | 113 | 25.1 % | 62.7 % |
| guidance `spread` | 130 | 780 | 181 | 23.2 % | 60.8 % |

**HOW BADLY THE PARENT FAILS IS THE DOMINANT VARIABLE, and it is a clean monotone effect.**
Parents split into tertiles of their worst-leg margin (IQRs below threshold, the Phase 9
spread normalisation):

| tertile | margin range | parents | children | BOTH | child both % | parents w/ >=1 | parent % |
|---|---|---|---|---|---|---|---|
| worst third | [-65.11, -1.86] | 96 | 576 | 83 | **14.4 %** | 43 | **44.8 %** |
| middle third | [-1.80, -0.302] | 96 | 576 | 141 | **24.5 %** | 66 | **68.8 %** |
| best third | [-0.296, -0.003] | 96 | 576 | 203 | **35.2 %** | 75 | **78.1 %** |

chi2 = 67.21, df 2, p = 2.5e-15; **Cochran-Armitage trend z = +8.20, p = 2.5e-16**
(parent level chi2 = 24.59, p = 4.6e-06). The worst third converts at **below** the
fresh-generation rate of 20.0 %, i.e. **refining a badly failing design is worse than
generating a new one**; the best third is **1.76x** fresh generation.

**ON WHICH LEG DOES IT ACTUALLY IMPROVE ANYTHING?** Paired parent -> child on the parent's
*own* failing leg, sign-normalised so positive = toward passing, against **Job 3's measured
re-score |delta|** on both-pass designs (p90, the band that matters for a shortlist):

| parent's worst leg | children | median delta | mean delta | % better | % crossing that leg | Job 3 p90\|d\| | median exceeds noise? |
|---|---|---|---|---|---|---|---|
| `af3_min_ipae` | 648 | **+0.030** | **-0.614** | 51.5 % | 36.4 % | 0.0805 | **no** |
| `af3_ptm` | 474 | **+0.000** | **-1.557** | 46.0 % | 25.3 % | 1.0000 | **no** |
| `af3_rmsd` | 270 | **+0.828 A** | +0.491 | 77.4 % | 65.9 % | 0.4976 | **YES** |
| `af2_rmsd` | 210 | **+0.594 A** | +0.578 | 69.5 % | 48.6 % | 0.1860 | **YES** |
| `af2_pae` | 114 | **+3.182** | +3.864 | 64.9 % | 46.5 % | 0.7020 | **YES** |
| `af2_plddt` | 12 | **+6.33** | -3.088 | 58.3 % | 25.0 % | 1.5563 | **YES** |

**This is 7A's finding, confirmed at scale and extended to both scorers.** On the two AF3
*confidence* legs the median child is indistinguishable from its parent (+0.030 and exactly
0.000, both inside Job 3's band) and the **mean is negative** -- children are on average
slightly worse, and crossover comes from the spread, not from the model optimising anything.
On every *geometry* leg -- AF3 binder-only RMSD, AF2 binder RMSD, AF2 interface pAE -- the
median improvement is large and **beyond scorer noise**. 7A saw this only for `af3_rmsd` at
n=22 parents and called it suggestive; at n=270 parents, plus two independent AF2 legs, it is
established.

**Band note, and a correction worth making:** the figure 0.604 is **7B's 10 %-flip margin on
`af3_min_ipae`, fitted on the WHOLE campaign** (passes, near-misses and fails together). Job 3
then showed that 7B's tail came almost entirely from *bad* designs, and measured the re-score
spread on both-pass designs at **median \|d\| 0.025, p90 0.0805, max 0.280** -- about **24x
tighter**. Using 0.604 as the band here would have been ~24x too loose and would have hidden
nothing (the `af3_min_ipae` median improvement of +0.030 is inside both), but on the legs
where the improvement is real the tight band is what makes the call. Both are quoted above.

### (b) JOB 6 — f=0.3 on the 186 BOTH-PASS fold representatives, 1,116 children
These parents already pass both scorers, and each is the most robust member of its fold
(maximum spread-normalised worst-leg margin). The control for "do nothing" is **Job 3**:
100 both-pass designs re-scored by both models at new seeds.

AF2 on these children was **never submitted** -- it was item 4 of the staged
post-maintenance queue, dependent on Job 6, and Job 6 finished on Dec 5 without it firing. It
was built and run today: **job 20093901**, 4 tasks, `COMPLETED 0:0` in 37-49 min,
**1,116/1,116 `.done.txt` and 1,116 `model_1` PDBs**, **1,116 `Loaded <jobname>.pickle`** lines,
and **0** logs containing `SUBMIT`/`COMPLETE:`/`api.colabfold` with **0** `uniref.a3m` anywhere
under `runs/job6af2/` -- nothing left the cluster.

| | result | Job 3 control (plain re-score, new seeds, no diffusion) |
|---|---|---|
| children still **BOTH**-pass | **915 / 1,116 = 82.0 %** (95 % CI 79.6-84.2) | **87 / 100 = 87.0 %** |
| children still **AF3**-pass | **1,024 / 1,116 = 91.8 %** | **95 / 100 = 95.0 %** |
| children still **AF2**-pass | **977 / 1,116 = 87.5 %** | **92 / 100 = 92.0 %** |
| parents with >=1 both-pass child | **185 / 186 = 99.5 %** | — |
| parents with **all 6** children both-pass | 95 / 186 = 51.1 % | — |
| parents with **0** both-pass children | **1** | — |

**82.0 % vs 87.0 %: Fisher OR 0.680, p = 0.272 -- not distinguishable** (AF3 alone 91.8 % vs
95.0 %, OR 0.586, p = 0.335; AF2 alone 87.5 % vs 92.0 %). Gentle refinement of an
already-passing design is, at the verdict level, the same as doing nothing -- and every point
estimate is *below* the control, not above it.

Paired parent -> child, per leg, sign-normalised so positive = better:

| leg | n | parent med | child med | median delta | mean delta | % better | exceeds Job 3 p90? |
|---|---|---|---|---|---|---|---|
| `af3_min_ipae` | 1116 | 0.970 | 0.980 | **-0.010** | -0.168 | 39.2 % | no (0.0805) |
| `af3_ptm` | 1116 | 87.5 | 87.0 | **0.000** | -0.479 | 21.4 % | no (1.000) |
| `af3_rmsd` (binder-only) | 1116 | 1.030 | 1.127 | **-0.068** | -0.423 | 40.5 % | no (0.4976) |
| `af2_plddt` | 1116 | 95.207 | 94.974 | **-0.062** | -2.587 | 43.5 % | no (1.5563) |
| `af2_pae` | 1116 | 4.109 | 4.153 | **-0.024** | -1.180 | 41.5 % | no (0.7020) |
| `af2_rmsd` | 1116 | 0.325 | 0.359 | **-0.014** | -0.342 | 36.9 % | no (0.1860) |

**All six median deltas are inside Job 3's re-score band and all six point the wrong way**, with
only 21-44 % of children better than their own parent. The AF2 mean deltas (-2.59 pLDDT,
-1.18 pAE) are much larger than their medians, which is AF2's bistability from Job 3 showing up
again: a handful of children flip fold, the rest reproduce almost exactly.
And on the quantity Job 3 showed actually predicts surviving a re-score -- the spread-normalised
**worst-leg margin** -- refinement makes things slightly *worse*: parent median **1.400 IQRs**,
child median **1.200**, median delta **-0.147**, and only **23.0 %** of children are more robust
than their own parent. **There is no improvement to report, on any leg.**

And the interface itself is simply **preserved, not improved** -- paired on the child's own
AF3 refold with the same two workers that produced the Phase 10 and Phase 11 tables
(`work/physics/physics_worker2.py`, `work/blocking/blocking_worker.py`):

| column | n | parent med | child med | median delta | % better | % same | % worse |
|---|---|---|---|---|---|---|---|
| PD-1 occlusion `occl_frac` | 1116 | 0.486 | 0.488 | **+0.000** | 51.0 % | 0.0 % | 49.0 % |
| epitope residues blocked (of 21) | 1116 | 15 | 15 | **0** | 17.5 % | 64.0 % | 18.5 % |
| buried area `bsa_total` | 1116 | 1769.3 | 1767.0 | **-0.3 A^2** | 49.7 % | 0.0 % | 50.3 % |
| interface H-bonds | 1116 | 12.5 | 12 | **0** | 39.4 % | 16.7 % | 43.9 % |
| buried unsatisfied polars | 1116 | 4 | 4 | **0** | 37.5 % | 24.6 % | 38.0 % |
| salt bridges | 1116 | 4 | 4 | **0** | 26.9 % | 42.3 % | 30.8 % |

A near-perfect 50/50 better/worse split on the two continuous columns is what **symmetric
noise about the parent** looks like. So f=0.3 is doing exactly what 7A measured it to do
mechanically (backbone moves ~0.09 A, 8-12 residues change) and **none of that motion buys
anything on a design that already passes.** The only honest use for it on this population is
as a *source of sequence variants at constant quality* -- which is a real use, but it is not
refinement.

**Same comparison for Job 4's f=0.7 children, which is the contrast that matters:**

| column | n | parent med | child med | median delta | % better | % worse |
|---|---|---|---|---|---|---|
| PD-1 occlusion | 948 | 0.468 | 0.449 | **-0.008** | 43.1 % | **56.9 %** |
| epitope residues blocked (of 21) | 948 | 15 | 14 | 0 | 23.3 % | **40.5 %** |
| buried area | 948 | 1732.2 | 1689.8 | **-22.2 A^2** | 42.8 % | **57.2 %** |
| interface H-bonds | 948 | 12 | 11 | **-1** | 38.3 % | **51.9 %** |

n is **948 of 1,728** and not more, for a stated reason: a parent's interface numbers are only
comparable with its child's if both were measured on **AF3 refold** coordinates (the Phase 10
coordinate rule), and 130 of the 288 set-(e) representatives exist only in **set C**, whose row
is measured on **AF2** coordinates. Those 130 parents are excluded rather than compared across
scorers. **f=0.7 costs interface: occlusion, buried area and H-bonds all move the wrong way in
~52-57 % of children.** f=0.3 costs nothing. (`count_of_22` was not recomputed for children;
`n_epitope_blocked` out of 21 is the Phase 11 measure and is the stronger one.)

### (c) PUTTING IT TOGETHER WITH THE TARGETED EXPERIMENT (Job 7, Dec 5)
Job 7 is also absent from every earlier section, so it is recorded here. Two single designs,
chosen as opposites, each diffused and scored on both models:
jobs **20087606** (f=0.7 on `spread_8`), **20087608** (f=0.7 on `spread_124`),
**20087758** (f=0.3 on `spread_124`), AF2 **20087902_[0-3]**, all `COMPLETED 0:0`.
Scripts `work/job7/{score_children.py,compare.py}`, table `work/job7/compare.json`.

| parent | what it was | f | children | AF3 | AF2 | BOTH | epitope (of 21) |
|---|---|---|---|---|---|---|---|
| `pdl1_96_120_spread_8_job1` | **failing**: AF3 `min_ipae` **+0.480** over | 0.7 | 24 | 17 | 11 | **10** | **21/21 kept in all 10** |
| `pdl1_71_95_spread_124_job0` | **nearly passing**: AF2 binder RMSD **+0.045** over | 0.7 | 18 | 12 | 5 | 4 | **18/21 — LOST in all 4** |
| `pdl1_71_95_spread_124_job0` | same | 0.3 | 24 | **24** | 9 | **9** | **19/21 kept in 7 of 9** |
| `pdl1_71_95_spread_124_job0` | same, from Job 4 | 0.7 | 6 | 1 | 0 | **0** | — |

**The two single designs and the two populations say the same thing.** `spread_8` fails a leg
by a wide margin and f=0.7 rescued it ten times over without losing a single epitope residue.
`spread_124` misses by 0.045 A and f=0.7 **destroyed** it -- every one of the 4 surviving
children dropped from 19/21 epitope residues to 18/21, and in Job 4's independent 6 children at
the same f **none** passed both -- while f=0.3 kept all 24 children AF3-passing and preserved
the epitope in 7 of 9 both-pass children.

**And the f-dependence is a measurable population effect, not two anecdotes.** 7A's 3,708
children re-read on the headline binder-only leg plus the AF2 filter
(`work/j46/an_7a_perf.py`; 7A itself reported the whole-complex leg, so these are lower than
7A's published numbers):

| f | children | AF3 pass | **BOTH pass** | child both % | parents with >=1 both |
|---|---|---|---|---|---|
| 0.3 | 1236 | 388 | 254 | **20.6 %** | 195 |
| 0.5 | 1236 | 411 | 285 | **23.1 %** | 219 |
| 0.7 | 1236 | 436 | 325 | **26.3 %** | 247 |
| union | 3708 | 1235 | 864 | 23.3 % | **380 / 618 = 61.5 %** |

**Cochran-Armitage trend z = +3.378, p = 7.3e-04.** On *failing* parents more drift is
monotonically better, and **f=0.3 (20.6 %) is indistinguishable from fresh generation
(20.0 %)** -- i.e. gentle diffusion of a near-miss buys nothing over starting again, which is
the same null result Job 6 returns for gentle diffusion of a *passing* design.

#### THE RULE, with the numbers behind it
| parent state | use | evidence |
|---|---|---|
| **fails a leg badly** (worst-leg margin worse than ~-1.8 IQR) | **don't refine -- generate instead.** 14.4 % child both-pass is *below* the 20.0 % fresh rate | Job 4 margin tertiles, CA z=+8.20 p=2.5e-16 |
| **fails a leg by a clear but moderate margin** | **f=0.7.** 35.2 % child both-pass, 78.1 % of parents convert; and the geometry legs genuinely improve beyond scorer noise | Job 4 best tertile; Job 4 per-leg table; 7A f-trend p=7.3e-04; Job 7 `spread_8` |
| **misses by less than scorer noise** (e.g. 0.045 A on an AF2 leg) | **f=0.3, or re-score and move on.** f=0.7 destroys the epitope placement it was selected for | Job 7 `spread_124` at both f; Job 4's 6 f=0.7 children of it, 0 both-pass |
| **already passes both** | **nothing to gain.** 91.8 % vs 95.0 % for doing nothing (p=0.335), every leg median inside the noise band and pointing down, interface preserved not improved | Job 6 vs Job 3; Job 6 interface table |

**The mechanism is consistent throughout and worth stating plainly: partial diffusion does not
optimise a confidence score. It resamples sequence on a near-fixed backbone, and it repairs
geometry.** A parent whose problem is geometric (either scorer's RMSD, or AF2's interface pAE)
gets genuinely fixed. A parent whose problem is AF3's `min_ipae_coi` or `ptm_coi` gets rerolled,
and the yield is whatever the spread of the reroll happens to deliver -- which is why Job 2's
McNemar result (diffusion beats plain re-scoring, p=6.8e-24) and this one coexist without
contradiction: diffusion beats a reroll **on average across all legs**, while on the two AF3
confidence legs specifically it *is* essentially a reroll.

### Files added
`work/j46/score.py`, `job4_children.csv` (1,728 x 19), `job6_children.csv` (1,116 x 19),
`an_job4.py`, `job4_summary.json`, `an_job4_noise.py`, `job4_noise.json`,
`an_job6.py`, `job6_summary.json`, `an_7a_perf.py`, `sevenA_perf.json`,
`epi_block.py`, `job4_epiblock.csv`, `job6_epiblock.csv`, `an_preserve.py`, `preserve.json`.
AF2 on Job 6's children: inputs `work/job6af2/{a3m,pickles,shards}` (1,116 each, binder
template mask asserted 0 for all 1,116, target template computed once), log
`logs/postmaint/build_job6af2.log`, run `runs/job6af2/shard{0..3}` (job **20093901**).
Backup `CLAUDE.md.bak.1206`.

---

## PHASE 11C — THE 450 ns ANALYSED. System 4 dropped. (2026-12-07)

**HEADLINE: both designs held for the whole 50 ns in every replicate, and on the three
measurements asked for they held at least as well as the natural PD-1/PD-L1 complex.
Nothing dissociated anywhere: the PBC-aware target-binder minimum distance sat at
2.62-2.66 A in all nine runs from t=0 to t=50 ns. The one place a design looks worse
than nature -- binder internal RMSD -- reverses once the 8 residues MODELLER built into
PD-1's unmodelled loop are excluded, and that control is reported below rather than left
as a flattering comparison.**

No simulation was started in this phase. Nothing here is converted into a binding
strength, a Kd, a Ki or an affinity, and none of these numbers supports one.

### SYSTEM 4 DROPPED, as instructed
`pdl1_71_95_spread_124_job0` was never prepared and is now dropped. Reason, measured
with gemmi on the structures themselves (Phase 11B): **PD-L1's own CYS23-CYS97 SG-SG is
3.248 A in that design's AF3 refold** (3.548 A in its designed CIF) **against 2.036 A in
the MODELLER-completed 4ZQK crystal**. `pdb2gmx` links a disulfide only inside
1.80-2.20 A, so the system could only have been built with PD-L1's structural IgV
disulfide absent -- i.e. with the target as a different molecule in that one system,
and no longer comparable with the other three.

**This is a prediction-quality observation about that one design, not a defect in the
protocol.** The protocol reproduced the disulfide correctly everywhere it was given a
structure that has one: 1.912 A (`spread11`), 1.827 A (`c8_rep10`), 2.036/2.044 A (the
two crystal disulfides). What varies is how faithfully a given AF3 refold reproduces the
target's own covalent geometry, and on this design it does not. Three systems are
reported. The other options recorded in 11B (take another member of fold 161; force the
bond and let EM pull 1.2 A through a buried pair; simulate it reduced) were not taken.

### WHAT WAS SIMULATED
| system | what it is | binder | atoms | replicates |
|---|---|---|---|---|
| `4zqk` | MODELLER-completed 4ZQK crystal complex, the natural reference | PD-1, 114 res | 46,386 | 3 x 50 ns |
| `spread11` | `pdl1_50_70_spread_11_job2`, AF3 refold (a Phase 10 final-3 design) | 68 res | 31,320 | 3 x 50 ns |
| `c8_rep10` | `pdl1_96_120_spread_8_job1_generated_rep10_job0`, an f=0.7 child of the campaign's best blocker | 101 res | 51,309 | 3 x 50 ns |

450 ns in total, 5,001 frames per replicate (10 ps), all nine `COMPLETED 0:0` on Dec 6.
The three replicates of a system are independent trajectories from the same NPT
endpoint with fresh velocities (`gen-vel=yes`, distinct `gen-seed`), not continuations.

### PREPARATION, AND THE FIRST FAILURE
**`gmx trjconv -pbc mol -center` ALONE DID NOT HOLD THE COMPLEX TOGETHER.** Run exactly
as specified on `4zqk` r1 it produced a binder centre-of-mass track with **237
discontinuities larger than 1 nm and a single 10 ps step of 12.324 nm** -- a protein
cannot move 12 nm in 10 ps. Cause: `-pbc mol` re-images **each molecule's centre of mass**
into the box independently, so once the complex drifted against a box face the binder
was placed a whole box vector away from the target. Taken at face value this run -- which is the NATURAL
complex, not a design -- would have shown PD-1 flying 85.8 A (8.576 nm) off PD-L1 by
t = 50 ns, and every measurement in this phase would have been wrong in the same way.

Settled with a PBC-INDEPENDENT measurement before changing anything: `gmx mindist`
between target and binder heavy atoms on the **untouched** `md.xtc` gives
mean 0.263 nm, max 0.281 nm over the full 50 ns. The complex never separates; the jumps
were imaging, not physics.

Sequence actually used, and it is reported rather than silently substituted:
```
gmx trjconv -pbc whole    repair molecules broken across a face
gmx trjconv -pbc nojump   keep every atom in the image it occupied at t=0
gmx trjconv -center       no -pbc flag, so a pure translation; cannot re-image
```
| | requested `-pbc mol -center` | `whole + nojump + center` |
|---|---|---|
| max 10 ps COM step | **12.324 nm** | **0.220 nm** |
| steps > 0.5 nm | 342 | **0** |
| max COM displacement | 12.359 nm | 0.488 nm |

Verified on **all nine** replicates after the fix: **zero** steps above 0.5 nm anywhere,
largest single 10 ps step 0.235 nm, largest COM displacement 0.570 nm.

### A SECOND TRAP, CAUGHT BEFORE IT COST ANYTHING: the chain order is not the same in all three systems
`topol.top`'s `[ molecules ]` block lists **`Protein_chain_B` FIRST in `spread11` and
`c8_rep10`** and `Protein_chain_A` first in `4zqk`. The binder is therefore atoms
1-1053 in `spread11` and 1-1582 in `c8_rep10`, but atoms 1853-3610 in `4zqk`. "The first
1852 atoms are the target" -- the obvious assumption -- **would have swapped target and
binder in two of the three systems** and silently inverted every measurement there.
Index groups are built by `work/md/analysis/scripts/make_ndx.py`, which reads the
molecule order from `topol.top` and then identifies the target **by its sequence** (the
115-residue PD-L1 string), never by chain letter or position; the gro atom order is
asserted against the topology before anything is written. Same rule as the Phase 3
numbering trap, the 6D length-based chain bug and the Phase 8B renumbering bug.

### WHAT EACH MEASUREMENT IS FITTED ON
| # | measurement | tool | fit group | measured group | reference |
|---|---|---|---|---|---|
| 1 | binder COM displacement | `gmx trjconv -fit rot+trans` then `gmx traj -com` | **target backbone** (N,CA,C,O of the 115 PD-L1 residues, 461 atoms) | binder, all atoms, mass-weighted COM | its own position at t=0 |
| 2 | interface buried area | freesasa 2.2.1 | **no fit** -- SASA is invariant to rigid motion | protein heavy atoms, both chains | none |
| 3 | binder internal RMSD | `gmx rms -fit rot+trans` | **binder backbone on itself** | the same binder backbone | the binder's own t=0 structure |
| C | control: minimum distance | `gmx mindist` | none, PBC-aware | target heavy vs binder heavy | none |

Measurement 2 uses the **Phase 10 convention exactly**, so the numbers sit on the same
scale as `work/physics/bothpass_physics.csv`: freesasa defaults (Lee & Richards, probe
1.4 A, 20 slices, ProtOr radii), `bsa_total = SASA(target) + SASA(binder) -
SASA(complex)` summed over every atom. Two stated differences from Phase 10, both
applied identically to every system and frame: hydrogens are removed (an MD frame has
them, the refolded CIFs did not), and GROMACS's C-terminal `OC1/OC2` are renamed
`O/OXT`. Sampled every **50 ps** (1,001 points per replicate); measurements 1 and 3 use
all 5,001 frames.

**Third failure, found by the tool complaining rather than by reading the output:**
AMBER names isoleucine's delta carbon **CD**, the PDB and freesasa's ProtOr classifier
call it **CD1**. Left alone freesasa printed `atom 'ILE CD' unknown, guessing element
is C, radius 1.700 A` where ProtOr gives **1.880 A** -- a silent per-ILE radius
difference against every Phase 10 number. Renamed, and the script now asserts that
**every** (residue, atom) pair in the frame is known to the classifier
(`Classifier().radius()` returns -1.0 for an unknown pair), so a future naming
difference stops the run instead of shifting the areas.

### CONTROL FIRST: NOTHING CAME APART, ANYWHERE
PBC-aware minimum heavy-atom distance between target and binder, last 20 ns:

| system | r1 | r2 | r3 | mean | spread across reps | within-rep SD | agree? |
|---|---|---|---|---|---|---|---|
| `4zqk` natural | 2.63 | 2.64 | 2.60 | **2.62 A** | 0.03 | 0.07 | **yes** |
| `spread11` | 2.64 | 2.63 | 2.69 | **2.65 A** | 0.06 | 0.07 | **yes** |
| `c8_rep10` | 2.66 | 2.65 | 2.66 | **2.66 A** | 0.01 | 0.08 | **yes** |

A dissociation would appear here and nowhere else in this analysis. There is none: over
all nine replicates and the full 450 ns the maximum this quantity ever reached was
**2.94 A**. Every verdict below is about *how* each complex held, not whether it held.

**AGREEMENT CRITERION, fixed before the numbers were looked at:** the three replicates of
a system agree on a measurement if the spread of their last-20-ns means (max - min) is no
larger than the mean within-replicate SD over that same window -- i.e. the replicates
differ by less than each one fluctuates on its own. Both numbers are given either way and
no disagreeing replicate is averaged away.

### 1. DOES THE BINDER SLIDE OFF?  Binder COM displacement, last 20 ns (A)
| system | r1 | r2 | r3 | mean | spread | within-SD | agree? |
|---|---|---|---|---|---|---|---|
| `4zqk` natural | 2.47 +- 0.63 | **3.73** +- 0.49 | 2.20 +- 0.66 | **2.80** | 1.53 | 0.59 | **no** (2.6x) |
| `spread11` | 0.99 +- 0.28 | 1.17 +- 0.33 | 0.76 +- 0.23 | **0.97** | 0.41 | 0.28 | no (1.5x) |
| `c8_rep10` | 1.38 +- 0.45 | 0.90 +- 0.38 | 1.07 +- 0.38 | **1.12** | 0.48 | 0.40 | no (1.2x) |

**Neither design slides.** Both sit about **1 A** from where they started after 50 ns,
against **2.8 A** for the natural complex -- the designs move 35 % (`spread11`) and
40 % (`c8_rep10`) as far as PD-1 does. No replicate of either design ever exceeded 1.4 A as a last-20-ns mean, and
the largest excursion at any single frame of the whole 50 ns was 2.7 A
(`spread11`) and 4.1 A (`c8_rep10`), against 5.7 A for the natural complex.

Disagreement, named: **`4zqk` r2 is the outlier** (3.73 A against 2.47 and 2.20) and it
drives the natural complex's failure of the agreement test. Both designs also fail the
test formally, but the absolute disagreement is **0.41 A and 0.48 A** -- sub-Angstrom,
i.e. the criterion is strict rather than the replicates being contradictory.

### 2. DOES THE GRIP HOLD?  Interface buried area, last 20 ns (A^2)
| system | r1 | r2 | r3 | mean | spread | within-SD | agree? |
|---|---|---|---|---|---|---|---|
| `4zqk` natural | 1576 +- 74 | 1698 +- 69 | **1484** +- 99 | **1586** | 213 | 81 | **no** (2.6x) |
| `spread11` | 2093 +- 98 | 2046 +- 109 | 2116 +- 78 | **2085** | 70 | 95 | **yes** |
| `c8_rep10` | 2355 +- 88 | 2420 +- 74 | 2333 +- 100 | **2369** | 87 | 88 | **yes** |

**The grip holds, and both designs hold a larger interface than the natural complex
does** -- 2,085 and 2,369 A^2 against 1,586 A^2, i.e. +31 % and +49 %. **Both designs
agree across their three replicates; the natural complex does not** (r3 falls to 1,484
A^2 while r2 sits at 1,698).

Each interface relaxes on entering explicit water and then stops:
| system | t = 0 | last 20 ns | loss |
|---|---|---|---|
| `4zqk` | 1704.9 | 1586.0 | **7.0 %** |
| `spread11` | 2395.7 | 2084.8 | **13.0 %** |
| `c8_rep10` | 2585.6 | 2369.4 | **8.4 %** |

Worth noting against the static tables: `spread11`'s Phase 10 value on its AF3 refold was
**2311.6 A^2**, and its equilibrated t=0 is 2395.7 -- so the static number was not an
artefact of the refold. The natural complex's crystal value in the Phase 10 reference row
was **1570.6 A^2**, and 50 ns of unrestrained MD settles at **1586 A^2**: the MD
reproduces the crystal interface to **1 %**, which is the strongest available check that
the force field and this measurement are not drifting somewhere of their own.

### 3. DOES THE BINDER STAY FOLDED?  Binder internal backbone RMSD, last 20 ns (A)
| system | r1 | r2 | r3 | mean | spread | within-SD | agree? |
|---|---|---|---|---|---|---|---|
| `4zqk` natural, all 114 res | 1.84 +- 0.17 | 1.86 +- 0.15 | **2.44** +- 0.25 | **2.05** | 0.60 | 0.19 | **no** (3.2x) |
| **`4zqk`, excluding the rebuilt loop** | 1.20 | 1.38 | 1.27 | **1.28** | **0.17** | 0.11 | no (1.5x) |
| `spread11` | **1.85** +- 0.20 | 1.20 +- 0.13 | 1.28 +- 0.14 | **1.44** | 0.65 | 0.16 | **no** (4.2x) |
| `c8_rep10` | **2.41** +- 0.43 | 1.15 +- 0.29 | 1.56 +- 0.58 | **1.71** | **1.26** | 0.44 | **no** (2.9x) |

**Both designs stay folded** -- every replicate of both ends between 1.15 and 2.41 A of
its own starting structure, which for a 68- and a 101-residue de novo backbone is a
folded protein breathing, not one coming apart. But this is the one measurement where
the replicates genuinely disagree, and where the flattering comparison does not survive
its control:

- **The natural binder's 2.05 A is mostly ONE loop.** PD-1's residues auth 85-92 are
  unmodelled in 4ZQK and were built by MODELLER (Phase 11B). Excluding those 8 residues
  from the RMSD -- the same `gmx rms` call on one index group narrower -- drops the
  natural binder to **1.20 / 1.38 / 1.27 A, mean 1.28 A**, and its replicate spread from
  0.60 A to **0.17 A**. So **the natural binder is the most stably folded of the three
  after all**, and the designs at 1.44 and 1.71 A are comparable to slightly worse, not
  better. Figure `md_3b_4zqk_loop_control.png`.
- **`c8_rep10` r1 disagrees with its own siblings** (2.41 A against 1.15 and 1.56) and
  its curve shows a **step at ~23 ns**, not a drift; r3 steps at ~43 ns. Within-run it
  goes 1.05 A over the first 20 ns to 2.41 A over the last 20 ns. One of three replicates
  of this design undergoes a discrete internal rearrangement that the other two do not.
  Reported, not averaged: on this measurement `c8_rep10` has the widest replicate spread
  anywhere in the phase (1.26 A).
- **`spread11` r1 likewise** goes 1.22 -> 1.85 A while r2 and r3 stay at 1.20 and 1.28.

### SO, PLAINLY
| | held? | as well as the natural complex? |
|---|---|---|
| **`spread11`** (68 res) | **Yes.** Never left contact; 0.97 A of COM drift; 2,085 A^2 of interface with all three replicates agreeing; folded in all three. | **On binding, better** -- a third of the natural complex's drift and +31 % interface, and its replicates agree where the natural complex's do not. **On its own fold, slightly worse** (1.44 A vs 1.28 A for PD-1 with its rebuilt loop excluded), and one replicate of three drifts to 1.85 A. |
| **`c8_rep10`** (101 res) | **Yes, with one caveat.** Never left contact; 1.12 A of COM drift; the largest interface of the three at 2,369 A^2, replicates agreeing. | **On binding, better** -- +49 % interface, 40 % of the natural drift. **On its own fold, the weakest of the three**: mean 1.71 A, and replicate 1 steps to 2.41 A at ~23 ns while the other two do not. |
| `4zqk` natural (reference) | Yes. | - |

**What this does not say.** These are 50 ns rigid-free simulations of three complexes;
holding for 50 ns is a necessary property, not a sufficient one, and a larger or
longer-held interface is not an affinity. The natural complex here is a **8.2 uM** binder
(Cheng et al. 2013, recorded in Phase 10) and it is outperformed on both binding
measurements by both designs -- which is a reason to be careful about reading these
measures as quality, not a reason to believe the designs bind more tightly. **No Kd, Ki,
IC50 or binding free energy is computed or implied anywhere in this phase.**

Other caveats, in full: three replicates per system is enough to see a disagreement and
not enough to weight it; the designs' starting structures are AF3 **predictions** while
`4zqk` is a crystal structure completed by MODELLER (26 side chains plus PD-1's 85-92
loop), so the two arms do not start from evidence of the same kind; the force field,
water model and the single 300 K / 1 bar state point are those of Phase 11B and were not
varied; and the interface-area convention, while identical to Phase 10's, counts a
heavy-atom-only surface with no hydrogens on a model that has them.

### THE SIDE-BY-SIDE MOVIE
**Best design = `spread11`**, chosen on the measurements above and stated rather than
assumed: it is the only system that **agrees across its three replicates on interface
area while also having the smallest COM drift of the three**, and its binder-RMSD spread
(0.65 A) is half `c8_rep10`'s (1.26 A). `c8_rep10` buries more area but is the one design
with a replicate that visibly rearranges. **Replicate 1** is shown for both systems,
picked by the same rule applied to both and recorded in `rep_choice.json`: rank each of
a system's three replicates by how far its last-20-ns mean sits from that system's mean
of means, on each of the three measurements, and take the smallest rank sum. `spread11`
r1 = 5 (r3 6, r2 7); `4zqk` r1 = 4 (r2 7, r3 7). No tie in either case. (The same rule
picks r3 for `c8_rep10`, which is not in the movie.)

How the two panels come to share one camera, which is the only non-obvious part:
1. each trajectory is already fitted on **its own** PD-L1 backbone, so PD-L1 is
   stationary inside each panel;
2. **one** rigid transform -- Kabsch, computed once from the design's frame-0 PD-L1
   backbone onto 4ZQK's frame-0 PD-L1 backbone, 461 atoms atom-for-atom -- puts the two
   trajectories in a single coordinate frame. It brings the two PD-L1 copies to
   **0.72 A** of each other (from 25.00 A), and it is applied unchanged to every atom of
   every frame, so **no per-frame fitting is hidden in the movie and the motion shown is
   the real motion**;
3. both are loaded into **one** VMD session and the camera matrices are copied from one
   molecule to the other, so the panels are the same camera by construction rather than
   by matching numbers by hand.
PD-L1's own backbone wanders at most **1.63 A** (4ZQK) and **1.47 A** (`spread11`) across
the 251 frames -- that residual is the target's internal flexibility, not camera motion.

251 frames at 200 ps apart (0-50 ns), 900x900 per panel, VMD 1.9.3 TachyonInternal with
ambient occlusion and shadows, orthographic, white background; stacked horizontally by
`ffmpeg hstack`, titles and the running time stamp by `drawtext`. 25 fps, so 5 ns of
simulation per second of video and 10.0 s in total.

**FAILURE, reported not worked around: this `ffmpeg/6.0` build has no `libx264`**
(`ffmpeg -encoders` lists `mpeg4`, `msmpeg4`, `apng` and no H.264 encoder at all). The
`.mp4` is therefore **MPEG-4 part 2**, which VLC and QuickTime open but some slide
software will not. A **GIF** is written alongside it for that case, and a PNG of the
first frame for a slide that cannot carry video at all.

### VERDICT TABLE, one line each
| design | slid off? | grip held? | stayed folded? | as good as the natural complex? |
|---|---|---|---|---|
| `spread11` | **no** -- 0.97 A | **yes** -- 2,085 A^2, replicates agree | **yes** -- 1.44 A, one replicate at 1.85 | **better on both binding measures, slightly worse on its own fold** |
| `c8_rep10` | **no** -- 1.12 A | **yes** -- 2,369 A^2, replicates agree | **yes, but** -- 1.71 A, replicate 1 steps to 2.41 A at ~23 ns | **better on both binding measures, the weakest of the three on its own fold** |

### FILES, sizes read off disk with `stat -c %s`

**Plots -- every one 150 dpi, white background, ready for slides. Exact paths:**

| bytes | px | path |
|---|---|---|
| **381,375** | 1440x750 | `<PROJECT_ROOT>/work/md/analysis/png/md_1_com_displacement.png` |
| **451,392** | 1440x750 | `<PROJECT_ROOT>/work/md/analysis/png/md_2_interface_area.png` |
| **359,929** | 1440x750 | `<PROJECT_ROOT>/work/md/analysis/png/md_3_binder_rmsd.png` |
| **255,812** | 1440x750 | `<PROJECT_ROOT>/work/md/analysis/png/md_3b_4zqk_loop_control.png` |
| **418,394** | 1440x750 | `<PROJECT_ROOT>/work/md/analysis/png/md_0_mindist_control.png` |
| **109,113** | 1680x630 | `<PROJECT_ROOT>/work/md/analysis/png/md_4_last20ns_summary.png` |

What each one is: `md_1_com_displacement.png` measurement 1, all 9 replicates + the natural complex; `md_2_interface_area.png` measurement 2, same axes; `md_3_binder_rmsd.png` measurement 3, same axes; `md_3b_4zqk_loop_control.png` the MODELLER-loop control for measurement 3; `md_0_mindist_control.png` the dissociation control; `md_4_last20ns_summary.png` last-20-ns means, one dot per replicate.

**Movie:**

| bytes | path |
|---|---|
| **19,836,409** | `<PROJECT_ROOT>/work/md/analysis/movie/md_sidebyside.mp4` |
| **14,685,432** | `<PROJECT_ROOT>/work/md/analysis/movie/md_sidebyside.gif` |
| **717,009** | `<PROJECT_ROOT>/work/md/analysis/movie/md_sidebyside_frame0.png` |

`md_sidebyside.mp4` -- 251 frames, 1800x900, MPEG-4 part 2, 25 fps, 10.0 s; `md_sidebyside.gif` -- same movie as a GIF (12 fps, 1100 px wide) because this ffmpeg has no libx264; `md_sidebyside_frame0.png` -- frame 0 as a still.

**Numbers behind every table above:**

| bytes | path |
|---|---|
| 2,375 | `<PROJECT_ROOT>/work/md/analysis/csv/last20ns_per_replicate.csv` |
| 11,166 | `<PROJECT_ROOT>/work/md/analysis/csv/stats.json` |
| 402 | `<PROJECT_ROOT>/work/md/analysis/csv/loop_control.json` |
| 2,526 | `<PROJECT_ROOT>/work/md/analysis/csv/rep_choice.json` |
| 2,094 | `<PROJECT_ROOT>/work/md/analysis/ndx/index_meta.json` |

Per-replicate raw series (9 x 4 files, `gmx`-written `.xvg` plus the freesasa `.csv`) in `work/md/analysis/xvg/`:
**49 files, 3,828,988 bytes in total** (`<sys>_r<n>_{com_binder,rmsd_binder,mindist,numcont}.xvg`, `_bsa.csv`, and the three `4zqk_r<n>_rmsd_binder_noloop.xvg`).

Scripts, all under `work/md/analysis/scripts/`: `make_ndx.py` (index groups, target found by sequence), `prep_measure.sh` (PBC + the three measurements + the mindist control), `sasa_traj.py` (Phase 10 freesasa convention over a trajectory), `analyse.py` (statistics + four figures), `loop_control.py`, `pick_rep.py`, `align_movie.py`, `render_movie.tcl`, `make_movie.sh`. Logs in `logs/md/analysis/`. Backup of the previous notebook: `CLAUDE.md.bak.1207`.

Intermediates (the PBC-repaired and target-fitted trajectories, the 1,001-frame heavy-atom PDBs and the 502 rendered TGAs) were written to session scratch and are **not** durable; `prep_measure.sh` regenerates them from `work/md/prod/` in about 35 s per replicate.

---

## PHASE 11C ADDENDUM — one movie per design, surface renders, and tall plots
## (2026-12-07). No new simulation; the 450 ns on disk is unchanged.

Four movies now exist: **ribbon and surface, for `spread11` and for `c8_rep10`**, each
against 4ZQK. The ribbon movie reported earlier is kept untouched and the three new
ones are additions, so nothing already handed over was rewritten. The three curve
figures also exist in a second, tall layout for a narrow side panel; the wide ones are
untouched.

### WHICH REPLICATE, AND WHY IT IS NOT REPLICATE 1 FOR BOTH
The second movie uses **`c8_rep10` replicate 3**, by the *same* rule the first movie
used, applied unchanged (`work/md/analysis/scripts/pick_rep.py`, `csv/rep_choice.json`):
rank a system's three replicates by how far each last-20-ns mean sits from that system's
mean of means, on each of the three measurements, and take the smallest rank sum.
`4zqk` r1 = 4 (r2 7, r3 7) · `spread11` r1 = 5 (r3 6, r2 7) · **`c8_rep10` r3 = 4
(r1 7, r2 7)**. No tie anywhere. Using r1 for `c8_rep10` to "match" the first movie
would have shown the one replicate that steps to 2.41 A at ~23 ns — the least
representative of its three — so matching the *rule* and not the *number* is what keeps
the two movies comparable.

### ONE CAMERA FOR ALL FOUR MOVIES, AND IT IS THE FIRST MOVIE'S
`render_movie2.tcl` loads 4ZQK and `spread11`, calls `display resetview` and applies the
same rotate/scale/translate the first movie used, captures the view matrices, and only
**then** loads `c8_rep10` and hands it the same matrices. So the third molecule cannot
perturb the camera, and every panel of every movie is the same view by construction.
The camera numbers are no longer command-line arguments but constants in the script —
VMD's own option parser eats an argument beginning with `-`, and the y translation is
negative, which is why the first attempt died with `argv: Subscript out of range`.
The single Kabsch transform that puts `c8_rep10` in 4ZQK's frame closes the two PD-L1
copies to **0.87 A** (from 27.47 A); PD-L1's own backbone wanders at most **1.27 A**
across the 251 frames of that movie, against 1.63 A for 4ZQK's, so what moves in the
panel is the binder, not the camera.

### THE SURFACE SCENE, IDENTICAL IN ALL SIX PANELS
| element | representation | colour |
|---|---|---|
| PD-L1 | QuickSurf, opaque `AOChalky` | neutral grey `#b8b8bf` (ColorID 25) |
| the 22 PD-1 contact residues on PD-L1 | QuickSurf, opaque | warm red `#b21c26` (ColorID 26) |
| binder | QuickSurf, semi-transparent (opacity 0.42, angle-modulated) | PD-1 `#257de0`, designed binder `#f47230` |

**QuickSurf, and it does not look wrong.** `QuickSurf 1.00 0.70 0.80 3` — radius scale
1.00, density isovalue 0.70, grid 0.80 A, quality 3. MSMS was not tried and would not
have been viable: it re-triangulates the analytic molecular surface every frame, and
there are 753 surface frames here. The QuickSurf surfaces are smooth, closed, and show
the binder sitting over the red patch, which is what the ribbon could not show.

**One artifact, stated because it is deliberate:** the epitope patch is drawn as its own
QuickSurf at radius scale **1.09** rather than 1.00. A surface computed from only those
22 residues otherwise coincides with the PD-L1 surface it sits on and the two z-fight
into speckle. The 9 % larger radius lifts the patch ~0.15 A clear. It is a drawing
device, not a measurement, and no number in this project uses it.

### THE 22 RESIDUES ARE READ, NOT RE-DERIVED — and that caught the numbering trap again
`work/md/analysis/scripts/epitope_sel.py` lifts `EPITOPE_AUTH` straight out of
**`work/blocking/blocking_worker.py`** with `ast`, asserts it against `work/8d/
epitope_worker.py`'s copy, and writes both numbering schemes to
`work/md/analysis/ndx/epitope_resids.txt`. Nothing is recomputed from a structure.

Two schemes are needed, and this is the fourth time the same trap has appeared in this
project: the MODELLER-completed 4ZQK carries the crystal's **author** numbering 18-132,
while the designs' PD-L1 carries the design **output** numbering 1-115. `auth = out + 17`,
the identical offset `epitope_worker.py` applies. A single list would have selected the
wrong residues in two of the three systems. The selection is also conjoined with the
target's atom-index range, because in 4ZQK the *binder* occupies resid 33-146 and would
otherwise match half the epitope ids.

The script asserts the result rather than trusting it, and VMD printed the same answer
for all three systems:
```
EPITOPE_CHECK mol 0 : 350 atoms in 22 residues      (4ZQK,     auth numbering)
EPITOPE_CHECK mol 1 : 350 atoms in 22 residues      (spread11, output numbering)
EPITOPE_CHECK mol 2 : 350 atoms in 22 residues      (c8_rep10, output numbering)
```
**350 atoms in all three** — the same 22 PD-L1 residues, same atoms, reached through two
different numbering schemes. The render aborts if the count is not 22.

### THREE FAILURES, ALL OF THEM SILENT
**1. VMD ran a third of the script, rendered nothing, and exited 0.** The background
render produced zero frames while printing `Info) Exiting normally`. Cause: VMD executes
an `-e` script from *inside* its text console, and the console quits the instant **stdin
reaches EOF** — which it does immediately for any `nohup`'d or backgrounded job. The
script stopped part way down, after the epitope file was read and before the first
`mol new`. Dropping `-eofexit` does **not** fix it; the console exits on EOF either way.
Fixed by feeding the script **on stdin** with `set argv` prepended, so stdin ends only
once the whole script has been read. The same command run in a foreground pipeline had
worked, which is exactly why this was worth chasing rather than retrying.

**2. The `vmd/1.9.3` module does not work in a non-interactive shell.** Its modulefile is
a set of lmod `execute{cmd="spack load ..."}` blocks, which do not survive `bash -c`;
`which vmd` comes back empty and the module appears to load cleanly. Addressed the
binary directly, and with it the gcc-12.3.0 `libstdc++` the module also prepends —
without that, VMD dies on `GLIBCXX_3.4.29 not found`.

**3. `render TachyonInternal` is the CPU ray tracer and uses ONE core.** VMD detected the
node's L40S and compiled OptiX shaders at startup (`Detected 1 available TachyonL/OptiX
ray tracing accelerator`), which reads like GPU rendering is in use. It is not:
`nvidia-smi` showed **0 % GPU** throughout and the process sat at 88-93 % CPU, i.e. one
core, **12 frames/min**. 1,004 renders would have taken ~84 minutes serially. The GPU
renderer (`TachyonLOptiXInternal`) is a *different* renderer and its frames would not
match the ones already on disk, so the frames were split across six cores instead
(`render_parallel.sh`) rather than changing renderer. Measured wall times below.

**And the fix for (3) bought nothing, which corrects my own diagnosis.** Measured
end to end: ribbon frames came out at **11.9 frames/min across 6 workers** against
**12 frames/min on one worker** — no speed-up at all. So `TachyonInternal` *is*
already using the node's cores, and the 88-93 % CPU reading that said otherwise came
from a 3-frame run whose wall time was dominated by VMD's startup. The six-way split
was harmless but pointless; the honest number is that this renderer costs what it
costs. Recorded rather than quietly left as a success.

### RENDER COST, MEASURED
| set | frames | wall | per frame |
|---|---|---|---|
| ribbon, `c8_rep10` panel | 251 | **1,266 s** (21 min) | **5.0 s** |
| surface, all three panels | 753 | **17,007 s** (4 h 43 min) | **22.6 s** |
| **total** | **1,004** | **18,273 s = 5 h 05 min** | |
A QuickSurf frame costs **4.5x** a NewCartoon frame at the same size, quality and
lighting (900x900, ambient occlusion and shadows on, orthographic).

### DOES THE mp4 PLAY WITHOUT libx264, AND IS THERE ANY H.264 ENCODER HERE?
**The mp4 plays; libx264 is an encoder, not a decoder.** Each of the four mp4s was
decoded end to end to verify it, not assumed:
`ffmpeg -v error -i <file> -f null -` returns **0 errors** on all four, and `ffprobe`
reads `mpeg4, 1800x900, 25/1 fps, 251 frames` from each. The stream is **MPEG-4 part 2**
(the DivX/XviD-era codec), which any player with a full codec set opens — VLC, QuickTime,
mpv, ffmpeg itself. What it is **not** is H.264, so a browser's HTML5 `<video>` will not
play it, and slide software that leans on the browser stack may refuse it. That is why a
**GIF** (1100x550, 120 frames) and a **first-frame PNG** ship beside every mp4.

**There is no usable H.264 encoder on this cluster, and this was tested rather than read
off a list.** `ffmpeg/6.0` is the only ffmpeg module, and both ffmpeg binaries found
anywhere under `/cluster/software` are the same spack build. Its encoder list contains
no `libx264`, no `libopenh264` and no `h264_nvenc`; the only H.264 entry is
**`h264_v4l2m2m`**, a wrapper around a Video4Linux hardware encoder, and running it fails:
```
[h264_v4l2m2m] Could not find a valid device
[h264_v4l2m2m] can't configure encoder
```
There are no `/dev/video*` nodes on this host, so that encoder cannot work here. No
conda environment on the cluster ships an ffmpeg, and none of the project's Python
environments carries `imageio_ffmpeg`, `av` or `cv2`.

**The one route to a normal H.264 mp4, NOT taken because it is an install:** PyPI serves
`imageio-ffmpeg` 0.8.2 as a `manylinux_2_28_x86_64` wheel (**67,998,765 bytes**,
`pypi.org` reachable from this node, HTTP 200) which bundles a static ffmpeg built with
libx264. `manylinux_2_28` is the tag this glibc-2.28 host takes (the Phase 2 wheel
audit). Installing it into the physics venv and re-running `make_movie2.sh` with
`-c:v libx264 -preset slow -crf 18` would produce H.264 files from the TGA frames
already on disk, in a couple of minutes and with no re-rendering. **I did not install
it** — the question asked what is on the cluster, and the answer to that is nothing.

### FILES, sizes read off disk with `stat -c %s`

**The four movies.** Each is 251 frames, 1800x900, MPEG-4 part 2, 25 fps, 10.0 s, and each ships with a GIF (1100x550, 120 frames) and a first-frame PNG.

| movie | mp4 bytes | gif bytes | frame0 png bytes |
|---|---|---|---|
| spread11, ribbon  (the one already reported; unchanged) | **19,836,409** | 14,685,432 | 717,009 |
| c8_rep10, ribbon  **new** | **21,537,188** | 15,609,872 | 793,213 |
| spread11, surface **new** | **13,019,751** | 20,385,101 | 918,502 |
| c8_rep10, surface **new** | **14,342,039** | 21,868,880 | 1,014,109 |

Full paths are `<PROJECT_ROOT>/work/md/analysis/movie/<name>`.

**The three tall figures, 150 dpi, white background.** The six wide figures reported earlier are untouched.

| bytes | px | path |
|---|---|---|
| **277,365** | 600x1399 | `<PROJECT_ROOT>/work/md/analysis/png/md_1_com_displacement_tall.png` |
| **321,158** | 600x1399 | `<PROJECT_ROOT>/work/md/analysis/png/md_2_interface_area_tall.png` |
| **268,058** | 600x1399 | `<PROJECT_ROOT>/work/md/analysis/png/md_3_binder_rmsd_tall.png` |

New scripts, all under `work/md/analysis/scripts/`: `render_movie2.tcl` (three molecules, ribbon or surface, one frozen camera), `render.sh` (headless launcher, script fed on stdin), `render_parallel.sh`, `epitope_sel.py` (the 22 residues, read out of the blocking worker), `make_movie2.sh`, `tall_plots.py`. Durable data file: `work/md/analysis/ndx/epitope_resids.txt`. Logs in `logs/md/analysis/`. Backup of the previous notebook: `CLAUDE.md.bak.1207b`.

The 1,506 rendered TGA frames live in session scratch and are **not** durable; `render_parallel.sh` regenerates any panel from `work/md/prod/` in the times above.

---

## PHASE 13 — A PHYSICS GATE ON THE 639 BLOCKING BOTH-PASS DESIGNS, AS A SWEEP
## (2026-12-07). CPU only, nothing generated, nothing re-clustered.

**HEADLINE: ALL THREE OF THE CURRENT CANDIDATES FAIL THE MIDDLE GATE.** Two of them
(`pdl1_71_95_spread_105_job2` and `pdl1_71_95_nohot_201_job0`) fail on **buried
unsatisfied polar atoms, 8 against a bar of 6**; the third
(`pdl1_50_70_spread_11_job2`) fails on **net charge, |-9| against a bar of 8**. None
fails on buried area or on free cysteines, and all three clear the loosest level of
every criterion. This is the Phase 10 Part B finding arriving where it hurts: the
epitope bar selected designs with *more* unsatisfied buried polars than a random
both-pass design, and the shortlist was then chosen on buried area and robustness,
so nothing in the selection pushed back on `buns`.

### THE SET
`work/gate/build_639.py`. Set A (both scorers accepted it) ∩ `blocks = 1` (the Phase 11
call: occlusion of PD-1's binding surface >= 0.50 **and** at least one heavy-atom pair
< 2.5 A), after the 2 of 1,981 that Phase 11 flagged `alignment_ok = 0` are dropped:
```
set A in blocking_sets.csv            1981
  alignment_ok = 1                    1979
  and blocks = 1                       639   <- the set gated here, in 164 folds
```
Every column is read, not recomputed: physics from `work/physics/sets_physics.csv`,
blocking from `work/blocking/blocking_sets.csv`, the reference lines from
`work/physics/ref4zqk.json`. Folds are the `fold_set` ids of the both-pass clustering
(asserted: 193 folds over the 1,981), so a fold count here is comparable with every
other fold count in this notebook. **Nothing was re-clustered for this phase.**

Reference values of the natural complex, read from `ref4zqk.json`:
**buried unsat polars 2 · net charge +2 · buried area 1570.59 A^2 · free cysteines 0.**

### 1. EACH CRITERION ALONE, APPLIED TO THE 639
| criterion | designs | % of 639 | folds | % of 164 |
|---|---|---|---|---|
| buried unsat polars <= 10 | 624 | 97.7 | 160 | 97.6 |
| buried unsat polars <= 6 (the median) | 470 | 73.6 | 139 | 84.8 |
| buried unsat polars <= 4 | 320 | 50.1 | 112 | 68.3 |
| **buried unsat polars <= 2 (natural)** | **115** | **18.0** | **64** | **39.0** |
| \|net charge\| <= 12 | 473 | 74.0 | 139 | 84.8 |
| \|net charge\| <= 10 | 381 | 59.6 | 125 | 76.2 |
| \|net charge\| <= 8 | 282 | 44.1 | 102 | 62.2 |
| \|net charge\| <= 6 | 181 | 28.3 | 74 | 45.1 |
| **\|net charge\| <= 4** | **102** | **16.0** | **48** | **29.3** |
| buried area >= 1571 (natural) | 612 | 95.8 | 160 | 97.6 |
| buried area >= 2000 | 269 | 42.1 | 120 | 73.2 |
| free cysteines = 0 | 529 | 82.8 | 152 | 92.7 |

**Folds survive much better than designs at every cut**, which is the useful part: the
cuts remove crowded folds, not the fold space itself. `buns <= 6` keeps 74 % of designs
but 85 % of folds; `|q| <= 8` keeps 44 % of designs and 62 % of folds. The two cheap
criteria are buried area at the natural line (-4 %) and buried unsat polars at <= 10
(-2 %) — neither does real work. The expensive ones are charge and `buns <= 2`.

### 2. STACKED: the full grid, designs / folds, free cysteines = 0 throughout
**buried area unconstrained**

| buns \ \|q\| | <= 12 | <= 10 | <= 8 | <= 6 | <= 4 |
|---|---|---|---|---|---|
| <= 10 | 385 / 123 | 316 / 111 | 240 / 89 | 153 / 62 | 89 / 42 |
| <= 6 | 291 / 106 | 231 / 94 | 177 / 78 | 117 / 55 | 68 / 36 |
| <= 4 | 201 / 85 | 155 / 72 | 118 / 56 | 83 / 43 | 52 / 29 |
| <= 2 | 79 / 51 | 57 / 39 | 41 / 28 | 28 / 19 | 18 / 13 |

**buried area >= 1571 A^2 (the natural complex)**

| buns \ \|q\| | <= 12 | <= 10 | <= 8 | <= 6 | <= 4 |
|---|---|---|---|---|---|
| <= 10 | 362 / 118 | 298 / 106 | 224 / 86 | 139 / 57 | 83 / 40 |
| <= 6 | 268 / 100 | 213 / 89 | **161 / 75** | 103 / 49 | 62 / 33 |
| <= 4 | 184 / 82 | 141 / 69 | 105 / 53 | 72 / 38 | 47 / 27 |
| <= 2 | 73 / 49 | 51 / 36 | 36 / 26 | 23 / 17 | **16 / 13** |

**buried area >= 2000 A^2**

| buns \ \|q\| | <= 12 | <= 10 | <= 8 | <= 6 | <= 4 |
|---|---|---|---|---|---|
| <= 10 | 139 / 76 | 113 / 68 | 77 / 52 | 38 / 29 | 18 / 15 |
| <= 6 | 83 / 57 | 62 / 46 | 41 / 31 | 24 / 20 | 12 / 10 |
| <= 4 | 54 / 39 | 37 / 30 | 24 / 19 | 16 / 14 | **9 / 8** |
| <= 2 | 21 / 18 | 12 / 11 | 7 / 6 | **4 / 4** | **1 / 1** |

Incremental, in order, at the middle setting:
| step | designs | folds |
|---|---|---|
| start (both-pass and blocking) | 639 | 164 |
| free cysteines = 0 | 529 | 152 |
| + buried area >= 1571 | 503 | 148 |
| + buried unsat polars <= 6 | 363 | 122 |
| + \|net charge\| <= 8 | **161** | **75** |

### 3. THE MIDDLE SETTING — `buns <= 6`, `|q| <= 8`, `bsa >= 1571`, free Cys 0
**161 designs in 75 folds** — `spread` 127, `focused` 27, `nohot` 7; by length bin
50-70 **71**, 71-95 **60**, 96-120 **30**. Chosen as the middle because each of the
three graded criteria sits at the middle of its own ladder, and because every one of
its levels is a value something measured rather than a round number: `buns <= 6` is the
median of the Phase 10 survivors, `bsa >= 1571` is the natural complex, `|q| <= 8` is
the flag Phase 10 already used (71 % of the epitope-bar survivors carried \|q\| >= 8).
**None of the three current candidates is in it.** Full list:
`work/gate/survivors_middle.csv`; the 20 largest interfaces:

| design | fold | L | buns | q | bsa | HB | c22 | occl | blocked |
|---|---|---|---|---|---|---|---|---|---|
| `pdl1_71_95_spread_42_job3` | 34 | 89 | 5 | -7 | 2498.2 | 13 | 18 | 0.580 | 18/21 |
| `pdl1_71_95_spread_252_job0` | 159 | 71 | 3 | -8 | 2374.8 | 16 | 20 | 0.625 | 18/21 |
| `pdl1_50_70_focused_34_job1` | 113 | 54 | **2** | **-4** | 2325.9 | 18 | 17 | 0.516 | 15/21 |
| `pdl1_71_95_spread_130_job3` | 24 | 76 | 5 | -5 | 2322.5 | 16 | **22** | 0.659 | **21/21** |
| `pdl1_96_120_spread_230_job0` | 90 | 112 | 4 | -7 | 2300.0 | 21 | 18 | 0.612 | 18/21 |
| `pdl1_50_70_spread_181_job1` | 163 | 60 | 5 | -7 | 2270.0 | 18 | 20 | 0.611 | 19/21 |
| `pdl1_50_70_spread_77_job1` | 36 | 58 | **2** | -6 | 2266.6 | 16 | 20 | 0.652 | 19/21 |
| `pdl1_71_95_spread_175_job0` | 3 | 73 | 4 | -5 | 2258.7 | 16 | 20 | 0.630 | 18/21 |
| `pdl1_96_120_spread_188_job2` | 79 | 101 | 3 | -5 | 2244.3 | 16 | 20 | 0.606 | 19/21 |
| `pdl1_50_70_spread_141_job2` | 177 | 59 | 5 | -5 | 2241.6 | 12 | 20 | 0.627 | 20/21 |
| `pdl1_96_120_spread_172_job3` | 90 | 116 | 4 | -3 | 2235.3 | 13 | 18 | 0.590 | 17/21 |
| `pdl1_71_95_spread_104_job1` | 71 | 93 | 5 | -8 | 2232.7 | 15 | 18 | 0.607 | 20/21 |
| `pdl1_96_120_spread_238_job3` | 95 | 98 | 5 | -6 | 2221.5 | 13 | 20 | 0.593 | 20/21 |
| `pdl1_71_95_spread_185_job1` | 27 | 94 | 4 | -8 | 2180.5 | 16 | 20 | 0.569 | 18/21 |
| `pdl1_50_70_spread_106_job0` | 123 | 56 | 3 | -6 | 2180.3 | 18 | **21** | 0.616 | 18/21 |
| `pdl1_71_95_spread_149_job0` | 173 | 72 | 5 | -8 | 2178.5 | 17 | **21** | 0.648 | **21/21** |
| `pdl1_50_70_spread_167_job2` | 158 | 52 | 3 | -4 | 2166.2 | 18 | 20 | 0.563 | 17/21 |
| `pdl1_50_70_spread_71_job3` | 177 | 59 | 3 | -4 | 2163.6 | **24** | **21** | 0.571 | 19/21 |
| `pdl1_50_70_spread_94_job3` | 155 | 66 | 4 | **+1** | 2152.2 | 16 | 19 | 0.579 | 19/21 |
| `pdl1_71_95_spread_57_job0` | 181 | 76 | 5 | -8 | 2144.8 | **25** | **21** | 0.591 | 19/21 |

### 4. THE STRICTEST SETTING THAT STILL LEAVES MORE THAN ONE FOLD
Searching the whole grid for points with >= 2 folds and keeping only those no other
surviving point beats on all three axes at once gives **three equally tight corners**,
not one — they trade the three criteria off against each other:

| setting | designs | folds |
|---|---|---|
| **`buns <= 2`, `\|q\| <= 6`, `bsa >= 2000`** | **4** | **4** |
| `buns <= 4`, `\|q\| <= 4`, `bsa >= 2000` | 9 | 8 |
| `buns <= 2`, `\|q\| <= 4`, `bsa >= 1571` | 16 | 13 |

The first is the strictest by survivor count, and it is **4 designs in 4 distinct
folds** — one step tighter (`|q| <= 4` as well) collapses to a single design in a single
fold, `pdl1_50_70_focused_34_job1`, which is the only design in the campaign that clears
every criterion at its tightest level simultaneously.

| design | fold | guid | L | buns | q | bsa | HB | c22 | occl | blocked |
|---|---|---|---|---|---|---|---|---|---|---|
| `pdl1_50_70_focused_34_job1` | 113 | focused | 54 | 2 | -4 | **2325.9** | 18 | 17 | 0.516 | 15/21 |
| `pdl1_50_70_spread_77_job1` | 36 | spread | 58 | 2 | -6 | 2266.6 | 16 | 20 | 0.652 | **19/21** |
| `pdl1_50_70_spread_10_job2` | 143 | spread | 53 | 2 | -6 | 2019.4 | 19 | 18 | 0.597 | 18/21 |
| `pdl1_96_120_spread_147_job2` | 7 | spread | 115 | 2 | -6 | 2018.1 | **27** | 18 | 0.609 | 18/21 |

**None of the three current candidates is in this list either.** Three of the four are
50-70-residue binders, which is a practical bonus, and all four bury more than the
natural complex while matching its unsatisfied-polar count exactly.

### 5. THE VERDICT ON THE THREE CURRENT CANDIDATES, PLAINLY
| design | buns | q | bsa | free Cys | middle gate | strict gate |
|---|---|---|---|---|---|---|
| `pdl1_71_95_spread_105_job2` | **8** | -8 | 2396.5 | 0 | **FAIL — buried unsat polars 8 > 6** | FAIL — buns 8 > 2; \|q\| 8 > 6 |
| `pdl1_50_70_spread_11_job2` | 3 | **-9** | 2311.6 | 0 | **FAIL — \|net charge\| 9 > 8** | FAIL — buns 3 > 2; \|q\| 9 > 6 |
| `pdl1_71_95_nohot_201_job0` | **8** | -5 | 2070.1 | 0 | **FAIL — buried unsat polars 8 > 6** | FAIL — buns 8 > 2 |

The tightest level of each criterion each one does clear:
- `spread_105_job2`: `buns <= 10`, `|q| <= 8`, `bsa >= 2000`, free Cys 0
- `spread_11_job2`: `buns <= 4`, `|q| <= 10`, `bsa >= 2000`, free Cys 0
- `nohot_201_job0`: `buns <= 10`, `|q| <= 6`, `bsa >= 2000`, free Cys 0

So the loosest gate all three survive is **`buns <= 10`, `|q| <= 10`, `bsa >= 1571`,
free Cys 0 — 298 designs in 106 folds**, i.e. a gate that removes only 53 % of the
blocking set and is doing very little work. **The thresholds were not moved to let them
through, and they are not moved here.** What the gate says is that the three were picked
on buried area, robustness and epitope coverage, and that on the one standard pass/fail
physics filter in the panel — buried unsatisfied polar atoms — two of them are among the
worse half of the blocking population.

Two things to weigh against that before dropping them, both already on record:
- `spread_11_job2` misses the middle gate by **one charge unit**, and it is the design
  the MD held best (0.97 A COM drift, 2,085 A^2 interface with all three replicates
  agreeing, Phase 11C). Nothing in this gate touches its MD behaviour.
- `nohot_201_job0` is the only `nohot` design anywhere near the shortlist and fold 80 is
  the only fold in which a `nohot` design survives the Phase 10 epitope bar. Dropping it
  removes the no-hotspot arm entirely; the gate has no `nohot` survivor at the middle
  setting beyond the 7 it keeps, and none at the strict setting.

### Figure
One PNG, 150 dpi, white background, 1800 x 1230 px: survivors (designs and folds)
against each threshold, each criterion alone in the first three panels and the stacked
cascade in the fourth, with the natural complex's own value noted under each panel
title. Colours are categorical slots 1 and 2 of the dataviz reference palette,
unchanged.
**FAILURE, reported: the palette validator could not be run — `node` is not installed
anywhere on this cluster** (`command -v node nodejs npm` empty, no module). The pair is
from the reference palette's first three slots, which its own `palette.md` documents as
validating all-pairs in both modes, so it needs no re-stepping; but the check was not
executed here and is recorded as not executed.

### Files
`work/gate/build_639.py`, `set639.csv` (639 rows x 18 cols), `sweep.py`, `sweep.json`,
`survivors.py`, `survivors.json`, `survivors_middle.csv` (161), `survivors_strict.csv`
(4), `survivors_strict_b.csv` (9), `survivors_strict_c.csv` (16),
`survivors_tightest_of_all.csv` (1), `candidates.json`, `figure.py`, **`gate_sweep.png`**.

---

## PHASE 13b — THE GATE RE-ANCHORED TO THE NATURAL COMPLEX, ON EVERY BLOCKING
## DESIGN (2026-12-07). CPU only, nothing generated, nothing re-clustered.

**This supersedes PHASE 13's thresholds.** Phase 13 used round numbers picked off the
population (`buns<=6` was its median, `|q|<=8` was a Phase 10 flag); those were mine.
Every threshold here is a value the natural PD-1/PD-L1 complex actually has, read out of
`work/physics/ref4zqk.json` by the script, not typed:

| criterion | threshold | where it comes from |
|---|---|---|
| buried unsatisfied polars | **<= 2** | `n_buried_unsat_polar` of 4ZQK |
| \|net charge\| at pH 7 | **<= 2** | 4ZQK's PD-1 is **+2** |
| interface H-bonds | **>= 14** | `n_hbonds_interface` of 4ZQK -- **never gated before** |
| buried area | **>= 1570.59 A^2** | `bsa_total` of 4ZQK |
| free cysteines | **= 0** | 4ZQK has none |

**And it is run on EVERY blocking design in every set, not just set A.** Phase 13's
universe was set A alone, which is why two of the three current candidates were never
tested: **B2 is in no set at all** (it is a Job 7 child) and **B3 is in set B**, the
designs AF3 accepted and AF2 rejected. Universe here: `blocks = 1` and
`alignment_ok = 1` in `work/blocking/blocking_sets.csv`, **2,159 designs**, reported per
set and never summed, because set C is measured on AF2 coordinates while the rest are on
AF3 refolds, and **C and D share 574 designs**.

### THE ANSWER: SIX DESIGNS CLEAR ALL FIVE. It is not zero, but it is nearly zero.
| set | what it is | blocking | folds | **clear all 5** | folds | clear 4 of 5 | folds |
|---|---|---|---|---|---|---|---|
| **A** | both pass | 639 | 164 | **2** | 2 | 62 | 39 |
| **B** | AF3 pass, AF2 fail | 329 | 118 | **3** | 3 | 30 | 18 |
| **C** | AF2 pass, AF3 fail | 620 | 151 | **0** | 0 | 43 | 31 |
| **D** | AF3 near-miss | 269 | 76 | **1** | 1 | 25 | 15 |
| **E** | passing 7A children | 302 | 60 | **0** | 0 | 28 | 17 |

A, B and D are disjoint by construction, so the six are six distinct designs. In the
single union clustering of all five sets they occupy **5 distinct `fold_union` ids** --
`spread_124_job3` (A) and `spread_13_job3` (B) are the same shape, 226.

| set | design | guid | L | fold | buns | q | HB | bsa | Cys | occl | blocked |
|---|---|---|---|---|---|---|---|---|---|---|---|
| A | `pdl1_50_70_spread_4_job3` | spread | 59 | 153 | 2 | -1 | 14 | 1922.7 | 0 | 0.555 | 16/21 |
| A | `pdl1_71_95_spread_124_job3` | spread | 94 | 80 | **1** | **+1** | 18 | 1791.7 | 0 | 0.540 | 17/21 |
| B | `pdl1_71_95_spread_13_job3` | spread | 94 | 128 | 2 | **+1** | 18 | **2170.6** | 0 | 0.590 | 18/21 |
| B | `pdl1_71_95_spread_212_job0` | spread | 78 | 47 | 2 | -2 | 17 | 1821.1 | 0 | 0.570 | 18/21 |
| B | `pdl1_71_95_spread_266_job3` | spread | 85 | 62 | **1** | -2 | 16 | 1793.8 | 0 | 0.503 | 17/21 |
| D | `pdl1_50_70_focused_206_job1` | focused | 69 | 62 | 2 | **+1** | 15 | 1712.6 | 0 | 0.514 | 14/21 |
| **REF** | **4ZQK natural complex** | natural | 106 | -- | **2** | **+2** | **14** | **1570.6** | **0** | 1.000 | 21/21 |

Three points worth stating:
- **Three of the six are in set B**, i.e. designs **AF2 rejected**. The strongest of
  them on buried area, `pdl1_71_95_spread_13_job3` (2,170.6 A^2, 18 H-bonds, buns 2,
  q +1), is a design the headline both-pass filter discarded.
- **Set C and set E produce none at all.** For C that is partly the AF2 coordinates it
  is measured on, but mostly its charge distribution; for E it is stark -- only **15 of
  302** blocking children have \|q\| <= 2, the worst rate of any set.
- **Not one of the six touches the natural complex's occlusion.** Nature buries its own
  epitope by definition (occl 1.000, 21/21); the six sit at **0.503-0.590** and block
  14-18 of 21. Matching nature's *interface chemistry* and matching its *coverage* are
  different things, and no design in this project does both.

### WHICH CRITERION DOES THE WORK
Designs passing each criterion **alone**, per set:

| set | n blocking | buns <= 2 | \|q\| <= 2 | HB >= 14 | bsa >= 1571 | Cys = 0 |
|---|---|---|---|---|---|---|
| A | 639 | 115 | **37** | 336 | 612 | 529 |
| B | 329 | 43 | **38** | 175 | 314 | 277 |
| C | 620 | 74 | **50** | 265 | 570 | 554 |
| D | 269 | 20 | **38** | 127 | 257 | 237 |
| E | 302 | 40 | **15** | 154 | 285 | 265 |

**`|net charge| <= 2` is the hardest criterion in four of the five sets** (5.0 % of E,
5.8 % of A, 8.1 % of C, 11.6 % of B pass it); the exception is **D, where `buns <= 2` is
harder still** (20 designs pass it against 38 for charge). Across all sets `buns <= 2`
passes 7.4-18.0 %, and the new H-bond criterion 42.7-53.2 %. Buried area and free
cysteines barely bite. The designed population is simply far more acidic than PD-1: this
is the Phase 10 charge gap, now expressed as a pass rate.

How many of the five each blocking design fails:

| set | fails 0 | 1 | 2 | 3 | 4 | 5 |
|---|---|---|---|---|---|---|
| A | 2 | 62 | 277 | 243 | 54 | 1 |
| B | 3 | 30 | 152 | 112 | 32 | 0 |
| C | 0 | 43 | 248 | 273 | 51 | 5 |
| D | 1 | 25 | 107 | 118 | 17 | 1 |
| E | 0 | 28 | 126 | 122 | 25 | 1 |

Summed over the five sets, **188** designs clear four of five (that sum double-counts
the 574 designs C and D share, so it is an upper bound on distinct designs). The single
miss is `|net charge|` for **121**, `buns` for **60**, H-bonds for **5**, buried area
for **1** and free cysteines for **1**. So the gate is, in practice, almost entirely a
charge gate followed by a buried-unsatisfied-polar gate.

### THE THREE CURRENT CANDIDATES, ALL FIVE VALUES AGAINST NATURE'S
All three **block** (occl 0.633-0.720 against the 0.50 call), and all three fail.

| | B1 `spread_11_job2` | B2 `..._spread_8_job1_..._rep10_job0` | B3 `spread_124_job0` | nature |
|---|---|---|---|---|
| where it lives | **set A**, both pass | **NO set** -- a Job 7 child, run `pd07_s8`, f=0.7 | **set B**, AF3 pass / AF2 fail | crystal |
| binder length | 68 | 101 | 87 | 106 |
| fold (`fold_set` / `fold_union`) | 147 / 35 | not clustered | 65 / 161 | -- |
| buried unsat polars | **3** FAIL | **12** FAIL | 2 pass | 2 |
| \|net charge\| | **-9** FAIL | **-12** FAIL | **-5** FAIL | +2 |
| interface H-bonds | 19 pass | 16 pass | **25** pass | 14 |
| buried area | 2311.6 pass | **2596.4** pass | 2277.7 pass | 1570.6 |
| free cysteines | 0 pass | 0 pass | 0 pass | 0 |
| **fails** | **2 of 5** | **2 of 5** | **1 of 5** | -- |
| occlusion / epitope blocked | 0.651 / **21/21** | **0.720** / **21/21** | 0.633 / 19/21 |1.000 / 21/21|

- **B3 is the closest any current candidate comes: it misses on charge alone**, -5
  against +2, and it beats the natural complex on every other criterion, with **25
  interface H-bonds against nature's 14**. It is one of the 121 designs whose only miss
  is charge.
- **B1 misses on two**, charge (-9) and buried unsatisfied polars (3 vs 2) -- the latter
  by a single atom.
- **B2 misses on two and misses them widely**: 12 buried unsatisfied polars against 2,
  and -12 charge against +2. It has the largest interface of the three (2,596 A^2) and
  the best occlusion (0.720), so on coverage it is the strongest candidate in the
  project; on interface chemistry it is the weakest of the three by a wide margin.
- **B2 was never in any gated set, and that was not an oversight of the sets but of the
  shortlist**: it is a Job 7 child of `pdl1_96_120_spread_8_job1`, and Job 7's 72
  children were scored and physics-measured (`work/job7/children_scored.csv`) but were
  never folded into sets A-E. **Gating that pool the same way: 62 of 72 block, 23 are
  both-pass, and ZERO clear all five.**

### Honest limits on this gate
- Four of the five criteria come from a **crystal structure** and are compared against
  **predicted** complexes; 4ZQK chain A is also missing side-chain heavy atoms for 13
  residues, so its contact-based values (buried area, H-bonds, buried unsat polars) are
  slight **under**-estimates and the gate is, if anything, slightly lenient on those.
- `n_hbonds_interface` is this project's **heavy-atom surrogate** (Phase 10 Part B): the
  refolded CIFs carry no hydrogens, so the D-H...A angle cannot be applied. It is
  permissive in absolute terms but applied identically to every design and to 4ZQK, so
  the comparison holds even though the absolute count would not match a Rosetta
  `hbonds_int` on a protonated model.
- Matching the natural complex is **not** a prediction of binding. PD-1 binds PD-L1 at
  **Kd 8.2 uM** (Cheng et al. 2013). Nothing here is converted into an affinity.

### Files
`work/gate/gate_nature.py`, `gate_nature.json`, `gate_nature_report.py`,
`candidates_nature.json`, **`blocking_all_gated.csv`** (2,159 rows x 19 cols: every
blocking design in every set with its five values, how many it fails and which).
Backup of the previous notebook: `CLAUDE.md.bak.1207c`.

---

## PHASE 14 — SEQUENCE DIVERSITY, AND THE MEASURED COMPARISON AGAINST PD-1
## (2026-12-07). CPU only, nothing left the cluster.

**HEADLINE: the generator found MANY DIFFERENT SEQUENCES FOR THE SAME SHAPE, not one
sequence per shape.** All 1,981 both-pass binder sequences are distinct strings; at 50 %
identity they form **1,904 sequence clusters against 193 folds**, and the largest fold
(100 designs) holds **99 distinct sequence clusters**. **Every fold with two or more
designs holds at least two sequence clusters** -- the 54 folds that hold exactly one are
exactly the 54 folds that contain exactly one design.

**And the PD-1 comparison, measured rather than assumed: 1,952 of 1,981 designs have no
detectable sequence similarity to PD-1 at all**, 8 clear E <= 0.001, and the best is
**31.2 % identity over a 95-residue gapless alignment** (`pdl1_71_95_spread_251_job3`,
E = 8.8e-11). That design, and the 6 others like it, carry **both immunoglobulin V-set
signature motifs** -- so the resemblance is a re-invented Ig fold, not a copy: PD-1 was
never shown to the generator. **7 of 1,981 (0.4 %) are Ig-like** (corrected from 6 in
PHASE 15, which also shows they are the structurally most PD-1-like subset).
**None of the four candidates is among them**, and MMseqs2 finds no alignment between
any pair of them.

### TOOL AND PARAMETERS
**MMseqs2 18.8cc5c.** NOT in the colabfold env -- that was checked first
(`find .../envs/colabfold -iname '*mmseq*'` returns nothing). It is the cluster's own
module `mmseqs2/v18-8cc5c`, whose modulefile only prepends PATH, so the binary is
addressed directly at
`/cluster/software/conda-envs-global/MMseqs2/miniforge3/envs/mmseqs2_v18-8cc5c/bin/mmseqs`.
`easy-cluster` and `easy-search` touch no database and no network.

```
mmseqs easy-cluster bothpass_binders.fasta <out> <tmp> \
    --min-seq-id {0.9,0.7,0.5,0.3} -c <C> --cov-mode <M> \
    -s 7.5 --cluster-mode 0 --cluster-reassign 1 --alignment-mode 3 --threads 8
```
- `-s 7.5` (MMseqs2's "sensitive"; the default is 4.0) held constant at **every**
  threshold so the four points are comparable -- at 30 % identity the default would
  undercount matches and make the curve look flatter than it is.
- `--cluster-mode 0` greedy set-cover, `--cluster-reassign 1` (cascaded clustering can
  otherwise leave members that do not meet the criteria in a cluster),
  `--alignment-mode 3` so score, coverage and identity are all computed rather than
  estimated.

**Coverage, and how the length spread is handled.** The binders run **50 to 120
residues, median 74**, so the coverage rule decides whether a 55-mer can ever cluster
with a 110-mer. Three settings were run and all three are reported:
- **primary `--cov-mode 0 -c 0.8`** -- bidirectional: 80 % of *both* sequences must be
  covered, so a short and a long binder **cannot** be grouped. This matches
  `--cov-mode 0` as used in every foldseek run in this project, and it keeps "same
  sequence family" meaning something rather than letting a domain-sized fragment carry
  a cluster.
- `--cov-mode 0 -c 0.5` -- the same rule relaxed, which is the setting that *can* join
  designs of different length; it is the lower bound on cluster count.
- `--cov-mode 1 -c 0.8` -- target coverage only, the asymmetric case.

Input: `work/seqdiv/bothpass_binders.fasta`, the `binder_seq` column of
`work/physics/bothpass_physics.csv`, asserted to be 1,981 sequences whose lengths match
the recorded `binder_length` and whose fold ids are the 193-fold both-pass clustering.
**All 1,981 are distinct strings -- there is not one exact duplicate in the set.**

### 1. CLUSTER COUNTS
| min-seq-id | cov-mode 0, c 0.8 (primary) | cov-mode 0, c 0.5 | cov-mode 1, c 0.8 |
|---|---|---|---|
| **90 %** | **1978** | 1978 | 1978 |
| **70 %** | **1963** | 1963 | 1963 |
| **50 %** | **1904** | 1864 | 1900 |
| **30 %** | **1753** | 1554 | 1727 |
| *(reference)* | *1,981 designs · 193 folds* | | |

At 90 % identity the 1,981 sequences collapse into 1,978 clusters -- **three merges in
the whole campaign**. Even at 30 % with the loosest coverage rule, 1,554 clusters
remain, i.e. **8.0x more sequence clusters than folds**. The coverage setting only
starts to matter at 50 % and below, and even there it moves the count by 2-11 %.

### 2. SEQUENCE CLUSTERS vs THE 193 FOLDS (primary setting, 50 % identity)
| | |
|---|---|
| sequence clusters | **1,904** |
| fold clusters | **193** |
| sequence clusters inside one fold | min **1**, median **3**, mean **10.0**, max **99** |
| folds holding exactly 1 sequence cluster | **54 of 193** -- and all 54 contain exactly 1 design |
| folds with >= 2 designs holding only 1 sequence cluster | **0** |
| median (sequence clusters / designs) over folds with >= 2 designs | **1.00** |
| sequence clusters spanning more than one fold | **22 of 1,904 (1.2 %)** |

**The largest fold, fold 11: 100 designs, 99 distinct sequence clusters (0.99 per
design).** The ten largest folds:

| fold | designs | sequence clusters | clusters per design |
|---|---|---|---|
| **11** | **100** | **99** | 0.99 |
| 127 | 90 | 84 | 0.93 |
| 80 | 86 | 73 | 0.85 |
| 12 | 81 | 78 | 0.96 |
| 123 | 67 | 65 | 0.97 |
| 142 | 56 | 55 | 0.98 |
| 155 | 55 | 55 | **1.00** |
| 122 | 55 | 54 | 0.98 |
| 136 | 45 | 42 | 0.93 |
| 8 | 42 | 42 | **1.00** |

**22 sequence clusters span more than one fold**, the largest spanning three (folds 140,
155, 165, via `pdl1_50_70_nohot_234_job3`). At 30 % identity that rises to 69 (primary)
or 159 (loose coverage) -- i.e. relaxing the sequence threshold starts to merge designs
that foldseek calls different shapes, which is the expected direction and the reason the
50 % cross-tab is the one reported.

**ANSWER: many different sequences for the same shape.** A fold is a backbone the model
reaches repeatedly, and essentially every time it reaches it the model writes a
different sequence onto it. The design campaign is diverse in sequence by a factor of
~10 over its diversity in structure, and the structural redundancy recorded since 7C
(10.3 designs per fold) is **not** accompanied by sequence redundancy.

### 3. THE FOUR CANDIDATES AGAINST EACH OTHER
Biopython 1.88 `PairwiseAligner`, BLOSUM62, gap open -11 extend -1 (the BLAST defaults),
local (Smith-Waterman). `id_aln` = identical / aligned columns; `id_short` = identical /
length of the shorter sequence.

| pair | id_aln | id_short | aligned residues | global id_aln |
|---|---|---|---|---|
| B1 x B2 | 0.400 | 0.118 | 20 | 0.308 |
| B1 x B3 | 0.400 | 0.059 | 10 | 0.242 |
| B1 x `spread_13_job3` | 0.364 | 0.059 | 11 | 0.277 |
| B2 x B3 | 0.286 | 0.092 | 28 | 0.279 |
| B2 x `spread_13_job3` | 0.300 | 0.032 | 10 | 0.149 |
| B3 x `spread_13_job3` | 0.714 | 0.057 | 7 | 0.270 |

(lengths: B1 68, B2 101, B3 87, `spread_13_job3` 94 aa.)

**One sentence: the four are completely unrelated to one another -- the best alignment
between any pair covers 7-28 residues, at most 12 % of the shorter sequence, and
MMseqs2 finds no alignment at all between any pair even at E <= 10,000, so each is its
own sequence family.** The eye-catching 0.714 for B3 x `spread_13_job3` is 5 identities
over a 7-residue stretch and means nothing; this is exactly why `id_aln` alone must not
be quoted.

### 4. AGAINST PD-1 — THE MEASURED ANSWER
**Reference.** PD-1 from 4ZQK chain B, two versions, both reported:
`STRUCT` = the **106** modelled residues this project has used throughout
(`ref4zqk.json`), `DEPOS` = the **118**-residue deposited entity 2 (UNP 33-150) read
from `downloads/4zqk/4zqk.cif`. STRUCT is **not** a literal substring of DEPOS, but
aligns to it at **106/106 identical**: DEPOS carries the 12 residues unmodelled in the
crystal, and 4ZQK's PD-1 carries the **C93S** point mutation recorded in Phase 3.

**The homology search is the decisive measurement, not the pairwise identity.**
```
mmseqs easy-search pd1.fasta bothpass_binders.fasta out tmp -s 7.5 -e 10000 --max-seqs 4000
```
| | |
|---|---|
| designs returning **any** alignment at E <= 10,000 | **29 of 1,981** |
| at E <= 1 | 21 |
| at E <= 0.01 | 13 |
| **at E <= 0.001** | **8** |
| **designs with no alignment to PD-1 at all** | **1,952 (98.5 %)** |

| rank | design | identity | aligned | E-value | bits |
|---|---|---|---|---|---|
| 1 | **`pdl1_71_95_spread_251_job3`** | **0.312** | **95** | **8.8e-11** | 52 |
| 2 | `pdl1_96_120_nohot_269_job2` | 0.329 | 77 | 1.9e-05 | 37 |
| 3 | `pdl1_96_120_spread_61_job2` | 0.325 | 77 | 3.5e-05 | 36 |
| 4 | `pdl1_71_95_nohot_187_job3` | 0.280 | 89 | 6.5e-05 | 35 |
| 5 | `pdl1_96_120_focused_229_job1` | 0.321 | 80 | 8.9e-05 | 35 |
| 6 | `pdl1_71_95_nohot_217_job2` | 0.304 | 82 | 1.2e-04 | 34 |
| 7 | `pdl1_96_120_focused_245_job1` | 0.288 | 86 | 1.7e-04 | 34 |
| 8 | `pdl1_96_120_spread_54_job0` | 0.256 | 80 | 7.8e-04 | 32 |

**The best hit is real, and it is not a copy.** `pdl1_71_95_spread_251_job3` is 95 aa and
aligns to PD-1 residues 4-98 with **zero gaps** at 31.2 % identity. The E-value is
computed against this 1,981-sequence / 153,631-residue database; rescaled by database
size it is **2.3e-05** against a UniRef90-sized database, so it would still be a
significant hit anywhere. What it shares with PD-1 is the **immunoglobulin V-set
signature**:
```
PD-1    ...VTEGDNATFTCSF...   ...ARRNDSGTYLCGA...
design  ..VSEGQTATLTCSW...    ...APEDSGTYICAV...
```
the first-cysteine B-strand motif and the canonical `DxGxYxC` F-strand motif, the two
most conserved features of every Ig variable domain. **7 of the 1,981 both-pass
designs carry both motifs, and all 7 are among the 29 PD-1 hits.**
[CORRECTED 2026-12-08, PHASE 15: this section originally said 6. That count came from an
ad-hoc command that was never saved and cannot be reproduced; re-running the same two
regexes from a saved script (`work/fsearch/analyse.py`) returns 7. The substance is
unchanged -- all of them are PD-1 sequence hits, and PHASE 15 shows they are also the
structurally most PD-1-like subset, median TM 0.749 against the population's 0.309.] So the generator
independently produced a handful of immunoglobulin-like domains -- which is what PD-1
is -- and those are the designs that look like PD-1. PD-1's sequence and structure were
never supplied to it (only PD-L1's backbone, sequence and hotspot atoms), so this is
convergence on a common fold, not leakage.

**The four candidates against PD-1** (local, BLOSUM62; `aligned` = residues in the
optimal local alignment):

| candidate | ref | id_aln | id_short | aligned | global id_aln | MMseqs2 hit? |
|---|---|---|---|---|---|---|
| **B1** `pdl1_50_70_spread_11_job2` | STRUCT | 0.333 | 0.088 | 18 | 0.250 | **none** |
| **B2** `..._spread_8_job1_..._rep10_job0` | STRUCT | 0.297 | 0.109 | 37 | 0.198 | **none** |
| **B3** `pdl1_71_95_spread_124_job0` | STRUCT | 0.212 | 0.080 | 33 | 0.269 | **none** |
| `pdl1_71_95_spread_13_job3` | STRUCT | 0.750 | 0.064 | 8 | 0.193 | **none** |
| (same four against DEPOS) | DEPOS | 0.289-0.750 | 0.046-0.109 | 8-38 | 0.189-0.268 | — |

**None of the four returns any alignment to PD-1 at E <= 10,000**, their optimal local
alignments are 8-37 residues long, and they account for at most **10.9 %** of the
shorter sequence. **All four are de novo by this measurement**, including the one
(`spread_13_job3`) whose 0.750 `id_aln` is 6 identities over 8 residues.

**A caution the numbers themselves make:** the best *local identity* over all 1,981 is
**1.000** -- **12** designs align to PD-1 at 100 % identity over **2 to 5 residues**.
Smith-Waterman optimises score, not length, and on unrelated sequences it returns short
high-scoring fragments. The median optimal local alignment against PD-1 across the 1,981
is **15 residues**. `id_aln` must never be quoted without the aligned length, which is
why the E-value search is the measurement reported above.

### Figure
`work/seqdiv/seq_clusters_vs_identity.png` -- 150 dpi, white background, 1440x840 px:
sequence-cluster count against identity threshold for all three coverage settings, with
the 193-fold count and the 1,981-design count as reference lines. Categorical slots 1-3
of the dataviz reference palette, unchanged. **FAILURE carried over from Phase 13: the
palette validator could not be run -- `node` is not installed on this cluster.** The
three slots are documented in `palette.md` as validating all-pairs in both modes, but
the check was not executed.

### Files
`work/seqdiv/make_fasta.py`, `bothpass_binders.fasta` (210,902 B, 1,981 sequences),
`folds.json`, `cluster.sh`, `clu/` (48 MMseqs2 output files, 6,880,020 B -- 12 runs x
`_cluster.tsv` / `_rep_seq.fasta` / `_all_seqs.fasta` / `.log`), `crosstab.py`,
`crosstab.json`, `fold_vs_seqcluster.csv` (2,637 B, 193 rows), `cluster_counts.json`,
`pd1_and_pairs.py`, `pd1_and_pairs.json`, `pd1_identity_all.csv` (134,440 B, 1,981 rows),
`pd1.fasta`, `four.fasta`, `pd1_search.m8` (2,607 B, 29 hits), `four.m8`, `figure.py`,
**`seq_clusters_vs_identity.png`**. Backup: `CLAUDE.md.bak.1207d`.

---

## PHASE 15 — IDENTITY TO PD-1 WITH A MEASURED CHANCE BASELINE, THE WHOLE-CAMPAIGN
## SEQUENCE DIVERSITY, AND SHAPE AGAINST PD-1 (2026-12-08). CPU only, nothing left
## the cluster, nothing generated.

**HEADLINE, all three parts pointing the same way: the candidates are de novo by
sequence and by shape. Every candidate-vs-PD-1 global identity (16.0 / 18.9 / 18.3 %)
sits INSIDE its own measured shuffle distribution, so it is chance. The whole 9,900 is
as sequence-diverse as the 1,981 survivors were -- 9,763 clusters at 90 % identity, 7,852
at 50 %, against 561 structural folds. And the one eye-catching structural number,
2,737 of 9,900 reaching TM >= 0.5 against PD-1, DIES UNDER ITS OWN CONTROL: 2,616 reach
0.5 against PD-L1 chain A as well, 2,598 reach it against both, and TM against PD-1
tracks binder LENGTH at Pearson +0.66. No design in this campaign is specifically
PD-1-shaped.**

---

### PART 1 — SEQUENCE IDENTITY TO PD-1, PER DESIGN, WITH THE CHANCE LEVEL MEASURED

`work/pd1id/identity.py`. Sequences are read, not retyped: B1 and B3 from
`work/physics/sets_physics.csv`, B2 from `work/job7/children_scored.csv` (asserted to be
the single row matching `spread_8_job1_generated_rep10`, and asserted equal to the
sequence read back out of its own generated CIF in Part 3). PD-1 comes through the same
two routes Phase 14 used -- `STRUCT` = the 106 modelled residues
(`work/physics/ref4zqk.json`), `DEPOS` = the 118-residue deposited entity 2 -- and they
align at **106/106 identical**, as before.

**Method, stated in full.** Biopython 1.88 `PairwiseAligner`, **BLOSUM62, gap open -11,
gap extend -1** (the BLAST defaults), **mode = global (Needleman-Wunsch)**, end gaps
penalised exactly like internal gaps. The headline percentage is
**identities / total alignment columns including gaps** -- the strict global convention.
Two softer denominators are given beside it because one number alone misleads between
sequences of different length: `/alignedcols` divides by columns where both sequences
have a residue, `/shorter` by the length of the shorter sequence.

| | length | **GLOBAL id / aln columns** | id / aligned cols | id / shorter | local (SW) |
|---|---|---|---|---|---|
| **B1** `pdl1_50_70_spread_11_job2` | 68 | **16.0 %** (17/106) | 25.0 % | 25.0 % | 33.3 % over 18 cols |
| **B2** `..._spread_8_job1_..._rep10_job0` | 101 | **18.9 %** (20/106) | 19.8 % | 19.8 % | 29.7 % over 37 cols |
| **B3** `pdl1_71_95_spread_124_job0` | 87 | **18.3 %** (21/115) | 26.9 % | 24.1 % | 21.2 % over 33 cols |

Against the 118-residue deposited PD-1 the same three are **12.7 / 17.4 / 17.9 %**.

**Between the three designs** (same aligner, same denominator):

| pair | **GLOBAL** | id / aligned cols | local (SW) |
|---|---|---|---|
| **B1 x B2** | **19.2 %** (20/104) | 30.8 % | 40.0 % over 20 cols |
| **B1 x B3** | **16.1 %** (15/93) | 24.2 % | 40.0 % over 10 cols |
| **B2 x B3** | **23.5 %** (24/102) | 27.9 % | 28.6 % over 28 cols |

**WHAT TWO UNRELATED SEQUENCES OF THESE LENGTHS SHOW BY CHANCE -- MEASURED, NOT QUOTED.**
1,000 composition-preserving shuffles of the second sequence per pair, same global
aligner, seed 20261208, so the null has the identical length pair, amino-acid composition,
substitution matrix and gap penalties as the real comparison:

| comparison | observed | chance mean | chance p95 | chance max | verdict |
|---|---|---|---|---|---|
| B1 vs PD-1 | **16.0 %** | 13.2 % | 17.0 % | 20.9 % | **inside the null** |
| B2 vs PD-1 | **18.9 %** | 14.7 % | 18.8 % | 22.1 % | **at the null's 95th centile** |
| B3 vs PD-1 | **18.3 %** | 14.9 % | 19.3 % | 25.0 % | **inside the null** |
| B1 x B2 | 19.2 % | 15.6 % | 20.2 % | 24.8 % | inside the null |
| B1 x B3 | 16.1 % | 16.8 % | 21.8 % | 25.8 % | **below** the null mean |
| B2 x B3 | 23.5 % | 17.5 % | 21.9 % | 25.9 % | just above p95, below the null max |

**So the plain answer: ~13-18 % is what unrelated proteins of these lengths score, and
every number in the two tables above is in that band.** Not one comparison -- candidate
to PD-1, or candidate to candidate -- is distinguishable from chance by global identity.
The one marginal case, B2 x B3 at 23.5 % against a p95 of 21.9 %, is still inside the
null's own maximum and rests on 24 identities spread over a 102-column alignment.
This is the general reason the literature uses an E-value and not a percentage: at these
lengths the percentage alone cannot separate homology from noise, which is why Phase 14's
decisive measurement was the MMseqs2 search (none of the four returns any alignment to
PD-1 at E <= 10,000) and this one is reported as context for it.

---

### PART 2 — ALL 9,900 BINDER SEQUENCES CLUSTERED, SAME SETTINGS AS THE 1,981

`work/seqdiv9900/{make_fasta.py,cluster.sh,counts.py}`. MMseqs2 **18.8cc5c**, the same
binary, and the same invocation as the 1,981 run character for character:
```
--min-seq-id {0.9,0.7,0.5,0.3} -c C --cov-mode M \
-s 7.5 --cluster-mode 0 --cluster-reassign 1 --alignment-mode 3 --threads 8
```
`-s 7.5` is held at **every** threshold, as before, so the four points are comparable;
the primary coverage setting is `--cov-mode 0 -c 0.8` (bidirectional, so a 55-mer and a
110-mer cannot be grouped) with `-c 0.5` and `--cov-mode 1` reported beside it.

**Three assertions before a single sequence was written** (`make_fasta.py`): the 1,524 of
`work/8b/seqs8b.json` and the 8,376 of `work/8c/seqs_remaining.json` are disjoint and
union to exactly 9,900; the **target chain is byte-identical to the Phase 3 PD-L1 string
in all 9,900**; and every design that is also in the both-pass set has a binder string
here equal to the one in `work/physics/bothpass_physics.csv` -- **1,981 independent
cross-checks, 0 mismatches**. Lengths 50-120, median 83.

| min-seq-id | cov 0, c 0.8 (primary) | | cov 0, c 0.5 | | cov 1, c 0.8 | |
|---|---|---|---|---|---|---|
| | **9,900** | *1,981* | **9,900** | *1,981* | **9,900** | *1,981* |
| **90 %** | **9,763** | *1,978* | 9,756 | *1,978* | 9,761 | *1,978* |
| **70 %** | **9,093** | *1,963* | 9,050 | *1,963* | 9,065 | *1,963* |
| **50 %** | **7,852** | *1,904* | 7,286 | *1,864* | 7,745 | *1,900* |
| **30 %** | **6,628** | *1,753* | 5,577 | *1,554* | 6,408 | *1,727* |
| *(reference)* | *561 structural folds* | *193* | | | | |

Cluster-size shape at the primary setting, 9,900:

| min-seq-id | largest cluster | top 10 | singletons | mean size |
|---|---|---|---|---|
| 90 % | 18 | 18, 7, 5, 5, 5, 5, 4, 4, 4, 4 | **9,676** | 1.01 |
| 70 % | 83 | 83, 63, 61, 53, 50, 38, 36, 31, 28, 26 | 8,899 | 1.09 |
| 50 % | 311 | 311, 144, 104, 71, 62, 55, 50, 43, 35, 33 | 7,319 | 1.26 |
| 30 % | 304 | 304, 253, 242, 209, 82, 59, 59, 52, 52, 47 | 5,839 | 1.49 |

**The whole campaign is as sequence-diverse as its survivors were, and more so in
absolute terms.** At 90 % identity 9,763 clusters from 9,900 designs -- **9,676
singletons**, i.e. 98 % of the campaign shares no close sequence relative with anything
else it produced. Normalised: **0.99 sequence clusters per design at 90 %, 0.79 at 50 %,
0.67 at 30 %**, against the both-pass set's 1.00 / 0.96 / 0.88. The survivors are
slightly *more* diverse per design than the campaign at large at the loose thresholds,
which is the opposite of what a filter that selected a favourite sequence family would do.

**Against structure the gap is enormous: 7,852 sequence clusters at 50 % identity against
561 structural folds, a ratio of 14.0** (the both-pass set's was 1,904 / 193 = 9.9). So
the Phase 14 conclusion -- many different sequences per shape, not one sequence per shape
-- holds for the whole campaign and is **stronger** there than among the survivors.

**FIVE EXACT DUPLICATE SEQUENCES, AND THEY ARE INFORMATIVE.** 9,895 of the 9,900 binder
strings are distinct (the 1,981 both-pass set had no duplicate at all). The five
duplicated strings are each shared by exactly two designs, and **every one of the five
pairs is the same replicate index and the same job id in the `focused` and `nohot` cells
of the 50-70 bin**:
`focused/nohot_10_job0` (66 aa), `_15_job0` (55), `_147_job3` (55), `_157_job2` (53),
`_232_job3` (57). That is the seed pairing working exactly as 6C intended -- task *k* of
every cell runs on seed `20261130+k` in the same replicate order -- and it means that for
these five draws **the three focused hotspot atoms changed the output not at all**: the
same seed produced a bit-identical binder with and without them. Five of 1,100 paired
draws, i.e. 0.45 %, so it is a curiosity rather than a result, but it is the only direct
evidence in the project of hotspot conditioning being a no-op on a specific draw.

---

### PART 3 — SHAPE AGAINST PD-1: foldseek easy-search, all 9,900 designed backbones

`work/fsearch/{make_target.py,make_ctrl.py,extract_extra.py,search.sh,search_extra.sh,
verify_tm.py,analyse.py}`. **foldseek 9-427df8a**, the project's own static build.

**Queries** are `work/7c/chains_pdb/` -- the **designed** binder coordinates, the very
files every fold clustering in this project has used, so this search and the 561-fold
count see the same structures. **B2 is not one of the 9,900** (it is a Job 7 child), so
its binder chain was extracted separately from its own generated CIF by the same route as
`work/export/fix_chains_pdb.py` -- target chain identified **by sequence**, written with
biotite's `PDBFile`, first bytes asserted to be real PDB (the Phase 8C writer bug) -- and
its sequence asserted equal to the one `children_scored.csv` records. It is searched and
reported but **excluded from every distribution**, which is stated on every table.

**Targets.** `pd1_4zqk_B` = author chain B of the deposited crystal, amino acids only,
**106 residues**, whose sequence is asserted equal to `ref4zqk.json`'s `binder_seq`.
`pd1_4zqk_B_full` = the same chain from the MODELLER-completed complex the MD used, 114
residues, which additionally carries the 8 residues (auth 85-92) unmodelled in the
crystal -- included so the loop's effect is measurable rather than assumed.

**Settings, the same as the fold clustering**: `--alignment-type 1` (TMalign),
`--cov-mode 0`, `--min-seq-id 0.0`. Two deliberate differences, both stated rather than
buried: `--tmscore-threshold 0.0`, because the clustering uses 0.5 to *decide* and this
search must *report* the whole distribution; and `--exhaustive-search 1`, which bypasses
the prefilter so **all 9,900 x 2 pairs are aligned** -- 19,800 rows, nothing dropped,
every query present for every target.

#### POSITIVE CONTROLS — the metric's scale is verified, not assumed
| query | target | ttmscore | qtmscore | RMSD | lDDT | seq id |
|---|---|---|---|---|---|---|
| `pd1_4zqk_B` | `pd1_4zqk_B` | **1.000** | 1.000 | **0.00** | 1.000 | 1.000 |
| `pd1_4zqk_B` | `pd1_4zqk_B_full` | 0.928 | 0.998 | 0.19 | 0.999 | 0.929 |
| `pd1_4zqk_B_full` | `pd1_4zqk_B` | 0.998 | 0.928 | 0.17 | 0.980 | 0.929 |

PD-1 against itself returns exactly 1.000 at 0.00 A, and the crystal against the
MODELLER-completed copy returns 0.928 normalised by the longer chain -- the 8 rebuilt
residues cost exactly what adding 8 residues to the denominator should cost.

#### THE TM-SCORES WERE RECOMPUTED INDEPENDENTLY, FOR ALL 9,900
`work/fsearch/verify_tm.py`, the same kind of self-check the binder-only RMSD leg got in
7C before it was trusted. foldseek was asked for the alignment path (CIGAR) and its
superposition matrix, and the TM-score was rebuilt in numpy from
`TM = (1/Lnorm) * sum 1/(1 + (d_i/d0)^2)`, `d0 = 1.24*(Lnorm-15)^(1/3) - 1.8`
(Zhang & Skolnick 2004, Proteins 57:702).

- **The matrix convention was determined, not guessed.** Six candidate conventions were
  tried; exactly one reproduces foldseek's own RMSD -- `(u,t)` maps the **target onto the
  query** as `T @ u.T + t`. Every other convention is out by 25-270 A.
- **My own Kabsch superposition of foldseek's aligned pairs reproduces foldseek's RMSD to
  a median of 0.0003 A and a maximum of 0.0018 A over all 9,900.** The alignment and the
  superposition are therefore reproduced essentially exactly.
- Using foldseek's *printed* matrix instead gives a median RMSD difference of 0.058 A.
  That is the printed precision: `u` and `t` are emitted to 3 decimals, which is ~0.05 A
  of positional error on a 100-A molecule. Not a disagreement.
- My Kabsch TM-score is **lower than foldseek's by a median 0.035 in all 9,900 of 9,900
  cases**, never higher. That is the expected direction and the expected cause: TMalign
  iterates the superposition to **maximise TM**, while Kabsch minimises RMSD. So
  foldseek's number is the TM-optimal one, and is if anything the more generous of the
  two -- which matters, because the headline below is a count of designs clearing 0.5.
- Pearson(mine, foldseek) on ttmscore = **0.99928**. Median aligned pairs 52 of PD-1's
  106 (range 14-106).

#### THE DISTRIBUTION (9,900 designs, B2 excluded), against the crystal PD-1
| metric | min | p05 | p25 | **median** | p75 | p95 | max |
|---|---|---|---|---|---|---|---|
| **ttmscore** (normalised by PD-1, 106 res) | 0.110 | 0.185 | 0.248 | **0.309** | 0.504 | 0.805 | **0.890** |
| qtmscore (normalised by the design) | 0.133 | 0.219 | 0.293 | 0.374 | 0.566 | 0.818 | 0.898 |
| RMSD (A) | — | — | — | 3.63 | — | — | — |

| bar | TM >= 0.3 | >= 0.4 | >= 0.45 | **>= 0.5** | >= 0.6 | >= 0.7 | >= 0.8 |
|---|---|---|---|---|---|---|---|
| designs | 5,215 | 3,205 | 2,939 | **2,737** | 2,284 | 1,740 | 552 |

The distribution is strongly **bimodal** -- a mode at 0.20-0.35 holding ~6,000 designs
and a second at 0.65-0.85 holding ~2,000 -- not a tail. Among the 2,737 at >= 0.5 the
median alignment covers **111** residues at **RMSD 2.28 A**, lDDT 0.71 and sequence
identity 0.168, i.e. these are real backbone matches, not short fragments.

#### BUT THE SPECIFICITY CONTROL KILLS THE HEADLINE
The same 9,900 queries, the same settings, run against **PD-L1 chain A** -- the
campaign's own 115-residue target, a *different* immunoglobulin V-set domain from the
*same* crystal (`work/fsearch/ctrl_target/pdl1_4zqk_A.pdb`, sequence asserted equal to the
Phase 3 PD-L1 string). If the designs score as highly here, then a high TM against PD-1
means "an Ig-sized compact domain", not "PD-1-like".

| | vs PD-1 | vs PD-L1 (control) |
|---|---|---|
| median ttmscore | **0.3092** | **0.3035** |
| designs at TM >= 0.5 | **2,737** | **2,616** |
| at >= 0.5 against **both** | **2,598** | |
| at >= 0.5 against PD-1 only | **139** | |
| at >= 0.5 against PD-L1 only | 18 | |
| median paired delta (PD-1 minus PD-L1) | **+0.0148** | |
| designs where PD-1 beats PD-L1 by > 0.10 | **196 of 9,900** | |
| by > 0.15 | **17** | |

**2,598 of the 2,737 designs that "reach the same-fold threshold against PD-1" reach it
against PD-L1 as well, and the median design is 0.015 TM units closer to PD-1 than to
PD-L1 -- a difference of no consequence.** Only **196 designs, 2.0 % of the campaign**,
are more than 0.10 TM units closer to PD-1 than to a different Ig domain. The best of
them is `pdl1_71_95_spread_151_job1` at +0.250 (0.514 vs 0.265, 74 aa).

**And what the score really tracks is LENGTH.** Pearson(binder length, ttmscore vs PD-1)
= **+0.661**:

| binder length | 50-59 | 60-69 | 70-79 | 80-89 | 90-99 | 100-109 | 110-119 | 120 |
|---|---|---|---|---|---|---|---|---|
| n | 1,617 | 1,557 | 1,338 | 1,305 | 1,368 | 1,260 | 1,353 | 102 |
| median ttm | 0.224 | 0.257 | 0.289 | 0.332 | 0.418 | **0.652** | **0.634** | 0.544 |
| reaching 0.5 | **0** | 15 | 137 | 394 | 609 | 734 | 793 | 55 |

**Not one of the 1,617 designs under 60 residues reaches TM 0.5 against PD-1, and 59 % of
those at 110-119 do.** The same pattern runs through the cells: `nohot|96_120` median
0.696 and 690 of 1,100 over the bar, `spread|50_70` median 0.226 and **1** of 1,100.
A 106-residue reference simply cannot be matched to half its own length, so the bar is
measuring size as much as shape.

#### THE CANDIDATES
| | design | L | **ttm vs PD-1** | centile in the 9,900 | qtm | RMSD | lDDT | ttm vs PD-L1 control |
|---|---|---|---|---|---|---|---|---|
| **B1** | `pdl1_50_70_spread_11_job2` | 68 | **0.289** | 43rd | 0.393 | 4.21 | 0.398 | 0.249 |
| **B2** | `..._spread_8_job1_..._rep10_job0` | 101 | **0.297** | 46th | 0.308 | 4.45 | 0.323 | — (not in the 9,900 clustering frame) |
| **B3** | `pdl1_71_95_spread_124_job0` | 87 | **0.274** | 37th | 0.319 | 3.85 | 0.271 | 0.274 |
| | `pdl1_71_95_spread_13_job3` | 94 | **0.531** | 74th | 0.583 | 3.72 | 0.503 | **0.541** |

**All three candidates are below the campaign median and nowhere near the same-fold
threshold** -- 0.274-0.297 against a 0.5 bar, at backbone RMSDs of 3.8-4.5 A over the
whole chain. By shape as by sequence, B1, B2 and B3 are de novo.

`pdl1_71_95_spread_13_job3` -- the strongest set-B design from the Phase 13b
nature-anchored gate -- is the only one of the four above 0.5, at 0.531. **Its control
value is 0.541, i.e. it is marginally MORE similar to PD-L1 than to PD-1**, so it is an
Ig-sized compact domain rather than a PD-1 mimic. Worth knowing before it is described
either way in a talk.

#### TOP OF THE RANKING, AND THE Ig-MOTIF DESIGNS
The 10 highest TM-scores against PD-1 are **all from the 96-120 bin**, 116-120 residues,
ttm 0.865-0.890 at RMSD 1.8-2.3 A -- led by `pdl1_96_120_spread_269_job1` (**0.890**,
119 aa, RMSD 2.01). Every one of them scores 0.75-0.80 against the PD-L1 control, so they
are generically Ig-like rather than PD-1-specific, and their sequence identity to PD-1 is
0.15-0.25, i.e. chance.

The designs Phase 14 found carrying **both immunoglobulin V-set sequence motifs** are the
structurally most PD-1-like subset in the campaign: **median ttm 0.749 against the
population's 0.309**, and 5 of the 7 score higher against PD-1 than against PD-L1.
Phase 14's best sequence hit, `pdl1_71_95_spread_251_job3` (31.2 % identity over 95
gapless residues, E = 8.8e-11), is at **ttm 0.779 vs PD-1 and 0.663 vs PD-L1** -- the
largest PD-1-over-PD-L1 margin of the seven. **So the handful of designs that look like
PD-1 by sequence also look like it by shape, and they are the only designs in the
campaign for which both statements are true at once.** That is convergence on the
immunoglobulin fold, independently visible in two measurements; PD-1 was never shown to
the generator.

#### CORRECTION TO PHASE 14: the Ig-motif count is 7, not 6
Phase 14 records "exactly 6 of 1,981 carry both motifs". Re-running the same two regexes
(`[ST]EG..[AS][TS].TC` and `D.G[TV]Y.C`) over the same 1,981 `binder_seq` strings returns
**7**: `pdl1_71_95_nohot_216_job2`, `pdl1_71_95_spread_221_job3`,
`pdl1_71_95_spread_251_job3`, `pdl1_96_120_focused_35_job2`, `pdl1_96_120_nohot_77_job1`,
`pdl1_96_120_spread_176_job2`, `pdl1_96_120_spread_83_job3`. **All 7 are among the 29
designs that return any alignment to PD-1**, so the substance of the Phase 14 statement
is unchanged. The 6 came from an ad-hoc command that was never saved to a file and cannot
be reproduced; the scan is now in `work/fsearch/analyse.py` and **7 supersedes it**.

### Caveats, in full
- TM-score is a **global backbone** measure. Two proteins can share a fold at TM 0.8 and
  bind nothing alike; these numbers say nothing about binding and nothing about the
  epitope, which is what Phase 11's blocking test measures.
- The PD-L1 control is **one** alternative domain, not a database. It establishes that
  TM >= 0.5 against PD-1 is not PD-1-specific; it does not establish what the scores
  would be against an unrelated all-helical protein, which was not run.
- The chance baseline in Part 1 is a **composition-preserving shuffle**, which is the
  standard null for sequence identity but is more permissive than a real unrelated-protein
  null, because shuffling destroys the sequence's own local composition bias.
- All structures but the two PD-1 references and the PD-L1 control are **designed model
  coordinates**, not experimental.
- **No affinity, Kd, Ki or binding strength is computed or implied anywhere in this
  phase**, and none of these numbers supports one.

### Figures (150 dpi, white background; categorical slots 1-3 of the dataviz palette,
### unchanged. The palette validator again could not be run -- `node` is not installed
### on this cluster -- so the check is recorded as not executed.)
| bytes | px | path |
|---|---|---|
| **142,571** | 1440x690 | `<PROJECT_ROOT>/work/seqdiv9900/seq_clusters_9900.png` |
| **133,100** | 1500x690 | `<PROJECT_ROOT>/work/fsearch/tm_vs_pd1.png` |

`seq_clusters_9900.png` -- sequence clusters against identity threshold for all 9,900 and
for the 1,981, with both fold counts as reference lines, and the same curves normalised
per design. `tm_vs_pd1.png` -- the TM-score histogram against PD-1 with the PD-L1 control
overlaid and the 0.5 line, beside median TM and the fraction over 0.5 by binder length.

### Files, sizes read off disk with `stat -c %s`
| bytes | path |
|---|---|
| 5,327 / 7,268 | `work/pd1id/identity.py` / `identity.json` |
| 2,611 / 1,062 / 2,065 | `work/seqdiv9900/make_fasta.py` / `cluster.sh` / `counts.py` |
| **1,112,949** | `work/seqdiv9900/all9900_binders.fasta` (9,900 sequences) |
| 1,935 / 95 | `work/seqdiv9900/cluster_counts.json` / `fasta_meta.json` |
| **33,393,076** | `work/seqdiv9900/clu/` (36 MMseqs2 output files, 12 runs) |
| 2,214 / 1,362 / 2,614 | `work/fsearch/make_target.py` / `make_ctrl.py` / `extract_extra.py` |
| 1,188 / 1,252 | `work/fsearch/search.sh` / `search_extra.sh` |
| 6,138 / 954 | `work/fsearch/verify_tm.py` / `verify_tm.json` |
| 9,629 / 6,499 | `work/fsearch/analyse.py` / `figures.py` |
| **2,772,580** | `work/fsearch/pd1_tm.m8` (19,800 rows, 9,900 x 2 targets) |
| 2,374,312 | `work/fsearch/pd1_tm_aln.m8` (9,900 rows with CIGAR + superposition matrix) |
| 1,370,719 | `work/fsearch/pdl1_tm.m8` (the specificity control, 9,900 rows) |
| 785 | `work/fsearch/pd1_tm_extra.m8` (B2 + the two positive controls) |
| 24,300 | `work/fsearch/tm_summary.json` |
| **910,214** | `work/fsearch/pd1_tm_per_design.csv` (9,901 rows x 12 cols, B2 included and flagged) |
| 125,955 / 72,576 / 71,037 | `work/fsearch/target/pd1_4zqk_B.pdb` / `pd1_4zqk_B_full.pdb` / `ctrl_target/pdl1_4zqk_A.pdb` |
| 266,860 | `work/fsearch/extra/` (3 files: B2 + the two controls as queries) |

Logs: `logs/fsearch/{search,search_extra,ctrl}.log`, `logs/seqdiv9900/cluster.log`.
Backup of the previous notebook: `CLAUDE.md.bak.1208`.

---

## PHASE 11C ADDENDUM 2 — a still of DESIGN 3 in the movie's scene (2026-12-08).
## No new simulation; nothing already on disk was overwritten.

`pdl1_71_95_spread_124_job0` rendered as one still in exactly the scene the **surface**
movie panels use: PD-L1 grey QuickSurf, its 22 PD-1 contact residues in the warm red,
the binder as a semi-transparent orange QuickSurf on top, same camera, same lighting.

**What it is a picture of, stated because it is not an MD frame.** Design 3 was never
simulated -- MD system 4 was dropped (Phase 11C) because this design's own PD-L1
CYS23-CYS97 is 3.248 A in its AF3 refold against 2.036 A in the crystal. The structure
rendered is therefore its **AF3 refolded complex**, a single static prediction, which is
the same coordinate set Phases 10, 11 and 13 measured it on. Two consequences, neither
hidden:
- the other panels show a 50 ns-equilibrated structure and this one does not;
- the refold carries **heavy atoms only**, while the MD structures carry hydrogens, so
  its QuickSurf is computed on 177 epitope atoms against 350 in the other panels and its
  surface is marginally tighter. Adding hydrogens would have meant a protonation this
  design never had, so it was not done.

### The camera is the movie's, and that was verified rather than asserted
The scratch intermediates are not durable and the scratch was empty again, so
`movie_4zqk.pdb` and `movie_spread11.pdb` were rebuilt from `work/md/prod/` by the same
trjconv chain `prep_measure.sh` uses, at `-dt 200` -> **251 frames, 3,610 and 2,905 atoms
per frame**, and `align_movie.py` re-run. It reproduced its own recorded numbers exactly:
PD-L1 backbone RMSD to 4ZQK frame 0 **25.00 A before, 0.72 A after** the single rigid
transform, and max PD-L1 drift **1.63 A (4zqk) / 1.47 A (spread11)** -- the figures
already in Phase 11C.

`render_still3.tcl` then builds the camera the only way it is ever built here: load
molecules 0 (4ZQK) and 1 (spread11), `display resetview`, the same frozen
`ROTX 0 / ROTY 0 / SCALE 1.40 / TX -0.07 / TY 0.10`, capture the view matrices, and
*then* load design 3 as molecule 2 and hand it those matrices, exactly as c8_rep10 was.

**Check:** re-rendering the spread11 panel from this script and comparing it against the
stored `md_sidebyside_spread11_surface_frame0.png`, over the rows that hold the molecule
(the stored frame also carries burnt-in title and footer text), gives
**silhouette IoU 0.9956**, y-extent **131-812 in both**, centroids within **0.6 px**, and
a mean absolute pixel difference of **3.4/255** -- which is MPEG-4 quantisation in the
stored frame, not a camera difference.

Design 3 is placed in that frame by one rigid Kabsch transform of its PD-L1 backbone
(N,CA,C,O of the 115 residues, matched **positionally** -- the movie's 4ZQK target carries
author numbering 18-132 and this one carries output numbering 1-115, the same trap as
ever): **100.06 A before, 0.61 A after**, i.e. a slightly closer match than spread11's
0.72 A. The 22 epitope residues are read from `ndx/epitope_resids.txt` in the OUT
numbering and the render **aborts unless the selection is exactly 22 residues**; it
reported 22 for all three molecules.

### THE CANVAS IS 1800x1350, NOT SQUARE, AND THAT IS NOT A CAMERA CHANGE
At the movie's 900x900 the still is **clipped**: design 3's binder is 87 residues against
spread11's 68 and reaches further right, leaving **141 pixels of surface on the right
border** (measured, not judged by eye). In VMD's orthographic projection `scale` maps to
the **vertical** extent, so widening the canvas adds field of view sideways and changes
nothing else. Verified by rendering the spread11 control at both sizes: its y-extent is
**131-812 and its y-centroid 430.8 at 900x900 and at 1200x900, identical**, while design
3's right-edge contact goes 141 px -> 0. The deliverable is 1800x1350, the same 4:3 view
at 1.5x the raster.

### Two failures, both mine, both recorded
1. **The C-terminal oxygen naming.** Matching 4ZQK's PD-L1 backbone by atom name failed on
   residue 132: GROMACS writes the C-terminal carboxyl oxygens as **OC1/OC2**, not O,
   which is also why the `TargetBB` index group is **461** atoms and not 115x4 = 460.
   OC1 is mapped to O, and both sides are then 460 atoms in residue order.
2. **`printf %q` of an empty string is not empty.** `render_still.sh` passed the optional
   third argument through `printf '%q'`, which turns "" into the two literal characters
   `''`; Tcl saw a non-empty string and VMD wrote a file named `''`. The launcher now
   emits `{}` when the argument is absent. The stray file was deleted.

No overlay text is burnt into the still -- it is the bare render, so a caption can be set
in the slide. **No affinity, Kd or binding strength is implied by this image.**

### File, size read off disk with `stat -c %s`
| bytes | px | dpi | path |
|---|---|---|---|
| **1,025,629** | 1800x1350 | **150** (pHYs 5906 px/m, both axes) | `<PROJECT_ROOT>/work/md/analysis/png/md_still_design3_spread124_surface.png` |

New scripts, all under `work/md/analysis/scripts/`: `remake_movie_pdb.sh` (rebuilds the
two camera molecules from `work/md/prod/`), `stage_design3.py` (the Kabsch into the
movie frame), `render_still3.tcl`, `render_still.sh`. Backup of the previous notebook:
`CLAUDE.md.bak.1208b`.
