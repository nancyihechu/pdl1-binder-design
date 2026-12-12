# Guide to `results/`

Every table here was written by a script in `scripts/`; none of it was typed by
hand. Row counts are given so you can check a file is complete.

## `results/funnel/` — which designs passed which scorer

| File | Rows | What it is |
|---|---|---|
| `funnel_folds.csv` | 40 | The headline funnel: designs **and distinct structural folds** at each stage (`generated`, `af3_pass`, `af2_pass`, `both_pass`, `disagreement`), per cell and pooled. The `POOLED` row exists because per-cell fold counts double-count folds shared between cells. |
| `af2_metrics_all.csv` | 9,900 | AF2-Multimer v3 `model_1` metrics for every design: binder pLDDT, interface pAE, binder RMSD against its own design, and the pass flag. |
| `epitope_counts.csv` | 9,900 | How many of the 22 native PD-1 contact residues each design touches, with and without the hotspots it was given, plus both scorers' verdicts. |
| `ranked_epitope_counts.csv` | 2,778 | The AF3-passing designs ranked by non-hotspot epitope residues found. `denom` is the cell's ceiling — **do not compare across guidance groups without it** (see below). |

**The denominator trap.** The three guidance groups were given 0, 3 and 7
hotspot residues, so the number of epitope residues left for them to *discover*
is 22, 19 and 15. A raw count ranks the groups by how much they were told, not
by how well they did. `nonhotspot_count` and `denom` are both carried so the
comparison can be made correctly, which in practice means comparing only within
a guidance group.

## `results/physics/` — interface geometry and composition

| File | Rows | What it is |
|---|---|---|
| `bothpass_physics.csv` | 1,981 | The 29-column interface panel for every design both scorers accepted. |
| `sets_physics.csv` | 6,648 | The same panel across five differently-accepted sets (A both-pass, B AF3-only, C AF2-only, D near-miss, E refined children) plus one `REF` row for the natural PD-1/PD-L1 crystal. Grouped by `set` first so nothing is ranked across sets. |
| `ref4zqk.json` | — | The natural complex's own values, used as the reference line everywhere. |

Key columns: `bsa_total` (buried surface area, both partners, Å²),
`n_hbonds_interface`, `n_buried_unsat_polar` (buried polar atoms with no H-bond
partner — a standard filter designs should *minimise*), `net_charge_pH7`,
`free_cysteines`, `cms_binder_side` (Contact Molecular Surface).

Two honest caveats carried in the notebook: the H-bond count is a **heavy-atom
surrogate** (the predicted structures carry no hydrogens, so the D–H···A angle
cannot be applied), and `measure_source` records whether a row was measured on
AF3 or AF2 coordinates.

## `results/blocking/` — does the design actually get in PD-1's way?

| File | Rows | What it is |
|---|---|---|
| `blocking_sets.csv` | 6,647 | For every design: superimpose it onto the crystal, put PD-1 back in the same frame, and measure how much of PD-1's own 804 Å² binding surface the design occupies (`occl_frac`), how many epitope residues it takes over (`n_epitope_blocked`, of 21), and the steric clash count. `alignment_ok=0` marks the 15 designs whose superposition exceeded 1 Å; they are excluded from every statistic. |
| `blocking_all_gated.csv` | 2,159 | Every blocking design scored against the five criteria taken from the natural complex, with `n_fail` and `fails` naming which it missed. |
| `gate_nature.json`, `sweep.json`, `blocking_summary.json` | — | The threshold sweeps behind those tables. |

The `blocks` flag is `occl_frac >= 0.50` **and** at least one heavy-atom pair
under 2.5 Å. The 0.50 is a stated convention, not a boundary in the data — the
distribution is smooth there, and `sweep.json` lets you re-read the call at any
cut.

## `results/sequence/` — are these actually new proteins?

| File | Rows | What it is |
|---|---|---|
| `pd1_tm_per_design.csv` | 9,901 | TM-score of every designed backbone against PD-1, **and against PD-L1 chain A as a specificity control**. The control column is the important one. |
| `pd1_identity_all.csv` | 1,981 | Sequence identity to PD-1, with aligned length — never read `id_aln` without it. |
| `pd1_identity_candidates.json` | — | The three candidates against PD-1 with a measured chance baseline (1,000 composition-preserving shuffles per pair). |
| `fold_vs_seqcluster.csv` | 193 | Sequence clusters per structural fold. |
| `cluster_counts.json`, `cluster_counts_9900.json` | — | MMseqs2 cluster counts at 90/70/50/30 % identity under three coverage rules. |
| `bothpass_binders.fasta` | 1,981 | The binder sequences themselves. |

## `results/md/` — 450 ns of molecular dynamics

| File | Rows | What it is |
|---|---|---|
| `last20ns_per_replicate.csv` | 36 | The four measurements × 3 systems × 3 replicates, over the final 20 ns. `sd_within` is the within-replicate fluctuation, which is what the replicate agreement test compares the between-replicate spread against. |
| `stats.json` | — | Full statistics including the whole-trajectory ranges. |
| `loop_control.json` | — | The control that re-runs the binder RMSD with MODELLER's rebuilt PD-1 loop excluded. This control **reverses** the comparison, so it is shipped with the result. |
| `rep_choice.json` | — | Which replicate each movie shows, and the rule that chose it. |
