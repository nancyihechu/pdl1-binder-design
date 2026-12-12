# External tools and exact versions

Everything in this project was run on one AlmaLinux 8.10 HPC cluster
(glibc 2.28), on NVIDIA A100 80GB PCIe and H100 NVL GPUs. These are the exact
versions used — recorded because several results in the lab notebook turn on a
specific version's behaviour.

## Design model

| Tool | Version | Notes |
|---|---|---|
| [RFD4-Proteina](https://github.com/RosettaCommons/RFD4-Proteina) | `0.0.3`, commit `db115af` | The generator. Not vendored here — clone it separately. |
| Model weights | `nvidia/RFD4-Proteina` rev `a06e250` | 1.74 GB, downloaded by the repo's own `setup.sh`. |
| PyTorch | `2.14.1+cu126` | **CUDA 12 profile, not the repo-default CUDA 13.** The CUDA 13 profile is unsatisfiable on glibc 2.28 because `bionemo-ir` ships `manylinux_2_34` wheels only. |
| Python | `3.12.10` (uv-managed `.venv`) | |

## Structure prediction (scoring)

| Tool | Version | Notes |
|---|---|---|
| AlphaFold 3 | `alphafold3-open` in the repo's refolding container | Run as the repo's own `oracle_ppi` metric. |
| AF3 weights | DeepMind `af3.bin`, 2024-11-21 | **Not redistributable and not included.** Request from Google DeepMind. |
| ColabFold | `1.5.5` | AF2-Multimer v3, `model_1`, 3 recycles, single-sequence, target templated. |
| alphafold-colabfold | `2.3.6` | |
| JAX / jaxlib | `0.4.34` (cuda12 plugin) | For ColabFold. The AF3 container ships JAX `0.10.2` separately. |
| AF2 parameters | `params_model_{1..5}_multimer_v3.npz` | CC BY 4.0, from DeepMind. Not included. |

## Clustering and search

| Tool | Version | Used for |
|---|---|---|
| foldseek | `9-427df8a` (static AVX2) | Structural clustering (`easy-cluster`, TM 0.5) and the TM-score search against PD-1. |
| MMseqs2 | `18.8cc5c` | Sequence clustering and the PD-1 homology search (`easy-search`). |
| HH-suite / HHsearch | `3.3.0` | Template search for the ColabFold template control. |
| Kalign | `3.4.0` | Required by ColabFold's template path. |

## Molecular dynamics

| Tool | Version | Notes |
|---|---|---|
| GROMACS | `2022.5` (gcc 9.5.0, OpenMPI 4.1.5, CUDA) | **Every `gmx` tool in this build calls `MPI_Init`** — launch with `mpirun -np 1 gmx_mpi`, not bare `srun`. |
| Force field | AMBER99SB-ILDN | |
| Water model | TIP3P | |
| MODELLER | `10.8` | Rebuilding the 26 incomplete side chains and PD-1's unmodelled 85–92 loop in 4ZQK. **Needs a free academic licence key.** |

## Rendering

| Tool | Version | Notes |
|---|---|---|
| VMD | `1.9.3` | `render TachyonInternal` (CPU ray tracer, ambient occlusion + shadows). |
| ffmpeg | `6.0` | **This build has no H.264 encoder** (`libx264`, `libopenh264` and `h264_nvenc` are all absent; `h264_v4l2m2m` fails with no `/dev/video*`). The source videos are therefore MPEG-4 part 2, which is why this repository ships GIFs. |
| ChimeraX | — | Used for the two static overlay figures (`figures/fig1_*`, `fig2_*`). |

## Not available, and deliberately not substituted

- **PyRosetta** — not installed anywhere on the cluster, not on PyPI, and the
  download is credentialed behind a Rosetta Commons academic licence this
  account does not hold. Shape complementarity (`sc`, Lawrence & Colman 1993)
  was therefore **not computed**. The repo's own Contact Molecular Surface
  module was measured instead, and it turned out to correlate with buried area
  at Spearman +0.95 to +0.97, i.e. it added almost no independent information.
- **Node.js** — absent, so the colour-palette validator referenced in the
  figure scripts could not be executed. Recorded as not executed rather than
  assumed to pass.
