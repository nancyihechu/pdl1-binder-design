#!/bin/bash
# Site configuration template.
#
# The scripts in this repository were written for a university HPC cluster and
# refer to site paths through the variables below. Copy this file to config.sh,
# fill in your own paths, and source it before running anything:
#
#     cp config.example.sh config.sh    # config.sh is gitignored
#     source config.sh
#
# Python scripts carry the literal placeholder "/path/to/PROJECT5" where this
# variable would appear; edit that to your own root, or set PROJECT_ROOT and
# adapt the few scripts that read it.

# Root of the working tree that holds runs/, work/ and logs/.
export PROJECT_ROOT="/path/to/PROJECT5"

# Scratch space for intermediates (PBC-repaired trajectories, render frames).
export SCRATCH="/tmp/scratch"

# Slurm account charged for GPU jobs.
export SLURM_ACCOUNT="your-account"

# ColabFold 1.5.5 conda environment and the AlphaFold2-Multimer v3 parameters.
export COLABFOLD_ENV="/path/to/envs/colabfold"
export COLABFOLD_WEIGHTS="/path/to/colabfold_weights"

# MMseqs2 binary (sequence clustering and the PD-1 homology search).
export MMSEQS_BIN="/path/to/mmseqs"

# Foldseek binary (structural clustering and the TM-score search).
export FOLDSEEK_EXEC="/path/to/foldseek"

# VMD 1.9.3 install prefix and a libstdc++ new enough for it, for the renders.
export VMD_PREFIX="/path/to/vmd-1.9.3"
export GCC12_LIB64="/path/to/gcc-12/lib64"

# AlphaFold 3 model parameters. NOT included in this repository and not
# redistributable - request them from Google DeepMind. See README.
export AF3_MODEL_DIR="/path/to/alphafold3_model_parameters"
