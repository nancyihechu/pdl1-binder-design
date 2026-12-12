#!/bin/bash
# Build the AF2 pickle-route inputs for a set of partial-diffusion children.
#   usage: build_child_af2.sh <runs-root> <tag>
#     e.g. build_child_af2.sh runs/job4/pd07 job4
# Reuses, unchanged, the exact route validated on 8,376 + 1,524 + 1,382 designs:
#   target = real 4zqk_A template (computed once), binder = explicit mk_mock_template,
#   binder mask asserted 0 for every design before anything is written.
set -euo pipefail
P5=${PROJECT_ROOT}
ROOT=$1; TAG=$2
cd $P5
export PATH="$P5/tools/hhsuite/bin:$P5/tools/kalign/bin:$PATH"
export LD_LIBRARY_PATH="$P5/tools/kalign/lib64:${LD_LIBRARY_PATH:-}"
command -v hhsearch >/dev/null || { echo "hhsearch not on PATH"; exit 1; }
command -v kalign   >/dev/null || { echo "kalign not on PATH"; exit 1; }
PY=$P5/RFD4-Proteina/.venv/bin/python
# build_8b_inputs.py imports colabfold.batch, which lives ONLY in the colabfold env,
# not in the repo .venv.  Using $PY for it fails with ModuleNotFoundError (hit 2026-12-05).
CFPY=${COLABFOLD_ENV}/bin/python
$CFPY -c "import colabfold.batch" || { echo "colabfold env broken"; exit 1; }
mkdir -p work/$TAG/a3m work/$TAG/pickles
$PY -I work/postmaint/extract_child_seqs.py "$ROOT" "work/$TAG/seqs.json"
# positional interface, read from the source: seqs_json tmpl_cif a3m_dir pkl_dir
$CFPY -I work/8b/build_8b_inputs.py work/$TAG/seqs.json \
      work/8b/templates/4zqk.cif work/$TAG/a3m work/$TAG/pickles
$PY -I work/postmaint/shard_by_length.py work/$TAG/a3m work/$TAG/shards 4
echo "a3m $(ls work/$TAG/a3m/*.a3m | wc -l)  pickles $(ls work/$TAG/pickles/*.pickle | wc -l)"
