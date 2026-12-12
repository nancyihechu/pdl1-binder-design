#!/bin/bash
# Same headless launcher as render.sh: binary addressed directly (the vmd/1.9.3 module's
# lmod execute{spack load} blocks do not survive a non-interactive shell), and the Tcl
# fed ON STDIN with argv prepended (with -e, VMD's console quits at stdin EOF and the
# script stops part way through while still exiting 0).
set -euo pipefail
P5=${PROJECT_ROOT}
VMDROOT=${VMD_PREFIX}
GCCLIB=${GCC12_LIB64}
export PATH="$VMDROOT/bin:$PATH"
export LD_LIBRARY_PATH="$GCCLIB${LD_LIBRARY_PATH:+:$LD_LIBRARY_PATH}"
IN=$(mktemp "${TMPDIR:-/tmp}/vmdstill.XXXXXX.tcl")
trap 'rm -f "$IN"' EXIT
# NOTE: printf %q of an empty string yields the two literal characters '' , which Tcl
# then sees as a NON-empty argument -- the first run of this wrote a file named '' .
# So the third element is emitted only when it is actually given.
if [ -n "${3:-}" ]; then
  printf 'set argv [list %q %q %q]\n' "$1" "$2" "$3" > "$IN"
else
  printf 'set argv [list %q %q {}]\n' "$1" "$2" > "$IN"
fi
cat "$P5/work/md/analysis/scripts/render_still3.tcl" >> "$IN"
vmd -dispdev text -eofexit < "$IN"
