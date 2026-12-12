#!/bin/bash
# Launch VMD headless to render movie frames.
#
# The vmd/1.9.3 module drives `spack load` through lmod `execute{}` blocks, which do
# not survive a non-interactive shell, so the binary and its gcc-12 libstdc++ are
# addressed directly.  VMD 1.9.3, the build the first movie used.
#
# FAILURE THIS WORKS AROUND, reported because it is silent: with `-e script.tcl` VMD
# runs the script from inside its text console, and the console quits the moment stdin
# reaches EOF -- which it does immediately for any background or nohup'd job.  VMD then
# prints "Info) Exiting normally", returns 0, and has rendered NOTHING, having stopped
# part way down the script.  Dropping -eofexit does not help; the console exits on EOF
# either way.  So the script is fed ON STDIN instead, with argv set ahead of it, and
# stdin only ends once the whole script has been read.
#
# usage: render.sh <ribbon|surface> <mols, e.g. 0,1,2> <first frame> <last frame, -1=end>
set -euo pipefail
P5=${PROJECT_ROOT}
VMDROOT=${VMD_PREFIX}
GCCLIB=${GCC12_LIB64}
export PATH="$VMDROOT/bin:$PATH"
export LD_LIBRARY_PATH="$GCCLIB${LD_LIBRARY_PATH:+:$LD_LIBRARY_PATH}"
IN=$(mktemp "${TMPDIR:-/tmp}/vmdin.XXXXXX.tcl")
trap 'rm -f "$IN"' EXIT
printf 'set argv [list %q %q %q %q]\n' "$1" "$2" "$3" "$4" > "$IN"
cat "$P5/work/md/analysis/scripts/render_movie2.tcl" >> "$IN"
vmd -dispdev text -eofexit < "$IN"
