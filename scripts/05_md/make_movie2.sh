#!/bin/bash
# Side-by-side movie: 4ZQK natural (left) and one design (right), PD-L1 stationary and
# the SAME camera in both -- both trajectories were put in one coordinate frame by
# align_movie.py and rendered from one VMD session with the view matrices copied
# across (render_movie2.tcl).  Panels stacked by ffmpeg hstack, labels by drawtext.
#
# Generalised over design (spread11 | c8_rep10) and representation (ribbon | surface).
# The spread11 ribbon movie already on disk as md_sidebyside.{mp4,gif} was made by
# make_movie.sh and is NOT rewritten by this script.
#
# usage: make_movie2.sh <spread11|c8_rep10> <ribbon|surface> [nframes]
set -euo pipefail
P5=${PROJECT_ROOT}
F=${SCRATCH}/md/frames
OUT=$P5/work/md/analysis/movie
DESIGN=$1 ; MODE=$2 ; NFR=${3:-251}
mkdir -p "$OUT"
source /etc/profile.d/modules.sh
module load ffmpeg/6.0
FONT=$P5/RFD4-Proteina/.venv/lib/python3.12/site-packages/matplotlib/mpl-data/fonts/ttf/DejaVuSans.ttf
FONTB=$P5/RFD4-Proteina/.venv/lib/python3.12/site-packages/matplotlib/mpl-data/fonts/ttf/DejaVuSans-Bold.ttf
[ -f "$FONTB" ] || FONTB=$FONT
D="drawtext=fontfile=$FONTB"
d="drawtext=fontfile=$FONT"

case "$DESIGN" in
  spread11) RP=des  ; LEN=68  ; REP=1 ;;
  c8_rep10) RP=des2 ; LEN=101 ; REP=3 ;;
  *) echo "unknown design $DESIGN" >&2 ; exit 1 ;;
esac
LP=nat
if [ "$MODE" = surface ]; then
  LP=natS ; RP=${RP}S
  SUBL="PD-L1 grey, its 22 PD-1 contact residues red, PD-1 blue (114 aa)"
  SUBR="PD-L1 grey, its 22 PD-1 contact residues red, binder orange ($LEN aa)"
  SUBSIZE=19
  SCENE="QuickSurf surfaces, binder semi-transparent"
else
  SUBL="PD-L1 (grey) + PD-1 (blue), 114 aa"
  SUBR="PD-L1 (grey) + binder (orange), $LEN aa"
  SUBSIZE=22
  SCENE="NewCartoon ribbons"
fi
BASE=md_sidebyside_${DESIGN}_${MODE}
FOOT="$SCENE   |   PD-L1 held stationary, same camera in both panels   |   50 ns, replicate $REP   |   no affinity is implied"

# 5 rendered frames = 1 ns (frames are 200 ps apart); 25 fps -> 5 ns of simulation per
# second of video, 10 s in total.  Identical to the first movie.
ffmpeg -y -loglevel error \
  -framerate 25 -start_number 0 -i "$F/${LP}_%04d.tga" \
  -framerate 25 -start_number 0 -i "$F/${RP}_%04d.tga" \
  -filter_complex "\
[0:v]${D}:text='4ZQK natural complex':x=(w-text_w)/2:y=26:fontsize=34:fontcolor=0x191919,\
${d}:text='${SUBL}':x=(w-text_w)/2:y=70:fontsize=${SUBSIZE}:fontcolor=0x666666[n];\
[1:v]${D}:text='design ${DESIGN}':x=(w-text_w)/2:y=26:fontsize=34:fontcolor=0x191919,\
${d}:text='${SUBR}':x=(w-text_w)/2:y=70:fontsize=${SUBSIZE}:fontcolor=0x666666[e];\
[n][e]hstack=inputs=2[s];\
[s]drawbox=x=(iw/2)-1:y=0:w=2:h=ih:color=0xd9d9d9@1:t=fill,\
${d}:text='%{eif\:n/5\:d} ns of simulation':x=(w-text_w)/2:y=h-96:fontsize=30:fontcolor=0x191919,\
${d}:text='${FOOT}':x=(w-text_w)/2:y=h-52:fontsize=18:fontcolor=0x666666[v]" \
  -map "[v]" -frames:v $NFR -c:v mpeg4 -q:v 5 -pix_fmt yuv420p "$OUT/$BASE.mp4"

# a GIF as well: this ffmpeg build has NO libx264, so the mp4 above is MPEG-4 part 2,
# which some slide software will not open.  The GIF always opens.
ffmpeg -y -loglevel error -i "$OUT/$BASE.mp4" \
  -filter_complex "[0:v]fps=12,scale=1100:-1:flags=lanczos,split[a][b];\
[a]palettegen=max_colors=160[p];[b][p]paletteuse=dither=bayer:bayer_scale=3" \
  "$OUT/$BASE.gif"

ffmpeg -y -loglevel error -i "$OUT/$BASE.mp4" -frames:v 1 "$OUT/${BASE}_frame0.png"
stat -c "%s  %n" "$OUT/$BASE.mp4" "$OUT/$BASE.gif" "$OUT/${BASE}_frame0.png"
