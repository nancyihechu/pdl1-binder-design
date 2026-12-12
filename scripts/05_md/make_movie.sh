#!/bin/bash
# Side-by-side movie: 4ZQK natural (left) and the best design (right), PD-L1 stationary
# and the SAME camera in both -- both trajectories were put in one coordinate frame by
# align_movie.py and rendered from one VMD session with the view matrices copied across.
# Panels are stacked horizontally by ffmpeg's hstack; labels by drawtext.
set -euo pipefail
P5=${PROJECT_ROOT}
F=${SCRATCH}/md/frames
OUT=$P5/work/md/analysis/movie
NFR=${1:-251}
mkdir -p "$OUT"
source /etc/profile.d/modules.sh
module load ffmpeg/6.0
FONT=$P5/RFD4-Proteina/.venv/lib/python3.12/site-packages/matplotlib/mpl-data/fonts/ttf/DejaVuSans.ttf
FONTB=$P5/RFD4-Proteina/.venv/lib/python3.12/site-packages/matplotlib/mpl-data/fonts/ttf/DejaVuSans-Bold.ttf
[ -f "$FONTB" ] || FONTB=$FONT
D="drawtext=fontfile=$FONTB"
d="drawtext=fontfile=$FONT"

# 5 rendered frames = 1 ns (frames are 200 ps apart); 25 fps -> 5 ns of simulation per
# second of video, 10 s in total.
ffmpeg -y -loglevel error \
  -framerate 25 -start_number 0 -i "$F/nat_%04d.tga" \
  -framerate 25 -start_number 0 -i "$F/des_%04d.tga" \
  -filter_complex "\
[0:v]${D}:text='4ZQK natural complex':x=(w-text_w)/2:y=26:fontsize=34:fontcolor=0x191919,\
${d}:text='PD-L1 (grey) + PD-1 (blue), 114 aa':x=(w-text_w)/2:y=70:fontsize=22:fontcolor=0x666666[n];\
[1:v]${D}:text='design spread11':x=(w-text_w)/2:y=26:fontsize=34:fontcolor=0x191919,\
${d}:text='PD-L1 (grey) + binder (orange), 68 aa':x=(w-text_w)/2:y=70:fontsize=22:fontcolor=0x666666[e];\
[n][e]hstack=inputs=2[s];\
[s]drawbox=x=(iw/2)-1:y=0:w=2:h=ih:color=0xd9d9d9@1:t=fill,\
${d}:text='%{eif\:n/5\:d} ns of simulation':x=(w-text_w)/2:y=h-96:fontsize=30:fontcolor=0x191919,\
${d}:text='PD-L1 held stationary, same camera in both panels   |   50 ns, replicate 1   |   no affinity is implied':x=(w-text_w)/2:y=h-52:fontsize=20:fontcolor=0x666666[v]" \
  -map "[v]" -frames:v $NFR -c:v mpeg4 -q:v 5 -pix_fmt yuv420p "$OUT/md_sidebyside.mp4"

# a GIF as well: this ffmpeg build has NO libx264, so the mp4 above is MPEG-4 part 2,
# which some slide software will not open.  The GIF always opens.
ffmpeg -y -loglevel error -i "$OUT/md_sidebyside.mp4" \
  -filter_complex "[0:v]fps=12,scale=1100:-1:flags=lanczos,split[a][b];\
[a]palettegen=max_colors=160[p];[b][p]paletteuse=dither=bayer:bayer_scale=3" \
  "$OUT/md_sidebyside.gif"

# one still, for a slide that cannot carry video
ffmpeg -y -loglevel error -i "$OUT/md_sidebyside.mp4" -frames:v 1 "$OUT/md_sidebyside_frame0.png"
stat -c "%s  %n" "$OUT"/md_sidebyside.mp4 "$OUT"/md_sidebyside.gif "$OUT"/md_sidebyside_frame0.png
