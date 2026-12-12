# Side-by-side movie frames.  Both trajectories are in ONE coordinate frame (see
# align_movie.py), both are loaded into ONE VMD session, and the camera matrices are
# copied from one molecule to the other, so the two panels are the same camera by
# construction rather than by matching numbers by hand.
# Selections are by ATOM INDEX RANGE from index_meta.json, never by chain letter:
# the binder is the FIRST molecule in spread11 and the SECOND in 4zqk.
set SCR ${SCRATCH}/md
set OUT $SCR/frames
file mkdir $OUT
set ROTX [lindex $argv 0]
set ROTY [lindex $argv 1]
set SCALE [lindex $argv 2]
set NFR [lindex $argv 3]          ;# 0 = all frames, else render only frame 0

display resize 900 900
display projection Orthographic
display depthcue off
display ambientocclusion on
display shadows on
axes location Off
color Display Background white
color change rgb 23 0.145 0.490 0.878   ;# plot blue  #257de0 -> unused id 23
color change rgb 24 0.957 0.447 0.188   ;# plot orange #f47230
color change rgb 25 0.72 0.72 0.75      ;# target silver-grey

# ---- molecule 0 : 4ZQK natural, target idx 0-1851, binder idx 1852-3609
mol new $SCR/movie_4zqk.pdb type pdb waitfor all
mol delrep 0 0
mol representation NewCartoon 0.30 12 4.1
mol color ColorID 25
mol selection "index 0 to 1851"
mol material AOChalky
mol addrep 0
mol representation NewCartoon 0.32 12 4.1
mol color ColorID 23
mol selection "index 1852 to 3609"
mol material AOChalky
mol addrep 0

# ---- molecule 1 : spread11 design, binder idx 0-1052, target idx 1053-2904
mol new $SCR/movie_spread11_aligned.pdb type pdb waitfor all
mol delrep 0 1
mol representation NewCartoon 0.30 12 4.1
mol color ColorID 25
mol selection "index 1053 to 2904"
mol material AOChalky
mol addrep 1
mol representation NewCartoon 0.32 12 4.1
mol color ColorID 24
mol selection "index 0 to 1052"
mol material AOChalky
mol addrep 1

# ---- one camera for both
display resetview
rotate x by $ROTX
rotate y by $ROTY
scale by $SCALE
translate by [lindex $argv 4] [lindex $argv 5] 0
set V [molinfo 0 get {center_matrix rotate_matrix scale_matrix global_matrix}]
molinfo 0 set {center_matrix rotate_matrix scale_matrix global_matrix} $V
molinfo 1 set {center_matrix rotate_matrix scale_matrix global_matrix} $V

set n [molinfo 0 get numframes]
puts "FRAMES $n"
if {$NFR == 0} { set last [expr {$n - 1}] } else { set last 0 }
for {set f 0} {$f <= $last} {incr f} {
    animate goto $f
    mol top 0
    mol showrep 0 0 1; mol showrep 0 1 1
    mol showrep 1 0 0; mol showrep 1 1 0
    render TachyonInternal [format "$OUT/nat_%04d.tga" $f]
    mol showrep 0 0 0; mol showrep 0 1 0
    mol showrep 1 0 1; mol showrep 1 1 1
    render TachyonInternal [format "$OUT/des_%04d.tga" $f]
}
puts "RENDER_DONE"
quit
