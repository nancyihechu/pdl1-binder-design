# Side-by-side movie frames, generalised over THREE molecules and TWO representations.
#
# Camera: built exactly as render_movie.tcl built it -- molecules 0 (4ZQK) and 1
# (spread11) are loaded, `display resetview` is called, then the same rotate/scale/
# translate -- so the camera is bit-for-bit the one the ribbon movie already on disk
# used.  c8_rep10 is loaded AFTERWARDS and is handed the same matrices, so it cannot
# perturb the camera and every panel of every movie shares one view.
#
# Selections are by ATOM INDEX RANGE from index_meta.json, never by chain letter: the
# binder is the FIRST molecule in spread11 and c8_rep10 and the SECOND in 4zqk.
#
# The 22 epitope residues are passed in on the command line from
# work/blocking/blocking_worker.py's own EPITOPE_AUTH list; they are NOT re-derived
# here.  They arrive as two lists because the numbering is not the same: 4ZQK's target
# carries author numbering 18-132, the designs' targets carry output numbering 1-115
# (auth - 17), exactly the offset epitope_worker.py applies.
#
# argv: mode  mols  first  last
# The camera numbers are NOT arguments: they are the ones the ribbon movie already on
# disk was built with, frozen here so every movie is the same view.  (They cannot be
# passed on the command line anyway -- VMD's own option parser eats a leading '-', and
# the y translation is negative.)
set SCR ${SCRATCH}/md
set P5  /path/to/PROJECT5
set OUT $SCR/frames
file mkdir $OUT
set ROTX 0 ; set ROTY 0 ; set SCALE 1.40 ; set TX -0.07 ; set TY 0.10
set MODE  [lindex $argv 0]          ;# ribbon | surface
set MOLS  [split [lindex $argv 1] ,];# which molecules to render
set FIRST [lindex $argv 2]
set LAST  [lindex $argv 3]          ;# -1 = to the end

# the 22 epitope residues, read from the file epitope_sel.py wrote out of
# work/blocking/blocking_worker.py -- not re-derived, and not retyped
set fh [open $P5/work/md/analysis/ndx/epitope_resids.txt r]
set lines {}
foreach L [split [read $fh] "\n"] { if {[string length $L] && [string index $L 0] ne "#"} { lappend lines $L } }
close $fh
set EPI_AUTH [lindex $lines 0]
set EPI_OUT  [lindex $lines 1]
if {[llength $EPI_AUTH] != 22 || [llength $EPI_OUT] != 22} { puts "FATAL: epitope list is not 22 long" ; quit }

display resize 900 900
display projection Orthographic
display depthcue off
display ambientocclusion on
display shadows on
axes location Off
color Display Background white
color change rgb 23 0.145 0.490 0.878   ;# plot blue   #257de0  PD-1
color change rgb 24 0.957 0.447 0.188   ;# plot orange #f47230  designed binder
color change rgb 25 0.72  0.72  0.75    ;# neutral grey, PD-L1
color change rgb 26 0.698 0.110 0.149   ;# warm red    #b21c26  the 22 PD-1 contact residues

# semi-transparent material for the binder surface.  transmode 1 is angle-modulated
# transparency, which keeps the silhouette of a surface readable where a flat alpha
# would wash it out.
material add BinderClear
material change opacity      BinderClear 0.42
material change ambient      BinderClear 0.12
material change diffuse      BinderClear 0.88
material change specular     BinderClear 0.30
material change shininess    BinderClear 0.60
material change transmode    BinderClear 1
material change outline      BinderClear 0.0
material change outlinewidth BinderClear 0.0

# QuickSurf, not MSMS: MSMS re-triangulates the whole molecular surface every frame and
# would not finish 753 frames in any reasonable time.  The epitope patch is drawn at a
# slightly larger radius scale than the PD-L1 surface it sits on so that it protrudes
# instead of z-fighting with it.
set QS_T   "QuickSurf 1.00 0.70 0.80 3"
set QS_EPI "QuickSurf 1.09 0.70 0.80 3"
set QS_B   "QuickSurf 1.00 0.70 0.80 3"

proc build {m tsel bsel bcol epilist} {
    global MODE QS_T QS_EPI QS_B
    mol delrep 0 $m
    if {$MODE == "ribbon"} {
        mol representation NewCartoon 0.30 12 4.1
        mol color ColorID 25 ; mol selection $tsel ; mol material AOChalky ; mol addrep $m
        mol representation NewCartoon 0.32 12 4.1
        mol color ColorID $bcol ; mol selection $bsel ; mol material AOChalky ; mol addrep $m
    } else {
        set esel "($tsel) and resid $epilist"
        set s [atomselect $m $esel]
        set nres [llength [lsort -unique [$s get residue]]]
        puts "EPITOPE_CHECK mol $m : [$s num] atoms in $nres residues"
        if {$nres != 22} { puts "FATAL: expected 22 epitope residues, got $nres" ; quit }
        $s delete
        mol representation $QS_T
        mol color ColorID 25 ; mol selection $tsel ; mol material AOChalky ; mol addrep $m
        mol representation $QS_EPI
        mol color ColorID 26 ; mol selection $esel ; mol material AOChalky ; mol addrep $m
        mol representation $QS_B
        mol color ColorID $bcol ; mol selection $bsel ; mol material BinderClear ; mol addrep $m
    }
}

mol new $SCR/movie_4zqk.pdb type pdb waitfor all              ;# mol 0
mol new $SCR/movie_spread11_aligned.pdb type pdb waitfor all  ;# mol 1
display resetview
rotate x by $ROTX
rotate y by $ROTY
scale by $SCALE
translate by $TX $TY 0
set V [molinfo 0 get {center_matrix rotate_matrix scale_matrix global_matrix}]
mol new $SCR/movie_c8_rep10_aligned.pdb type pdb waitfor all  ;# mol 2
foreach m {0 1 2} { molinfo $m set {center_matrix rotate_matrix scale_matrix global_matrix} $V }

build 0 "index 0 to 1851"    "index 1852 to 3609" 23 $EPI_AUTH
build 1 "index 1053 to 2904" "index 0 to 1052"    24 $EPI_OUT
build 2 "index 1582 to 3433" "index 0 to 1581"    24 $EPI_OUT

set PREFIX(0) nat ; set PREFIX(1) des ; set PREFIX(2) des2
if {$MODE == "surface"} { foreach m {0 1 2} { set PREFIX($m) "$PREFIX($m)S" } }
set NREP(0) 2 ; set NREP(1) 2 ; set NREP(2) 2
if {$MODE == "surface"} { foreach m {0 1 2} { set NREP($m) 3 } }

set n [molinfo 0 get numframes]
if {$LAST < 0} { set LAST [expr {$n - 1}] }
puts "FRAMES $n  rendering $FIRST..$LAST  mode $MODE  mols $MOLS"
foreach m {0 1 2} { for {set r 0} {$r < $NREP($m)} {incr r} { mol showrep $m $r 0 } }
for {set f $FIRST} {$f <= $LAST} {incr f} {
    animate goto $f
    foreach m $MOLS {
        for {set r 0} {$r < $NREP($m)} {incr r} { mol showrep $m $r 1 }
        mol top $m
        render TachyonInternal [format "$OUT/$PREFIX($m)_%04d.tga" $f]
        for {set r 0} {$r < $NREP($m)} {incr r} { mol showrep $m $r 0 }
    }
}
puts "RENDER_DONE"
quit
