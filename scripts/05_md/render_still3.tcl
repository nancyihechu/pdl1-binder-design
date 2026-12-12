# One still of design 3 (pdl1_71_95_spread_124_job0) in EXACTLY the scene the surface
# movie panels use.
#
# Camera: built the way render_movie2.tcl builds it and nowhere else -- molecules 0
# (4ZQK) and 1 (spread11) are loaded, `display resetview` is called, then the same
# ROTX/ROTY/SCALE/TX/TY constants.  Design 3 is loaded AFTERWARDS as molecule 2 and is
# handed those matrices, so it cannot perturb the view, exactly as c8_rep10 was.
#
# Colours, materials and QuickSurf parameters are copied from render_movie2.tcl
# unchanged.  The 22 epitope residues are read from the file epitope_sel.py wrote out of
# work/blocking/blocking_worker.py -- not re-derived, not retyped -- and the OUT
# numbering (auth - 17) is used for design 3, whose target is numbered 1-115.
#
# argv: WxH  outfile  [also_render_spread11_to]
# The canvas may be WIDER than the movie's 900x900 panels.  Design 3's binder is 87
# residues against spread11's 68 and reaches further right, so at 900x900 it is CLIPPED
# (141 pixels of surface on the right border, measured).  In VMD's orthographic
# projection `scale` maps to the VERTICAL extent, so widening the canvas keeps the
# molecule's size and vertical placement identical and simply shows more field of view
# sideways -- the same camera, uncropped.  Verified below by re-rendering the spread11
# panel at both sizes and comparing its vertical bbox and centroid.
set SCR ${SCRATCH}/md
set P5  /path/to/PROJECT5
set ROTX 0 ; set ROTY 0 ; set SCALE 1.40 ; set TX -0.07 ; set TY 0.10
set WH   [split [lindex $argv 0] x]
set PXW  [lindex $WH 0]
set PXH  [lindex $WH 1]
set OUTF [lindex $argv 1]
set CHKF [lindex $argv 2]

set fh [open $P5/work/md/analysis/ndx/epitope_resids.txt r]
set lines {}
foreach L [split [read $fh] "\n"] { if {[string length $L] && [string index $L 0] ne "#"} { lappend lines $L } }
close $fh
set EPI_AUTH [lindex $lines 0]
set EPI_OUT  [lindex $lines 1]
if {[llength $EPI_AUTH] != 22 || [llength $EPI_OUT] != 22} { puts "FATAL: epitope list is not 22 long" ; quit }

set fh [open $SCR/design3_ranges.txt r]
set RG [read $fh] ; close $fh
set T0 [lindex $RG 0] ; set T1 [lindex $RG 1] ; set B0 [lindex $RG 2] ; set B1 [lindex $RG 3]

display resize $PXW $PXH
display projection Orthographic
display depthcue off
display ambientocclusion on
display shadows on
axes location Off
color Display Background white
color change rgb 23 0.145 0.490 0.878   ;# #257de0  PD-1
color change rgb 24 0.957 0.447 0.188   ;# #f47230  designed binder
color change rgb 25 0.72  0.72  0.75    ;# neutral grey, PD-L1
color change rgb 26 0.698 0.110 0.149   ;# #b21c26  the 22 PD-1 contact residues

material add BinderClear
material change opacity      BinderClear 0.42
material change ambient      BinderClear 0.12
material change diffuse      BinderClear 0.88
material change specular     BinderClear 0.30
material change shininess    BinderClear 0.60
material change transmode    BinderClear 1
material change outline      BinderClear 0.0
material change outlinewidth BinderClear 0.0

set QS_T   "QuickSurf 1.00 0.70 0.80 3"
set QS_EPI "QuickSurf 1.09 0.70 0.80 3"
set QS_B   "QuickSurf 1.00 0.70 0.80 3"

proc build {m tsel bsel bcol epilist} {
    global QS_T QS_EPI QS_B
    mol delrep 0 $m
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

mol new $SCR/movie_4zqk.pdb type pdb waitfor all              ;# mol 0
mol new $SCR/movie_spread11_aligned.pdb type pdb waitfor all  ;# mol 1
display resetview
rotate x by $ROTX
rotate y by $ROTY
scale by $SCALE
translate by $TX $TY 0
set V [molinfo 0 get {center_matrix rotate_matrix scale_matrix global_matrix}]
mol new $SCR/still_design3_aligned.pdb type pdb waitfor all   ;# mol 2
foreach m {0 1 2} { molinfo $m set {center_matrix rotate_matrix scale_matrix global_matrix} $V }

build 0 "index 0 to 1851"    "index 1852 to 3609" 23 $EPI_AUTH
build 1 "index 1053 to 2904" "index 0 to 1052"    24 $EPI_OUT
build 2 "index $T0 to $T1"   "index $B0 to $B1"   24 $EPI_OUT

foreach m {0 1 2} { for {set r 0} {$r < 3} {incr r} { mol showrep $m $r 0 } }
animate goto 0

for {set r 0} {$r < 3} {incr r} { mol showrep 2 $r 1 }
mol top 2
render TachyonInternal $OUTF
for {set r 0} {$r < 3} {incr r} { mol showrep 2 $r 0 }
puts "RENDERED $OUTF"

if {[string length $CHKF]} {
    for {set r 0} {$r < 3} {incr r} { mol showrep 1 $r 1 }
    mol top 1
    render TachyonInternal $CHKF
    puts "RENDERED $CHKF  (spread11 control, must match the surface movie's right panel)"
}
quit
