#!/bin/bash
#
# Copyright (C) 2024-2026 Alin-Adrian Anton <alin.anton@upt.ro>
# Part of resimFoam (GPLv3, see COPYING), built on OpenFOAM.
#
#------------------------------------------------------------------------------
# Validate the solver-validated WINNER store-codec recipes (the configs the
# precision plots selected -- not a mantissa sweep):
#
#   mode-2 band : A12  (resimPotential -mant 12)  + p8  (resimQuantize p -mant 8)
#   mode-3 rim  : U6 + p3 (resimQuantize)  +  static gradU/gradp (resimStatic)
#
# Each tool is checked against a DETERMINISTIC property, not a golden file:
#   resimPotential  the A12 reconstruction keeps div(U) at machine zero
#                   (>> better than direct float32 flux rounding: the div lock)
#   resimQuantize   block-float is a true projection: lossy but idempotent
#   resimStatic     every frame becomes the single time-mean field
#
# Non-destructive: quantize/static run on scratch copies; potential uses the
# read-only -report path.  Requires an OpenFOAM env sourced and PETSC_DIR set,
# and the mode-2 / mode-3 testcase stores present (run those testcases first):
#   ( cd tutorials/squareCylinderFace/testcases/mode2-band && COARSE=1 ./Allrun )
#   ( cd tutorials/squareCylinderFace/testcases/mode3-shell && COARSE=1 ./Allrun )
#   sh tools/validate-recipes.sh
#------------------------------------------------------------------------------
set -u

REPO=$(cd "$(dirname "$0")/.." && pwd)
RT=${RT:-$REPO/tutorials/squareCylinderFace/testcases}
POTCASE=${POTCASE:-$RT/mode2-band/resimulation/subset}                                  # mesh + ghostCells zone + band store
BANDSTORE=${BANDSTORE:-$RT/mode2-band/extraction/store/constant/boundaryData/ghostCells} # p8
RIMSTORE=${RIMSTORE:-$RT/mode3-shell/extraction/store/constant/boundaryData/oldInternalFaces} # U6/p3/static
WORK=${TMPDIR:-/tmp}/resim-recipes-$$

command -v resimQuantize >/dev/null 2>&1 || { echo "ERROR: source an OpenFOAM env with resimFoam on PATH" >&2; exit 2; }

pass=0; fail=0
ok(){ echo "  PASS: $1"; pass=$((pass+1)); }
no(){ echo "  FAIL: $1"; fail=$((fail+1)); }
have(){ [ -e "$1" ] || { echo "  SKIP: missing $2 ($1) -- run its testcase first" >&2; return 1; }; }

mkcase(){ # $1 = source boundaryData/<patch> dir, $2 = patch -> prints scratch case dir
  local src="$1" patch="$2"
  local c="$WORK/$patch"
  rm -rf "$c"; mkdir -p "$c/system" "$c/constant/boundaryData/$patch"
  printf 'FoamFile{version 2.0;format ascii;class dictionary;object controlDict;}\nstartTime 0;stopAt endTime;endTime 1;deltaT 1;writeControl timeStep;writeInterval 1;\n' > "$c/system/controlDict"
  cp "$src/points" "$c/constant/boundaryData/$patch/" 2>/dev/null
  local d; for d in $(ls "$src" | grep -E '^[0-9]'); do cp -r "$src/$d" "$c/constant/boundaryData/$patch/"; done
  echo "$c"
}

echo "### mode-2 band -- A12 (resimPotential -mant 12): the divergence lock"
if have "$POTCASE/constant/polyMesh" "mode-2 subset case"; then
  rep=$( cd "$POTCASE" && resimPotential -zone ghostCells -frames all -mant 12 -report 2>&1 )
  adiv=$(echo "$rep" | awk '/A-b12/{print $2; exit}')
  pdiv=$(echo "$rep" | awk '/phi-f32/{print $2; exit}')
  echo "    A-b12 div/med|phi*| = ${adiv:-?}   phi-f32 div/med|phi*| = ${pdiv:-?}"
  awk "BEGIN{exit !(\"$adiv\"+0 < 1e-9)}" && ok "A12 divergence at machine zero (< 1e-9)" || no "A12 divergence"
  awk "BEGIN{exit !(\"$pdiv\"+0 > 1e-6)}" && ok "direct phi-f32 divergence >> A12 (the codec is load-bearing)" || no "phi-f32 not worse"
fi

echo "### mode-2 band -- p8 (resimQuantize p -ncomp 1 -mant 8): lossy + idempotent"
if have "$BANDSTORE" "mode-2 band store"; then
  c=$(mkcase "$BANDSTORE" ghostCells); f=$c/constant/boundaryData/ghostCells; d1=$(ls "$f"|grep -E '^[0-9]'|head -1); pf=$f/$d1/p
  o=$(md5sum "$pf"|cut -d' ' -f1)
  resimQuantize -case "$c" -patch ghostCells -field p -ncomp 1 -mant 8 >/dev/null 2>&1; a=$(md5sum "$pf"|cut -d' ' -f1)
  resimQuantize -case "$c" -patch ghostCells -field p -ncomp 1 -mant 8 >/dev/null 2>&1; b=$(md5sum "$pf"|cut -d' ' -f1)
  { [ "$o" != "$a" ] && [ "$a" = "$b" ]; } && ok "p8: lossy quantization applied, and idempotent (re-quantize byte-identical)" || no "p8"
fi

echo "### mode-3 rim -- U6 + p3 (resimQuantize): lossy + idempotent"
if have "$RIMSTORE" "mode-3 rim store"; then
  c=$(mkcase "$RIMSTORE" oldInternalFaces); base=$c/constant/boundaryData/oldInternalFaces; d1=$(ls "$base"|grep -E '^[0-9]'|head -1)
  for fm in "U 3 6" "p 1 3"; do set -- $fm; fld=$1 nc=$2 mt=$3; ff=$base/$d1/$fld
    o=$(md5sum "$ff"|cut -d' ' -f1)
    resimQuantize -case "$c" -patch oldInternalFaces -field $fld -ncomp $nc -mant $mt >/dev/null 2>&1; a=$(md5sum "$ff"|cut -d' ' -f1)
    resimQuantize -case "$c" -patch oldInternalFaces -field $fld -ncomp $nc -mant $mt >/dev/null 2>&1; b=$(md5sum "$ff"|cut -d' ' -f1)
    { [ "$o" != "$a" ] && [ "$a" = "$b" ]; } && ok "${fld}${mt}: lossy + idempotent" || no "${fld}${mt}"
  done

  echo "### mode-3 rim -- static gradU/gradp (resimStatic): frames become the time-mean"
  # resimStatic is deliberately NOT full-file idempotent (per-frame header, and
  # ~1 ULP FP re-accumulation of the mean); the winner property is that every
  # frame's DATA becomes the one time-mean, which a second pass confirms by
  # reporting exactly zero fluctuation.
  for fm in "gradU 3" "gradp 1"; do set -- $fm; fld=$1 nc=$2; ff=$base/$d1/$fld
    o=$(md5sum "$ff"|cut -d' ' -f1)
    f1=$(resimStatic -case "$c" -patch oldInternalFaces -field $fld -ncomp $nc 2>&1 | grep -oE 'fraction \(sampled\): [0-9.eE+-]+' | grep -oE '[0-9.eE+-]+$')
    a=$(md5sum "$ff"|cut -d' ' -f1)
    ref=""; ident=yes; for d in $(ls "$base"|grep -E '^[0-9]'); do h=$(tail -c +200 "$base/$d/$fld"|md5sum|cut -d' ' -f1); [ -z "$ref" ] && ref=$h; [ "$h" != "$ref" ] && ident=no; done
    f2=$(resimStatic -case "$c" -patch oldInternalFaces -field $fld -ncomp $nc 2>&1 | grep -oE 'fraction \(sampled\): [0-9.eE+-]+' | grep -oE '[0-9.eE+-]+$')
    echo "    $fld: run1 fluct=$f1  all-frames-equal-mean=$ident  post-static fluct=$f2"
    { [ "$o" != "$a" ] && [ "$ident" = yes ] && awk "BEGIN{exit !(\"$f2\"+0 == 0)}"; } && ok "static $fld: every frame replaced by the time-mean" || no "static $fld"
  done
fi

rm -rf "$WORK"
echo "### winner-recipe validation: $pass passed, $fail failed"
[ "$fail" -eq 0 ] && [ "$pass" -gt 0 ]
