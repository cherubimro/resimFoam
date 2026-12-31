#!/bin/bash
#
# Copyright (C) 2026 Alin-Adrian Anton <alin.anton@upt.ro>
# Part of resimFoam (GPLv3, see COPYING), built on OpenFOAM.
#
#------------------------------------------------------------------------------
# System tests of four parts of v1.2 that no testcase uses, on the stores and
# windows of the square-cylinder testcases.  Each check is a property:
#
#   resimWindowPhi     every window face found in the source, no orientation
#                      disagreement, the mapped flux has the source's
#                      continuity on the same cells; the window replays from it
#   resimOuterMap      (a mode-2 store extracted with extractOuterFlux true)
#                      every outer face mapped by position, no store face used
#                      twice; the replay with the map (pimpleFoamPrecise) puts
#                      the store's outer flux on those faces exactly
#   resimInletOutlet   (resimInit -inletOutletBC on the mode-3 rim store) after
#                      the replay every inflow face carries the store's table,
#                      every outflow face its cell's value
#   resimUpwindValue   (k / omega in the source's upwind cell; here nut, from
#                      the neighbour tables of the internal-face store) the
#                      same split, by valueFraction 0 / 1, which follows phi
#
# The replays are written in ASCII with 17 digits (the checks compare to 1e-9;
# 6 digits gave 5e-7).  Run the testcases first, each in its own directory; the mode-2 one with the
# outer flux extracted:
#   sed -i 's/^\( *\)extractGhostCells true;/&\n\1extractOuterFlux true;/' \
#       tutorials/squareCylinderFace/windows/controlDict.Alltest      (a copy of the tree)
#   ( cd .../mode2-band  && COARSE=1 ./Allrun )
#   ( cd .../mode3-shell && COARSE=1 ./Allrun )                      (rule c)
#   ( cd <a copy of mode3-shell> && COARSE=1 M3RULE=internal ./Allrun )
#   M2=... M3C=... M3I=... bash tests/validate-window-tools.sh
# A part whose testcase is missing is skipped.  OpenFOAM sourced, resimFoam on
# PATH, python3 with numpy.  WORK: scratch (default $TMPDIR).
#------------------------------------------------------------------------------
set -u

REPO=$(cd "$(dirname "$0")/.." && pwd)
RT=$REPO/tutorials/squareCylinderFace/testcases
M2=${M2:-$RT/mode2-band}
M3C=${M3C:-$RT/mode3-shell}
M3I=${M3I:-}
WORK=${WORK:-${TMPDIR:-/tmp}/resim-window-tools-$$}
WC="python3 -I $REPO/tests/window-check.py"
CC="python3 -I $REPO/tests/codec-check.py"

pass=0; fail=0; skip=0
ok(){ echo "  PASS: $1"; pass=$((pass+1)); }
no(){ echo "  FAIL: $1"; fail=$((fail+1)); }
sk(){ echo "  SKIP: $1"; skip=$((skip+1)); }
gate(){ if eval "$1"; then ok "$2"; else no "$2"; fi; }
run(){ local log=$1; shift; "$@" > "$log" 2>&1; }
cdict(){ awk -v k="$2" '$1 == k {gsub(";", "", $2); print $2; exit}' "$1/system/controlDict"; }
# fresh(<case> <copy>): a copy of a replayed window at its start (later times and probes removed), written in ASCII
fresh(){ rm -rf "$2"; cp -a "$1" "$2"; local T0 d; T0=$(cdict "$2" startTime)
  for d in $(ls "$2" | grep -E '^[0-9]'); do [ "$d" = "$T0" ] || rm -rf "$2/$d"; done
  rm -rf "$2/postProcessing" "$2"/log.replay "$2"/processor*
  foamDictionary "$2/system/controlDict" -entry writeFormat -set ascii > /dev/null 2>&1
  foamDictionary "$2/system/controlDict" -entry writeCompression -set off > /dev/null 2>&1
  foamDictionary "$2/system/controlDict" -entry writePrecision -set 17 > /dev/null 2>&1; }   # the face checks compare to 1e-9
lasttime(){ ls "$1" | grep -E '^[0-9]' | sort -g | tail -1; }
probes(){ echo "U $($CC probes $1/postProcessing/windowProbes/*/U $2/postProcessing/windowProbes/*/U 3 0 | sed 's/.*= //'), p $($CC probes $1/postProcessing/windowProbes/*/p $2/postProcessing/windowProbes/*/p 1 0 | sed 's/.*= //')"; }

command -v resimWindowPhi > /dev/null 2>&1 || { echo "ERROR: resimWindowPhi not on PATH" >&2; exit 2; }
python3 -c 'import numpy' 2> /dev/null || { echo "ERROR: python3 with numpy needed" >&2; exit 2; }
mkdir -p "$WORK" || exit 2
echo "validate-window-tools: work directory $WORK"

S2=$M2/resimulation/subset
#------------------------------------------------------------------------------
echo "### resimWindowPhi: the source's face flux on a mode-2 window"
if [ -f $S2/constant/boundaryData/ghostCells/sourceCellMap ] && [ -f $S2/log.replay ]
then
    C=$WORK/wphi; fresh $S2 $C; T0=$(cdict $C startTime)
    (cd $C && run log.wphi resimWindowPhi -sourceCase $M2/extraction/source -wallBCs "(U p nut)"); rc=$?
    m=$(grep -a 'internal faces .* matched' $C/log.wphi | sed 's/resimWindowPhi: //')
    gate "[ $rc = 0 ] && [ -f $C/$T0/phi ] && echo '$m' | grep -q ' 0 missed; boundary faces .* 0 missed; orientation disagreements 0'" "every window face found in the source at $T0 ($m)"
    line=$(grep -a 'sum phi| per window cell' $C/log.wphi)
    mx=$(echo "$line" | sed 's/.*cell max \([^ ]*\) .*/\1/'); ms=$(echo "$line" | sed 's/.*same cells max //')
    gate "awk -v a=$mx -v b=$ms 'BEGIN{d = a - b; if (d < 0) d = -d; exit !(a == a && d <= 1e-6*b + 1e-15)}'" "continuity of the mapped flux = the source's on the same cells (max |sum phi| $mx, source $ms)"
    echo "    -wallBCs (U p nut): $(grep -a -- '-wallBCs' $C/log.wphi | sed 's/resimWindowPhi -wallBCs: //' | tr '\n' ';' | cut -c1-200)"
    (cd $C && run log.replay pimpleFoamPrecise); rc=$?
    gate "[ $rc = 0 ] && grep -q '^End' $C/log.replay" "the window replays from the source's flux (End); probes against the plain replay: $(probes $C $S2)"
else sk "resimWindowPhi: no mode-2 window under $S2 (run mode2-band first)"; fi

#------------------------------------------------------------------------------
echo "### resimOuterMap: the outer faces of the band onto the store's outer-face list"
if [ -f $S2/constant/boundaryData/ghostCells/outerSf ] && [ -f $S2/log.replay ]
then
    C=$WORK/omap; fresh $S2 $C
    (cd $C && run log.omap resimOuterMap); rc=$?
    nF=$(grep -a 'patch oldInternalFaces' $C/log.omap | sed 's/.*oldInternalFaces \([0-9]*\) faces.*/\1/')
    gate "[ $rc = 0 ] && grep -aq '^resimOuterMap: $nF of $nF outer faces matched by position' $C/log.omap" "$(grep -a 'matched by position' $C/log.omap | sed 's/resimOuterMap: //' | cut -c1-160)"
    MAP=$C/constant/boundaryData/ghostOuterMap
    r=$($WC mapcheck $MAP ${nF:-0} 2>&1); rc=$?
    gate "[ $rc = 0 ]" "the map: every face mapped, no store face twice ($r)"
    (cd $C && run log.replay pimpleFoamPrecise); rc=$?
    gate "[ $rc = 0 ] && grep -q '^End' $C/log.replay && grep -aq 'resimOuterFlux: the source flux' $C/log.replay" "replay with the map: the outer flux imposed ($(grep -a -m1 'resimOuterFlux: the source flux' $C/log.replay | cut -c1-110)), End; probes against the plain replay: $(probes $C $S2)"
    ET=$(lasttime $C)
    r=$($WC outerflux $C $ET $MAP $C/constant/boundaryData/ghostCells/$ET/outerPhi 2>&1); rc=$?
    gate "[ $rc = 0 ]" "at $ET the flux on the outer faces is the store's outer flux ($r)"
else sk "resimOuterMap: no store with extractOuterFlux under $S2 (extract the mode-2 testcase with extractOuterFlux true)"; fi

#------------------------------------------------------------------------------
echo "### resimInletOutlet: resimInit -inletOutletBC on the mode-3 rim store"
if [ -d $M3C/extraction/store/constant/boundaryData/oldInternalFaces ] && [ -f $M3C/resimulation/subset/log.replay ]
then
    C=$M3C/resimulation/io; rm -rf $C
    (   set +eu; cd $M3C; source ../common/testcase-functions.sh > /dev/null
        cp -a extraction/store resimulation/io
        alias_source_times extraction/source 0.02 > /dev/null || true
        (cd resimulation/io && run_logged log.resimInit resimInit -sourceCase ../../extraction/source -initialFields "(U p nut)" -overwrite -inletOutletBC)
        fix_subset_start_face resimulation/io extraction/source > /dev/null
        add_probes_functions resimulation/io/system/controlDict extraction/probes.dict > /dev/null
    ) > $WORK/log.io.build 2>&1; rc=$?
    T0=$(cdict $C startTime)
    gate "[ $rc = 0 ] && grep -aq 'resimInletOutlet' $C/$T0/U" "resimInit -inletOutletBC writes U = resimInletOutlet on the rim (p: $(foamDictionary $C/$T0/p -entry boundaryField.oldInternalFaces.type -value 2>/dev/null), nut: $(foamDictionary $C/$T0/nut -entry boundaryField.oldInternalFaces.type -value 2>/dev/null))"
    foamDictionary $C/system/controlDict -entry writeFormat -set ascii > /dev/null 2>&1; foamDictionary $C/system/controlDict -entry writeCompression -set off > /dev/null 2>&1
    foamDictionary $C/system/controlDict -entry writePrecision -set 17 > /dev/null 2>&1
    (cd $C && run log.replay pimpleFoam); rc=$?
    gate "[ $rc = 0 ] && grep -q '^End' $C/log.replay && grep -aq 'resimInletOutlet BC on patch' $C/log.replay" "the replay reaches End with the resimInletOutlet rim; probes against the rule-c replay: $(probes $C $M3C/resimulation/subset)"
    ET=$(lasttime $C)
    r=$($WC facecheck $C $ET U 3 $C/constant/boundaryData/oldInternalFaces/$ET/U phi 2>&1); rc=$?
    gate "[ $rc = 0 ]" "at $ET: $r"
else sk "resimInletOutlet: no mode-3 rule-c testcase under $M3C"; fi

#------------------------------------------------------------------------------
echo "### resimUpwindValue: the source's upwind cell on the rim (nut from the neighbour tables)"
S3I=${M3I:+$M3I/resimulation/subset}
if [ -n "$S3I" ] && [ -f $S3I/constant/boundaryData/oldInternalFaces/nbrDistance ] && [ -f $S3I/log.replay ]
then
    C=$WORK/upw; fresh $S3I $C; T0=$(cdict $C startTime)
    P=$C/constant/boundaryData/oldInternalFaces; G=$C/constant/boundaryData/ghostCells; mkdir -p $G
    n=0; for d in $(ls $P | grep -E '^[0-9]'); do [ -f $P/$d/nbrnut ] && { mkdir -p $G/$d; cp $P/$d/nbrnut $G/$d/nut; n=$((n+1)); }; done
    nF=$($WC nfaces $C)
    { echo "$nF"; echo "("; seq 0 $((nF - 1)); echo ")"; } > $P/upwindCell
    foamDictionary $C/$T0/nut -entry boundaryField.oldInternalFaces -set "{ type resimUpwindValue; dataDir \"constant/boundaryData\"; fieldTableName nut; mapFile upwindCell; allowTimeInterpolation true; timeInterpolationScheme cubic; phi phi; refValue uniform 0; refGradient uniform 0; valueFraction uniform 0; value uniform 0; }" > $WORK/log.upw.set 2>&1
    gate "[ $n -gt 2 ] && grep -aq resimUpwindValue $C/$T0/nut" "the band table of the upwind cell: $n frames of nut (the source's neighbour cell, nbrnut), the map of $nF faces; nut on the rim = resimUpwindValue"
    (cd $C && run log.replay pimpleFoamPrecise); rc=$?
    gate "[ $rc = 0 ] && grep -q '^End' $C/log.replay" "the replay reaches End; probes against the plain replay: $(probes $C $S3I)"
    ET=$(lasttime $C)
    r=$($WC facecheck $C $ET nut 1 $G/$ET/nut vf 2>&1); rc=$?
    gate "[ $rc = 0 ]" "at $ET: $r"
else sk "resimUpwindValue: no internal-face store (set M3I to a mode3-shell run with M3RULE=internal)"; fi

echo "WINDOWTOOLS: $pass passed, $fail failed, $skip skipped"
[ $fail = 0 ]
