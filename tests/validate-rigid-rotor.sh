#!/bin/bash
#
# Copyright (C) 2026 Alin-Adrian Anton <alin.anton@upt.ro>
# Part of resimFoam (GPLv3, see COPYING), built on OpenFOAM.
#
#------------------------------------------------------------------------------
# System tests of the two opt-in libraries, libresimRigidRotor and
# libresimFastBC, on the 2D rotor / guide-vane mixer of
# tests/multiMotionWindow (3072 cells: a solidBody rotor zone behind an
# AMI, a displacementLaplacian zone with the inverseDistance diffusivity, which
# computes a wall distance at every mesh update; movingWallVelocity walls).
# Every variant runs against the same case with the stock classes, 20 steps,
# fields written in ASCII with 17 digits, and is compared field by field:
#
#   meshWaveFast (serial; 4 ranks)   verify: 0 cells differ from the stock wave
#                                    at every update; U, p, the points equal to
#                                    the bit; verifyStock and debugDetectSkips
#   movingWallVelocityFast (Euler; backward)   U, p, points equal to the bit
#   multiMotionRigidRotorFvMesh      (frozen guide-vane entry, rigid geometry of
#                                    the rotor with cacheMovedFaces) the points
#                                    equal to the bit; the geometry check
#                                    against a full recomputation at round-off;
#                                    the frozen entry would not move; U and p
#                                    at the level of the solver tolerances
#
#   bash tests/validate-rigid-rotor.sh      (OpenFOAM sourced, both libraries
#                                            built, python3 with numpy, mpirun)
# Environment: WORK (scratch, default $TMPDIR), NP (ranks, default 4).
#------------------------------------------------------------------------------
set -u

REPO=$(cd "$(dirname "$0")/.." && pwd)
SRC=$REPO/tutorials/examples/common/mixer2D
WORK=${WORK:-${TMPDIR:-/tmp}/resim-rigid-rotor-$$}
NP=${NP:-4}
WC="python3 -I $REPO/tests/window-check.py"
FIELDS="U p polyMesh/points"

pass=0; fail=0
ok(){ echo "  PASS: $1"; pass=$((pass+1)); }
no(){ echo "  FAIL: $1"; fail=$((fail+1)); }
gate(){ if eval "$1"; then ok "$2"; else no "$2"; fi; }
lt(){ awk -v a="$1" -v b="$2" 'BEGIN{exit !(a == a && a+0 < b+0)}'; }
fd(){ foamDictionary "$1" -entry "$2" -set "$3" > /dev/null 2>&1 || { echo "foamDictionary $1 $2 failed" >&2; return 1; }; }

for l in libresimRigidRotor libresimFastBC; do
    [ -e "$FOAM_USER_LIBBIN/$l.so" ] || [ -e "$FOAM_LIBBIN/$l.so" ] || { echo "ERROR: $l.so not built (neither in $FOAM_USER_LIBBIN nor in $FOAM_LIBBIN)" >&2; exit 2; }
done
python3 -c 'import numpy' 2> /dev/null || { echo "ERROR: python3 with numpy needed" >&2; exit 2; }
mkdir -p "$WORK" || exit 2
echo "validate-rigid-rotor: work directory $WORK"

# the base case: the mixer mesh, the multi-motion layout, 20 steps, written every 5 in ASCII (17 digits), both libraries loaded
B=$WORK/base; rm -rf $B; cp -r $SRC $B
(   cd $B || exit 1
    rm -rf 0 [1-9]* 0.[0-9]* log.*
    m4 system/blockMeshDict.m4 > system/blockMeshDict
    echo "// no function objects" > system/extract.dict
    blockMesh > log.blockMesh 2>&1 && topoSet > log.topoSet 2>&1 || exit 1
    cp -r 0.orig 0; cp constant/dynamicMeshDict.multi constant/dynamicMeshDict
    fd system/controlDict endTime 0.02 && fd system/controlDict writeInterval 5 && fd system/controlDict writePrecision 17 \
      && fd system/controlDict libs '("libresimRigidRotor.so" "libresimFastBC.so")'
) || { echo "ERROR: the base case could not be built (see $B/log.*)" >&2; exit 2; }

variant(){ rm -rf "$WORK/$1"; cp -r $B "$WORK/$1"; echo "$WORK/$1"; }
serial(){ (cd "$1" && pimpleFoam > log.pimpleFoam 2>&1) && grep -q '^End' "$1/log.pimpleFoam"; }
parallel(){
    printf 'FoamFile{version 2.0;format ascii;class dictionary;object decomposeParDict;}\nnumberOfSubdomains %s;\nmethod simple;\ncoeffs { n (2 %s 1); }\n' \
        "$NP" "$((NP/2))" > "$1/system/decomposeParDict"
    (cd "$1" && decomposePar -force > log.decomposePar 2>&1 && mpirun --oversubscribe -np "$NP" pimpleFoam -parallel > log.pimpleFoam 2>&1 \
        && reconstructPar > log.reconstructPar 2>&1) && grep -q '^End' "$1/log.pimpleFoam"; }
fast_wave(){ fd "$1/system/fvSchemes" patchDist "{ method meshWaveFast; verify true; report true; $2 }"; }
fast_bc(){ sed -i 's/type  *movingWallVelocity;/type            movingWallVelocityFast;/' "$1/0/U"; grep -q movingWallVelocityFast "$1/0/U"; }
backward(){ fd "$1/system/fvSchemes" ddtSchemes.default backward; }
verified(){ # verified <log>: every verify line reports 0 differing cells, at least one line, no skip violation
    local n z; n=$(grep -ac 'meshWaveFast verify: cells differing' "$1"); z=$(grep -ac 'meshWaveFast verify: cells differing from meshWave = 0,' "$1")
    [ "$n" -gt 0 ] && [ "$n" = "$z" ] && ! grep -aq 'SKIP VIOLATION' "$1"; }

#------------------------------------------------------------------------------
echo "### the stock runs (serial, $NP ranks, backward)"
S0=$(variant s0); serial $S0; rc=$?
gate "[ $rc = 0 ] && grep -aq 'Selecting patchDistMethod meshWave' $S0/log.pimpleFoam" "stock, serial: 20 steps, End (the wall distance by meshWave at every update)"
P0=$(variant p0); parallel $P0; rc=$?
gate "[ $rc = 0 ]" "stock, $NP ranks: End, reconstructed"
B0=$(variant b0); backward $B0 && serial $B0; rc=$?
gate "[ $rc = 0 ]" "stock, backward ddt: End"

#------------------------------------------------------------------------------
echo "### patchDistMethods::meshWaveFast"
S1=$(variant s1); fast_wave $S1 "debugDetectSkips true;" && serial $S1; rc=$?
gate "[ $rc = 0 ] && verified $S1/log.pimpleFoam" "serial: $(grep -ac 'meshWaveFast verify: cells differing from meshWave = 0,' $S1/log.pimpleFoam) updates, 0 cells differ from meshWave at each, no skip violation"
r=$($WC cmpcases $S1 $S0 0 $FIELDS 2>&1); gate "[ \$? = 0 ] && echo '$r' | grep -q 'worst max|A-B|/max|B| = 0.000e+00'" "serial: U, p, points against the stock run: $r"
P1=$(variant p1); fast_wave $P1 "verifyStock true;" && parallel $P1; rc=$?
nvs=$(grep -ac 'verifyStock: cells differing' $P1/log.pimpleFoam); nvz=$(grep -ac 'verifyStock: cells differing between two stock meshWave runs = 0,' $P1/log.pimpleFoam)
gate "[ $rc = 0 ] && verified $P1/log.pimpleFoam && [ $nvs -gt 0 ] && [ $nvs = $nvz ]" "$NP ranks: 0 cells differ at every update ($(grep -a -m1 'meshWaveFast: iterations' $P1/log.pimpleFoam | sed 's/meshWaveFast: //' | cut -c1-90)); two stock waves agree (verifyStock)"
r=$($WC cmpcases $P1 $P0 0 $FIELDS 2>&1); gate "[ \$? = 0 ]" "$NP ranks: U, p, points against the stock $NP-rank run: $r"

#------------------------------------------------------------------------------
echo "### movingWallVelocityFast"
S2=$(variant s2); fast_bc $S2 && serial $S2; rc=$?
r=$($WC cmpcases $S2 $S0 0 $FIELDS 2>&1); rc2=$?
gate "[ $rc = 0 ] && [ $rc2 = 0 ]" "Euler: U, p, points against movingWallVelocity: $r"
B2=$(variant b2); backward $B2 && fast_bc $B2 && serial $B2; rc=$?
r=$($WC cmpcases $B2 $B0 0 $FIELDS 2>&1); rc2=$?
gate "[ $rc = 0 ] && [ $rc2 = 0 ]" "backward: U, p, points against movingWallVelocity: $r"

#------------------------------------------------------------------------------
echo "### multiMotionRigidRotorFvMesh (frozen guide-vane entry, rigid rotor geometry, cacheMovedFaces)"
S3=$(variant s3)
sed -e 's/dynamicMultiMotionSolverFvMesh/multiMotionRigidRotorFvMesh/g' \
    -e 's/^\( *\)cellZone baffleRing;/&\n\1frozen   true;\n\1checkInterval 4;/' \
    -e 's/^\( *\)cellZone rotor;/&\n\1rigidGeometry true;\n\1rigidGeometryCoeffs { checkInterval 4; cacheMovedFaces true; verifyInterval 5; }/' \
    $B/constant/dynamicMeshDict.multi > $S3/constant/dynamicMeshDict
fast_wave $S3 "" && serial $S3; rc=$?
gate "[ $rc = 0 ] && grep -aq 'rigid geometry installed for entry runnerRotation' $S3/log.pimpleFoam && grep -aq 'frozen: points kept' $S3/log.pimpleFoam" "End; rigid geometry installed for the rotor, the guide-vane entry frozen ($(grep -a -m1 'rigidRotorFvGeometryScheme: rigid points' $S3/log.pimpleFoam | sed 's/rigidRotorFvGeometryScheme: //' | cut -c1-80))"
chk=$(grep -a 'rigidRotorFvGeometryScheme check vs full recomputation' $S3/log.pimpleFoam)
worst=$(echo "$chk" | awk '{ for (i = 1; i <= NF; i++) { if ($i == "max|dCf|") c = $(i+2); if ($i == "max|dSf|") s = $(i+2); if ($i == "(max|Sf|") S = $(i+1); if ($i == "max|dV|") v = $(i+2); if ($i == "(max") V = $(i+2) }
        gsub(/\)/, "", S); gsub(/\)/, "", V); r = c/0.1; if (s/S > r) r = s/S; if (v/V > r) r = v/V; if (r > w) w = r } END { printf "%.3e", w + 0 }')
gate "[ -n \"$chk\" ] && lt $worst 1e-12" "the geometry against a full recomputation ($(echo "$chk" | wc -l) checks): worst relative deviation $worst (round-off)"
fr=$(grep -a 'frozen entry gvMovement: the solver would move its points by at most' $S3/log.pimpleFoam | awk '{print $NF}' | sort -g | tail -1)
gate "[ -n \"$fr\" ] && awk -v a=$fr 'BEGIN{exit !(a+0 <= 1e-300)}'" "the frozen entry: the Laplacian would move its points by at most ${fr:-?} ($(grep -ac 'frozen entry gvMovement' $S3/log.pimpleFoam) checks)"
r=$($WC cmpcases $S3 $S0 0 polyMesh/points 2>&1); gate "[ \$? = 0 ]" "the points against the stock mesh: $r"
r=$($WC cmpcases $S3 $S0 1e-4 U p 2>&1); gate "[ \$? = 0 ]" "U and p against the stock run (round-off of the rotor geometry through the solvers; < 1e-4): $r"

echo "RIGIDROTOR: $pass passed, $fail failed"
[ $fail = 0 ]
