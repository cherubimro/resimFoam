#!/bin/bash
# Copyright (C) 2026 Alin-Adrian Anton <alin.anton@upt.ro>
# Part of resimFoam (GPLv3, see COPYING), built on OpenFOAM.
#------------------------------------------------------------------------------
# The exact outflow face value of the internal-face rim (resimInternalFace,
# a window made by resimInit -mode3BC -mode3InternalFaceBC) against the face
# value OpenFOAM's own convection scheme gives on the same face of the source,
# with resimRimFaceCheck (no solver in the check itself), for a few schemes
# that stand for each way the rim computes it:
#   store with no neighbour-gradient table (the source ran limitedLinear 0.95):
#       limitedLinear 0.95, linearUpwind, vanLeer, QUICK
#   store with nbrGradMagSqrU (filteredLinear2 1 0): filteredLinear2 1 0,
#       limitedCubic 1
#   store with nbrGradU (filteredLinear2V 1 0): filteredLinear2V 1 0,
#       limitedCubicV 1
#   store with nbrGaussGradU (cubic): cubic
# The pressure, which no convection scheme carries: on every rim face the
# window's face value and normal gradient against the source's linear
# interpolation and snGrad on the same face (the two ways p enters the
# solver: the Gauss gradient and the Laplacian).
# Each pair must agree to rounding (largest |window - source| below 1e-12 of
# the largest |source|, every rim face paired).  Three schemes the store
# cannot serve must stop with the message naming what is missing (cubic and
# filteredLinear on the store without tables, midPoint).  A control: the
# window with linear against the source with upwind must differ (above 1e-6),
# so the agreement is not that of a uniform field.
# The cubic family follows the OpenFOAM it is built against (v2606 changed
# the face value); this test is the one that finds such a change.
#   bash tests/validate-rim-face.sh
# The coarse square cylinder (115k cells, the tutorial case with dx 0.003):
# 30 steps from rest, then four 7-step sources that extract every step.
# About 3.5 min on one core (c1, 2026-12-09: 20 of 20).  OpenFOAM sourced, resimFoam built with
# resimRimFaceCheck, python3.  WORK: scratch (default $TMPDIR).
#------------------------------------------------------------------------------
set -u

REPO=$(cd "$(dirname "$0")/.." && pwd)
TUT=$REPO/tutorials/squareCylinderFace/case
CMP=$REPO/tests/rim-face-cmp.py
WORK=${WORK:-${TMPDIR:-/tmp}/resim-rim-face-$$}

pass=0; fail=0
ok(){ echo "  PASS: $1"; pass=$((pass+1)); }
no(){ echo "  FAIL: $1"; fail=$((fail+1)); }

if ! command -v resimRimFaceCheck > /dev/null 2>&1
then
    echo "  SKIP: resimRimFaceCheck not built (an optional application of ./Allwmake)"; exit 0
fi
for t in blockMesh pimpleFoam resimInit python3
do
    command -v $t > /dev/null 2>&1 || { echo "ERROR: $t not on PATH (OpenFOAM sourced, resimFoam built)" >&2; exit 2; }
done
rm -rf "$WORK"; mkdir -p "$WORK"; cd "$WORK" || exit 2

# cdict <file> <start> <end> <writeInterval> [store directory]
cdict(){
cat > $1 <<EOC
FoamFile { version 2.0; format ascii; class dictionary; object controlDict; }
application pimpleFoam; startFrom startTime; startTime $2; stopAt endTime; endTime $3; deltaT 1e-04;
writeControl timeStep; writeInterval $4; purgeWrite 0; writeFormat binary; writePrecision 17; writeCompression off;
timeFormat general; timePrecision 8; runTimeModifiable no; adjustTimeStep no;
EOC
[ -n "${5:-}" ] && cat >> $1 <<EOC
functions
{
    xW { type resimExtract; libs (resimFoam); writeControl timeStep; writeInterval 1; timeStart 0.003; timeEnd 0.004;
         box ((0.10 -0.175 0.02) (0.45 0.175 0.37)); outputDir "$5"; fields (U p nut); initialFields (U p nut);
         extractGhostCells true; nGhostLayers 3; extractGradients true; gradientFields (p);
         extractVectorGradients true; vectorGradientFields (U); writeFormat binary; }
}
EOC
}
setscheme(){ sed -i "s|^\( *\)div(phi,U) .*|\1div(phi,U)      $2;|" $1/system/fvSchemes; grep -q "div(phi,U)      $2;" $1/system/fvSchemes; }

#------------------------------------------------------------------------------
echo "### the coarse case: 30 steps from rest"
P=$WORK/P; cp -a $TUT $P; rm -rf $P/0 $P/[1-9]* $P/system/controlDict
sed -i 's/^dx       0.001;/dx       0.003;/' $P/system/blockMeshDict
cdict $P/system/controlDict 0 0.003 30
if grep -q '^dx       0.003;' $P/system/blockMeshDict && (cd $P && cp -r 0.orig 0 && blockMesh > log.blockMesh 2>&1 && pimpleFoam > log.pimpleFoam 2>&1) && [ -d $P/0.003 ]
then ok "the coarse case ran to 0.003 ($(grep -a -m1 nCells $P/log.blockMesh | tr -s ' '))"
else no "the coarse case (see $P/log.*)"; echo "RIMFACE: $pass passed, $fail failed"; exit 1
fi

echo "### four sources, each with its store and its window"
# store <name> <scheme>: a 7-step source from 0.003 that extracts every step, then the window from its store
store(){
    local n=$1 su=$2 c=$WORK/E$1 W=$WORK/w$1 rc
    mkdir -p $c; cp -a $P/system $P/constant $P/0.003 $c/
    setscheme $c "$su" || { no "store $n: scheme not set"; return; }
    cdict $c/system/controlDict 0.003 0.0037 1 "../X$n"
    (cd $c && pimpleFoam > log.extract 2>&1); rc=$?
    local B=$WORK/X$n/constant/boundaryData/oldInternalFaces
    local nf=$(ls $B 2>/dev/null | grep -c '^[0-9]')
    cp -a $WORK/X$n $W
    (cd $W && resimInit -sourceCase $c -initialFields "(U p nut)" -overwrite -mode3BC -mode3InternalFaceBC > log.resimInit 2>&1) || rc=1
    local td=$(ls $W | grep -E '^[0-9.e-]+$' | sort -g | head -1)
    echo $td > $W/T0
    if [ $rc = 0 ] && [ $nf -ge 3 ] && grep -aq resimInternalFace $W/$td/U 2>/dev/null
    then ok "store $n ($su): $nf frames ($(ls $B/$(ls $B | grep '^[0-9]' | sort -g | head -1) | grep '^nbr.*Grad' | tr '\n' ' ')), window from $td"
    else no "store $n ($su): rc $rc, $nf frames (see $c/log.extract, $W/log.resimInit)"
    fi
}
store L "Gauss limitedLinear 0.95"
store m "Gauss filteredLinear2 1 0"
store v "Gauss filteredLinear2V 1 0"
store c "Gauss cubic"

#------------------------------------------------------------------------------
echo "### the rim face against the source's scheme"
NQ=0
# facepair <label> <store> <window scheme> <source scheme> <expect: same | differ | stop:<text>>
facepair(){
    local lab=$1 n=$2 sw=$3 ss=$4 ex=$5 k s
    local W=$WORK/w$n S=$WORK/E$n t; t=$(cat $W/T0 2>/dev/null)
    [ -n "$t" ] && [ -d $W/$t ] && [ -d $S/$t ] || { no "$lab: no window or source state"; return; }
    NQ=$((NQ + 1)); local D=$WORK/q/q$NQ; mkdir -p $D
    for k in src win
    do
        s=$S; [ $k = win ] && s=$W
        mkdir -p $D/$k/constant; cp -a $s/system $s/$t $D/$k/; rm -rf $D/$k/$t/uniform
        for e in $(ls $s/constant)
        do
            if [ $e = boundaryData ]; then ln -s $(readlink -f $s/constant/boundaryData) $D/$k/constant/boundaryData
            else cp -a $s/constant/$e $D/$k/constant/; fi
        done
        sed -i 's/^\( *\)startFrom .*/\1startFrom latestTime;/; s/startFrom startTime;/startFrom latestTime;/' $D/$k/system/controlDict
        if [ $k = src ]; then setscheme $D/$k "$ss"; else setscheme $D/$k "$sw"; fi
    done
    local F='-fields (U)'; [ $ex = pressure ] && F='-faceFields (p)'
    (cd $D/src && resimRimFaceCheck -source $F -out $D/src.txt > log.face 2>&1) \
        || { no "$lab: the source side failed ($(grep -a -m1 -A3 FATAL $D/src/log.face | tr '\n' ' ' | cut -c1-200))"; return; }
    (cd $D/win && resimRimFaceCheck $F -out $D/win.txt > log.face 2>&1); local rc=$?
    case $ex in
    stop:*)
        if [ $rc != 0 ] && grep -aq "${ex#stop:}" $D/win/log.face
        then ok "$lab: stops, naming ${ex#stop:}"
        else no "$lab: rc $rc, expected a stop naming ${ex#stop:}"
        fi ;;
    *)
        [ $rc = 0 ] || { no "$lab: the window side stopped ($(grep -a -m1 -A3 'FOAM FATAL' $D/win/log.face | tr '\n' ' ' | cut -c1-250))"; return; }
        local L what
        python3 -I $CMP "$lab" $D/src.txt $D/win.txt > $D/cmp.txt
        [ -s $D/cmp.txt ] || { no "$lab: no comparison line"; return; }
        while read -r L
        do
            what=$(echo "$L" | grep -o ' U \| p value \| p snGrad ' | head -1 | xargs)
            echo "    $L" | tr -s ' ' | cut -c1-200
            # every rim face paired; same/pressure: below 1e-12 of the largest source value (and that value not 0);
            # differ: above 1e-6
            if echo "$L" | awk -v ex=$ex '{for (i = 1; i <= NF; i++) { if ($i == "paired,") np = $(i-2); if ($i == "not:") nn = $(i-1);
                    if ($i == "|source|") ms = $(i+1); if ($i == "ratio" && $(i-1) != "rms") r = $(i+1) }}
                    END { if (np + 0 < 1 || nn + 0 != 0) exit 1; if (ex == "differ") exit !(r + 0 > 1e-6); exit !(r + 0 < 1e-12 && ms + 0 > 0) }'
            then ok "$lab${what:+ ($what)}: $( [ $ex = differ ] && echo 'differs, as it must' || echo 'the same to rounding')"
            else no "$lab${what:+ ($what)}: expected $( [ $ex = differ ] && echo differ || echo same)"
            fi
        done < $D/cmp.txt ;;
    esac
    rm -rf $D
}
facepair "L limitedLinear 0.95"        L "Gauss limitedLinear 0.95"   "Gauss limitedLinear 0.95"   same
facepair "L linearUpwind"              L "Gauss linearUpwind grad(U)" "Gauss linearUpwind grad(U)" same
facepair "L vanLeer"                   L "Gauss vanLeer"              "Gauss vanLeer"              same
facepair "L QUICK"                     L "Gauss QUICK"                "Gauss QUICK"                same
facepair "L control: linear / upwind"  L "Gauss linear"               "Gauss upwind"               differ
facepair "L cubic (no table)"          L "Gauss cubic"                "Gauss cubic"                stop:nbrGaussGradU
facepair "L filteredLinear (no table)" L "Gauss filteredLinear"       "Gauss filteredLinear"       stop:nbrGradMagSqrU
facepair "L midPoint"                  L "Gauss midPoint"             "Gauss midPoint"             "stop:not supported by the internal-face rule"
facepair "m filteredLinear2 1 0"       m "Gauss filteredLinear2 1 0"  "Gauss filteredLinear2 1 0"  same
facepair "m limitedCubic 1"            m "Gauss limitedCubic 1"       "Gauss limitedCubic 1"       same
facepair "v filteredLinear2V 1 0"      v "Gauss filteredLinear2V 1 0" "Gauss filteredLinear2V 1 0" same
facepair "v limitedCubicV 1"           v "Gauss limitedCubicV 1"      "Gauss limitedCubicV 1"      same
facepair "c cubic"                     c "Gauss cubic"                "Gauss cubic"                same
# the pressure: no convection scheme; its rim face value and normal gradient (the Gauss gradient, the Laplacian)
facepair "L pressure"                  L "Gauss limitedLinear 0.95"   "Gauss limitedLinear 0.95"   pressure

echo "RIMFACE: $pass passed, $fail failed"
[ $fail = 0 ]
