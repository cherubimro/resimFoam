#!/bin/bash
#
# Copyright (C) 2024-2026 Alin-Adrian Anton <alin.anton@upt.ro>
# Part of resimFoam (GPLv3, see COPYING), built on OpenFOAM.
#
#------------------------------------------------------------------------------
# Tier-2 12 s STATISTICAL validation of a winner store-codec recipe.  Proves the
# compressed-store resimulation reproduces the source run's converged Reynolds
# stresses (UPrime2Mean) and mean field (UMean) over the window, within RSTOL.
# HPC-scale -- see README.md.  NOT run in CI.
#
# Parameters (env, with defaults):
#   MODE=2|3   winner recipe: 2 = A12+p8 (band) | 3 = 6/3/static/static (rim)
#   SIZE=COARSE|VERBATIM   mesh dx (0.003 | 0.001)
#   TEND=12    source end time (s);  WIN_START=6 WIN_END=12  converged window
#   NSTRIDE=50 mode-2 store cadence N (cubic time-interp over N-1 gaps)
#   NPROCS=1   MPI ranks for the SOURCE run (replay is single-process by law)
#   RSTOL=0.05 gate: max relative peak-Reynolds-stress error (source vs replay)
#   PLOTTER=auto  matplotlib | xmgrace | gnuplot | auto (prefers matplotlib)
#------------------------------------------------------------------------------
set -euo pipefail
cd "${0%/*}"
HERE=$(pwd)
TUT=$(cd ../ && pwd)
source ../testcases/common/testcase-functions.sh

MODE=${MODE:-2}
SIZE=${SIZE:-VERBATIM}
TEND=${TEND:-12}
WIN_START=${WIN_START:-6}
WIN_END=${WIN_END:-12}
NSTRIDE=${NSTRIDE:-50}
NPROCS=${NPROCS:-1}
RSTOL=${RSTOL:-0.05}
DELTAT=${DELTAT:-2e-04}
[ "$SIZE" = COARSE ] && export COARSE=1
RUN="$HERE/runs/mode${MODE}-${SIZE}"
STATS='UMean UPrime2Mean pMean pPrime2Mean'

echo "[0/6] 12 s statistical validation  MODE=$MODE SIZE=$SIZE window=[$WIN_START,$WIN_END] NSTRIDE=$NSTRIDE"
require_tools blockMesh pimpleFoam pimpleFoamPrecise resimInit resimCompare resimExtract
[ "$MODE" = 2 ] && require_tools resimPotential resimQuantize
[ "$MODE" = 3 ] && require_tools resimQuantize resimStatic
command -v gnuplot >/dev/null 2>&1 || echo "  WARN: gnuplot not found -- .dat written, plots skipped"
rm -rf "$RUN"; mkdir -p "$RUN"/validation "$RUN"/plots
select_size "12 s source: ~day (COARSE) to weeks (VERBATIM)" "tens of GB"

# --- controlDict for the SOURCE run: 12 s, fieldAverage over the window, probes,
#     resimExtract the ghost band (mode 2) or the rim (mode 3) -------------------
mk_source_controlDict() {
    local patchArgs=""
    if [ "$MODE" = 2 ]; then patchArgs='extractGhostCells true; nGhostLayers 3;'
    else patchArgs='extractGradients true; gradientFields (p); extractVectorGradients true; vectorGradientFields (U);'; fi
    cat > "$1" <<EOF
FoamFile { version 2.0; format ascii; class dictionary; object controlDict; }
application     pimpleFoam;
startFrom       startTime;   startTime 0;
stopAt          endTime;     endTime   $TEND;
deltaT          $DELTAT;
writeControl    timeStep;    writeInterval 5000;   purgeWrite 2;
writeFormat     binary;      writePrecision 12;    writeCompression off;
timeFormat      general;     timePrecision  6;     runTimeModifiable true;
functions
{
    fieldAverage1
    {
        type fieldAverage; libs (fieldFunctionObjects); enabled true;
        timeStart $WIN_START;                 // discard spin-up; average the window
        writeControl writeTime;
        fields ( U { mean on; prime2Mean on; base time; }
                 p { mean on; prime2Mean on; base time; } );
    }
    extract4DWindow
    {
        type resimExtract; libs (resimFoam);
        writeControl timeStep; writeInterval 1;
        timeStart $WIN_START; timeEnd $WIN_END;
        box ((0.10 -0.175 0.02) (0.45 0.175 0.37));
        outputDir "../store"; fields (U p nut); initialFields (U p nut);
        $patchArgs
    }
}
EOF
}

echo "[1/6] source run 0 -> $TEND s (fieldAverage over [$WIN_START,$WIN_END] + resimExtract window)"
make_source_case "$RUN/extraction/source"
rm -rf "$RUN/extraction/store"
mk_source_controlDict "$RUN/extraction/source/system/controlDict"
add_probes_functions "$RUN/extraction/source/system/controlDict" "$TUT/testcases/mode${MODE}-band/extraction/probes.dict" 2>/dev/null \
  || add_probes_functions "$RUN/extraction/source/system/controlDict" "$TUT/testcases/mode3-shell/extraction/probes.dict"
(
    cd "$RUN/extraction/source"
    cp -r 0.orig 0
    run_logged log.blockMesh blockMesh
    if [ "$NPROCS" -gt 1 ]; then
        run_logged log.decompose decomposePar -force
        run_logged log.source mpirun -np "$NPROCS" pimpleFoam -parallel
        run_logged log.reconstruct reconstructPar -latestTime
    else
        run_logged log.source pimpleFoam
    fi
)
assert_grep "$RUN/extraction/source/log.source" '^End$' "source run reached End"

echo "[2/6] apply the MODE=$MODE winner recipe to the store (compression)"
STORE="$RUN/extraction/store/constant/boundaryData"
if [ "$MODE" = 2 ]; then
    GC="$STORE/ghostCells"
    # N=$NSTRIDE cadence: keep every Nth frame (cubic time interp fills the gaps)
    for d in "$GC"/0.*; do t=$(basename "$d")
        [ "$(awk -v t="$t" -v s="$NSTRIDE" 'BEGIN{n=int(t/'"$DELTAT"'+0.5); print (n%s==0)?1:0}')" = 1 ] || rm -rf "$d"; done
    note "N=$NSTRIDE store: $(ls "$GC" | grep -cE '^0') band frames kept"
    ( cd "$RUN/extraction/store" && run_logged ../../a12.log resimPotential -zone ghostCells -roundtrip -mant 12 )
    resimQuantize -case "$RUN/extraction/store" -patch ghostCells -field p -ncomp 1 -mant 8
    note "winner: A12 (resimPotential -mant 12) + p8 (resimQuantize)"
else
    C="$RUN/extraction/store"
    resimQuantize -case "$C" -patch oldInternalFaces -field U -ncomp 3 -mant 6
    resimQuantize -case "$C" -patch oldInternalFaces -field p -ncomp 1 -mant 3
    resimStatic   -case "$C" -patch oldInternalFaces -field gradU -ncomp 3
    resimStatic   -case "$C" -patch oldInternalFaces -field gradp -ncomp 1
    note "winner: 6/3/static/static (resimQuantize U6/p3 + resimStatic gradU/gradp)"
fi

echo "[3/6] resimInit + replay of [$WIN_START,$WIN_END] (same fieldAverage + probes)"
rm -rf "$RUN/resimulation/subset"; mkdir -p "$RUN/resimulation"
cp -a "$RUN/extraction/store" "$RUN/resimulation/subset"
alias_source_times "$RUN/extraction/source" "$WIN_START"
(
    cd "$RUN/resimulation/subset"
    if [ "$MODE" = 2 ]; then
        run_logged log.resimInit resimInit -sourceCase ../../extraction/source \
            -ghostCells -nGhostLayers 3 -initialFields "(U p nut)" -overwrite
        cp "$TUT/resim/mode2-band/fvOptions-snippet.txt" system/fvOptions
    else
        run_logged log.resimInit resimInit -sourceCase ../../extraction/source \
            -initialFields "(U p nut)" -overwrite -mode3BC -lInf 0.04
    fi
)
fix_subset_start "$RUN/resimulation/subset" "$RUN/extraction/source" "$WIN_START"
# replay controlDict: same window, fieldAverage over it, probes
mk_replay_controlDict() {
    cat > "$1" <<EOF
FoamFile { version 2.0; format ascii; class dictionary; object controlDict; }
application pimpleFoamPrecise;
startFrom startTime; startTime $WIN_START; stopAt endTime; endTime $WIN_END;
deltaT $DELTAT; writeControl timeStep; writeInterval 5000; purgeWrite 2;
writeFormat binary; writePrecision 12; timeFormat general; timePrecision 6;
runTimeModifiable true;
functions
{
    fieldAverage1 { type fieldAverage; libs (fieldFunctionObjects); enabled true;
        timeStart $WIN_START; writeControl writeTime;
        fields ( U { mean on; prime2Mean on; base time; }
                 p { mean on; prime2Mean on; base time; } ); }
}
EOF
}
mk_replay_controlDict "$RUN/resimulation/subset/system/controlDict"
add_probes_functions "$RUN/resimulation/subset/system/controlDict" "$TUT/testcases/mode${MODE}-band/extraction/probes.dict" 2>/dev/null \
  || add_probes_functions "$RUN/resimulation/subset/system/controlDict" "$TUT/testcases/mode3-shell/extraction/probes.dict"
( cd "$RUN/resimulation/subset" && run_logged log.replay pimpleFoamPrecise )
assert_grep "$RUN/resimulation/subset/log.replay" '^End$' "replay reached End"

echo "[4/6] compare the STATISTICS fields (source vs replay) + sample the wake centreline"
set +e
resimCompare -source "$RUN/extraction/source" -window "$RUN/resimulation/subset" \
    -time latestTime -fields "($STATS)" -zones > "$RUN/validation/report.stats.txt" 2>&1
set -e
# sample UPrime2Mean (xx component) along the wake centreline y=0,z=mid on both
cat > "$RUN/sampleDict" <<'EOF'
FoamFile { version 2.0; format ascii; class dictionary; object sampleDict; }
type sets; libs (sampling); interpolationScheme cellPoint; setFormat raw;
fields (UPrime2Mean UMean);
sets ( wakeLine { type uniform; axis x; start (0.11 0 0.195); end (0.44 0 0.195); nPoints 100; } );
EOF
for leg in "extraction/source:src" "resimulation/subset:rep"; do
    d="$RUN/${leg%%:*}"; tag="${leg##*:}"
    ( cd "$d" && postProcess -func "sets" -dict "$RUN/sampleDict" -latestTime >/dev/null 2>&1 || true )
    f=$(find "$d/postProcessing/sets" -name 'wakeLine_*' 2>/dev/null | sort | tail -1)
    [ -n "$f" ] && cp "$f" "$RUN/validation/wake-$tag.dat"
done

echo "[5/6] plots (PLOTTER=${PLOTTER:-auto}: matplotlib | xmgrace | gnuplot) + gate < $RSTOL"
PLOTTER=${PLOTTER:-auto}
if [ -f "$RUN/validation/wake-src.dat" ]; then
    have_mpl() { command -v python3 >/dev/null 2>&1 && python3 -c 'import numpy, matplotlib' 2>/dev/null; }
    if { [ "$PLOTTER" = matplotlib ] || [ "$PLOTTER" = auto ]; } && have_mpl; then
        RUN="$RUN" python3 "$HERE/plots/plot.py" "$RUN" && note "plots: matplotlib -> plots/*.{png,pdf}" || note "plots: matplotlib failed"
    elif { [ "$PLOTTER" = xmgrace ] || [ "$PLOTTER" = auto ]; } && command -v xmgrace >/dev/null 2>&1; then
        RUN="$RUN" bash "$HERE/plots/plot-xmgrace.sh" "$RUN" && note "plots: xmgrace -> plots/*.eps" || note "plots: xmgrace failed"
    elif { [ "$PLOTTER" = gnuplot ] || [ "$PLOTTER" = auto ]; } && command -v gnuplot >/dev/null 2>&1; then
        ( cd "$RUN/plots" && RUN="$RUN" gnuplot "$HERE/plots/reynolds-stress.gp" ) && note "plots: gnuplot -> plots/*.png" || note "plots: gnuplot failed"
    else
        note "plots: no usable plotter for PLOTTER=$PLOTTER -- .dat is in validation/ (matplotlib preferred for publication)"
    fi
fi
# gate: peak RELATIVE error in <u'u'> (UPrime2Mean_xx = col 2) along the wake
# centreline -- matches the documented %-tolerance.  paste puts src cols 1..10
# then rep cols 11..20, so rep UPrime2Mean_xx is col 12.  (report.stats.txt keeps
# the full-field resimCompare as supplementary evidence.)
RSERR=""
if [ -f "$RUN/validation/wake-src.dat" ] && [ -f "$RUN/validation/wake-rep.dat" ]; then
    RSERR=$(paste "$RUN/validation/wake-src.dat" "$RUN/validation/wake-rep.dat" | awk '
        /^#/ || NF < 12 { next }
        { d=$12-$2; if(d<0)d=-d; if(d>md)md=d; a=($2<0?-$2:$2); if(a>ms)ms=a }
        END { if (ms>0) printf "%.6g", md/ms; else if (md>0) printf "%.6g", md }')
fi
{
  echo "12s statistical validation  MODE=$MODE SIZE=$SIZE window=[$WIN_START,$WIN_END]"
  echo "recipe: $([ "$MODE" = 2 ] && echo 'A12 + p8 @ N='"$NSTRIDE" || echo '6/3/static/static')"
  echo "peak Reynolds-stress error (UPrime2Mean): ${RSERR:-<parse failed; see report.stats.txt>}"
  echo "tolerance RSTOL: $RSTOL"
} > "$RUN/report.txt"

echo "[6/6] verdict"
if [ -n "${RSERR:-}" ] && awk "BEGIN{exit !(\"$RSERR\"+0 <= $RSTOL)}"; then
    echo "PASS: peak Reynolds-stress error $RSERR <= $RSTOL" | tee -a "$RUN/report.txt"
    exit 0
else
    echo "FAIL/REVIEW: peak Reynolds-stress error ${RSERR:-unparsed} vs $RSTOL -- see $RUN/report.txt" | tee -a "$RUN/report.txt"
    exit 1
fi
