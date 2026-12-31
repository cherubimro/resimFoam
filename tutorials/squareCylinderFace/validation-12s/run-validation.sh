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
#   NSTRIDE=50 mode-2 BAND store cadence N (cubic time-interp over N-1 gaps)
#   RIM_NSTRIDE  mode-3 RIM store cadence.  Defaults to NSTRIDE for MODE=3 and
#              to 1 otherwise -- mode 2 needs every rim frame (window ICs), so
#              never stride the rim there.  Two things make a strided rim work,
#              and both are automatic:
#                * the first two frames after WIN_START are kept DENSE, because
#                  cubic Catmull-Rom needs two knots of lookback; without them
#                  resimInit reports "Usable startTime: <t0+N*deltaT>" and the
#                  replay loses the head of the window -- and its start dir
#                  comes out EMPTY, since the source retains only WIN_START and
#                  TEND and has no fields at that later time.
#                * `nut` is NOT written to the strided rim frames.  Mode 3
#                  drives resimValue(U+gradU) and resimPressure(p+gradp) only,
#                  and with the algebraic sigma LES model nut is recomputed
#                  locally; it is on the rim purely because resimExtract has a
#                  single fields() list feeding both writers.  Dropping it
#                  saves storage; resimInit then falls back to zeroGradient.
#                  (Before 2026-12-19 resimInit gave it a store-reading BC
#                  without allowTimeInterpolation, fatal on any non-dense
#                  store; -mode3BC now writes the key on every table, so the
#                  frames would also work.)  The BAND keeps nut -- it is what allows
#                  nGhostLayers 3 instead of 4 in modes 1 and 2.
#   NPROCS     MPI ranks for the SOURCE run.  Defaults to the node's physical
#              cores so a clean clone runs unconfigured; pass it explicitly on a
#              multi-node cluster (this campaign used 96 across four nodes).
#   RPROCS     MPI ranks for the REPLAY.  Defaults to the node's PHYSICAL core
#              count for MODE=2|3, and to 1 for MODE=1 -- the strict-0 law
#              (decomposition reorders FP summation and breaks bit-exactness)
#              binds MODE=1 only; 2/3 gate a statistical tolerance, never
#              exact-0.0.  Serial VERBATIM replay costs ~26 h vs ~4.5 h on 24
#              ranks.  Set explicitly to share a contended node: measured
#              efficiency is 40% at 12 ranks, 33% at 16, 24% at 24 (the
#              subset is mesh-size bound, ~29k cells/rank at 24).
#   EXTRACT=mode|both   both = the ONE source run writes band AND rim stores
#              (single extraction serves modes 1+2+3; see README "Shared source")
#   SOURCE_REUSE=<runDir>  consume a prior run's source+store instead of running
#              the source again (skips stage 1; copies only this mode's frames)
#   M1_SLICE="t0 t1"  before compression, save the every-step full-precision
#              band frames in [t0,t1] to <run>/m1-slice (mode-1 strict-0 input;
#              lossy codecs are FORBIDDEN on this slice)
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
# rim cadence: strided for mode 3, dense everywhere else (see header)
if [ "${MODE:-2}" = 3 ]; then RIM_NSTRIDE=${RIM_NSTRIDE:-$NSTRIDE}
else RIM_NSTRIDE=${RIM_NSTRIDE:-1}; fi
# NPROCS default is resolved below, once physical_cores() is defined.
# Replay rank count.  PHYSICAL cores, not logical: the c1-class nodes are
# 2x12 with SMT, so nproc/_NPROCESSORS_ONLN report 48 and using them would
# oversubscribe 2x, which this project forbids.  MODE=1 stays serial (strict-0).
physical_cores() {
    local n
    # lscpu first; it is in util-linux and present on any normal host
    n=$(lscpu -p=CORE,SOCKET 2>/dev/null | grep -v '^#' | sort -u | wc -l)
    # /proc/cpuinfo second: minimal containers can lack lscpu, and falling
    # straight through to _NPROCESSORS_ONLN there would return LOGICAL cpus and
    # silently oversubscribe 2x on any SMT machine
    case "$n" in ''|0|*[!0-9]*)
        n=$(awk -F: '/^physical id/{p=$2} /^core id/{print p"-"$2}' /proc/cpuinfo 2>/dev/null \
            | sort -u | wc -l) ;;
    esac
    # last resort: logical count, which is right only on machines without SMT
    case "$n" in ''|0|*[!0-9]*) n=$(getconf _NPROCESSORS_ONLN 2>/dev/null || echo 1) ;; esac
    echo "$n"
}
if [ "$MODE" = 1 ]; then
    RPROCS=${RPROCS:-1}
else
    RPROCS=${RPROCS:-$(physical_cores)}
fi
# Source ranks: default to the node's physical cores so a clean clone runs
# without being told anything.  On a multi-node cluster pass NPROCS explicitly
# (this campaign used 96 across four nodes).
NPROCS=${NPROCS:-$(physical_cores)}
RSTOL=${RSTOL:-0.05}
EXTRACT=${EXTRACT:-mode}
SOURCE_REUSE=${SOURCE_REUSE:-}
# DELTAT must match the cadence the store was written at.  When reusing a
# source, INHERIT it from that run instead of falling back to the default:
# consuming a store built at one deltaT with a replay at another is silently
# accepted by the BCs (they interpolate) and produces a result that cannot be
# compared with the run that made the store.  Measured the hard way -- a reuse
# of an 8e-04 store replayed at the 2e-04 default ran 30000 steps instead of
# 7500 and was uninterpretable.
if [ -z "${DELTAT:-}" ] && [ -n "$SOURCE_REUSE" ]; then
    _srcdict="$SOURCE_REUSE/resimulation/subset/system/controlDict"
    [ -f "$_srcdict" ] || _srcdict="$SOURCE_REUSE/extraction/source/system/controlDict"
    DELTAT=$(grep -oE '(^|[^a-zA-Z])deltaT[[:space:]]+[0-9.eE+-]+' "$_srcdict" 2>/dev/null \
             | head -1 | grep -oE '[0-9.eE+-]+$')
    [ -n "$DELTAT" ] && echo "      DELTAT=$DELTAT inherited from the reused source" \
                     || fail "SOURCE_REUSE set but deltaT could not be read from $_srcdict -- pass DELTAT explicitly"
fi
DELTAT=${DELTAT:-2e-04}
M1_SLICE=${M1_SLICE:-}
[ "$SIZE" = COARSE ] && export COARSE=1
RUN="$HERE/runs/mode${MODE}-${SIZE}"
STATS='UMean UPrime2Mean pMean pPrime2Mean'
# probes fragment, picked explicitly (the old `call || fallback` pattern could
# never fall back: fail() inside the helper exits the whole script)
PROBES_FRAG="$TUT/testcases/mode${MODE}-band/extraction/probes.dict"
[ -f "$PROBES_FRAG" ] || PROBES_FRAG="$TUT/testcases/mode3-shell/extraction/probes.dict"
# checkpoints must land exactly on WIN_START and WIN_END (writeControl
# timeStep fires on ABSOLUTE time index): writeInterval = WIN_START/DELTAT
# steps aligns writes for BOTH the source and the replay
WSTEPS=$(awk -v w="$WIN_START" -v dt="$DELTAT" 'BEGIN{printf "%d", w/dt+0.5}')
[ "$WSTEPS" -ge 1 ] || WSTEPS=5000

echo "[0/6] 12 s statistical validation  MODE=$MODE SIZE=$SIZE window=[$WIN_START,$WIN_END] NSTRIDE=$NSTRIDE"
# resimExtract is a function object inside libresimFoam.so (checked by
# require_tools' library probe), not a standalone binary
require_tools blockMesh pimpleFoam pimpleFoamPrecise resimInit resimCompare
[ "$MODE" = 2 ] && require_tools resimPotential resimQuantize
[ "$MODE" = 3 ] && require_tools resimQuantize resimStatic
# mirror stage [5/6]'s backend chain: matplotlib | xmgrace | gnuplot.  Warning
# on gnuplot alone told container users (matplotlib, no gnuplot) plots were
# skipped while the figures were in fact produced.
{ command -v python3 >/dev/null 2>&1 && python3 -c 'import numpy, matplotlib' 2>/dev/null; } \
    || command -v xmgrace >/dev/null 2>&1 || command -v gnuplot >/dev/null 2>&1 \
    || echo "  WARN: no plotter (matplotlib/xmgrace/gnuplot) -- .dat written, plots skipped"
rm -rf "$RUN"; mkdir -p "$RUN"/validation "$RUN"/plots
select_size "12 s source: ~day (COARSE) to weeks (VERBATIM)" "tens of GB"

# --- controlDict for the SOURCE run: 12 s, fieldAverage over the window, probes,
#     resimExtract the ghost band (mode 2) or the rim (mode 3) -------------------
mk_source_controlDict() {
    local wsteps=$WSTEPS
    local patchArgs=""
    if [ "$EXTRACT" = both ]; then
        patchArgs='extractGhostCells true; nGhostLayers 3; extractGradients true; gradientFields (p); extractVectorGradients true; vectorGradientFields (U);'
    elif [ "$MODE" = 2 ]; then patchArgs='extractGhostCells true; nGhostLayers 3;'
    else patchArgs='extractGradients true; gradientFields (p); extractVectorGradients true; vectorGradientFields (U);'; fi
    cat > "$1" <<EOF
FoamFile { version 2.0; format ascii; class dictionary; object controlDict; }
application     pimpleFoam;
startFrom       startTime;   startTime 0;
stopAt          endTime;     endTime   $TEND;
deltaT          $DELTAT;
writeControl    timeStep;    writeInterval $wsteps;   purgeWrite 2;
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

# Populate the rim frames at RIM_NSTRIDE cadence.  $1 = source rim dir,
# $2 = destination rim dir; echoes the number of frames written.
# At RIM_NSTRIDE=1 this is a plain copy of everything, nut included, i.e.
# byte-for-byte the historic behaviour.  Above 1 it keeps every Nth frame PLUS
# the two dense lookback knots after WIN_START, and omits nut (see header).
populate_rim() {
    local src=$1 dst=$2 t keep kept=0 f
    mkdir -p "$dst"
    for d in "$src"/[0-9]*; do
        [ -d "$d" ] || continue
        t=$(basename "$d")
        keep=$(awk -v t="$t" -v s="$RIM_NSTRIDE" -v dt="$DELTAT" -v w="$WIN_START" 'BEGIN{
            i=int(t/dt+0.5); w0=int(w/dt+0.5);
            print (i%s==0 || i==w0+1 || i==w0+2) ? 1 : 0 }')
        [ "$keep" = 1 ] || continue
        mkdir -p "$dst/$t"
        for f in "$d"/*; do
            [ -e "$f" ] || continue
            if [ "$RIM_NSTRIDE" -gt 1 ] && [ "$(basename "$f")" = nut ]; then continue; fi
            cp -a "$f" "$dst/$t/"
        done
        kept=$((kept+1))
    done
    echo "$kept"
}

if [ -n "$SOURCE_REUSE" ]; then
    echo "[1/6] SOURCE_REUSE: consuming source+store from $SOURCE_REUSE (no source run)"
    SRC_RUN=$(cd "$SOURCE_REUSE" && pwd)
    assert_grep "$SRC_RUN/extraction/source/log.source" '^End$' "reused source reached End"
    SRC_STORE="$SRC_RUN/extraction/store"
    [ -d "$SRC_STORE/constant/boundaryData" ] || fail "no boundaryData in reused store"
    mkdir -p "$RUN/extraction"
    ln -s "$SRC_RUN/extraction/source" "$RUN/extraction/source"
    # Selective copy: store skeleton + geometry/maps, WITHOUT any per-time
    # frame dirs -- then repopulate only this mode's frames.  Mode 2 copies
    # the band at the N-stride cadence directly (the prune expressed at copy
    # time, so the every-step band is never duplicated on disk); mode 3
    # needs every rim frame.  The reused store itself is never modified.
    # skeleton + geometry/maps + EVERY oldInternalFaces frame (both modes
    # need the rim: window ICs + rim BCs); band frames handled per mode below
    ( cd "$SRC_STORE" && find . \
        -path './constant/boundaryData/ghostCells/[0-9]*' -prune \
        -o -path './constant/boundaryData/oldInternalFaces/[0-9]*' -prune \
        -o -print ) | while read -r p; do
        if [ -d "$SRC_STORE/$p" ]; then mkdir -p "$RUN/extraction/store/$p"
        else cp -a "$SRC_STORE/$p" "$RUN/extraction/store/$p"; fi
    done
    # rim frames are repopulated at the mode's cadence (RIM_NSTRIDE=1 for
    # mode 2 reproduces the previous every-frame copy exactly)
    nrim=$(populate_rim "$SRC_STORE/constant/boundaryData/oldInternalFaces" \
                        "$RUN/extraction/store/constant/boundaryData/oldInternalFaces")
    if [ "$MODE" = 2 ]; then
        GCs="$SRC_STORE/constant/boundaryData/ghostCells"
        GCd="$RUN/extraction/store/constant/boundaryData/ghostCells"
        [ -d "$GCs" ] || fail "reused store has no ghostCells (was it extracted with EXTRACT=both or MODE=2?)"
        n=0
        for d in "$GCs"/[0-9]*; do t=$(basename "$d")
            [ "$(awk -v t="$t" -v s="$NSTRIDE" 'BEGIN{n=int(t/'"$DELTAT"'+0.5); print (n%s==0)?1:0}')" = 1 ] \
                && { cp -a "$d" "$GCd/$t"; n=$((n+1)); }
        done
        note "SOURCE_REUSE: copied $n band frames at N=$NSTRIDE cadence + $nrim rim frames (N=$RIM_NSTRIDE)"
    else
        note "SOURCE_REUSE: copied $nrim rim frames at N=$RIM_NSTRIDE cadence$([ "$RIM_NSTRIDE" -gt 1 ] && echo ' (+2 dense lookback knots, nut omitted)'), band frames skipped"
    fi
else
echo "[1/6] source run 0 -> $TEND s (fieldAverage over [$WIN_START,$WIN_END] + resimExtract window)"
make_source_case "$RUN/extraction/source"
rm -rf "$RUN/extraction/store"
mk_source_controlDict "$RUN/extraction/source/system/controlDict"
add_probes_functions "$RUN/extraction/source/system/controlDict" "$PROBES_FRAG"
(
    cd "$RUN/extraction/source"
    cp -r 0.orig 0
    run_logged log.blockMesh blockMesh
    if [ "$NPROCS" -gt 1 ]; then
        # the repo ships no decomposeParDict; generate it from NPROCS
        # (scotch: store canonicalization makes the extraction
        # decomposition-independent, so the partition needs no pinning)
        cat > system/decomposeParDict <<EOF2
FoamFile { version 2.0; format ascii; class dictionary; object decomposeParDict; }
numberOfSubdomains $NPROCS;
method scotch;
EOF2
        run_logged log.decompose decomposePar -force
        run_logged log.source mpirun -np "$NPROCS" pimpleFoam -parallel
        # reconstruct BOTH kept checkpoints: stage 3 needs WIN_START (the
        # replay's initial state), -latestTime alone only yields TEND
        run_logged log.reconstruct reconstructPar -time "$WIN_START,$TEND"
    else
        run_logged log.source pimpleFoam
    fi
)
assert_grep "$RUN/extraction/source/log.source" '^End$' "source run reached End"
fi

# --- mode-1 slice: BEFORE any compression, secure the every-step full-precision
#     band frames in [t0,t1] (strict-0 forbids lossy codecs on its input) -------
if [ -n "$M1_SLICE" ]; then
    read -r T0 T1 <<< "$M1_SLICE"
    GC1="$RUN/extraction/store/constant/boundaryData/ghostCells"
    [ -d "$GC1" ] || fail "M1_SLICE: store has no ghostCells subtree"
    rm -rf "$RUN/m1-slice"; mkdir -p "$RUN/m1-slice"
    n=0
    for d in "$GC1"/[0-9]*; do t=$(basename "$d")
        [ "$(awk -v t="$t" -v a="$T0" -v b="$T1" 'BEGIN{print (t+0>=a+0 && t+0<=b+0)?1:0}')" = 1 ] \
            && { cp -a "$d" "$RUN/m1-slice/$t"; n=$((n+1)); }
    done
    [ "$n" -gt 0 ] || fail "M1_SLICE [$T0,$T1] matched no frames"
    note "m1-slice: $n every-step full-precision band frames in [$T0,$T1] -> $RUN/m1-slice"
fi

echo "[2/6] apply the MODE=$MODE winner recipe to the store (compression)"
# the codec utilities run with -case <store>: give the store the minimal case
# skeleton they need (the extraction store carries no system/)
mkdir -p "$RUN/extraction/store/system"
[ -f "$RUN/extraction/store/system/controlDict" ] || cat > "$RUN/extraction/store/system/controlDict" <<'EOF'
FoamFile { version 2.0; format ascii; class dictionary; object controlDict; }
application none; startFrom startTime; startTime 0; stopAt endTime; endTime 1;
deltaT 1; writeControl timeStep; writeInterval 1;
EOF
STORE="$RUN/extraction/store/constant/boundaryData"
if [ "$MODE" = 2 ]; then
    GC="$STORE/ghostCells"
    # N=$NSTRIDE cadence: keep every Nth frame (cubic time interp fills the gaps)
    # ([0-9]*, not 0.*: frames past t=1 s must be pruned too -- windows like
    #  [6,12] would otherwise silently keep every step)
    for d in "$GC"/[0-9]*; do t=$(basename "$d")
        [ "$(awk -v t="$t" -v s="$NSTRIDE" 'BEGIN{n=int(t/'"$DELTAT"'+0.5); print (n%s==0)?1:0}')" = 1 ] || rm -rf "$d"; done
    note "N=$NSTRIDE store: $(ls "$GC" | grep -cE '^[0-9]') band frames kept"
    # A12+p8 needs the ghostCells cellZone, which only resimInit creates --
    # the codecs are applied to the SUBSET in stage 3 (the extraction store
    # itself stays pristine, which SOURCE_REUSE also relies on)
    note "winner A12+p8 deferred to stage 3 (needs the resimInit ghostCells zone)"
else
    C="$RUN/extraction/store"
    # Thin the rim BEFORE the codecs: quantizing frames that are about to be
    # discarded is pure waste (7501 -> 153 here).  No-op at RIM_NSTRIDE=1.
    if [ "$RIM_NSTRIDE" -gt 1 ] && [ -z "$SOURCE_REUSE" ]; then
        OIF="$C/constant/boundaryData/oldInternalFaces"
        for d in "$OIF"/[0-9]*; do t=$(basename "$d")
            [ "$(awk -v t="$t" -v s="$RIM_NSTRIDE" -v dt="$DELTAT" -v w="$WIN_START" 'BEGIN{
                  i=int(t/dt+0.5); w0=int(w/dt+0.5);
                  print (i%s==0 || i==w0+1 || i==w0+2) ? 1 : 0 }')" = 1 ] \
                || { rm -rf "$d"; continue; }
            rm -f "$d/nut"   # see header: mode 3 does not need it on the
        done                 # strided frames (storage)
        note "N=$RIM_NSTRIDE rim store: $(ls "$OIF" | grep -cE '^[0-9]') frames kept (incl. 2 dense lookback knots), nut dropped"
    fi
    resimQuantize -case "$C" -patch oldInternalFaces -field U -ncomp 3 -mant 6
    resimQuantize -case "$C" -patch oldInternalFaces -field p -ncomp 1 -mant 3
    resimStatic   -case "$C" -patch oldInternalFaces -field gradU -ncomp 3
    resimStatic   -case "$C" -patch oldInternalFaces -field gradp -ncomp 1
    note "winner: 6/3/static/static (resimQuantize U6/p3 + resimStatic gradU/gradp) @ rim N=$RIM_NSTRIDE"
fi

echo "[3/6] resimInit + replay of [$WIN_START,$WIN_END] (same fieldAverage + probes)"
rm -rf "$RUN/resimulation/subset"; mkdir -p "$RUN/resimulation"
if [ "$MODE" = 3 ] && { [ "$EXTRACT" = both ] || [ -n "$SOURCE_REUSE" ]; }; then
    # mode 3 never consumes the band frames -- exclude them from the subset
    # copy (at 12 s VERBATIM they are tens of GB).  Mode 2 copies EVERYTHING:
    # resimInit needs the oldInternalFaces frames too (window ICs + rim BCs).
    ( cd "$RUN/extraction/store" && find . -path './constant/boundaryData/ghostCells/[0-9]*' -prune -o -print ) \
    | while read -r p; do
        if [ -d "$RUN/extraction/store/$p" ]; then mkdir -p "$RUN/resimulation/subset/$p"
        else cp -a "$RUN/extraction/store/$p" "$RUN/resimulation/subset/$p"; fi
    done
else
    cp -a "$RUN/extraction/store" "$RUN/resimulation/subset"
fi
# pass DELTAT so the alias candidates are computed for THIS window (resimInit
# reads source initial fields at WIN_START-deltaT in ghost mode, e.g. 0.1998)
alias_source_times "$RUN/extraction/source" "$WIN_START" "$DELTAT"
(
    cd "$RUN/resimulation/subset"
    if [ "$MODE" = 2 ]; then
        run_logged log.resimInit resimInit -sourceCase ../../extraction/source \
            -ghostCells -nGhostLayers 3 -initialFields "(U p nut)" -overwrite
        cp "$TUT/resim/mode2-band/fvOptions-snippet.txt" system/fvOptions
        # winner A12+p8, applied HERE where the ghostCells cellZone exists
        run_logged ../../a12.log resimPotential -zone ghostCells -roundtrip -mant 12
        run_logged ../../p8.log resimQuantize -patch ghostCells -field p -ncomp 1 -mant 8
        note "winner: A12 (resimPotential -mant 12) + p8 (resimQuantize) applied to the subset"
    else
        run_logged log.resimInit resimInit -sourceCase ../../extraction/source \
            -initialFields "(U p nut)" -overwrite -mode3BC -lInf 0.04
    fi
)
fix_subset_start "$RUN/resimulation/subset" "$RUN/extraction/source" "$WIN_START" \
    "$(awk -v dt="$DELTAT" 'BEGIN{print 3*dt}')"
# replay controlDict: same window, fieldAverage over it, probes
mk_replay_controlDict() {
    cat > "$1" <<EOF
FoamFile { version 2.0; format ascii; class dictionary; object controlDict; }
application pimpleFoamPrecise;
libs (resimFoam);   // resim BC types on the rim patches need the library
startFrom startTime; startTime $WIN_START; stopAt endTime; endTime $WIN_END;
deltaT $DELTAT; writeControl timeStep; writeInterval $WSTEPS; purgeWrite 2;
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
add_probes_functions "$RUN/resimulation/subset/system/controlDict" "$PROBES_FRAG"
(
    cd "$RUN/resimulation/subset"
    if [ "$RPROCS" -gt 1 ]; then
        # Parallel replay is safe for mode-2/3: ResimBandConstraint is
        # parallel by construction (Pstream::parRun guard; gatherList +
        # broadcastList of the global OIF face centres so every rank sees the
        # same sponge geometry; reduce() on the distance range and the layer
        # census), and pimpleFoamPrecise calls correctBoundaryConditions
        # collectively on all ranks.  Only bit-exactness is lost, and
        # mode-2/3 never gate on it.  MODE=1 must leave RPROCS at 1.
        # The subset inherits the SOURCE decomposeParDict (NPROCS subdomains)
        # from resimInit, so it must be rewritten for the replay rank count.
        cat > system/decomposeParDict <<EOF2
FoamFile { version 2.0; format ascii; class dictionary; object decomposeParDict; }
numberOfSubdomains $RPROCS;
method scotch;
EOF2
        run_logged log.decomposeReplay decomposePar -force
        run_logged log.replay mpirun -np "$RPROCS" pimpleFoamPrecise -parallel
        # stage 4 samples and compares the reconstructed WIN_END fields
        run_logged log.reconstructReplay reconstructPar -latestTime
    else
        run_logged log.replay pimpleFoamPrecise
    fi
)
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
    # postProcess -dict replaces the CONTROLDICT (it would just re-run the
    # case's own functions); install the sampler as a system/ function file
    # and invoke it by name instead
    cp "$RUN/sampleDict" "$d/system/wakeSample"
    ( cd "$d" && postProcess -func wakeSample -latestTime >/dev/null 2>&1 || true )
    f=$(find "$d/postProcessing" -name 'wakeLine_*' 2>/dev/null | sort | tail -1)
    if [ -n "$f" ]; then cp "$f" "$RUN/validation/wake-$tag.dat"
    else note "sampling produced no wakeLine output for $tag (see $d)"; fi
done

# y-profile stations for plots/plot-profiles.py (ERCOFTAC UFR2-02 layout: the
# five stations of the reference figure, plus 2.0 and 6.0 used by the
# replay-comparison and phase-averaged figures).  Sampled on BOTH legs.  A
# station outside the resimulation box yields an EMPTY file on the replay leg --
# that is expected, and plot-profiles.py renders such a column with the source
# and references only rather than failing.
cat > "$RUN/profilesDict" <<'EOF'
FoamFile { version 2.0; format ascii; class dictionary; object profilesDict; }
type sets; libs (sampling); interpolationScheme cellPoint; setFormat raw;
fields (UMean UPrime2Mean);
sets
(
    xH_0.25  { type uniform; axis y; start (0.010 -0.17 0.195); end (0.010 0.17 0.195); nPoints 200; }
    xH_1.0   { type uniform; axis y; start (0.040 -0.17 0.195); end (0.040 0.17 0.195); nPoints 200; }
    xH_1.375 { type uniform; axis y; start (0.055 -0.17 0.195); end (0.055 0.17 0.195); nPoints 200; }
    xH_2.0   { type uniform; axis y; start (0.080 -0.17 0.195); end (0.080 0.17 0.195); nPoints 200; }
    xH_2.5   { type uniform; axis y; start (0.100 -0.17 0.195); end (0.100 0.17 0.195); nPoints 200; }
    xH_4.0   { type uniform; axis y; start (0.160 -0.17 0.195); end (0.160 0.17 0.195); nPoints 200; }
    xH_6.0   { type uniform; axis y; start (0.240 -0.17 0.195); end (0.240 0.17 0.195); nPoints 200; }
);
EOF
for leg in "extraction/source" "resimulation/subset"; do
    d="$RUN/$leg"
    cp "$RUN/profilesDict" "$d/system/profiles"
    ( cd "$d" && postProcess -func profiles -latestTime >/dev/null 2>&1 || true )
done

echo "[5/6] plots (PLOTTER=${PLOTTER:-auto}: matplotlib | xmgrace | gnuplot) + gate < $RSTOL"
PLOTTER=${PLOTTER:-auto}
if [ -f "$RUN/validation/wake-src.dat" ]; then
    have_mpl() { command -v python3 >/dev/null 2>&1 && python3 -c 'import numpy, matplotlib' 2>/dev/null; }
    if { [ "$PLOTTER" = matplotlib ] || [ "$PLOTTER" = auto ]; } && have_mpl; then
        RUN="$RUN" python3 "$HERE/plots/plot.py" "$RUN" && note "plots: matplotlib -> plots/*.{png,pdf}" || note "plots: matplotlib failed"
        # y-profile comparison against Lyn/Trias.  The references are optional
        # (see ../reference-data/README.md); without them the CFD curves are
        # still drawn, so this is never a hard failure.
        RUN="$RUN" python3 "$HERE/plots/plot-profiles.py" "$RUN" \
            && note "plots: profiles -> plots/profiles.{png,pdf}" \
            || note "plots: plot-profiles.py failed (references are optional; see reference-data/README.md)"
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
