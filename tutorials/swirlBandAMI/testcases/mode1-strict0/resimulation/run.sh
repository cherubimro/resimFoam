#!/bin/bash
# mode1-strict0/resimulation/run.sh - build and run the CONGRUENT PAIR:
#   subset  : window replay, reduced MUMPS direct solves, band Dirichlet
#   re-run  : full-domain source restart, SAME reduced solves (g3Congruent)
# Both serial processes at the SAME OMP_NUM_THREADS (same-width law); run
# SEQUENTIALLY (MUMPS factor storage - one member at a time in RAM).
set -euo pipefail
cd "$(dirname "$0")/.."
source ../common/lib.sh
pin_omp 4
require_tools
require_precise

M1_NSTEPS=$((3 * LONGER))
M1_END=$(time_name "$M1_NSTEPS")
DUMP="$TSG_RIG/mode1/dump"
SUBSET="$TSG_RIG/mode1/subset"
RERUN="$TSG_RIG/mode1/rerun"
[ -d "$SUBSET/constant/boundaryData/ghostCells" ] || fail "no dump store (run extraction/run.sh first)"

# ---- subset member -------------------------------------------------------
cd "$SUBSET"
note "resimInit (ghost band, 3 layers) on the dump store"
resimInit -sourceCase "$DUMP" -ghostCells -nGhostLayers 3 \
          -initialFields "(U p k omega nut)" -overwrite \
          > log.resimInit 2>&1 || fail "resimInit failed (see $SUBSET/log.resimInit)"
[ -d 0.00000000 ] && mv 0.00000000 0
[ -d 0 ] || fail "no start dir after resimInit"

sed -i -e 's|^startTime.*|startTime       0;|' \
       -e "s|^endTime.*|endTime         $M1_END;|" \
       -e 's|^timeFormat.*|timeFormat      general;|' \
       -e 's|^timePrecision.*|timePrecision   8;|' \
       -e 's|^writeInterval.*|writeInterval   1;|' \
       -e 's|^adjustTimeStep.*|adjustTimeStep  no;|' \
       system/controlDict
grep -q "pimpleFoam" system/controlDict || fail "controlDict lost the solver entry"
sed -i 's|^application.*|application     pimpleFoamPrecise;|' system/controlDict
assert_fixed_dt "$SUBSET"
assert_timeformat_general "$SUBSET"

cp "$TESTCASES_DIR/mode1-strict0/resimulation/fvSolution.subset" system/fvSolution
cp "$TESTCASES_DIR/mode1-strict0/resimulation/fvOptions.komega" system/fvOptions

# ---- re-run member -------------------------------------------------------
make_source_case "$RERUN" frozen
mk_controldict "$RERUN" "$M1_END" 1
sed -i 's|^application.*|application     pimpleFoamPrecise;|' "$RERUN/system/controlDict"
sed "s|__SUBSET_GHOST_DIR__|$SUBSET/constant/boundaryData/ghostCells|" \
    "$TESTCASES_DIR/mode1-strict0/resimulation/fvSolution.rerun" \
    > "$RERUN/system/fvSolution"
cd "$TESTCASES_DIR/mode1-strict0"

# ghostCells cellZone (labels = the store's sourceGhostCells), replacing the
# rotor zone file. The polyMesh files are HARDLINKED from source-base: unlink
# first so the zone write cannot truncate the shared inode.
rm -f "$RERUN/constant/polyMesh/cellZones"
resimCompare -window "$SUBSET" -writeSourceZone "$RERUN" \
    || fail "writeSourceZone failed"

# fvOptions data shadow: the constraint on THIS member must map data by
# SOURCE cell labels. Its dataDir gets frames via symlinks and a
# ghostCellMap that is the store's sourceGhostCells list (data order ->
# source cell labels); the subset's own ghostCellMap must NOT be visible
# here (it maps to subset-mesh indices).
GD="$RERUN/constant/boundaryData/ghostCells"
mkdir -p "$GD"
cp "$SUBSET/constant/boundaryData/ghostCells/sourceGhostCells" "$GD/ghostCellMap"
for d in "$SUBSET/constant/boundaryData/ghostCells/"0.*/; do
    ln -sfn "$d" "$GD/$(basename "$d")"
done
cp "$TESTCASES_DIR/mode1-strict0/resimulation/fvOptions.komega" "$RERUN/system/fvOptions"

# ---- pair state law (three state laws, applied to ALL fields) ------------
# both-or-neither at the start dirs: *_0 (incl. k_0/omega_0/nut_0), phi,
# uniform/time. Fresh t=0 starts carry none on either member.
state_law_check "$RERUN" "$SUBSET" 0
assert_fixed_dt "$RERUN"
assert_timeformat_general "$RERUN"

# ---- run the pair sequentially at the same width -------------------------
# Leg-start stamps: validation's anti-vacuity guard requires the endpoint
# fields of EACH member to be newer than that member's stamp, so a verdict
# can never be computed from stale time dirs of an earlier run.
touch "$SUBSET/.leg-start"
note "pair member 1/2: subset (reduced direct solves), OMP=$OMP_NUM_THREADS"
( cd "$SUBSET" && pimpleFoamPrecise > log.subset 2>&1 ) \
    || fail "subset member failed (see $SUBSET/log.subset)"
assert_end "$SUBSET/log.subset"
rm -rf "$SUBSET/mumps_debug"       # hardcoded step-1 debug dump (~0.7 GB)

touch "$RERUN/.leg-start"
note "pair member 2/2: congruent source re-run, OMP=$OMP_NUM_THREADS"
( cd "$RERUN" && pimpleFoamPrecise > log.rerun 2>&1 ) \
    || fail "re-run member failed (see $RERUN/log.rerun)"
assert_end "$RERUN/log.rerun"
rm -rf "$RERUN/mumps_debug"
note "pair complete"
