#!/bin/bash
# mode1-strict0/extraction/run.sh - the DUMP run: frozen-rotor TSG source on
# pimpleFoamPrecise with the resimExtract cylinder FO (ghost band, 3 layers)
# plus g3OnlyDump per-step converged band frames into the future subset store.
set -euo pipefail
cd "$(dirname "$0")/.."
source ../common/lib.sh
pin_omp 4                    # threads-only parallelism; pair runs SAME width
require_tools
require_precise
df_guard 8
prepare_source_base

M1_NSTEPS=$((3 * LONGER))
M1_END=$(time_name "$M1_NSTEPS")
DUMP="$TSG_RIG/mode1/dump"
SUBSET="$TSG_RIG/mode1/subset"

rm -rf "$TSG_RIG/mode1"
mkdir -p "$TSG_RIG/mode1"

# Frozen rotor: strict-0 needs a static mesh - the moving exterior
# (correctPhi/meshPhi state) has no counterpart in the static window replay.
make_source_case "$DUMP" frozen
mk_controldict "$DUMP" "$M1_END" 1
# Cylinder FO from the tutorial dict; nut joins the ghost store (its
# recomputation stencil does not close at the band edge); initialFields
# stays empty - the subset extracts its ICs itself (resimInit ghost mode).
append_extraction_fo "$DUMP" "$SUBSET" "$TSG_DT" "1.0" \
    -e 's|fields          ( U p k omega );|fields          ( U p k omega nut );|'
sed "s|__SUBSET_GHOST_DIR__|$SUBSET/constant/boundaryData/ghostCells|" \
    extraction/fvSolution.dump > "$DUMP/system/fvSolution"

assert_fixed_dt "$DUMP"
assert_timeformat_general "$DUMP"

note "dump run: pimpleFoamPrecise (frozen rotor), $M1_NSTEPS steps, OMP=$OMP_NUM_THREADS"
( cd "$DUMP" && pimpleFoamPrecise > log.dump 2>&1 ) \
    || fail "dump run failed (see $DUMP/log.dump)"
assert_end "$DUMP/log.dump"
assert_endpoint "$DUMP" "$M1_END"

NFR=$(ls -d "$SUBSET/constant/boundaryData/ghostCells/"0.*/ 2>/dev/null | wc -l)
[ "$NFR" -eq "$M1_NSTEPS" ] || fail "dump wrote $NFR ghost frames (expected $M1_NSTEPS)"
for f in U p k omega nut; do
    [ -f "$SUBSET/constant/boundaryData/ghostCells/$M1_END/$f" ] \
        || fail "ghost frame $M1_END lacks $f"
done
note "dump complete: $NFR frames with U p k omega nut"
