#!/bin/bash
# mode2-band/resimulation/run.sh - build the mode-2 window case from the
# shared store (resimInit -ghostCells) and replay it with the band+sponge
# fvOptions on pimpleFoamPrecise (stock pimpleFoam lacks
# fvOptions.constrain(pEqn): the p-band would be silently inert).
set -euo pipefail
cd "$(dirname "$0")/.."
source ../common/lib.sh
source ../common/shared-store.sh
pin_omp 1
require_tools
require_precise

W="$TSG_RIG/mode2"
rm -rf "$W"
mkdir -p "$W"
cp -a "$SHARED_STORE" "$W/case"
cd "$W/case"

# The store carries FO-written mode-3 ICs (ROI-only mesh) at the 3rd frame;
# mode 2 recreates a LARGER mesh (ROI+band) and extracts its own ICs at t=0.
# Drop the store IC dir so no mis-sized fields linger in the case.
rm -rf ./0.*/

note "resimInit (ghost band, 3 layers) from the cylinder store"
resimInit -sourceCase "$SHARED_SRC" -ghostCells -nGhostLayers 3 \
          -initialFields "(U p k omega nut)" -overwrite \
          > log.resimInit 2>&1 || fail "resimInit failed (see $W/case/log.resimInit)"

# resimInit derives the subset start dir from the extraction metadata in a
# FIXED-format name; normalize to the source's start dir name and fix the
# documented traps (timeFormat general, fixed dt, window end).
[ -d 0.00000000 ] && mv 0.00000000 0
[ -d 0 ] || fail "no start time dir after resimInit"
sed -i -e 's|^startTime.*|startTime       0;|' \
       -e "s|^endTime.*|endTime         $M23_END;|" \
       -e 's|^timeFormat.*|timeFormat      general;|' \
       -e 's|^timePrecision.*|timePrecision   8;|' \
       -e "s|^writeInterval.*|writeInterval   $((M23_NSTEPS / 2));|" \
       -e 's|^adjustTimeStep.*|adjustTimeStep  no;|' \
       system/controlDict
assert_fixed_dt "$W/case"
assert_timeformat_general "$W/case"

# pRef trap: resimInit puts pRefPoint at the window centre, which for the TSG
# sits ON the machine axis inside the precessing vortex rope. Move it to a
# wall-adjacent quiet point (near probe MG1 on the cone wall).
sed -i 's|pRefPoint.*;|pRefPoint       (0.054 0 0.172);|' system/fvSolution
grep -q "pRefPoint" system/fvSolution || fail "no pRefPoint in subset fvSolution"

# uniform/time mirror check (pair state law, resimInit(1)): present in the
# subset start iff present in the source start.
if [ -e "$SHARED_SRC/0/uniform/time" ]; then
    [ -e 0/uniform/time ] || fail "resimInit did not mirror uniform/time into the subset"
else
    [ ! -e 0/uniform/time ] || fail "subset has uniform/time but the source start does not"
fi
state_law_check "$SHARED_SRC" "$W/case" 0

# fvOptions from the tutorial snippet (single source of truth), fixed up:
#  - FoamFile header prepended (a headerless fvOptions is SILENTLY ignored -
#    the vacuous-PASS lesson);
#  - snippet's draft 'fieldName X;' key -> the implemented 'fields ( X );';
#  - dataDir added (required by the constraint, absent from the snippet);
#  - sponge true added (the snippet documents sponge tuning but the code
#    default is sponge false).
write_fvoptions system/fvOptions "$TUT_DIR/resim/mode2-band/fvOptions-snippet.txt" \
    -e 's|fieldName[[:space:]]*\([a-zA-Z]*\);|fields          ( \1 );|' \
    -e '/cellZone        ghostCells;/a\    dataDir         "constant/boundaryData";' \
    -e '/spongeMinWeight 0.3;/a\    sponge          true;' \
    -e 's|^//.*||'

note "mode-2 replay: pimpleFoamPrecise, $M23_NSTEPS steps on the window"
pimpleFoamPrecise > log.m2 2>&1 || fail "mode-2 replay failed (see $W/case/log.m2)"
assert_end log.m2
note "mode-2 replay done"
