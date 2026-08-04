#!/bin/bash
# mode3-shell/resimulation/run.sh - build the mode-3 window case (rim mixed
# BCs on the two cylinder discs, no ghost band) and replay it on STOCK
# pimpleFoam. resimInit -mode3BC writes the production rim BCs directly:
#   U     resimValue    (advective/non-reflecting value table + gradU arm)
#   p     resimPressure (Robin Dirichlet/Neumann fluxMagnitude blend + gradp)
#   k,w   resim value tables (Experiment-0 variant A: value arm only; see
#         ../../resim/mode3-face/boundaryField-snippets.txt for variant B)
set -euo pipefail
cd "$(dirname "$0")/.."
source ../common/lib.sh
source ../common/shared-store.sh
pin_omp 1
require_tools

# lInf: relaxation length of the resimValue U rim BC. Large (>= 10, i.e.
# effectively pure Sommerfeld) for strongly swirling flows - a small lInf
# drains angular momentum through the discs (resimInit(1)).
M3_LINF="${M3_LINF:-10}"

W="$TSG_RIG/mode3"
rm -rf "$W"
mkdir -p "$W"
cp -a "$SHARED_STORE" "$W/case"
cd "$W/case"

note "resimInit (-mode3BC -lInf $M3_LINF) from the cylinder store"
resimInit -sourceCase "$SHARED_SRC" -mode3BC -lInf "$M3_LINF" \
          -initialFields "(U p k omega nut)" -overwrite \
          > log.resimInit 2>&1 || fail "resimInit failed (see $W/case/log.resimInit)"

# The mode-3 usable window is clipped by the cubic interpolation buffers:
# [3rd frame, (N-2)th frame]. resimInit derives both; verify against the
# expected values instead of overriding.
grep -Eq "^startTime[[:space:]]+$M3_START;" system/controlDict \
    || fail "mode-3 startTime != $M3_START (see system/controlDict)"
grep -Eq "^endTime[[:space:]]+$M3_END;" system/controlDict \
    || fail "mode-3 endTime != $M3_END (see system/controlDict)"

# Trap fixes: timeFormat general (fixed breaks the FO-written IC dir lookup
# and the BC table time dirs), fixed dt asserted, write at every step (the
# window is short).
sed -i -e 's|^timeFormat.*|timeFormat      general;|' \
       -e 's|^timePrecision.*|timePrecision   8;|' \
       -e 's|^writeInterval.*|writeInterval   1;|' \
       -e 's|^adjustTimeStep.*|adjustTimeStep  no;|' \
       system/controlDict
assert_fixed_dt "$W/case"
assert_timeformat_general "$W/case"

# ICs: written by the serial extraction FO itself at the 3rd frame
# (cubic-safe start) - resimInit cannot re-subset them when it reuses the
# store mesh. Verify they are present and carry the full field set.
for f in U p k omega nut; do
    [ -f "$M3_START/$f" ] || fail "store IC $M3_START/$f missing (extraction ran without initialFields?)"
done

# uniform/time mirror check (pair state law): mirrored iff the source start
# dir has one.
if [ -e "$SHARED_SRC/$M3_START/uniform/time" ]; then
    [ -e "$M3_START/uniform/time" ] || fail "uniform/time not mirrored into $M3_START"
else
    [ ! -e "$M3_START/uniform/time" ] || fail "window has uniform/time but source $M3_START does not"
fi
state_law_check "$SHARED_SRC" "$W/case" "$M3_START"

# pRef trap: keep the reference OFF the machine axis (vortex-rope core).
# (resimPressure's Dirichlet arm fixes the level; the pRef is a fallback.)
sed -i 's|pRefPoint.*;|pRefPoint       (0.054 0 0.172);|' system/fvSolution

# omega FPE guard: resimInit's BC-copy step stubs binary patch values as
# 'uniform 0'. kOmegaSSTSAS's CONSTRUCTOR divides by omega on every patch
# (F2/F23 blending) BEFORE any wall function or resim table refreshes the
# values, so a zero-valued omega patch SIGFPEs at startup. Floor the omega
# IC patch values to 1 (they are overwritten at the first updateCoeffs).
sed -i 's/value           uniform 0;/value           uniform 1;/' "$M3_START/omega"

# BC sanity before running: rim types as written by -mode3BC.
grep -q "resimValue" "$M3_START/U" || fail "0/U rim BC is not resimValue"
grep -q "resimPressure" "$M3_START/p" || fail "0/p rim BC is not resimPressure"

note "mode-3 replay: stock pimpleFoam, $M3_START -> $M3_END"
pimpleFoam > log.m3 2>&1 || fail "mode-3 replay failed (see $W/case/log.m3)"
assert_end log.m3
note "mode-3 replay done"
