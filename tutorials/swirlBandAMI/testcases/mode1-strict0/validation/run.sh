#!/bin/bash
# mode1-strict0/validation/run.sh - the HARD gate: resimCompare chain mode
# (per-step pair strict-0 sweep + final-step 64-bit word identity + the
# ungated solver-noise reference vs the dump), fields U p k omega nut.
# PASS if and only if the pair closes to exact 0.0.
set -euo pipefail
cd "$(dirname "$0")/.."
source ../common/lib.sh
pin_omp 4
require_tools
MODE=tsg-mode1-strict0

M1_NSTEPS=$((3 * LONGER))
M1_END=$(time_name "$M1_NSTEPS")
DUMP="$TSG_RIG/mode1/dump"
SUBSET="$TSG_RIG/mode1/subset"
RERUN="$TSG_RIG/mode1/rerun"

[ -f "$SUBSET/log.subset" ] || verdict_fail "$MODE" "no subset log"
[ -f "$RERUN/log.rerun" ]   || verdict_fail "$MODE" "no re-run log"

# ---- anti-vacuity guards -------------------------------------------------
assert_endpoint "$SUBSET" "$M1_END"
assert_endpoint "$RERUN" "$M1_END"
assert_endpoint "$DUMP" "$M1_END"
assert_end "$SUBSET/log.subset"
assert_end "$RERUN/log.rerun"

# Freshness guard (added after the 2026-07-25 phantom-PASS incident: a
# verdict must never be computed from time dirs that the just-completed
# pair legs did not themselves write). Each member's endpoint fields must
# be NEWER than the leg-start stamp resimulation/run.sh touched right
# before launching that member; the compared identities and mtimes are
# echoed into the log for the record.
for M in "$SUBSET" "$RERUN"; do
    [ -f "$M/.leg-start" ] || verdict_fail "$MODE" "$M/.leg-start missing (resimulation stage too old for the freshness guard?)"
    for f in U p k omega nut; do
        [ "$M/$M1_END/$f" -nt "$M/.leg-start" ] \
            || verdict_fail "$MODE" "STALE ENDPOINT: $M/$M1_END/$f is not newer than $M/.leg-start - refusing to gate on fields the pair legs did not write"
    done
done
note "freshness guard OK - compared endpoint dirs:"
stat -c '==   %y  %n' "$SUBSET/.leg-start" "$SUBSET/$M1_END/U" \
                      "$RERUN/.leg-start" "$RERUN/$M1_END/U"
[ "$(readlink -f "$SUBSET")" != "$(readlink -f "$RERUN")" ] \
    || verdict_fail "$MODE" "subset and re-run resolve to the SAME directory"

# same-width law: the OpenMP banner must match across the pair
WS=$(grep -i "openmp" "$SUBSET/log.subset" | head -1 || true)
WR=$(grep -i "openmp" "$RERUN/log.rerun" | head -1 || true)
[ -n "$WS" ] || verdict_fail "$MODE" "no OpenMP width banner in subset log"
[ "$WS" = "$WR" ] || verdict_fail "$MODE" "OpenMP width mismatch across pair: [$WS] vs [$WR]"

# activation evidence: g3 machinery + the SST-SAS k/omega band constraints
for L in "$SUBSET/log.subset" "$RERUN/log.rerun"; do
    NS=$(grep -c "Selecting finite volume options type scalarResimBandConstraint" "$L" || true)
    [ "$NS" -eq 2 ] || verdict_fail "$MODE" "$L: expected 2 scalar band constraints (k, omega), found $NS"
    grep -q "Source: bandK" "$L" && grep -q "Source: bandOmega" "$L" \
        || verdict_fail "$MODE" "$L: bandK/bandOmega never constructed at runtime"
    grep -qi "MUMPS" "$L" || verdict_fail "$MODE" "$L: no MUMPS activity - direct solver never engaged"
    grep -q "g3FluxReset" "$L" || verdict_fail "$MODE" "$L: g3FluxReset never initialized"
done
grep -q "g3Congruent\|Source re-run\|congruent" "$RERUN/log.rerun" \
    || note "WARNING: no explicit congruent-mode banner found in re-run log (continuing on solve evidence)"

# sourceWallDist activation evidence (the FROZEN WALL-DISTANCE remedy that
# closed the shadowing blocker): imposed on the SUBSET member; intentionally
# ABSENT on the re-run - its native full-mesh meshWave y IS the stored y,
# which the y-law gate below verifies bitwise.
grep -q "sourceWallDist: frozen source wall-distance imposed" "$SUBSET/log.subset" \
    || verdict_fail "$MODE" "subset log: sourceWallDist remedy never engaged (fvSolution.subset must set sourceWallDist true)"
if grep -q "sourceWallDist: frozen source wall-distance imposed" "$RERUN/log.rerun"; then
    verdict_fail "$MODE" "re-run log: sourceWallDist unexpectedly active (the recipe imposes it on the subset only; both-or-neither applies to the EFFECTIVE y, which the y-law gate checks)"
fi

# ---- wall-distance state law (effective-y symmetry across the pair) ------
# subset/0/yWallDist = the frozen-source y the solver imposes at startup,
# reproduced OUTSIDE the solver by the standalone writeStoredWallDist tool
# (same store files, same mapping, pure copies). The re-run's native y
# comes from the shipped writeWallDist tool. Exact 0.0 (band AND interior)
# proves the store->mesh mapping is total AND that stored y == the re-run's
# recomputed meshWave y on the same mesh. If this ever breaks: set
# sourceWallDist true on BOTH members.
# (STANDALONE on purpose - 2026-07-25 incident: an in-solver evidence write
# changed the compiled numerics of the g3Congruent path by 1 ULP; the
# solver image must never carry diagnostic-only code.)
for tool in writeWallDist writeStoredWallDist; do
    if ! command -v $tool >/dev/null; then
        ( cd "$TESTCASES_DIR/common/$tool" && wmake > /dev/null 2>&1 ) || true
    fi
    command -v $tool >/dev/null || verdict_fail "$MODE" "$tool tool unavailable (wmake failed?)"
done
( cd "$SUBSET" && writeStoredWallDist > log.yswd 2>&1 ) \
    || verdict_fail "$MODE" "writeStoredWallDist failed on the subset member"
grep -q "mapping sourceCellMap" "$SUBSET/log.yswd" \
    || verdict_fail "$MODE" "writeStoredWallDist did not map through sourceCellMap"
[ -f "$SUBSET/0/yWallDist" ] || verdict_fail "$MODE" "subset/0/yWallDist missing (writeStoredWallDist)"
( cd "$RERUN" && writeWallDist > log.ywd 2>&1 ) \
    || verdict_fail "$MODE" "writeWallDist failed on the re-run member"
cd "$TSG_RIG/mode1"
if ! resimCompare -source "$RERUN" -window "$SUBSET" -time 0 \
        -fields "(yWallDist)" -zones > cmp-y.txt 2>&1; then
    grep -E "yWallDist|band|interior" cmp-y.txt | sed 's/^/  [y-law] /'
    verdict_fail "$MODE" "wall-distance state law BROKEN: subset effective y != re-run native y (see cmp-y.txt); a stored/native divergence needs sourceWallDist on BOTH members (both-or-neither)"
fi
grep -E "yWallDist|band|interior" cmp-y.txt | sed 's/^/  [y-law] /'
note "wall-distance state law OK: pair effective y bit-identical"

# ---- the hard gate -------------------------------------------------------
cd "$TSG_RIG/mode1"
rm -f cmp-chain.txt
set +e
resimCompare -chain -source "$RERUN" -window "$SUBSET" -dump "$DUMP" \
    -fields "(U p k omega nut)" -zones > cmp-chain.txt 2>&1
RC=$?
set -e
cat cmp-chain.txt

if [ "$RC" -eq 0 ]; then
    verdict_pass "$MODE" "congruent pair EXACT 0.0: strict-0 at all $M1_NSTEPS steps + final step bit-identical (fields U p k omega nut; frozen rotor, SST-SAS with k/omega band Dirichlet + unitDiagDirichlet + frozen source wall-distance sourceWallDist)"
    exit 0
fi

# ---- pair did not close: run the diagnosis battery -----------------------
echo ""
echo "pair did not close to exact 0.0 - diagnosis battery:"

# (1) IC congruence (the both-or-neither bisection step)
resimCompare -source "$RERUN" -window "$SUBSET" -time 0 \
    -fields "(U p k omega nut)" > cmp-ic.txt 2>&1 || true
IC0=$(grep -c "STRICT-0: PASS" cmp-ic.txt || true)
grep -E "max\|diff\|" cmp-ic.txt | sed 's/^/  [IC t=0] /'

# (2) wall-distance shadowing evidence: the window mesh cannot see walls
# OUTSIDE the window, so band cells whose nearest wall lies outside get a
# DIFFERENT wallDist y than the source - the SST-SAS blending functions
# (F1/F2) at those band cells leak into the shared interior-band face
# diffusivities. Build the shipped dump tool on demand and compare.
if ! command -v writeWallDist >/dev/null; then
    ( cd "$TESTCASES_DIR/common/writeWallDist" && wmake > /dev/null 2>&1 ) || true
fi
YDIAG=""
if command -v writeWallDist >/dev/null; then
    ( cd "$SUBSET" && writeWallDist > log.ywd 2>&1 ) || true
    ( cd "$RERUN" && writeWallDist > log.ywd 2>&1 ) || true
    resimCompare -source "$RERUN" -window "$SUBSET" -time 0 \
        -fields "(yWallDist)" -zones > cmp-y.txt 2>&1 || true
    grep -E "yWallDist|band|interior" cmp-y.txt | sed 's/^/  [wallDist] /'
    YBAND=$(sed -n '/yWallDist/,$p' cmp-y.txt | grep band | head -1 \
        | sed -e 's/.*max|diff| = //' -e 's/ .*//')
    YINT=$(sed -n '/yWallDist/,$p' cmp-y.txt | grep interior | head -1 \
        | sed -e 's/.*max|diff| = //' -e 's/ .*//')
    [ -n "$YBAND" ] && YDIAG="band y max|diff|=$YBAND, interior y max|diff|=$YINT"
fi

# (3) signature classification
S1=$(grep "^\[pair\] " cmp-chain.txt | head -1)
WORST=$(grep "^\[pair\] strict-0" cmp-chain.txt | sed -e 's/.*worst //' -e 's/)//')
UP_EXACT=no
echo "$S1" | grep -q "U_max=0.000e+00 p_max=0.000e+00" && UP_EXACT=yes

echo ""
echo "classification (strict0-recipe.md + TSG SST-SAS findings):"
echo "  growing impulse from step 1        -> phi-IC asymmetry (both-or-neither law)"
echo "  decaying step-1 pressure impulse   -> step-1 ddt/timeIndex asymmetry"
echo "  U/p exact at step 1, k/omega noise at band-adjacent interior cells,"
echo "  interior wallDist exact but band wallDist macroscopic"
echo "                                     -> SST-SAS WALL-DISTANCE SHADOWING"
echo "                                        (walls outside the window are"
echo "                                        invisible to the subset meshWave;"
echo "                                        band F1/F2(y) leaks through the"
echo "                                        interior-band face diffusivities)"

if [ "$UP_EXACT" = yes ] && [ "$IC0" -ge 1 ]; then
    verdict_fail "$MODE" "shadowing-like signature DESPITE the sourceWallDist remedy (ICs exact 0.0; step-1 U/p exact 0.0; $YDIAG; worst pair residual $WORST) - the y-law gate passed, so suspect a SECOND y-adjacent mechanism (e.g. rim-patch boundary values in F1/F2, or a store/mapping defect) - see README KNOWN RESULT history"
else
    verdict_fail "$MODE" "pair did not close AND the signature does not match the (remedied) shadowing blocker (worst $WORST; step-1: $S1) - investigate before trusting"
fi
