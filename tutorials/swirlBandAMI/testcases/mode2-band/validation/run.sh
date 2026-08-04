#!/bin/bash
# mode2-band/validation/run.sh - activation evidence + resimCompare -zones
# RMS report + verdict. A run without activation proof is NOT a pass.
set -euo pipefail
cd "$(dirname "$0")/.."
source ../common/lib.sh
source ../common/shared-store.sh
pin_omp 1
require_tools
MODE=tsg-mode2-band
W="$TSG_RIG/mode2/case"
LOG="$W/log.m2"

[ -f "$LOG" ] || verdict_fail "$MODE" "no replay log at $LOG"

# ---- anti-vacuity guards -------------------------------------------------
# endpoint written in BOTH members (a verdict about a run that never got
# there is void):
assert_endpoint "$SHARED_SRC" "$M23_END"
assert_endpoint "$W" "$M23_END"
assert_end "$LOG"

# ---- activation evidence -------------------------------------------------
NV=$(grep -c "Selecting finite volume options type vectorResimBandConstraint" "$LOG" || true)
NS=$(grep -c "Selecting finite volume options type scalarResimBandConstraint" "$LOG" || true)
NR=$(grep -c "ResimBandConstraint" "$LOG" || true)
grep -q "sponge relax range" "$LOG" || verdict_fail "$MODE" "no 'sponge relax range' line: sponge geometry never initialized"
for name in bandU bandP bandK bandOmega; do
    grep -q "^$name$\|^$name\b" "$W/system/fvOptions" \
        || verdict_fail "$MODE" "constraint $name missing from materialized fvOptions"
    grep -q "Source: $name" "$LOG" \
        || verdict_fail "$MODE" "constraint $name never constructed at runtime (no 'Source: $name' in log)"
done
[ "$NV" -eq 1 ] && [ "$NS" -eq 3 ] \
    || verdict_fail "$MODE" "expected 1 vector + 3 scalar band constraints, log shows $NV + $NS (headerless/ignored fvOptions?)"
NMAP=$(grep -c "ghost cell mappings" "$LOG" || true)
[ "$NMAP" -ge 4 ] || verdict_fail "$MODE" "constraints did not read the ghostCellMap"

# ---- resimCompare -zones RMS report -------------------------------------
cd "$TSG_RIG"
rm -f mode2/cmp-mid.txt mode2/cmp-end.txt
resimCompare -source "$SHARED_SRC" -window "$W" -time "$M23_MID" \
    -fields "(U p k omega)" -zones > mode2/cmp-mid.txt 2>&1 || true
resimCompare -source "$SHARED_SRC" -window "$W" -time "$M23_END" \
    -fields "(U p k omega)" -zones > mode2/cmp-end.txt 2>&1 || true
echo "---- resimCompare @ $M23_MID (mid-window) ----"
cat mode2/cmp-mid.txt
echo "---- resimCompare @ $M23_END (endpoint) ----"
cat mode2/cmp-end.txt

grep -q "max|diff|" mode2/cmp-end.txt || verdict_fail "$MODE" "resimCompare produced no report"
if grep -qi "nan\|non-finite" mode2/cmp-end.txt; then
    verdict_fail "$MODE" "non-finite differences at $M23_END"
fi

# rms_of FIELD FILE ZONE -> the rms|diff| number of the zone line after the field line
rms_of() {
    sed -n "/^  $1:/,/^  [a-z]/p" "$2" | grep "$3" | head -1 \
        | sed -e 's/.*rms|diff| = //' -e 's/ .*//'
}
URMS=$(rms_of U     mode2/cmp-end.txt interior)
PRMS=$(rms_of p     mode2/cmp-end.txt interior)
KRMS=$(rms_of k     mode2/cmp-end.txt interior)
WRMS=$(rms_of omega mode2/cmp-end.txt interior)
UBAND=$(rms_of U    mode2/cmp-end.txt band)
[ -n "$URMS" ] || verdict_fail "$MODE" "could not parse U interior rms from the report"

# sanity gate: a short-window replay must track the source closely
# (U scale in the cone is ~3-8 m/s). This catches divergence/vacuity, it is
# not a physics acceptance claim.
lt_num() {  # a < b for decimal strings, pure shell via sort -g
    [ "$(printf '%s\n%s\n' "$1" "$2" | sort -g | head -1)" = "$1" ] && [ "$1" != "$2" ]
}
lt_num "$URMS" "0.5" || verdict_fail "$MODE" "U interior rms=$URMS >= 0.5 m/s at $M23_END (window not tracking source)"

verdict_pass "$MODE" "activation 1+3 constraints, $NR ResimBandConstraint lines; interior rms@$M23_END: U=$URMS p=$PRMS k=$KRMS omega=$WRMS; band U rms=$UBAND"
