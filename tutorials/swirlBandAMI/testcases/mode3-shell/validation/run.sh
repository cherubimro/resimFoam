#!/bin/bash
# mode3-shell/validation/run.sh - BC activation evidence + resimCompare RMS
# report (window vs source through the serial store's sourceCellMap) +
# verdict. Mode 3 has no ghost band, so there is no -zones split here
# (that diagnostic belongs to the band modes).
set -euo pipefail
cd "$(dirname "$0")/.."
source ../common/lib.sh
source ../common/shared-store.sh
pin_omp 1
require_tools
MODE=tsg-mode3-shell
W="$TSG_RIG/mode3/case"
LOG="$W/log.m3"

[ -f "$LOG" ] || verdict_fail "$MODE" "no replay log at $LOG"

# ---- anti-vacuity guards -------------------------------------------------
assert_endpoint "$SHARED_SRC" "$M3_END"
assert_endpoint "$W" "$M3_END"
assert_end "$LOG"

# ---- activation evidence -------------------------------------------------
# BC types in the case files:
grep -q "resimValue" "$W/$M3_START/U" || verdict_fail "$MODE" "0/U rim BC is not resimValue"
grep -q "resimPressure" "$W/$M3_START/p" || verdict_fail "$MODE" "0/p rim BC is not resimPressure"
KTYPE=$(sed -n '/oldInternalFaces/,/}/p' "$W/$M3_START/k" | grep "type" | head -1 | tr -s ' ' | cut -d' ' -f3 | tr -d ';')
WTYPE=$(sed -n '/oldInternalFaces/,/}/p' "$W/$M3_START/omega" | grep "type" | head -1 | tr -s ' ' | cut -d' ' -f3 | tr -d ';')
# Runtime activation in the log (the BCs announce themselves when they load
# the store tables):
NBC=$(grep -c "resim BC on patch oldInternalFaces" "$LOG" || true)
NPR=$(grep -c "resimPressure: Found" "$LOG" || true)
[ "$NBC" -ge 1 ] || verdict_fail "$MODE" "no 'resim BC on patch oldInternalFaces' in log - rim value BCs never activated"
[ "$NPR" -ge 1 ] || verdict_fail "$MODE" "no 'resimPressure: Found' in log - rim pressure BC never activated"

# ---- resimCompare RMS report --------------------------------------------
cd "$TSG_RIG"
rm -f mode3/cmp-mid.txt mode3/cmp-end.txt
resimCompare -source "$SHARED_SRC" -window "$W" -time "$M3_MID" \
    -fields "(U p k omega)" > mode3/cmp-mid.txt 2>&1 || true
resimCompare -source "$SHARED_SRC" -window "$W" -time "$M3_END" \
    -fields "(U p k omega)" > mode3/cmp-end.txt 2>&1 || true
echo "---- resimCompare @ $M3_MID (mid-window) ----"
cat mode3/cmp-mid.txt
echo "---- resimCompare @ $M3_END (endpoint) ----"
cat mode3/cmp-end.txt

grep -q "max|diff|" mode3/cmp-end.txt || verdict_fail "$MODE" "resimCompare produced no report"
if grep -qi "nan\|non-finite" mode3/cmp-end.txt; then
    verdict_fail "$MODE" "non-finite differences at $M3_END"
fi

rms_of() {
    grep "^  $1:" "$2" | head -1 | sed -e 's/.*rms|diff| = //' -e 's/ .*//'
}
URMS=$(rms_of U     mode3/cmp-end.txt)
PRMS=$(rms_of p     mode3/cmp-end.txt)
KRMS=$(rms_of k     mode3/cmp-end.txt)
WRMS=$(rms_of omega mode3/cmp-end.txt)
[ -n "$URMS" ] || verdict_fail "$MODE" "could not parse U rms from the report"

lt_num() {
    [ "$(printf '%s\n%s\n' "$1" "$2" | sort -g | head -1)" = "$1" ] && [ "$1" != "$2" ]
}
lt_num "$URMS" "0.5" || verdict_fail "$MODE" "U rms=$URMS >= 0.5 m/s at $M3_END (window not tracking source)"

verdict_pass "$MODE" "rim BCs active (U=resimValue, p=resimPressure, k=$KTYPE, omega=$WTYPE; $NBC resim-BC + $NPR resimPressure log lines); rms@$M3_END: U=$URMS p=$PRMS k=$KRMS omega=$WRMS"
