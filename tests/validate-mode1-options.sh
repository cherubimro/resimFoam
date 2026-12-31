#!/bin/bash
# Copyright (C) 2026 Alin-Adrian Anton <alin.anton@upt.ro>
# Part of resimFoam (GPLv3, see COPYING), built on OpenFOAM.
#------------------------------------------------------------------------------
# The options of the mode-1 (strict-0) pipeline that no example sets, on the
# runs of tutorials/examples/mode1Strict0 (30 steps, the coarse size, about a
# minute).  Each check is a property:
#   pimpleFoamPrecise   PIMPLE { directFactorReuse false; }: every MUMPS call
#                       factors again, and the replay is the same to the bit
#                       (the reuse only skips a factorization of a matrix
#                       that is bitwise the same); PIMPLE { directSolverCensus
#                       true; }: one census line per call, the reused calls
#                       named, the MUMPS statistics printed once per solver,
#                       the replay the same to the bit; the calls of the run
#                       without reuse = factorizations + reuses of the run
#                       with it
#   resimCompare        an explicit -time, the default field list, -chain with
#                       -zones, the ASCII reader (the re-run converted to ASCII
#                       with 17 digits compares exactly 0.0), a value changed
#                       in the last digit is found (exit 1), and the refusals
#                       (exit 2): a time that is not there, a missing field,
#                       -dump without -chain, -chain without -dump, a dump
#                       that is not there, -writeSourceZone without -window,
#                       no -source, a case that is not there, a window with no
#                       sourceCellMap
#   bash tests/validate-mode1-options.sh
# The example is run first when it has not been run (it writes into its own
# directory, as every example does); EX=<a finished copy> uses that copy.
# OpenFOAM sourced, resimFoam built with PETSc (pimpleFoamPrecise), python3.
# WORK: scratch (default $TMPDIR).
#------------------------------------------------------------------------------
set -u

REPO=$(cd "$(dirname "$0")/.." && pwd)
EX=${EX:-$REPO/tutorials/examples/mode1Strict0}
WORK=${WORK:-${TMPDIR:-/tmp}/resim-mode1-options-$$}
FIELDS="U p nut phi"

pass=0; fail=0
ok(){ echo "  PASS: $1"; pass=$((pass+1)); }
no(){ echo "  FAIL: $1"; fail=$((fail+1)); }
gate(){ if eval "$1"; then ok "$2"; else no "$2"; fi; }
cnt(){ grep -a -c "$1" "$2" 2>/dev/null || true; }

for t in pimpleFoamPrecise resimCompare foamFormatConvert python3
do
    command -v $t > /dev/null 2>&1 || { echo "ERROR: $t not on PATH (OpenFOAM sourced, resimFoam built with PETSc)" >&2; exit 2; }
done
mkdir -p "$WORK"

#------------------------------------------------------------------------------
echo "### the example mode1Strict0"
if ! grep -q 'CHAIN VERDICT: PASS' "$EX/validation/report.chain.txt" 2>/dev/null
then
    (cd "$EX" && ./Allrun) > "$WORK/log.example" 2>&1
fi
gate "grep -q 'CHAIN VERDICT: PASS' $EX/validation/report.chain.txt 2>/dev/null" \
    "the example ran and is strict-0 (its own gates: pair and chain)"
S=$EX/validation/rerun; W=$EX/resimulation/subset; D=$EX/extraction/dump
TEND=$(ls "$W" | grep -E '^[0-9.e+-]+$' | sort -g | tail -1)
[ -n "$TEND" ] && [ "$TEND" != 0 ] || { echo "ERROR: no replayed time in $W" >&2; exit 2; }
echo "  (the replay ends at $TEND)"

#------------------------------------------------------------------------------
echo "### pimpleFoamPrecise: directFactorReuse false, directSolverCensus true"
# A copy of the subset member at its start, the PIMPLE keys added.  The copies
# are siblings of 'subset', so the relative ghostPerIterationDir of the
# PIMPLE fragment ("../subset/...") still finds the store (read only).
variant(){   # variant <name> <extra PIMPLE lines>
    local C=$EX/resimulation/$1 d
    rm -rf "$C"; cp -a "$W" "$C"
    for d in $(ls "$C" | grep -E '^[0-9]'); do [ "$d" = 0 ] || rm -rf "$C/$d"; done
    rm -rf "$C/postProcessing" "$C"/log.*
    awk -v add="$2" '
        /^PIMPLE$/ { inP = 1 }
        inP && /^}/ { n = split(add, a, ";"); for (i = 1; i < n; i++) print "    " a[i] ";"; inP = 0 }
        { print }' "$W/system/fvSolution" > "$C/system/fvSolution"
    (cd "$C" && pimpleFoamPrecise > log.subset 2>&1)
}
same(){      # same <case>: the fields at TEND byte for byte as in the subset member
    local f n=0
    for f in $FIELDS
    do
        [ -f "$W/$TEND/$f" ] || continue
        cmp -s "$W/$TEND/$f" "$1/$TEND/$f" || { echo "differs: $f"; return 1; }
        n=$((n+1))
    done
    [ $n -ge 3 ]
}
variant swNoReuse "directFactorReuse false;directSolverCensus true;"
variant swCensus  "directSolverCensus true;"
A=$EX/resimulation/swNoReuse; B=$EX/resimulation/swCensus
gate "grep -q '^End' $A/log.subset && grep -q '^End' $B/log.subset" "both variants reach their end"
gate "grep -q 'factor reuse (bit-identical matrix): off; per-call census lines: on' $A/log.subset" \
    "directFactorReuse false and directSolverCensus true are read (the start banner)"
gate "grep -q 'factor reuse (bit-identical matrix): on; per-call census lines: on' $B/log.subset" \
    "directSolverCensus true alone keeps the reuse (the start banner)"
fa=$(cnt 'MUMPS\[.*\] factor+solve #' $A/log.subset); ra=$(cnt 'MUMPS\[.*\] reused factor #' $A/log.subset)
fb=$(cnt 'MUMPS\[.*\] factor+solve #' $B/log.subset); rb=$(cnt 'MUMPS\[.*\] reused factor #' $B/log.subset)
r0=$(cnt 'MUMPS\[.*\] \(factor+solve #\|reused factor #\|stats: \)' $W/log.subset)
sa=$(cnt 'MUMPS\[.*\] stats: RINFOG' $A/log.subset)
echo "  (census: without reuse $fa factorizations, $ra reuses; with reuse $fb factorizations, $rb reuses; the example's own run $r0 census lines)"
gate "[ $fa -gt 0 ] && [ $ra = 0 ]" "without reuse every call factors ($fa factorizations, $ra reuses)"
gate "[ $fb -gt 0 ] && [ $rb -gt 0 ]" "with reuse the census names the reused calls ($fb factorizations, $rb reuses)"
gate "[ $fa = \$(( $fb + $rb )) ]" "the same calls in both runs: $fa = $fb + $rb"
gate "[ $sa -gt 0 ]" "the MUMPS statistics (RINFOG, INFOG) are printed with the census ($sa lines)"
gate "[ $r0 = 0 ]" "without the census key no census line ($r0; the timing summary is printed always)"
gate "same $A" "without reuse the replay is the same to the bit at $TEND ($FIELDS)"
gate "same $B" "with the census the replay is the same to the bit at $TEND"

#------------------------------------------------------------------------------
echo "### resimCompare: the options and the refusals"
rc(){ local log=$1; shift; resimCompare "$@" > "$WORK/$log" 2>&1; echo $?; }
r=$(rc time.txt -source $S -window $W -time $TEND)
gate "[ $r = 0 ] && grep -q 'STRICT-0: PASS' $WORK/time.txt" "-time $TEND with the default fields (U p): exit $r, STRICT-0"
gate "grep -q '^  U:' $WORK/time.txt && grep -q '^  p:' $WORK/time.txt && ! grep -q '^  nut:' $WORK/time.txt" "the default field list is (U p)"
r=$(rc chainz.txt -chain -zones -source $S -window $W -dump $D -fields "(U p nut)")
gate "[ $r = 0 ] && grep -q 'CHAIN VERDICT: PASS' $WORK/chainz.txt && grep -q '\[pair\]\[zones\]' $WORK/chainz.txt" "-chain -zones: exit $r, the band/interior split of the last step"
# the re-run in ASCII with 17 digits: the ASCII reader gives the same numbers
Q=$WORK/ascii; rm -rf $Q; mkdir -p $Q/constant
cp -a $S/system $Q/; cp -a $S/constant/polyMesh $Q/constant/; cp -a $S/$TEND $Q/
foamDictionary $Q/system/controlDict -entry writeFormat -set ascii > /dev/null 2>&1
foamDictionary $Q/system/controlDict -entry writeCompression -set off > /dev/null 2>&1
foamDictionary $Q/system/controlDict -entry writePrecision -set 17 > /dev/null 2>&1
(cd $Q && foamFormatConvert -time $TEND > log.convert 2>&1)
gate "grep -q '^ *format *ascii;' $Q/$TEND/p && grep -q '^ *format *ascii;' $Q/$TEND/U" "the re-run converted to ASCII (17 digits)"
r=$(rc ascii.txt -source $Q -window $W -time $TEND -fields "(U p nut)")
gate "[ $r = 0 ] && grep -q 'STRICT-0: PASS' $WORK/ascii.txt" "an ASCII source against the binary window: exit $r, exactly 0.0"
# p scaled by 1 + 1e-13 (every value of the source mesh: the window sees only its own cells): found
python3 -I - "$Q/$TEND/p" <<'EOF'
import sys
f = sys.argv[1]; L = open(f).read().split('\n')
i = next(k for k, l in enumerate(L) if l.startswith('internalField'))
while L[i].strip() != '(':
    i += 1
n = int(L[i - 1])
for k in range(i + 1, i + 1 + n):
    L[k] = repr(float(L[k])*(1 + 1e-13))
open(f, 'w').write('\n'.join(L))
EOF
r=$(rc changed.txt -source $Q -window $W -time $TEND -fields "(U p nut)")
gate "[ $r = 1 ] && grep -q 'STRICT-0: FAIL' $WORK/changed.txt" "p changed by 1e-13 (relative): found (exit $r)"
mkdir -p $WORK/empty/constant
for c in \
    "2|a time that is not there|-source $S -window $W -time 12.5" \
    "2|a field that is not there|-source $S -window $W -time $TEND -fields (U T)" \
    "2|-dump without -chain|-source $S -window $W -dump $D" \
    "2|-chain without -dump|-chain -source $S -window $W" \
    "2|-chain with a dump that is not there|-chain -source $S -window $W -dump $WORK/nodump" \
    "2|-writeSourceZone without -window|-writeSourceZone $WORK/empty" \
    "2|no -source|-window $W" \
    "2|a source that is not there|-source $WORK/nosource -window $W" \
    "2|a window with no sourceCellMap|-source $S -window $WORK/empty"
do
    e=${c%%|*}; rest=${c#*|}; what=${rest%%|*}; args=${rest#*|}
    if [[ $args == *"(U T)"* ]]
    then r=$(rc refuse.txt -source $S -window $W -time $TEND -fields "(U T)")
    else r=$(rc refuse.txt $args)
    fi
    gate "[ $r = $e ] && grep -q 'resimCompare: error' $WORK/refuse.txt" "refused: $what (exit $r: $(grep -a -m1 'resimCompare: error' $WORK/refuse.txt | cut -c22-110))"
done

echo "MODE1OPTIONS: $pass passed, $fail failed"
[ $fail = 0 ]
