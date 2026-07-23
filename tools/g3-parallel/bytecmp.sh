#!/bin/bash
#
# Copyright (C) 2024-2026 Alin-Adrian Anton <alin.anton@upt.ro>
# Part of resimFoam (GPLv3, see COPYING), built on OpenFOAM.
#
# bytecmp.sh <campA> <campB> — byte-compare the PRODUCTS of two campaigns:
#   [dump]  run1 written time dirs + the G3 store (maps + frames)
#   [pair]  source (congruent re-run) and subset (replay) time dirs
# Excluded: logs, mumps_debug diagnostics, serialGhostRef (crutch retired for
# g3OnlyDump; old-binary baselines still contain it).
A=${1:?usage: bytecmp.sh <campA> <campB>}
B=${2:?usage: bytecmp.sh <campB> <campB>}
X="-x log.* -x log.campaign -x log.chaincheck -x mumps_debug -x serialGhostRef"
rc=0
for sec in run1 source subset
do
    if diff -rq $X "$A/$sec" "$B/$sec" > /tmp/bytecmp.$$ 2>&1
    then
        echo "[$sec] BYTE-IDENTICAL"
    else
        n=$(wc -l < /tmp/bytecmp.$$)
        echo "[$sec] DIFFERS ($n entries):"
        head -12 /tmp/bytecmp.$$
        rc=1
    fi
done
rm -f /tmp/bytecmp.$$
[ $rc -eq 0 ] && echo "BYTECMP VERDICT: PASS (all products byte-identical)" \
             || echo "BYTECMP VERDICT: FAIL"
exit $rc
