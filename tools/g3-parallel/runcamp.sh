#!/bin/bash
#
# Copyright (C) 2024-2026 Alin-Adrian Anton <alin.anton@upt.ro>
# Part of resimFoam (GPLv3, see COPYING), built on OpenFOAM.
#
# runcamp.sh <camp-name> <T> — build a fresh campaign copy and run the full
# G3 chain (dump run1 -> resimInit -> congruent pair) single-process at
# OMP_NUM_THREADS=T, then run the acceptance checks.
NAME=${1:?usage: runcamp.sh <camp-name> <T>}
T=${2:?usage: runcamp.sh <camp-name> <T>}
HERE=$(cd "$(dirname "$0")" && pwd)
WT=$(cd "$HERE/../.." && pwd)

# OpenFOAM bashrc may return nonzero: source before enabling -e
source "$WT/_camp/env.sh" >/dev/null 2>&1 || true
set -e

CAMP=$WT/_camp/$NAME
rm -rf "$CAMP"
"$HERE/mkcamp.sh" "$CAMP" > /dev/null

cd "$CAMP"
echo "=== campaign $NAME @ OMP_NUM_THREADS=$T start $(date) ==="
T=$T bash ./Allrun-g3 > log.campaign 2>&1
grep -E "VERDICT" log.campaign
# chain acceptance: resimCompare(1) (C++ port of the retired chaincheck.py;
# [pair] gated strict-0 + final-step bit check, [noise] vs dump informational)
resimCompare -chain -source source -window subset -dump run1 \
    -fields "(p U)" > log.chaincheck 2>&1 || true
grep -E "strict-0|\[pair\]\[bit\]|\[noise\]|CHAIN VERDICT" log.chaincheck
echo "=== campaign $NAME done $(date) ==="
