#!/bin/bash
#
# Copyright (C) 2024-2026 Alin-Adrian Anton <alin.anton@upt.ro>
# Part of resimFoam (GPLv3, see COPYING), built on OpenFOAM.
#
# mkcamp.sh <dest-dir> — build a clean G3 campaign copy from the EVRIKA-3L rig,
# adapted to resimFoam naming (resimExtract / resimFoam lib / resimInit) and
# with OMP width parameterized via $T (default 1).
# The original rig is read-only input; never mutated.
set -e
RIG=/run/media/bu/16f51655-c32f-4840-aca9-e0e94b5bf6de/OpenFoam/openfoam/run/openfoam-spaceTimeWindow-precise/evrika-g3-3L
DEST=${1:?usage: mkcamp.sh <dest-dir>}
mkdir -p "$DEST"

for c in run1 source
do
    mkdir -p "$DEST/$c/constant" "$DEST/$c/system"
    cp -r "$RIG/$c/0.orig" "$DEST/$c/0.orig"
    cp -r "$RIG/$c/constant/polyMesh" "$DEST/$c/constant/polyMesh"
    # stale zone/decomposition leftovers from prior campaigns: not inputs
    rm -f "$DEST/$c/constant/polyMesh/cellZones" \
          "$DEST/$c/constant/polyMesh/cellDecomposition"
    cp "$RIG/$c/constant/transportProperties" \
       "$RIG/$c/constant/turbulenceProperties" "$DEST/$c/constant/"
    cp "$RIG/$c/system/"* "$DEST/$c/system/" 2>/dev/null || true
    # resimFoam naming
    sed -i 's/spaceTimeWindowExtract/resimExtract/g; s/( spaceTimeWindow )/( resimFoam )/g' \
        "$DEST/$c/system/controlDict"
done

cp "$RIG/compare.py" "$DEST/compare.py"

# Campaign driver: rig Allrun-g3 with resimInit naming and OMP width ${T}
sed 's/spaceTimeWindowInitCase/resimInit/g; s/OMP_NUM_THREADS=1 /OMP_NUM_THREADS=${T:-1} /g' \
    "$RIG/Allrun-g3" > "$DEST/Allrun-g3"
chmod +x "$DEST/Allrun-g3"

echo "campaign ready: $DEST (T=\${T:-1})"
