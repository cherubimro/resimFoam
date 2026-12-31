#!/bin/bash
#
# Part of resimFoam (GPLv3, see COPYING), built on OpenFOAM.
#
#------------------------------------------------------------------------------
# applyBEP.sh <published case> <new case>
#
# Make the BEP case from the unpacked published case (./Allfetch): a copy
# (hard links where the file system allows, so the 2 GB mesh is not doubled)
# with the three changes of the BEP run:
#   system/controlDict    <- bep/controlDict.bep
#   system/FOresimExtract <- bep/FOresimExtract
#   system/fvSolution     nOuterCorrectors 10 -> 3
# Every other file is the published one.  Nothing is run here.
#------------------------------------------------------------------------------
set -euo pipefail
cd "${0%/*}"
BEP=$PWD
SRC=${1:-}
DST=${2:-}
[ -n "$SRC" ] && [ -n "$DST" ] || { echo "usage: bep/applyBEP.sh <published case> <new case>" >&2; exit 1; }
[ -f "$SRC/constant/polyMesh/faces" ] || { echo "$SRC is not the unpacked published case (no constant/polyMesh/faces)" >&2; exit 1; }
[ ! -e "$DST" ] || { echo "$DST exists already" >&2; exit 1; }

mkdir -p "$(dirname "$DST")"
cp -al "$SRC" "$DST" 2>/dev/null || cp -a "$SRC" "$DST"

# the three changed files are written as NEW files (a hard link would change the published copy too)
rm -f "$DST/system/controlDict" "$DST/system/FOresimExtract"
cp "$BEP/controlDict.bep" "$DST/system/controlDict"
cp "$BEP/FOresimExtract" "$DST/system/FOresimExtract"
sed 's/^\( *nOuterCorrectors *\)10;/\13;/' "$SRC/system/fvSolution" > "$DST/system/fvSolution.new"
rm -f "$DST/system/fvSolution"
mv "$DST/system/fvSolution.new" "$DST/system/fvSolution"
grep -q '^ *nOuterCorrectors *3;' "$DST/system/fvSolution" \
    || { echo "nOuterCorrectors 10 not found in $SRC/system/fvSolution" >&2; exit 1; }

echo "BEP case: $DST"
echo "  system/controlDict    deltaT 2e-5, endTime 0.305, the window extraction included (disabled)"
echo "  system/fvSolution     nOuterCorrectors 3"
echo "  next: restore0Dir, decomposePar (set numberOfSubdomains), mpirun pimpleFoam -parallel"
