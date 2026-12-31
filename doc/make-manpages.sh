#!/bin/sh
#
# Copyright (C) 2024-2026 Alin-Adrian Anton <alin.anton@upt.ro>
# Part of resimFoam (GPLv3, see COPYING), built on OpenFOAM.
#
#------------------------------------------------------------------------------
# Generate the resimFoam tool man pages and rebrand OpenFOAM's generic
# -help-man boilerplate to resimFoam / GPLv3 / the actual author.
#
# resimFoam is GPLv3 software (C) Alin-Adrian Anton <alin.anton@upt.ro>, built
# on OpenFOAM.  foamCreateManpage stamps every page "part of OpenFOAM" and
# "Copyright OpenCFD Ltd" -- correct for OpenFOAM's own tools, wrong for these.
# This wrapper fixes the NAME line, the .TH manual/source fields, the SEE ALSO
# link and the COPYRIGHT footer after generation.
#
# Run after sourcing an OpenFOAM environment (needs $FOAM_USER_APPBIN and
# $WM_PROJECT_DIR):
#     sh doc/make-manpages.sh
#------------------------------------------------------------------------------
set -e

tools="pimpleFoamPrecise resimPotential resimStatic resimQuantize resimCompare resimInit resimCryptoTest resimCorotCase resimOuterMap resimWindowPhi resimRotorFrame resimCodec3p resimCodec3n resimCodec2a"
here=$(cd "$(dirname "$0")" && pwd)
# $1 = output dir (optional).  Default: the repo's doc/man1 (the committed copy).
# Allwmake passes a MANPATH dir (e.g. $HOME/.local/share/man/man1) to install so
# `man resimInit` works.
out="${1:-$here/man1}"
gen="$WM_PROJECT_DIR/bin/tools/foamCreateManpage"

[ -n "$FOAM_USER_APPBIN" ] || { echo "$0: source an OpenFOAM environment first" >&2; exit 1; }
[ -x "$gen" ] || { echo "$0: foamCreateManpage not found at $gen" >&2; exit 1; }
mkdir -p "$out"

"$gen" -dir="$FOAM_USER_APPBIN" -output="$out" $tools

for t in $tools; do
    f="$out/$t.1"
    [ -f "$f" ] || continue
    sed -i \
        -e 's/"OpenFOAM Commands Manual"/"resimFoam Manual"/' \
        -e 's#"www\.openfoam\.com"#"github.com/cherubimro/resimFoam"#' \
        -e 's/- part of \\fBOpenFOAM\\fR (The Open Source CFD Toolbox)\./- part of \\fBresimFoam\\fR (4D simulation-window reconstruction, GPLv3)./' \
        -e 's#Online documentation https://www\.openfoam\.com/documentation/#Online documentation https://github.com/cherubimro/resimFoam#' \
        -e 's/Copyright \\(co .* OpenCFD Ltd\./Copyright \\(co 2024-2026 Alin-Adrian Anton <alin.anton@upt.ro>.  GPLv3./' \
        "$f"
done

echo "resimFoam man pages generated and rebranded in $out"
