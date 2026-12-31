#!/bin/bash
#
# Copyright (C) 2026 Alin-Adrian Anton <alin.anton@upt.ro>
# Part of resimFoam (GPLv3, see COPYING), built on OpenFOAM.
#
#------------------------------------------------------------------------------
# lib.sh -- the steps the square-cylinder examples share.  Each example's
# Allrun sources this file and calls the steps in order; what is specific to
# the example (the extraction keys, the resimInit options, the tools, the
# solver) is written out in the Allrun itself.
#
#   ex_init <name>                 the environment, the size (coarse by default)
#   ex_source [keys] [top]         the source run 0 -> 0.03 s with the recording
#                                  of the window 0.02 -> 0.03 s; <keys> go into
#                                  the resimExtract dictionary, <top> into the
#                                  source's controlDict
#   ex_window_face <dir> <opts>    a mode-3 window case (resimInit <opts>)
#   ex_window_band <dir> <opts>    a mode-2 window case (resimInit -ghostCells ...)
#   ex_replay <dir> <solver>       the replay
#   ex_compare <dir> [tmin] [nop]  the probes of the replay against the source; nop: the pressure
#                                  fluctuation is reported, not gated (the coded stores)
#
# The helpers of tutorials/squareCylinderFace/testcases/common are used
# underneath (fail, pass, note, run_logged, the probe statistics).
#------------------------------------------------------------------------------

EXAMPLES=$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)
TUT=$(cd "$EXAMPLES/../squareCylinderFace" && pwd)
COMMON=$EXAMPLES/common

ex_init()
{
    MODE=$1
    # shellcheck source=/dev/null
    source "$TUT/testcases/common/testcase-functions.sh"
    COARSE=${COARSE:-1}       # the examples run at the coarse size (115 000 cells, minutes); COARSE=0: the full size (hours)
    export COARSE
    echo "== example $MODE"
}

ex_source()
{
    local keys=${1:-} top=${2:-}
    echo "[source] the square cylinder 0 -> 0.03 s, recording the window 0.02 -> 0.03 s"
    require_tools blockMesh pimpleFoam resimInit
    select_size "~11 h source + replay" "~30-60 GB"
    make_source_case extraction/source
    rm -rf extraction/store
    cp "$TUT/windows/controlDict.Alltest" extraction/source/system/controlDict
    if [ -n "$keys" ]
    then
        # the example's own keys of the resimExtract dictionary
        sed -i "s|^\( *\)nGhostLayers    3;|&\n\1$keys|" extraction/source/system/controlDict
        grep -qF "$keys" extraction/source/system/controlDict || fail "the extraction keys were not set"
    fi
    mkdir -p extraction; cp "$COMMON/probes.dict" extraction/probes.dict
    add_probes_functions extraction/source/system/controlDict extraction/probes.dict
    # top-level keys after the functions block (add_probes_functions needs it last)
    [ -z "$top" ] || printf '\n%s\n' "$top" >> extraction/source/system/controlDict
    (
        cd extraction/source
        cp -r 0.orig 0
        run_logged log.blockMesh blockMesh
        run_logged log.source pimpleFoam
    )
    assert_grep extraction/source/log.source '^End$' "the source reached its end"
    note "store: $(ls extraction/store/constant/boundaryData 2>/dev/null | tr '\n' ' ')"
}

ex_window_face()
{
    local sub=$1; shift
    echo "[window] resimInit $* -> $sub"
    rm -rf "$sub"; mkdir -p "$(dirname "$sub")" validation
    cp -a extraction/store "$sub"
    alias_source_times extraction/source 0.02
    local rel; rel=$(realpath --relative-to="$sub" extraction/source)    # before the cd: from the window to the source
    ( cd "$sub" && run_logged log.resimInit resimInit -sourceCase "$rel" "$@" )
    fix_subset_start_face "$sub" extraction/source
    # resimInit seeds the rim value of U with zero; resimValue relaxes from the current value on its outflow arm, so
    # the seed is dropped and the condition starts from the cells next to the faces (see testcases/mode3-shell)
    sed -i '/^    oldInternalFaces$/,/^    }$/{/^        value           uniform (0 0 0);$/d}' "$sub/$T0/U"
    add_probes_functions "$sub/system/controlDict" extraction/probes.dict
}

ex_window_band()
{
    local sub=$1; shift
    echo "[window] resimInit $* -> $sub"
    rm -rf "$sub"; mkdir -p "$(dirname "$sub")" validation
    cp -a extraction/store "$sub"
    alias_source_times extraction/source 0.02
    local rel; rel=$(realpath --relative-to="$sub" extraction/source)    # before the cd: from the window to the source
    ( cd "$sub" && run_logged log.resimInit resimInit -sourceCase "$rel" "$@" )
    fix_subset_start "$sub" extraction/source 0.02
    T0=0.02
    add_probes_functions "$sub/system/controlDict" extraction/probes.dict
}

ex_replay()
{
    echo "[replay] $2 in $1"
    ( cd "$1" && run_logged log.replay "$2" )
    assert_grep "$1/log.replay" '^End$' "the replay reached its end"
}

ex_compare()
{
    local sub=$1 tmin=${2:-} nop=${3:-}
    [ -n "$tmin" ] || tmin=$(awk -v a="$T0" -v d="${DT:-1e-4}" 'BEGIN{printf "%.6g", a + d}')
    local SRCP SRCU WINP WINU
    SRCP=$(ls extraction/source/postProcessing/windowProbes/*/p | head -1)
    SRCU=$(ls extraction/source/postProcessing/windowProbes/*/U | head -1)
    WINP=$(ls "$sub"/postProcessing/windowProbes/*/p | head -1)
    WINU=$(ls "$sub"/postProcessing/windowProbes/*/U | head -1)
    echo "[compare] the probes of $sub against the source"
    probe_report "$SRCP" "$WINP" 1 "$tmin" "p"    100
    probe_report "$SRCU" "$WINU" 3 "$tmin" "Umag" 5.4
    probe_gate_meanrel "$SRCU" "$WINU" 3 "$tmin" "Umag mean-tracking" 0.25
    [ -n "$nop" ] || probe_gate_rmscap "$WINP" 1 "$tmin" "p fluctuation" 0.05
}
