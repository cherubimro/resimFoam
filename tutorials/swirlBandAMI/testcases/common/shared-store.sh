# tutorials/swirlBandAMI/testcases/common/shared-store.sh
# Shared source-run + extraction store for modes 2 and 3 (sourced after lib.sh).
#
# The TSG campaign design is ONE extraction feeding BOTH resims (Runbook par.1:
# the store format is identical, upstream disc data shared). The testcases keep
# that shape: mode-2 and mode-3 consume copies of one store. The store is
# cached under $TSG_RIG/shared and rebuilt whenever the requested window
# length changes (stamp check), so each mode's Allrun stays independently
# end-to-end runnable.

# Number of extraction steps for modes 2/3 (even, so the midpoint write of
# the source lands on a time dir).
M23_NSTEPS=$((12 * LONGER))

M23_END=$(time_name "$M23_NSTEPS")
M23_MID=$(time_name $((M23_NSTEPS / 2)))
# mode-3 usable window (resimInit clips 2 frames off each end for the cubic
# interpolation buffers; the store's FO-written ICs sit at the 3rd frame):
M3_START=$(time_name 3)
M3_END=$(time_name $((M23_NSTEPS - 2)))
M3_MID=$M23_MID

SHARED_SRC="$TSG_RIG/shared/source"
SHARED_STORE="$TSG_RIG/shared/store"
SHARED_STAMP="$TSG_RIG/shared/.stamp"

shared_store_ok() {
    [ -f "$SHARED_STAMP" ] || return 1
    [ "$(cat "$SHARED_STAMP")" = "NSTEPS=$M23_NSTEPS DT=$TSG_DT" ] || return 1
    [ -d "$SHARED_SRC/$M23_END" ] || return 1
    [ -d "$SHARED_STORE/constant/boundaryData/ghostCells/$M23_END" ] || return 1
    [ -f "$SHARED_STORE/constant/boundaryData/ghostCells/sourceCellMap" ] || return 1
    [ -f "$SHARED_STORE/$M3_START/U" ] || return 1     # FO-written window ICs
    local nfr
    nfr=$(ls -d "$SHARED_STORE/constant/boundaryData/ghostCells/"0.*/ 2>/dev/null | wc -l)
    [ "$nfr" -eq "$M23_NSTEPS" ] || return 1
    return 0
}

# Build (or reuse) the shared source run + extraction store.
ensure_shared_store() {
    if shared_store_ok; then
        note "shared store cached ($M23_NSTEPS frames, end $M23_END) - reusing"
        return 0
    fi
    note "building shared source+store ($M23_NSTEPS steps, dt $TSG_DT, end $M23_END)"
    rm -rf "$TSG_RIG/shared"
    mkdir -p "$TSG_RIG/shared"

    make_source_case "$SHARED_SRC" rotor
    # writeInterval 2: source checkpoints land on every even step, covering
    # the mode-2 (mid, end) AND mode-3 (mid, end=NSTEPS-2) compare times.
    mk_controldict "$SHARED_SRC" "$M23_END" 2
    cp "$TSG_RIG/source-base/system/fvSolution" "$SHARED_SRC/system/"
    # Extraction FO: the tutorial cylinder dict, every step over the window.
    #  - nut joins the field set (SST-SAS: nut is algebraic but its
    #    recomputation stencil does not close at the band edge);
    #  - initialFields enabled: this is a SERIAL extraction, where the FO
    #    writes the window ICs itself at the 3rd frame (the cubic-safe
    #    mode-3 start). The tutorial dict ships them empty for the
    #    PARALLEL production source (fvMeshSubset/AMI hazard).
    append_extraction_fo "$SHARED_SRC" "$SHARED_STORE" "$TSG_DT" "1.0" \
        -e 's|fields          ( U p k omega );|fields          ( U p k omega nut );|' \
        -e 's|initialFields   ( );|initialFields   ( U p k omega nut );|'

    assert_fixed_dt "$SHARED_SRC"
    assert_timeformat_general "$SHARED_SRC"

    note "source run with extraction ($M23_NSTEPS steps serial, full 2.7M mesh + AMI rotor)"
    ( cd "$SHARED_SRC" && pimpleFoam > log.source 2>&1 ) \
        || fail "shared source run failed (see $SHARED_SRC/log.source)"
    assert_end "$SHARED_SRC/log.source"
    assert_endpoint "$SHARED_SRC" "$M23_END"

    local nfr
    nfr=$(ls -d "$SHARED_STORE/constant/boundaryData/ghostCells/"0.*/ 2>/dev/null | wc -l)
    [ "$nfr" -eq "$M23_NSTEPS" ] \
        || fail "extraction wrote $nfr ghost frames (expected $M23_NSTEPS)"
    [ -f "$SHARED_STORE/constant/boundaryData/ghostCells/sourceCellMap" ] \
        || fail "store has no sourceCellMap (resimExtract too old?)"
    # gradient tables must be present for mode 3 (gradU + gradp at least)
    local fr1
    fr1="$SHARED_STORE/constant/boundaryData/oldInternalFaces/$M23_END"
    for f in U p k omega gradU gradp gradk gradomega; do
        [ -f "$fr1/$f" ] || fail "store frame $fr1 lacks $f"
    done

    echo "NSTEPS=$M23_NSTEPS DT=$TSG_DT" > "$SHARED_STAMP"
    note "shared store ready: $nfr frames"
}
