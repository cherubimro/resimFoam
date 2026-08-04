# tutorials/swirlBandAMI/testcases/common/lib.sh
# Shared shell library for the TSG (Timisoara Swirl Generator) testcases.
# Pure POSIX-ish bash. Sourced by every Allrun / step script.
#
# Environment knobs (all optional):
#   TSG_SOURCE_CASE  TSRsetup-lineage source case: full TSG mesh + a developed
#                    reconstructed checkpoint time dir with U p k omega nut.
#                    Default: the workstation archive of the production case.
#   TSG_RIG          scratch/rig directory for the heavy runs (kept OUT of the
#                    repo). Default: the project-disk rig location.
#   LONGER           integer >= 1; multiplies the default time-window length.
#   OMP_NUM_THREADS  thread width; pinned by each Allrun (never left unset:
#                    an unset width lets OpenBLAS grab every core).

# ---------------------------------------------------------------- paths ----
_LIB_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
TESTCASES_DIR="$(dirname "$_LIB_DIR")"
TUT_DIR="$(dirname "$TESTCASES_DIR")"                # tutorials/swirlBandAMI

TSG_SOURCE_CASE="${TSG_SOURCE_CASE:-/run/media/bu/16f51655-c32f-4840-aca9-e0e94b5bf6de/hpc-archive/TSRsetup}"
TSG_RIG="${TSG_RIG:-/run/media/bu/16f51655-c32f-4840-aca9-e0e94b5bf6de/OpenFoam/openfoam/run/openfoam-spaceTimeWindow/tmp/testcases-tsg}"
LONGER="${LONGER:-1}"

# Production-heritage extraction time step (fixed; adjustTimeStep no).
TSG_DT="0.00012"

fail() { echo "FAIL: $*" >&2; exit 1; }
note() { echo "== $*"; }

# time_name N -> the %g time-directory name of t = N * 1.2e-4 (exact:
# N*12 e-5, trailing zeros stripped: 12 -> 0.00144, 25 -> 0.003).
time_name() {
    printf "0.%05d" $((12 * $1)) | sed -e 's/\(\.[0-9]*[1-9]\)0*$/\1/'
}

# ---------------------------------------------------------- tool checks ----
require_tools() {
    command -v pimpleFoam  >/dev/null || fail "pimpleFoam not in PATH (source the OpenFOAM environment, v2512 or newer)"
    command -v resimInit   >/dev/null || fail "resimInit not built (./Allwmake at the resimFoam repo root)"
    command -v resimCompare >/dev/null || fail "resimCompare not built (./Allwmake at the resimFoam repo root)"
    # libresimFoam.so is loadable from any of OpenFOAM's lib dirs, all of which
    # sit on LD_LIBRARY_PATH.  A user build (./Allwmake) lands it in
    # FOAM_USER_LIBBIN; a site or container/system install (e.g. relocated into
    # FOAM_LIBBIN so it survives a HOME-independent runtime) lands it elsewhere.
    # Accept any of them rather than assuming the user location.
    local d found=no
    for d in "${FOAM_USER_LIBBIN:-}" "${FOAM_SITE_LIBBIN:-}" "${FOAM_LIBBIN:-}"
    do
        [ -n "$d" ] && [ -e "$d/libresimFoam.so" ] && { found=yes; break; }
    done
    [ "$found" = yes ] \
        || fail "libresimFoam.so not found in FOAM_USER_LIBBIN/FOAM_SITE_LIBBIN/FOAM_LIBBIN (build it: ./Allwmake at repo root)"
}

require_precise() {
    command -v pimpleFoamPrecise >/dev/null \
        || fail "pimpleFoamPrecise not built (needs PETSc+MUMPS: set PETSC_DIR/PETSC_ARCH, ./Allwmake)"
}

# Pin the OpenMP width explicitly and EXPORT it. Never run without this.
pin_omp() {
    export OMP_NUM_THREADS="${OMP_NUM_THREADS:-$1}"
    note "OMP_NUM_THREADS pinned to $OMP_NUM_THREADS"
}

# Disk guard: require at least $1 GiB free on the rig filesystem.
df_guard() {
    local need_gb="$1"
    mkdir -p "$TSG_RIG"
    local avail_kb
    avail_kb=$(df -Pk "$TSG_RIG" | tail -1 | tr -s ' ' | cut -d' ' -f4)
    local need_kb=$((need_gb * 1024 * 1024))
    [ "$avail_kb" -ge "$need_kb" ] \
        || fail "only $((avail_kb/1024/1024)) GiB free on $TSG_RIG (need >= ${need_gb} GiB)"
    note "df guard: $((avail_kb/1024/1024)) GiB free (need ${need_gb})"
}

# ------------------------------------------------------- source staging ----
# Locate the newest reconstructed checkpoint time dir in TSG_SOURCE_CASE that
# carries all of U p k omega nut (skips 0/ and 0.orig/).
find_checkpoint() {
    local best="" d name
    for d in "$TSG_SOURCE_CASE"/*/; do
        name=$(basename "$d")
        case "$name" in
            0|0.orig|constant|system|processor*|postProcessing|*[!0-9.]*) continue ;;
        esac
        [ -f "$d/U" ] && [ -f "$d/p" ] && [ -f "$d/k" ] \
            && [ -f "$d/omega" ] && [ -f "$d/nut" ] || continue
        best="$name"
    done
    [ -n "$best" ] || fail "no reconstructed checkpoint with U p k omega nut in $TSG_SOURCE_CASE"
    echo "$best"
}

# Assemble a clean serial base case at $TSG_RIG/source-base (cached):
#   constant/polyMesh   plain (non-.gz) mesh files; points from the checkpoint
#                       time-dir polyMesh when present (rotor phase matches
#                       the checkpoint fields)
#   0/                  U p k omega nut from the checkpoint - NO *_0, NO phi,
#                       NO uniform/: every testcase starts fresh at t=0,
#                       timeIndex 0 (see the pair state law in
#                       pimpleFoamPrecise(1); the both-or-neither rule is then
#                       satisfied by construction at the start)
#   constant/ props + dynamicMeshDict, system/ fvSchemes+fvSolution verbatim.
prepare_source_base() {
    local base="$TSG_RIG/source-base"
    if [ -f "$base/.stamp" ] && [ -f "$base/0/omega" ] \
        && [ -f "$base/constant/polyMesh/points" ]; then
        note "source-base cached at $base ($(cat "$base/.stamp"))"
        return 0
    fi
    [ -d "$TSG_SOURCE_CASE" ] || fail "TSG_SOURCE_CASE not found: $TSG_SOURCE_CASE
    Point TSG_SOURCE_CASE at a TSRsetup-lineage TSG case (full mesh + a
    reconstructed developed checkpoint holding U p k omega nut)."
    local ckpt
    ckpt=$(find_checkpoint)
    note "staging source-base from $TSG_SOURCE_CASE (checkpoint $ckpt)"
    rm -rf "$base"
    mkdir -p "$base/constant/polyMesh" "$base/0" "$base/system"
    local f
    for f in boundary cellZones faces neighbour owner pointZones; do
        [ -f "$TSG_SOURCE_CASE/constant/polyMesh/$f" ] \
            && cp "$TSG_SOURCE_CASE/constant/polyMesh/$f" "$base/constant/polyMesh/" \
            || true
    done
    [ -f "$base/constant/polyMesh/faces" ] || fail "source mesh has no plain constant/polyMesh/faces"
    if [ -f "$TSG_SOURCE_CASE/$ckpt/polyMesh/points" ]; then
        cp "$TSG_SOURCE_CASE/$ckpt/polyMesh/points" "$base/constant/polyMesh/points"
    else
        cp "$TSG_SOURCE_CASE/constant/polyMesh/points" "$base/constant/polyMesh/points"
    fi
    for f in U p k omega nut; do
        cp "$TSG_SOURCE_CASE/$ckpt/$f" "$base/0/$f"
    done
    for f in transportProperties turbulenceProperties dynamicMeshDict; do
        [ -f "$TSG_SOURCE_CASE/constant/$f" ] && cp "$TSG_SOURCE_CASE/constant/$f" "$base/constant/"
    done
    cp "$TSG_SOURCE_CASE/system/fvSchemes" "$base/system/"
    cp "$TSG_SOURCE_CASE/system/fvSolution" "$base/system/"
    echo "checkpoint=$ckpt source=$TSG_SOURCE_CASE" > "$base/.stamp"
    note "source-base ready"
}

# make_source_case DST rotor|frozen
# Hardlink-copy of source-base (mesh + fields are read-only inputs).
# frozen: replace dynamicMeshDict by staticFvMesh (mode 1: a moving exterior
# has no congruent counterpart in the static window replay - correctPhi/
# meshPhi state is pair-asymmetric by construction).
make_source_case() {
    local dst="$1" rotor="$2"
    rm -rf "$dst"
    mkdir -p "$dst/constant" "$dst/system"
    cp -al "$TSG_RIG/source-base/constant/polyMesh" "$dst/constant/polyMesh"
    cp -al "$TSG_RIG/source-base/0" "$dst/0"
    cp "$TSG_RIG/source-base/constant/transportProperties" \
       "$TSG_RIG/source-base/constant/turbulenceProperties" "$dst/constant/"
    cp "$TSG_RIG/source-base/system/fvSchemes" "$dst/system/"
    if [ "$rotor" = "rotor" ]; then
        cp "$TSG_RIG/source-base/constant/dynamicMeshDict" "$dst/constant/"
    else
        cat > "$dst/constant/dynamicMeshDict" <<'EOF'
FoamFile
{
    version     2.0;
    format      ascii;
    class       dictionary;
    object      dynamicMeshDict;
}
// mode-1 strict-0: rotor FROZEN. The g3 congruent pair needs a static mesh:
// the moving exterior (correctPhi/meshPhi state) has no counterpart in the
// static window replay, so a spinning-rotor pair is asymmetric by design.
dynamicFvMesh   staticFvMesh;
EOF
    fi
}

# ------------------------------------------------- controlDict assembly ----
# mk_controldict CASE ENDTIME WRITEINTERVAL
# Built from the tutorial's windows/source-controlDict.reference (single
# source of truth), with the documented traps fixed by sed:
#   timeFormat fixed  -> general   (fixed breaks store time-dir lookups)
#   adjustTimeStep yes -> no       (extraction requires a FIXED deltaT)
#   deltaT             -> TSG_DT   (production extraction heritage: 1.2e-4)
#   purgeWrite 0 added             (keep every checkpoint in the window)
# The reference's functions{} block (production FO set, incl. the research-
# tree extraction FO name) is dropped; each testcase injects the packaged
# resimExtract cylinder FO from windows/extraction-cylinder.dict instead.
mk_controldict() {
    local case_dir="$1" end_time="$2" wint="$3"
    sed -n '1,/^functions/p' "$TUT_DIR/windows/source-controlDict.reference" \
        | sed -e '$d' \
              -e "s|^application.*|application     pimpleFoam;|" \
              -e "s|^startFrom.*|startFrom       startTime;|" \
              -e "s|^startTime.*|startTime       0;|" \
              -e "s|^endTime.*|endTime         ${end_time};|" \
              -e "s|^deltaT.*|deltaT          ${TSG_DT};|" \
              -e "s|^writeControl.*|writeControl    timeStep;|" \
              -e "s|^writeInterval.*|writeInterval   ${wint};|" \
              -e "s|^timeFormat.*fixed.*|timeFormat      general;|" \
              -e "s|^timePrecision.*|timePrecision   8;|" \
              -e "s|^adjustTimeStep.*|adjustTimeStep  no;|" \
              -e "s|^runTimeModifiable.*|runTimeModifiable no;|" \
              -e "s|^writeCompression.*|writeCompression off;|" \
        > "$case_dir/system/controlDict"
    cat >> "$case_dir/system/controlDict" <<'EOF'
purgeWrite      0;

libs            ("libresimFoam.so");
EOF
}

# append_extraction_fo CASE STOREDIR TSTART TEND [SED_EXPR...]
# Injects the tutorial cylinder-extraction FO (windows/extraction-cylinder.dict)
# into CASE/system/controlDict functions{}, retargeting outputDir and the
# extraction interval. Extra sed expressions may adapt the field set.
append_extraction_fo() {
    local case_dir="$1" store="$2" t0="$3" t1="$4"; shift 4
    {
        echo "functions"
        echo "{"
        sed -e 's|^//.*||' \
            -e "s|outputDir.*;|outputDir       \"${store}\";|" \
            -e "s|timeStart.*;|timeStart       ${t0};|" \
            -e "s|timeEnd.*;|timeEnd         ${t1};|" \
            "$@" \
            "$TUT_DIR/windows/extraction-cylinder.dict"
        echo "}"
    } >> "$case_dir/system/controlDict"
}

# --------------------------------------------------------- trap asserts ----
assert_fixed_dt() {
    local cd_="$1/system/controlDict"
    grep -Eq "^adjustTimeStep[[:space:]]+no;" "$cd_" \
        || fail "adjustTimeStep is not 'no' in $cd_ (extraction requires fixed deltaT)"
    grep -Eq "^deltaT[[:space:]]+${TSG_DT};" "$cd_" \
        || fail "deltaT != ${TSG_DT} in $cd_"
}

assert_timeformat_general() {
    grep -Eq "^timeFormat[[:space:]]+general;" "$1/system/controlDict" \
        || fail "timeFormat != general in $1/system/controlDict (fixed breaks store lookups)"
}

# state_law_check A B T
# Old-time/flux state symmetry across a congruent pair at start dirs A/T, B/T:
# for EVERY old-time field (*_0 incl. k_0/omega_0/nut_0 - the SST-SAS
# extension of the U/p law), phi, AND uniform/time: present in both or in
# neither. An asymmetric member integrates a DIFFERENT step-1 system.
state_law_check() {
    local a="$1" b="$2" t="$3" f base
    local items="phi uniform/time"
    for f in "$a/$t/"*_0 "$b/$t/"*_0; do
        [ -e "$f" ] || continue
        items="$items $(basename "$f")"
    done
    items=$(echo "$items" | tr ' ' '\n' | sort -u)
    for f in $items; do
        if [ -e "$a/$t/$f" ] && [ ! -e "$b/$t/$f" ]; then
            fail "state law: $f present in $a/$t but missing in $b/$t (both-or-neither)"
        fi
        if [ ! -e "$a/$t/$f" ] && [ -e "$b/$t/$f" ]; then
            fail "state law: $f present in $b/$t but missing in $a/$t (both-or-neither)"
        fi
    done
    note "state law OK at t=$t (checked: $(echo $items | tr '\n' ' '))"
}

# assert_endpoint CASE TIME  - the run must have WRITTEN the endpoint dir
# (anti-vacuity: a verdict on a run that never reached the endpoint is void).
assert_endpoint() {
    [ -d "$1/$2" ] || fail "endpoint time dir $2 missing in $1 (run did not complete?)"
}

# assert_end LOG - solver reached a clean End
assert_end() {
    grep -q "^End$" "$1" || fail "no clean 'End' in $1"
}

# fvOptions materialization: the shipped snippets are HEADERLESS on purpose
# (they are documentation fragments). A headerless system/fvOptions is
# SILENTLY IGNORED by OpenFOAM - the vacuous-PASS lesson. Always wrap:
write_fvoptions() {
    local dst="$1" snippet="$2"; shift 2
    {
        cat <<'EOF'
FoamFile
{
    version     2.0;
    format      ascii;
    class       dictionary;
    object      fvOptions;
}
EOF
        sed "$@" "$snippet"
    } > "$dst"
    grep -q "FoamFile" "$dst" || fail "fvOptions written without header"
}

# ------------------------------------------------------------- verdicts ----
verdict_pass() { echo ""; echo "TESTCASE $1: PASS ($2)"; }
verdict_fail() { echo ""; echo "TESTCASE $1: FAIL ($2)"; exit 1; }
