#
# Copyright (C) 2024-2026 Alin-Adrian Anton <alin.anton@upt.ro>
# Part of resimFoam (GPLv3, see COPYING), built on OpenFOAM.
#
# testcase-functions.sh — shared helpers for the sqc turnkey testcases.
#
# Sourced (not executed) by each mode's Allrun, which runs under
#   set -euo pipefail
# Pure bash + OpenFOAM/resim* C++ utilities only (no python/perl).
#
# Contract expected from the caller before sourcing:
#   MODE   short verdict tag, e.g. "sqc-mode2-band"
#   TUT    absolute path to tutorials/squareCylinderFace (the dict source of truth)
# OMP_NUM_THREADS is (re)pinned here — never rely on the inherited environment:
# an unset value lets OpenBLAS grab every core (measured ~20x slowdown), and
# strict-0 additionally requires the SAME width on both pair members.

export OMP_NUM_THREADS="${OMP_NUM_THREADS:-1}"

# ---------------------------------------------------------------- verdict ----
_tc_t0=$SECONDS
_tc_notes=()

note() { _tc_notes+=("$1"); echo "      $1"; }

fail()
{
    echo ""
    echo "=============================================================="
    echo "TESTCASE ${MODE}: FAIL ($1)"
    for n in "${_tc_notes[@]:-}"; do [ -n "$n" ] && echo "  $n"; done
    echo "  elapsed: $(( SECONDS - _tc_t0 )) s"
    echo "=============================================================="
    exit 1
}

pass()
{
    echo ""
    echo "=============================================================="
    echo "TESTCASE ${MODE}: PASS ($1)"
    for n in "${_tc_notes[@]:-}"; do [ -n "$n" ] && echo "  $n"; done
    echo "  elapsed: $(( SECONDS - _tc_t0 )) s"
    echo "=============================================================="
}

# ------------------------------------------------------------ environment ----
require_tools()   # require_tools tool [tool...]
{
    local t
    for t in "$@"
    do
        command -v "$t" >/dev/null \
            || fail "$t not in PATH (source the OpenFOAM environment; ./Allwmake at repo root)"
    done
    # libresimFoam.so is loadable from any of OpenFOAM's lib dirs, all of which
    # sit on LD_LIBRARY_PATH.  A user build (./Allwmake) lands it in
    # FOAM_USER_LIBBIN; a site or container/system install (e.g. relocated into
    # FOAM_LIBBIN so it survives a HOME-independent runtime) lands it elsewhere.
    # Accept any of them rather than assuming the user location.
    local d found=no
    for d in "$FOAM_USER_LIBBIN" "$FOAM_SITE_LIBBIN" "$FOAM_LIBBIN"
    do
        [ -n "$d" ] && [ -e "$d/libresimFoam.so" ] && { found=yes; break; }
    done
    [ "$found" = yes ] \
        || fail "libresimFoam.so not found in FOAM_USER_LIBBIN/FOAM_SITE_LIBBIN/FOAM_LIBBIN (build it: ./Allwmake at repo root)"
    echo "      OMP_NUM_THREADS=$OMP_NUM_THREADS (pinned)"
}

# ------------------------------------------------------------------ sizing ---
# Default is the VERBATIM production mesh (dx = 0.001, 3,328,308 cells,
# ~130 s/step serial).  COARSE=1 selects dx = 0.003 (~115k cells, minutes).
# The dictionaries are IDENTICAL between the two sizes except this one dx
# substitution (the same #eval blockMeshDict sed Alltest uses; the
# 1.36-0.4 ULP decimal-rounding guard lives inside blockMeshDict itself and
# is untouched by the sed).
#
# select_size "<verbatim wall-time estimate>" "<verbatim disk estimate>"
select_size()
{
    if [ "${COARSE:-0}" = "1" ]
    then
        SIZE=coarse; DX=0.003
        echo "      size: COARSE (dx=0.003, ~115k-cell source, minutes-scale)"
    else
        SIZE=verbatim; DX=0.001
        printf '\033[1m'
        echo "=============================================================="
        echo "  VERBATIM SIZE SELECTED (dx = 0.001 -> 3,328,308-cell source)"
        echo "  Measured ~130 s/step serial on this mesh."
        echo "  Estimated wall time (serial): $1"
        echo "  Estimated disk:               $2"
        echo "  Check the df line below before continuing."
        echo "  For a minutes-scale functional pass:   COARSE=1 ./Allrun"
        echo "=============================================================="
        printf '\033[0m'
        df -h . | tail -1
    fi
}

apply_size()      # apply_size <caseDir> — sed the dx line when coarse
{
    if [ "$SIZE" = coarse ]
    then
        sed -i 's/^dx       0.001;/dx       0.003;/' "$1/system/blockMeshDict"
    fi
    grep -q "^dx       $DX;" "$1/system/blockMeshDict" \
        || fail "dx substitution failed in $1/system/blockMeshDict"
}

# -------------------------------------------------------------- utilities ----
assert_grep()     # assert_grep <file> <pattern> <what>
{
    grep -q "$2" "$1" || fail "$3 (pattern '$2' not in $1)"
}

run_logged()      # run_logged <logName> <cmd...> — run in CWD, tee-free logging
{
    local log=$1; shift
    local t0=$SECONDS
    "$@" > "$log" 2>&1 || fail "'$*' failed (see $PWD/$log)"
    echo "      $* : $(( SECONDS - t0 )) s (log: $log)"
}

count_or_zero()   # count_or_zero <pattern> <file>  (grep -c that never kills -e)
{
    grep -c "$1" "$2" 2>/dev/null || true
}

# ----------------------------------------------------- source-case assembly --
# make_source_case <dest> — copy tutorials/squareCylinderFace/case (single
# source of truth) and apply the size substitution.  controlDict is NOT
# copied here; each mode installs its own.
make_source_case()
{
    rm -rf "$1"
    mkdir -p "$(dirname "$1")"
    cp -a "$TUT/case" "$1"
    rm -f "$1/system/controlDict"
    apply_size "$1"
    # v1.2: div(phi,U) of the tutorial source is the article's scheme
    # (Gauss limitedLinear 0.95).  SQC_DIVU="Gauss linear" restores the scheme
    # the resimFoam v1.1 tutorial shipped with.
    if [ -n "${SQC_DIVU:-}" ]
    then
        sed -i "s/^    div(phi,U)      .*;/    div(phi,U)      ${SQC_DIVU};/" "$1/system/fvSchemes"
        grep -q "^    div(phi,U)      ${SQC_DIVU};" "$1/system/fvSchemes" \
            || fail "div(phi,U) substitution failed in $1/system/fvSchemes"
        echo "      div(phi,U): ${SQC_DIVU} (SQC_DIVU)"
    fi
}

# alias_source_times <caseDir> <t0> [deltaT]
# resimInit derives the window start near the first stored frame and reads the
# source initial fields from a source time directory with that exact name
# (e.g. 0.0199/0.0201/0.0202 around a 0.02 window start).  Hard-link aliases
# of the written <t0> directory cover every candidate (Alltest technique).
# With the optional deltaT the candidates are COMPUTED for the actual window:
# t0-dt (ghost mode start), t0+dt, t0+2dt (face-mode cubic-safe start), named
# in the source's timeFormat-general spelling (%.6g, e.g. 0.1998 for a 0.2
# window at dt=2e-4).  Without it the historic 0.02-window list is kept.
alias_source_times()
{
    local c=$1 t0=$2 dt=${3:-} t list
    if [ -n "$dt" ]; then
        list=$(awk -v t0="$t0" -v dt="$dt" \
            'BEGIN{printf "%.6g %.6g %.6g", t0-dt, t0+dt, t0+2*dt}')
    else
        list="0.0199 0.0201 0.0202"
    fi
    for t in $list
    do
        [ "$t" = "$t0" ] && continue
        [ -d "$c/$t" ] || cp -al "$c/$t0" "$c/$t" 2>/dev/null || cp -a "$c/$t0" "$c/$t"
    done
}

# fix_subset_start <subsetDir> <sourceCaseDir> <t0>
# Normalizes the resimInit-derived start directory (0.0199xx) to the window
# start <t0>, asserts timeFormat general (trap: 'fixed' breaks the ghost
# frame directory lookups), and mirrors the source's <t0>/uniform (time
# index/deltaT state) into the subset start directory when the source has one
# (PAIR STATE LAW / backward-ddt step-1 operator selection; see
# man pimpleFoamPrecise, PAIR STATE LAW).
fix_subset_start()
{
    # optional 4th arg: numeric tolerance -- rename ANY start dir within
    # |t - t0| <= tol to t0 (resimInit derives its start from the first
    # store frame, which can land a few deltaT off the window start for
    # arbitrary windows; without the arg, the historic 0.02-window
    # behaviour is preserved)
    local sub=$1 src=$2 t0=$3 tol=${4:-} d b
    if [ -n "$tol" ]; then
        # resimInit can leave SEVERAL near-t0 dirs holding fields for
        # DIFFERENT meshes (e.g. interior-only vs interior+ghost band) --
        # never merge them.  The authoritative one is recorded by
        # resimInit itself: the startTime it wrote into the subset
        # controlDict.  Take that dir, drop every other near-t0 leftover.
        local tstart
        tstart=$(sed -n 's/^startTime[[:space:]]*\([0-9.eE+-]*\);.*/\1/p' \
                 "$sub/system/controlDict" | head -1)
        if [ -n "$tstart" ] && [ "$tstart" != "$t0" ] && [ -d "$sub/$tstart" ]
        then
            rm -rf "$sub/$t0"
            mv "$sub/$tstart" "$sub/$t0"
        fi
        for d in "$sub"/[0-9]*
        do
            [ -d "$d" ] || continue
            b=$(basename "$d")
            [ "$b" = "$t0" ] && continue
            if [ "$(awk -v a="$b" -v c="$t0" -v e="$tol" \
                    'BEGIN{x=a-c; if(x<0)x=-x; print (x<=e)?1:0}')" = 1 ]
            then rm -rf "$d"; fi
        done
        ls "$sub/$t0" 2>/dev/null | grep -qv '^uniform$' \
            || fail "start dir $t0 holds no fields after resimInit (controlDict startTime=$tstart; have: $(ls -d "$sub"/0* 2>/dev/null | tr '\n' ' '))"
    else
        for d in "$sub"/0.0199*
        do
            [ -d "$d" ] && mv "$d" "$sub/$t0"
        done
    fi
    [ -d "$sub/$t0" ] || fail "subset start dir $t0 missing after resimInit (have: $(ls -d "$sub"/0* 2>/dev/null | tr '\n' ' '))"
    sed -i -e "s/^startTime.*/startTime       $t0;/" \
           -e 's/^timeFormat.*/timeFormat      general;/' "$sub/system/controlDict"
    assert_grep "$sub/system/controlDict" '^timeFormat *general;' "timeFormat general"
    if [ -d "$src/$t0/uniform" ]
    then
        if [ -d "$sub/$t0/uniform" ]
        then
            note "uniform/time: present in subset start dir (mirrored by resimInit)"
        else
            cp -a "$src/$t0/uniform" "$sub/$t0/uniform"
            note "uniform/time: mirrored $src/$t0/uniform -> subset (resimInit did not)"
        fi
    else
        note "uniform/time: source $t0 has none (fresh start) - nothing to mirror"
    fi
}

# fix_subset_start_face <subsetDir> <sourceCaseDir>
# Face-mode (mode-3) variant: resimInit derives the start from the store's
# cubic-safe initial snapshot (t0 + 2 steps, e.g. 0.0202) and trims endTime
# for cubic lookahead (e.g. 0.0298) — the start directory is kept AS DERIVED.
# Fixes applied here: timeFormat general (resimInit writes 'fixed' on this
# path — the documented trap), writeInterval set to the window END time index
# so the endpoint actually gets written (see the arithmetic note below), and
# the uniform/time mirror guard.
# Sets: T0 (start time), ET (end time), DT, NSTEPS, EIDX.
fix_subset_start_face()
{
    local sub=$1 src=$2 d n=0
    T0=""
    for d in "$sub"/0.[0-9]*
    do
        [ -d "$d" ] || continue
        T0=$(basename "$d"); n=$((n+1))
    done
    [ "$n" -eq 1 ] && [ -n "$T0" ] \
        || fail "expected exactly one start dir in the subset, found $n ($(ls -d "$sub"/0* 2>/dev/null | tr '\n' ' '))"
    grep -q "^startTime *$T0;" "$sub/system/controlDict" \
        || fail "subset controlDict startTime does not match start dir $T0"
    ET=$(awk '/^endTime/{gsub(";","",$2); print $2; exit}' "$sub/system/controlDict")
    DT=$(awk '/^deltaT/{gsub(";","",$2); print $2; exit}' "$sub/system/controlDict")
    NSTEPS=$(awk -v a="$T0" -v b="$ET" -v d="$DT" 'BEGIN{printf "%d", (b-a)/d + 0.5}')
    [ "$NSTEPS" -gt 0 ] || fail "bad step count derived from $T0 -> $ET @ $DT"
    sed -i 's/^timeFormat.*/timeFormat      general;/' "$sub/system/controlDict"
    assert_grep "$sub/system/controlDict" '^timeFormat *general;' "timeFormat general"
    if [ -d "$src/$T0/uniform" ] && [ ! -d "$sub/$T0/uniform" ]
    then
        cp -a "$src/$T0/uniform" "$sub/$T0/uniform"
        note "uniform/time: mirrored $src/$T0/uniform -> subset"
    elif [ -d "$sub/$T0/uniform" ]
    then
        note "uniform/time: present in subset start dir"
    else
        note "uniform/time: none available at $T0 - nothing to mirror"
    fi
    # Endpoint-write arithmetic: 'writeControl timeStep' fires on the ABSOLUTE
    # timeIndex (mirrored from the source via uniform/time, e.g. 200), so the
    # interval must equal the END index — a smaller multiple of anything else
    # writes early or never (measured: interval 96 from index 200 wrote 0.029
    # and skipped the 0.0298 endpoint).
    local sidx=0
    if [ -f "$sub/$T0/uniform/time" ]
    then
        sidx=$(awk '/^index/{gsub(";","",$2); print $2; exit}' "$sub/$T0/uniform/time")
    fi
    EIDX=$(( sidx + NSTEPS ))
    sed -i "s/^writeInterval.*/writeInterval   $EIDX;/" "$sub/system/controlDict"
    note "window: $T0 -> $ET ($NSTEPS steps from time index $sidx; endpoint write at index $EIDX)"
}

# replace_pimple <fvSolutionFile> <fragmentFile>
# Wholesale replacement of the PIMPLE block.  resimInit copies the source
# fvSolution (inheriting the dump member's flags), so per-member dictionaries
# must be re-asserted — and a fragment splice beats a pile of per-key seds.
replace_pimple()
{
    sed -i '/^PIMPLE$/,/^}/d' "$1"
    cat "$2" >> "$1"
    [ "$(grep -c '^PIMPLE' "$1")" -eq 1 ] || fail "PIMPLE block splice failed in $1"
}

# ------------------------------------------------------------------ probes ---
# add_probes_functions <controlDict> <fragment>
# The shipped source controlDict ends with the functions{...} closing brace as
# the last non-empty content line; splice the probes entry before it.  The
# resimInit-generated subset controlDict has NO functions block; append one.
add_probes_functions()
{
    local cd=$1 frag=$2
    if grep -q '^functions' "$cd"
    then
        # last line of the file must be the functions closing brace
        [ "$(tail -1 "$cd" | tr -d '[:space:]')" = "}" ] \
            || fail "cannot splice probes: $cd does not end with functions '}'"
        sed -i '$ d' "$cd"
        cat "$frag" >> "$cd"
        echo "}" >> "$cd"
    else
        { echo ""; echo "functions"; echo "{"; cat "$frag"; echo "}"; } >> "$cd"
    fi
    assert_grep "$cd" windowProbes "probes functionObject spliced into $cd"
}

# probe_rms <probeFile> <ncomp> <tmin>
# Prints one line per station: "<i> <mean> <rmsFluct>" computed over rows with
# time >= tmin.  ncomp=1 for p; ncomp=3 for U (statistic taken on |U|).
probe_rms()
{
    awk -v NC="$2" -v TMIN="$3" '
        !/^#/ && NF > 1 && ($1+0) >= TMIN {
            gsub(/[()]/, "")
            n++
            np = (NF-1)/NC
            for (pi = 0; pi < np; pi++) {
                if (NC == 1) v = $(2+pi)
                else {
                    x = $(2+pi*3); y = $(3+pi*3); z = $(4+pi*3)
                    v = sqrt(x*x + y*y + z*z)
                }
                s[pi] += v; ss[pi] += v*v
            }
        }
        END {
            if (n == 0) exit 3
            for (pi = 0; pi < np; pi++) {
                m = s[pi]/n
                r2 = ss[pi]/n - m*m; if (r2 < 0) r2 = 0
                printf "%d %.6e %.6e\n", pi, m, sqrt(r2)
            }
        }' "$1"
}

# probe_report <srcFile> <winFile> <ncomp> <tmin> <label> <absCeiling>
# Side-by-side RMS report (source run vs window replay), station by station.
# Gates only sanity, not statistics: values finite, replay mean below an
# absurdity ceiling.  (On the 0.01 s smoke window — about 2% of a shedding
# cycle — RMS equality is not a meaningful acceptance criterion; see README.)
probe_report()
{
    local srcF=$1 winF=$2 nc=$3 tmin=$4 label=$5 ceil=$6
    [ -s "$srcF" ] || fail "$label: source probe file missing/empty ($srcF)"
    [ -s "$winF" ] || fail "$label: replay probe file missing/empty ($winF)"
    if grep -qi nan "$srcF" "$winF"; then fail "$label: NaN in probe data"; fi
    local srcR winR
    srcR=$(probe_rms "$srcF" "$nc" "$tmin") || fail "$label: no source probe rows past t=$tmin"
    winR=$(probe_rms "$winF" "$nc" "$tmin") || fail "$label: no replay probe rows past t=$tmin"
    echo "      $label RMS (fluctuation about the mean), t >= $tmin:"
    echo "        station |   source mean |    source RMS |   replay mean |    replay RMS"
    paste <(echo "$srcR") <(echo "$winR") | while read -r i sm sr j wm wr
    do
        printf '        %7s | %13s | %13s | %13s | %13s\n' "$i" "$sm" "$sr" "$wm" "$wr"
        awk -v m="$wm" -v c="$ceil" 'BEGIN{ exit !(m == m && m < c && m > -c) }' \
            || fail "$label: replay mean $wm at station $i beyond sanity ceiling $ceil"
    done
    # summarize into the verdict block (first station)
    note "$label station-0 RMS: source $(echo "$srcR" | awk 'NR==1{print $3}') vs replay $(echo "$winR" | awk 'NR==1{print $3}')"
}

# probe_gate_meanrel <srcFile> <winFile> <ncomp> <tmin> <label> <relTol>
# Quantitative gate: the replay station means must track the source station
# means within relTol (skipped for near-zero source means).  Catches the
# walled-rim / dead-window failure class (measured: a zero-seeded advective
# rim collapsed |U| from 0.53 to 0.21 while the run still printed End).
probe_gate_meanrel()
{
    local srcR winR
    srcR=$(probe_rms "$1" "$3" "$4") || fail "$5: no source probe rows"
    winR=$(probe_rms "$2" "$3" "$4") || fail "$5: no replay probe rows"
    paste <(echo "$srcR") <(echo "$winR") | while read -r i sm sr j wm wr
    do
        awk -v s="$sm" -v w="$wm" -v t="$6" 'BEGIN{
            d = w - s; if (d < 0) d = -d
            m = s;     if (m < 0) m = -m
            exit !(w == w && (m < 1e-6 || d <= t*m))
        }' || fail "$5: replay mean $wm vs source mean $sm at station $i (tolerance $6 relative)"
    done
    note "$5: replay station means within $6 (relative) of the source"
}

# probe_gate_rmscap <winFile> <ncomp> <tmin> <label> <absCap>
# Quantitative gate: replay fluctuation RMS below an absolute cap (for fields
# whose mean is ~0, where a relative mean check is meaningless — e.g. p:
# healthy smoke ~3e-3, walled-rim failure 5.9-30.7).
probe_gate_rmscap()
{
    probe_rms "$1" "$2" "$3" | while read -r i m r
    do
        awk -v r="$r" -v c="$5" 'BEGIN{ exit !(r == r && r <= c) }' \
            || fail "$4: replay RMS $r at station $i exceeds cap $5"
    done
    note "$4: replay RMS below $5 at all stations"
}
