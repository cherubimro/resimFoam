#!/bin/bash
#------------------------------------------------------------------------------
# Fetch the experimental and DNS reference data for the square-cylinder case.
#
# Only DATA is handled here.  The ERCOFTAC comparison FIGURE is deliberately not
# fetched or redistributed -- plots/plot-profiles.py reproduces its layout from
# the data instead.
#
# The datasets are third-party and are NOT redistributed in this repository.
# Provide a source and this script will place them in the layout the plotters
# expect, then verify what it got:
#
#     reference-data/lyn/    t_d0250_avg.dat, t_d1000_avg.dat, ...
#     reference-data/trias/  Cyl22K_X030, Cyl22K_X100, ...
#
# Usage:
#     ./fetch-reference-data.sh                     # report what is missing
#     LYN_SRC=<url|dir|archive> ./fetch-reference-data.sh
#     TRIAS_SRC=<url|dir|archive> ./fetch-reference-data.sh
#
# <url> is fetched with curl, <archive> (.tar.gz/.tgz/.zip) is unpacked, <dir>
# is copied.  In every case the files are flattened into the layout above.
#------------------------------------------------------------------------------
set -euo pipefail
cd "${0%/*}"
HERE=$(pwd)

# Stations the shipped plotters ask for.  plot-profiles.py defaults to the five
# ERCOFTAC UFR2-02 stations; the other two are used by the replay-comparison and
# phase-averaged figures.
LYN_FILES="t_d0250_avg.dat t_d1000_avg.dat t_d1375_avg.dat t_d2000_avg.dat
           t_d2500_avg.dat t_d4000_avg.dat t_d6000_avg.dat"
TRIAS_FILES="Cyl22K_X030 Cyl22K_X100 Cyl22K_X150 Cyl22K_X200 Cyl22K_X250 Cyl22K_X400"

place() {   # $1 = source spec, $2 = destination dir, $3 = find-pattern
    local src=$1 dst=$2 pat=$3 tmp
    mkdir -p "$dst"
    tmp=$(mktemp -d)
    trap 'rm -rf "$tmp"' RETURN
    case "$src" in
        http://*|https://*)
            echo "  fetching $src"
            curl -fsSL "$src" -o "$tmp/payload" || { echo "  FAILED: $src"; return 1; }
            case "$src" in
                *.zip)          (cd "$tmp" && unzip -q payload) ;;
                *.tar.gz|*.tgz) (cd "$tmp" && tar xzf payload) ;;
                *.tar)          (cd "$tmp" && tar xf payload) ;;
                *)              cp "$tmp/payload" "$dst/" ;;
            esac ;;
        *.zip)          (cd "$tmp" && unzip -q "$src") ;;
        *.tar.gz|*.tgz) tar xzf "$src" -C "$tmp" ;;
        *.tar)          tar xf "$src" -C "$tmp" ;;
        *)              [ -d "$src" ] || { echo "  not a directory: $src"; return 1; }
                        cp -a "$src/." "$tmp/" ;;
    esac
    # flatten: the collections nest the files under Data/... or profiles/...
    find "$tmp" -type f -name "$pat" -exec cp -f {} "$dst/" \;
}

report() {  # $1 = dir, $2 = file list, $3 = label
    local dir=$1 list=$2 label=$3 missing=0 have=0
    for f in $list; do
        if [ -s "$dir/$f" ]; then have=$((have+1)); else missing=$((missing+1)); fi
    done
    printf '  %-24s %d present, %d missing  (%s)\n' "$label" "$have" "$missing" "$dir"
    [ "$missing" -eq 0 ]
}

echo "reference-data: placing datasets"
[ -n "${LYN_SRC:-}"   ] && place "$LYN_SRC"   "$HERE/lyn"   't_d*_avg.dat' || true
[ -n "${TRIAS_SRC:-}" ] && place "$TRIAS_SRC" "$HERE/trias" 'Cyl22K_*'     || true

echo "reference-data: verification"
ok=0
report "$HERE/lyn"   "$LYN_FILES"   "Lyn 1995 LDV"    || ok=1
report "$HERE/trias" "$TRIAS_FILES" "Trias 2015 DNS"  || ok=1

if [ "$ok" -ne 0 ]; then
    cat <<'EOM'

Some reference files are missing.  They are third-party datasets and this repo
does not redistribute them -- see reference-data/README.md for the citations and
where each collection is published, then re-run with LYN_SRC= / TRIAS_SRC= set.

The validation gate does NOT depend on this data: run-validation.sh computes
RSTOL from source-vs-replay only.  Missing references degrade plot-profiles.py
to the CFD curves alone; nothing else changes.
EOM
    exit 1
fi
echo "reference-data: complete"
