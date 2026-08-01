#!/bin/bash
#------------------------------------------------------------------------------
# Fetch the experimental and DNS reference data for the square-cylinder case.
#
#     ./fetch-reference-data.sh            # download both, then verify
#     ./fetch-reference-data.sh            # again: no-op, already present
#
# Only DATA is fetched. The ERCOFTAC comparison FIGURE is deliberately not
# downloaded or redistributed -- plots/plot-profiles.py reproduces its layout
# from the data instead.
#
# Both datasets belong to their authors and are NOT redistributed in this
# repository; this script downloads them from the publishers and lays them out
# where the plotters look. See README.md for the citations.
#
#   Lyn et al. 1995 (LDV)   275 KB   ERCOFTAC Classic Collection, case 043
#   Trias et al. 2015 (DNS) 389 MB   CTTC/UPC -- only profiles/ is extracted
#
# Overrides:
#   LYN_URL= / TRIAS_URL=      alternative download URLs
#   LYN_SRC= / TRIAS_SRC=      a local directory or archive instead of a download
#   TLS_INSECURE=1             skip TLS verification (see the note below)
#------------------------------------------------------------------------------
set -uo pipefail
cd "${0%/*}"
HERE=$(pwd)

LYN_URL=${LYN_URL:-'http://cfd.mace.manchester.ac.uk/ercoftac/lib/exe/fetch.php?media=cdata:case043:vssc-allfiles.tar.gz'}
TRIAS_URL=${TRIAS_URL:-'https://www.cttc.upc.edu/downloads/SqCyl22K/Cyl22K.tar.gz'}

# Stations the shipped plotters ask for. plot-profiles.py defaults to the five
# ERCOFTAC UFR2-02 stations; the rest serve the replay-comparison and
# phase-averaged figures.
LYN_FILES="t_d0250_avg.dat t_d1000_avg.dat t_d1375_avg.dat t_d2000_avg.dat
           t_d2500_avg.dat t_d4000_avg.dat t_d6000_avg.dat"
TRIAS_FILES="Cyl22K_X030 Cyl22K_X100 Cyl22K_X150 Cyl22K_X200 Cyl22K_X250 Cyl22K_X400"

have_all() {  # $1=dir  $2=file list
    local f
    for f in $2; do [ -s "$1/$f" ] || return 1; done
    return 0
}

download() {  # $1=url  $2=output file -- echoes a reason on failure
    local url=$1 out=$2 insecure=""
    [ "${TLS_INSECURE:-0}" = 1 ] && insecure="--no-check-certificate"
    if command -v wget >/dev/null 2>&1; then
        wget -q --show-progress --timeout=90 --tries=3 $insecure -O "$out" "$url" && return 0
    elif command -v curl >/dev/null 2>&1; then
        # some publishers refuse curl's default agent; give it a browser one
        curl -fsSL --max-time 900 ${insecure:+-k} \
             -A 'Mozilla/5.0 (X11; Linux x86_64) Firefox/128.0' -o "$out" "$url" && return 0
    else
        echo "  neither wget nor curl is installed"; return 1
    fi
    rm -f "$out"
    return 1
}

unpack_into() {  # $1=archive-or-dir  $2=dest  $3=tar wildcard  $4=find pattern
    local src=$1 dst=$2 wild=$3 pat=$4 tmp
    mkdir -p "$dst"
    tmp=$(mktemp -d) || return 1
    case "$src" in
        *.tar.gz|*.tgz) tar xzf "$src" -C "$tmp" --wildcards "$wild" 2>/dev/null \
                        || tar xzf "$src" -C "$tmp" 2>/dev/null ;;
        *.tar)          tar xf  "$src" -C "$tmp" 2>/dev/null ;;
        *.zip)          (cd "$tmp" && unzip -q "$src") 2>/dev/null ;;
        *)              [ -d "$src" ] && cp -a "$src/." "$tmp/" ;;
    esac
    # flatten: the collections nest under phase_av/ and profiles/
    find "$tmp" -type f -name "$pat" -exec cp -f {} "$dst/" \; 2>/dev/null
    rm -rf "$tmp"
}

get() {  # $1=label $2=dir $3=filelist $4=url $5=src-override $6=tar-wildcard $7=find-pattern
    local label=$1 dir=$2 list=$3 url=$4 src=$5 wild=$6 pat=$7 tmp
    if have_all "$dir" "$list"; then
        echo "  $label: already present"; return 0
    fi
    if [ -n "$src" ]; then
        echo "  $label: taking $src"
        unpack_into "$src" "$dir" "$wild" "$pat"
    else
        echo "  $label: downloading"
        tmp=$(mktemp -d)/payload.tar.gz
        if download "$url" "$tmp"; then
            unpack_into "$tmp" "$dir" "$wild" "$pat"
            rm -rf "$(dirname "$tmp")"
        else
            rm -rf "$(dirname "$tmp")"
            return 1
        fi
    fi
    have_all "$dir" "$list"
}

echo "reference-data:"
ok=0
get "Lyn 1995 LDV  " "$HERE/lyn"   "$LYN_FILES"   "$LYN_URL"   "${LYN_SRC:-}" \
    '*phase_av/*' 't_d*_avg.dat' || ok=1
get "Trias 2015 DNS" "$HERE/trias" "$TRIAS_FILES" "$TRIAS_URL" "${TRIAS_SRC:-}" \
    '*profiles/*' 'Cyl22K_X*' || ok=1

echo "verification:"
for pair in "lyn:$LYN_FILES" "trias:$TRIAS_FILES"; do
    d=${pair%%:*}; l=${pair#*:}; have=0; miss=0
    for f in $l; do [ -s "$HERE/$d/$f" ] && have=$((have+1)) || miss=$((miss+1)); done
    printf '  %-6s %d present, %d missing\n' "$d" "$have" "$miss"
done

if [ "$ok" -ne 0 ]; then
    cat <<'EOM'

Something did not come down. Two things account for almost every failure:

  * TLS.  www.cttc.upc.edu is signed by a CA (GEANT / Hellenic Academic and
    Research Institutions) that some trust stores do not carry, and the
    download then fails verification rather than being blocked. Update your CA
    bundle (ca-certificates), or, if you accept the trade-off, re-run with
    TLS_INSECURE=1 -- it is not the default because silently skipping
    certificate checks is not something a fetch script should decide for you.

  * The publishers moved the files.  Take the current URLs from the citations
    in README.md and pass them as LYN_URL= / TRIAS_URL=, or download by hand
    and point LYN_SRC= / TRIAS_SRC= at the archive or directory.

The validation gate does NOT depend on this data: run-validation.sh computes
RSTOL from source-vs-replay only. Missing references degrade
plots/plot-profiles.py to the CFD curves alone; nothing else changes.
EOM
    exit 1
fi
echo "reference-data: complete"
