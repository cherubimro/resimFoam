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
#   TLS_INSECURE=1             skip TLS verification outright.  Not needed for
#                              the CTTC host: its incomplete certificate chain
#                              is completed automatically, verification intact.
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

# The CTTC host serves its LEAF CERTIFICATE ONLY -- it omits the "GEANT TLS
# RSA 1" intermediate, so the chain cannot be built and wget stops at "Unable
# to locally verify the issuer's authority".  Nothing is missing locally: the
# HARICA TLS RSA Root CA 2021 that signs that intermediate IS in the ordinary
# trust store, and the leaf publishes where the intermediate lives in its
# Authority Information Access extension.  So fetch it and complete the chain
# ourselves -- verification stays ON, which is the whole point.  Fetching the
# intermediate over plain HTTP is safe: a substituted one cannot chain to the
# trusted root, so the retry would simply fail again.
#
# Echoes the path of a CA bundle (system roots + intermediate), or nothing.
chain_bundle() {  # $1=https url
    local host aia inter sys bundle
    host=$(printf '%s' "$1" | sed -e 's|^https://||' -e 's|/.*$||')
    command -v openssl >/dev/null 2>&1 || return 1
    aia=$(openssl s_client -connect "$host:443" -servername "$host" </dev/null 2>/dev/null \
          | openssl x509 -noout -text 2>/dev/null \
          | sed -n 's|.*CA Issuers - URI:\(http://[^ ]*\).*|\1|p' | head -1)
    [ -n "$aia" ] || return 1
    for sys in /etc/ssl/certs/ca-certificates.crt /etc/pki/tls/certs/ca-bundle.crt \
               /etc/ssl/ca-bundle.pem /var/lib/ca-certificates/ca-bundle.pem; do
        [ -f "$sys" ] && break || sys=
    done
    [ -n "$sys" ] || return 1
    inter=$(mktemp) || return 1
    bundle=$(mktemp) || { rm -f "$inter"; return 1; }
    if download_raw "$aia" "$inter.raw" ""; then
        # the AIA copy is usually DER; openssl converts, or it was PEM already
        openssl x509 -inform DER -in "$inter.raw" -out "$inter" 2>/dev/null \
            || cp "$inter.raw" "$inter"
        if cat "$sys" "$inter" > "$bundle" 2>/dev/null && [ -s "$bundle" ]; then
            rm -f "$inter" "$inter.raw"; echo "$bundle"; return 0
        fi
    fi
    rm -f "$inter" "$inter.raw" "$bundle"
    return 1
}

download_raw() {  # $1=url  $2=out  $3=extra wget/curl TLS args
    local url=$1 out=$2 extra=$3
    if command -v wget >/dev/null 2>&1; then
        wget -q --show-progress --timeout=90 --tries=3 $extra -O "$out" "$url" && return 0
    elif command -v curl >/dev/null 2>&1; then
        # some publishers refuse curl's default agent; give it a browser one
        curl -fsSL --max-time 900 $extra \
             -A 'Mozilla/5.0 (X11; Linux x86_64) Firefox/128.0' -o "$out" "$url" && return 0
    else
        echo "  neither wget nor curl is installed"; return 1
    fi
    rm -f "$out"
    return 1
}

download() {  # $1=url  $2=output file -- echoes a reason on failure
    local url=$1 out=$2 bundle capath
    # forced insecure, if the caller has decided that trade-off up front
    if [ "${TLS_INSECURE:-0}" = 1 ]; then
        command -v wget >/dev/null 2>&1 && capath="--no-check-certificate" || capath="-k"
        download_raw "$url" "$out" "$capath" && return 0
        return 1
    fi
    # 1. ordinary, fully verified
    download_raw "$url" "$out" "" && return 0
    # 2. still verified, with the server's missing intermediate supplied by us
    case "$url" in https://*)
        if bundle=$(chain_bundle "$url"); then
            command -v wget >/dev/null 2>&1 \
                && capath="--ca-certificate=$bundle" || capath="--cacert $bundle"
            echo "  completing the server's certificate chain from its AIA and retrying"
            if download_raw "$url" "$out" "$capath"; then rm -f "$bundle"; return 0; fi
            rm -f "$bundle"
        fi
    ;; esac
    # 3. last resort: unverified.  Announced, never silent.
    command -v wget >/dev/null 2>&1 && capath="--no-check-certificate" || capath="-k"
    echo "  WARNING: falling back to an UNVERIFIED download (TLS chain could not be completed)"
    download_raw "$url" "$out" "$capath" && return 0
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

  * TLS.  www.cttc.upc.edu serves its leaf certificate WITHOUT the "GEANT TLS
    RSA 1" intermediate, so the chain cannot be built locally.  This script
    already handles that by itself: it reads the intermediate's address from
    the certificate's Authority Information Access extension, fetches it, and
    retries with verification still on.  If you are seeing this message the
    retry failed too -- most likely no openssl, no outbound HTTP to
    crt.harica.gr, or a trust store without the HARICA root.  The script then
    falls back to an unverified download and says so; TLS_INSECURE=1 skips
    straight to that if you have already accepted the trade-off.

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
