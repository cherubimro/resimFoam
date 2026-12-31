#!/bin/bash
#
# Copyright (C) 2026 Alin-Adrian Anton <alin.anton@upt.ro>
# Part of resimFoam (GPLv3, see COPYING), built on OpenFOAM.
#
#------------------------------------------------------------------------------
# Validate the three store codecs of v1.2 (resimCodec3p, resimCodec3n,
# resimCodec2a) and their shared core, on the stores of the square-cylinder
# testcases.  Every check is a property, not a golden file:
#
#   core        the unit tests of applications/resimCodec/test (plain C++)
#   all codecs  the coding is deterministic (two encodes: the same bytes);
#               the decoded tables keep the header and footer bytes of the
#               store; tables a codec does not code are copied unchanged;
#               a damaged sidecar or other knot options are refused
#   3p          node p within the 6-bit block-float bound; gradU keeps the
#               sign of every value; gradp is the time mean of the knots;
#               the net flux of the decoded U equals the true one (the
#               correction on) and does not without it; more bits, less error
#   3n          the lossless-knot null control is exact (error 0 at the
#               knots); 16-bit coding is near lossless; -everyStep writes
#               every frame; a table in log space; the mode-2 band path
#   2a          the band p within the 8-bit bound; with 16 bits and every
#               edge kept the decoded band U is close to the lossless vector-
#               potential reconstruction (resimPotential -reconstruct)
# (16 bits is the most a large table takes: the rANS table holds at most
#  65536 distinct values, see the unit tests)
#   replays     the mode-3 window replayed from a decoded store (3p, rule c;
#               3n -everyStep, internal face): reaches its end, finite, and
#               the probe deviation from the plain replay is printed
#
# Run the testcases first, each in its own directory (they write into their
# own tree; the two mode-3 rules use the same directory, so copy it):
#   ( cd tutorials/squareCylinderFace/testcases/mode2-band  && COARSE=1 ./Allrun )
#   ( cd tutorials/squareCylinderFace/testcases/mode3-shell && COARSE=1 ./Allrun )
#   cp -a tutorials/squareCylinderFace/testcases/mode3-shell /some/m3internal
#   ( cd /some/m3internal && COARSE=1 M3RULE=internal ./Allrun )
#   M3I=/some/m3internal bash tests/validate-codecs.sh
# A part whose testcase is missing is skipped (SKIP), not failed.
# Environment: M2, M3C, M3I (the testcase directories), WORK (scratch, default
# $TMPDIR), CXX / UNIT_CXXFLAGS / UNIT_OUT (the unit-test build), REPLAY=0
# (no replays).  OpenFOAM sourced, resimFoam on PATH, python3 with numpy.
#------------------------------------------------------------------------------
set -u

REPO=$(cd "$(dirname "$0")/.." && pwd)
RT=$REPO/tutorials/squareCylinderFace/testcases
M2=${M2:-$RT/mode2-band}
M3C=${M3C:-$RT/mode3-shell}
M3I=${M3I:-}
WORK=${WORK:-${TMPDIR:-/tmp}/resim-codecs-$$}
CHK="python3 -I $REPO/tests/codec-check.py"
REPLAY=${REPLAY:-1}
# knots every 5 steps, nodes every 25 (the testcase stores: 101 frames 0.02 -> 0.03 at 1e-4 -> 21 knots); the last
# step used is the last node in the store (setk below sets K, KN, NK for a store)
BOX=(-boxLo "(0.10 -0.175 0.02)" -boxHi "(0.45 0.175 0.37)")   # the testcase window (windows/controlDict.Alltest)

pass=0; fail=0; skip=0
ok(){ echo "  PASS: $1"; pass=$((pass+1)); }
no(){ echo "  FAIL: $1"; fail=$((fail+1)); }
sk(){ echo "  SKIP: $1"; skip=$((skip+1)); }
gate(){ if eval "$1"; then ok "$2"; else no "$2"; fi; }      # gate <shell test> <what>
lt(){ awk -v a="$1" -v b="$2" 'BEGIN{exit !(a == a && a+0 < b+0)}'; }   # a < b (and a is a number)
run(){ local log=$1; shift; "$@" > "$log" 2>&1; }             # run <log> <cmd...>
storedt(){ local m; for m in "$1/extractionMetadata" "$(dirname "$1")/oldInternalFaces/extractionMetadata"; do
           [ -f "$m" ] && awk '$1 == "deltaT" {gsub(";", "", $2); if ($2 + 0 > 0) {print $2; f = 1; exit}} END{exit !f}' "$m" && return; done; echo 1e-4; }
setk(){ # setk <store dir>: K (options), KN (knot frame names), NK, MAXS (last node step)
  local dt; dt=$(storedt "$1")
  MAXS=$(ls "$1" | grep -E '^[0-9]' | sort -g | awk -v d=$dt 'NR == 1{t0 = $1} {s = int(($1 - t0)/d + 0.5)} END{print int(s/25)*25}')
  K="-knot 5 -node 25 -maxStep $MAXS"
  KN=$(ls "$1" | grep -E '^[0-9]' | sort -g | awk -v d=$dt -v m=$MAXS 'NR == 1{t0 = $1} {s = int(($1 - t0)/d + 0.5); if (s % 5 == 0 && s <= m) print $1}')
  NK=$(echo "$KN" | wc -l); }
nodes(){ echo "$KN" | awk 'NR % 5 == 1'; }
md5dir(){ (cd "$1" && [ -n "$(find . -name "$2" -type f)" ] && find . -name "$2" -type f | sort | xargs md5sum | md5sum | cut -c1-32 || echo "none-$RANDOM"); }   # no file: never equal

command -v resimCodec3p > /dev/null 2>&1 || { echo "ERROR: resimCodec3p not on PATH (source OpenFOAM, build resimFoam)" >&2; exit 2; }
python3 -c 'import numpy' 2> /dev/null || { echo "ERROR: python3 with numpy needed" >&2; exit 2; }
mkdir -p "$WORK" || exit 2
echo "validate-codecs: work directory $WORK"

#------------------------------------------------------------------------------
echo "### core: unit tests (applications/resimCodec/test/unitCodecCore.C)"
UO=${UNIT_OUT:-$WORK}
if ${CXX:-g++} -std=c++17 -ffp-contract=off ${UNIT_CXXFLAGS:--O1} -I"$REPO/applications/resimCodec/core" \
     "$REPO/applications/resimCodec/test/unitCodecCore.C" -o "$UO/unitCodecCore" > "$WORK/log.unit.build" 2>&1
then
    "$UO/unitCodecCore" "$WORK" > "$WORK/log.unit" 2>&1; rc=$?
    grep -h "FAIL:" "$WORK/log.unit" | sed 's/^/    /'
    line=$(grep -a "^UNIT " "$WORK/log.unit")
    gate "[ $rc = 0 ] && [ -n \"$line\" ]" "unit tests: ${line#UNIT }"
else
    no "unit tests: the build failed ($(tail -3 "$WORK/log.unit.build" | tr '\n' ' ' | cut -c1-300))"
fi

#------------------------------------------------------------------------------
echo "### resimCodec3p: the mode-3 face table (rule c store)"
S3=$M3C/resimulation/subset
if [ -d "$S3/constant/boundaryData/oldInternalFaces" ] && [ -e "$(ls -d $S3/constant/boundaryData/oldInternalFaces/0* | head -1)/gradU" ]
then
    C=$WORK/c3p; rm -rf $C $C.2 $C.nf $C.hb; mkdir -p $C
    cp -a $S3/constant $S3/system $C/
    for d in $C.2 $C.nf $C.hb; do cp -a $C $d; done
    P=$C/constant/boundaryData/oldInternalFaces; setk $P
    (cd $C && run log.enc resimCodec3p -encode $K); rc=$?
    gate "[ $rc = 0 ] && [ \$(ls $P/*/R3P | wc -l) = $NK ] && [ -s $P/R3P.meta ]" "encode: $NK knots (last step $MAXS), one R3P per knot and R3P.meta ($(grep -a 'net-flux correction' $C/log.enc | head -1 | sed 's/.*resimCodec3p: //'))"
    raw=0; for t in $KN; do for f in U p gradU gradp; do raw=$((raw + $(stat -c %s $P/$t/$f))); done; done
    cod=$(cat $P/*/R3P $P/R3P.meta | wc -c)
    R=$(awk -v a=$cod -v b=$raw 'BEGIN{printf "%.4f", a/b}')
    gate "lt $R 0.3" "coded size $cod bytes = $R of the four tables at the knots ($raw bytes)"
    (cd $C.2 && run log.enc resimCodec3p -encode $K)
    gate "[ \"$(md5dir $P R3P)\" = \"$(md5dir $C.2/constant/boundaryData/oldInternalFaces R3P)\" ]" "deterministic: a second encode writes the same bytes"
    D=$WORK/c3p.dec; rm -rf $D
    (cd $C && run log.dec resimCodec3p -decode -out $D $K); rc=$?
    gate "[ $rc = 0 ] && [ \$(ls $D | grep -c '^[0-9]') = $NK ]" "decode: $NK knot frames"
    bad=0; for t in $KN; do for f in U p gradU gradp; do $CHK layout $D/$t/$f $P/$t/$f > /dev/null || bad=$((bad+1)); done; done
    gate "[ $bad = 0 ]" "decoded U p gradU gradp keep the header and footer bytes of the store ($bad differ)"
    nn=0; bb=0; for t in $(nodes); do nn=$((nn+1)); $CHK bound $D/$t/p $P/$t/p 6 > /dev/null || bb=$((bb+1)); done
    gate "[ $bb = 0 ] && [ $nn -ge 2 ]" "node p within the 6-bit block-float bound ($nn nodes, $bb outside)"
    bs=0; for t in $KN; do $CHK sign $D/$t/gradU $P/$t/gradU > /dev/null || bs=$((bs+1)); done
    gate "[ $bs = 0 ]" "gradU: the sign of every value kept, one magnitude per block ($bs knots not)"
    gp=""; for t in $KN; do gp="$gp $P/$t/gradp"; done; first=$(echo "$KN" | head -1)
    gate "$CHK same $(for t in $KN; do echo -n "$D/$t/gradp "; done) > /dev/null && $CHK mean $D/$first/gradp $gp > /dev/null" "gradp: every decoded frame is the time mean of the knots"
    other=0; cpok=0; for t in $KN; do for f in $(ls $P/$t); do case $f in U|p|gradU|gradp|R3P) ;; *) other=$((other+1)); cmp -s $P/$t/$f $D/$t/$f && cpok=$((cpok+1));; esac; done; done
    gate "[ $other = $cpok ]" "tables not coded ($other files: $(ls $P/$first | grep -v -x -e U -e p -e gradU -e gradp -e R3P | tr '\n' ' ')) copied unchanged"
    eu=$(for t in $KN; do $CHK relerr $D/$t/U $P/$t/U; done | awk '{s+=$2} END{printf "%.3e", s/NR}')
    ep=$(for t in $KN; do $CHK relerr $D/$t/p $P/$t/p; done | awk '{s+=$2} END{printf "%.3e", s/NR}')
    echo "    knot error, rms(decoded - true)/rms(true), mean over knots: U $eu, p $ep (6 node bits, 4 remainder bits)"
    # net flux through the faces, measured with resimCodec3n's check (its own copy of the face geometry)
    nf(){ (cd $1 && resimCodec3n -decode -check -exactKnots -knotStore $2 -tables "U:3:0 p:1:0" $K 2>&1) | awk '/^RESIMCODEC3N_CHECK U /{for(i=1;i<=NF;i++) if($i=="netflux_knots") print $(i+1)}'; }
    q1=$(nf $C $D)
    gate "lt ${q1:-x} 1e-10" "net flux of the decoded U = the true net flux (correction on): relative error ${q1:-none}"
    (cd $C.nf && run log.enc resimCodec3p -encode -noFluxCorrection $K && run log.dec resimCodec3p -decode -out $D.nf $K)
    q0=$(nf $C.nf $D.nf)
    gate "lt 1e-8 ${q0:-0}" "without the correction the net flux is off: relative error ${q0:-none} (the correction is load-bearing)"
    bu=0; for t in $(nodes); do $CHK bound $D.nf/$t/U $P/$t/U 6 > /dev/null || bu=$((bu+1)); done
    gate "[ $bu = 0 ]" "without the correction node U is within the 6-bit bound ($bu nodes outside)"
    (cd $C.hb && run log.enc resimCodec3p -encode -nodeBits 16 -remainder 16 $K && run log.dec resimCodec3p -decode -out $D.hb $K)
    eh=$(for t in $KN; do $CHK relerr $D.hb/$t/U $P/$t/U; done | awk '{s+=$2} END{printf "%.3e", s/NR}')
    gate "lt $eh 1e-4 && lt $eh \$(awk -v e=$eu 'BEGIN{print e/100}')" "16 node / 16 remainder bits: U knot error $eh (< 1e-4 and < 1/100 of the 6/4-bit error)"
    # damaged inputs
    mid=$(echo "$KN" | sed -n 2p); cp $P/$mid/R3P $WORK/R3P.keep; head -c $(( $(stat -c %s $P/$mid/R3P) / 2 )) $WORK/R3P.keep > $P/$mid/R3P
    (cd $C && run log.bad resimCodec3p -decode -out $WORK/c3p.bad $K); rc=$?; cp $WORK/R3P.keep $P/$mid/R3P
    gate "[ $rc != 0 ]" "a truncated R3P is refused (exit $rc: $(grep -a -m1 -i 'truncated\|underrun\|error' $C/log.bad | cut -c1-80))"
    (cd $C && run log.bad2 resimCodec3p -decode -out $WORK/c3p.bad2 -knot 10 -node 50); rc=$?
    gate "[ $rc != 0 ] && grep -aq 'does not match' $C/log.bad2" "other knot options than the encode are refused (meta does not match)"
    if [ "$REPLAY" = 1 ] && [ -f $S3/log.replay ]
    then
        # the rule-c window replayed from the decoded knots (every 5th frame; the reader interpolates in time)
        RC=$WORK/c3p.replay; rm -rf $RC; cp -a $S3 $RC; T0=$(awk '/^startTime/{gsub(";","",$2); print $2; exit}' $RC/system/controlDict)
        for d in $(ls $RC | grep -E '^[0-9]'); do [ "$d" = "$T0" ] || rm -rf $RC/$d; done; rm -rf $RC/postProcessing $RC/log.replay
        RP=$RC/constant/boundaryData/oldInternalFaces; for d in $(ls $RP | grep -E '^[0-9]'); do rm -rf $RP/$d; done; cp -a $D/* $RP/
        for f in $RC/$T0/*; do [ -f $f ] || continue      # a knot store: the rim entries interpolate in time
            case "$(foamDictionary $f -entry boundaryField.oldInternalFaces.type -value 2>/dev/null)" in
                resim*) foamDictionary $f -entry boundaryField.oldInternalFaces.allowTimeInterpolation -set true > /dev/null 2>&1 ;;
            esac; done
        (cd $RC && run log.replay pimpleFoam); rc=$?
        pa=$(ls $RC/postProcessing/windowProbes/*/U 2>/dev/null | head -1); pb=$(ls $S3/postProcessing/windowProbes/*/U 2>/dev/null | head -1)
        ppa=$(ls $RC/postProcessing/windowProbes/*/p 2>/dev/null | head -1); ppb=$(ls $S3/postProcessing/windowProbes/*/p 2>/dev/null | head -1)
        du_=$($CHK probes "$pa" "$pb" 3 0 2>&1); dp_=$($CHK probes "$ppa" "$ppb" 1 0 2>&1)
        gate "[ $rc = 0 ] && grep -q '^End' $RC/log.replay && echo '$du_' | grep -q 'rms' && echo '$dp_' | grep -q 'rms'" "replay (rule c) from the decoded 3p store reaches End, probes finite; against the plain replay: U ${du_#probes: }, p ${dp_#probes: }"
    else sk "3p replay (REPLAY=0 or no log.replay in $S3)"; fi
else sk "resimCodec3p: no rule-c mode-3 store with gradU under $S3 (run mode3-shell first)"; fi

#------------------------------------------------------------------------------
echo "### resimCodec3n: the mode-3 table with the neighbour tables (internal-face store)"
S3I=${M3I:+$M3I/resimulation/subset}
if [ -n "$S3I" ] && [ -e "$S3I/constant/boundaryData/oldInternalFaces/nbrDistance" ]
then
    C=$WORK/c3n; rm -rf $C $C.2 $C.hb $C.lg; mkdir -p $C
    cp -a $S3I/constant $S3I/system $C/
    for d in $C.2 $C.hb $C.lg; do cp -a $C $d; done
    P=$C/constant/boundaryData/oldInternalFaces; setk $P
    (cd $C && run log.enc resimCodec3n -encode $K); rc=$?
    R=$(awk '/^RESIMCODEC3N_RATIO/{print $3}' $C/log.enc)
    gate "[ $rc = 0 ] && [ \$(ls $P/*/R3N | wc -l) = $NK ] && lt ${R:-x} 0.5" "encode: $NK knots, tables $(grep -a 'resimCodec3n: tables' $C/log.enc | sed 's/.*tables //'), coded size ${R:-?} of the knots"
    (cd $C.2 && run log.enc resimCodec3n -encode $K)
    gate "[ \"$(md5dir $P R3N)\" = \"$(md5dir $C.2/constant/boundaryData/oldInternalFaces R3N)\" ]" "deterministic: a second encode writes the same bytes"
    (cd $C && run log.null resimCodec3n -decode -check -exactKnots $K)
    nz=$(awk '/^RESIMCODEC3N_CHECK/{if ($4 != 0) n++} END{print n+0}' $C/log.null); nl=$(grep -ac '^RESIMCODEC3N_CHECK' $C/log.null)
    gate "[ $nl -ge 4 ] && [ $nz = 0 ]" "null control (-exactKnots): error exactly 0 at the knots on all $nl tables"
    (cd $C && run log.chk resimCodec3n -decode -check $K)
    grep -a '^RESIMCODEC3N_CHECK' $C/log.chk | sed 's/^RESIMCODEC3N_CHECK /    coded (8\/6 bits): /'
    eu=$(awk '/^RESIMCODEC3N_CHECK U /{print $4}' $C/log.chk)
    gate "lt ${eu:-x} 0.5" "coded: U error at the knots ${eu:-none} (relative to the fluctuation rms; a sanity bound)"
    (cd $C.hb && run log.enc resimCodec3n -encode -nodeBits 16 -remainder 16 $K && run log.chk resimCodec3n -decode -check $K)
    worst=$(awk '/^RESIMCODEC3N_CHECK/{if ($4+0 > w) w = $4+0} END{printf "%.3e", w}' $C.hb/log.chk)
    gate "[ \$(grep -ac '^RESIMCODEC3N_CHECK' $C.hb/log.chk) -ge 4 ] && lt $worst 1e-3" "16 node / 16 remainder bits: the worst knot error over the tables $worst (< 1e-3)"
    D=$WORK/c3n.dec; rm -rf $D
    (cd $C && run log.every resimCodec3n -decode -everyStep -out $D $K); rc=$?
    nfr=$(ls $D | grep -c '^[0-9]'); ntr=$(ls $P | grep -E '^[0-9]' | sort -g | awk -v l="$(echo "$KN" | tail -1)" '$1 <= l+1e-12' | wc -l)
    gate "[ $rc = 0 ] && [ $nfr = $ntr ]" "-everyStep: $nfr frames written ($ntr in the store up to the last node)"
    one=0; for f in points nbrDistance extractionMetadata; do [ -e $P/$f ] && { cmp -s $P/$f $D/$f || one=$((one+1)); }; done
    gate "[ $one = 0 ]" "the one-time files (points, nbrDistance, extractionMetadata) copied"
    (cd $C.lg && run log.enc resimCodec3n -encode -tables "U:3:0 p:1:0 nut:1:1" $K && run log.chk resimCodec3n -decode -check -tables "U:3:0 p:1:0 nut:1:1" $K)
    en=$(awk '/^RESIMCODEC3N_CHECK nut /{print $4}' $C.lg/log.chk)
    gate "lt ${en:-x} 0.5" "a table in log space (nut): knot error ${en:-none}"
    mid=$(echo "$KN" | sed -n 2p); cp $P/$mid/R3N $WORK/R3N.keep; head -c 40 $WORK/R3N.keep > $P/$mid/R3N
    (cd $C && run log.bad resimCodec3n -decode -out $WORK/c3n.bad $K); rc=$?; cp $WORK/R3N.keep $P/$mid/R3N
    gate "[ $rc != 0 ]" "a truncated R3N is refused (exit $rc)"
    if [ "$REPLAY" = 1 ] && [ -f $S3I/log.replay ]
    then
        r3n(){ # r3n <decoded store> <replay dir>: the internal-face window replayed from it; prints the probe deviations from the plain replay
            local RC=$2 T0 d; rm -rf $RC; cp -a $S3I $RC; T0=$(awk '/^startTime/{gsub(";","",$2); print $2; exit}' $RC/system/controlDict)
            for d in $(ls $RC | grep -E '^[0-9]'); do [ "$d" = "$T0" ] || rm -rf $RC/$d; done; rm -rf $RC/postProcessing $RC/log.replay
            cp -a $1/. $RC/constant/boundaryData/oldInternalFaces/        # the decoded tables over the store (the rest stays)
            (cd $RC && run log.replay pimpleFoamPrecise) && grep -q '^End' $RC/log.replay || { echo "no End"; return; }
            echo "U $($CHK probes $RC/postProcessing/windowProbes/*/U $S3I/postProcessing/windowProbes/*/U 3 0 | sed 's/.*= //') p $($CHK probes $RC/postProcessing/windowProbes/*/p $S3I/postProcessing/windowProbes/*/p 1 0 | sed 's/.*= //')"; }
        (cd $C && run log.everyx resimCodec3n -decode -everyStep -exactKnots -out $D.x $K)
        rc_=$(r3n $D $WORK/c3n.replay); rx_=$(r3n $D.x $WORK/c3n.replayx)
        echo "    probe deviation from the plain replay, rms(A - plain)/rms(plain): coded store: ${rc_}; true knots, the same interpolation: ${rx_}"
        uc=$(echo "$rc_" | awk '{print $2}')
        gate "lt ${uc:-x} 1e-3" "replay (internal face) from the -everyStep decoded 3n store: End, probes finite, U within 1e-3 of the plain replay (${uc:-none})"
    else sk "3n replay (REPLAY=0 or no log.replay in $S3I)"; fi
else sk "resimCodec3n: no internal-face store (set M3I to a mode3-shell run with M3RULE=internal)"; fi

#------------------------------------------------------------------------------
echo "### resimCodec2a: the mode-2 band (and resimCodec3n on the band)"
S2=$M2/resimulation/subset
if [ -d "$S2/constant/boundaryData/ghostCells" ] && [ -d "$S2/constant/polyMesh" ]
then
    C=$WORK/c2a; rm -rf $C $C.2 $C.hb $C.rec $C.b3n; mkdir -p $C
    cp -a $S2/constant $S2/system $C/
    P=$C/constant/boundaryData/ghostCells; setk $P
    cp -a $C $C.b3n
    (cd $C && run log.pot resimPotential -zone ghostCells -frames all -encode -mant 0); rc=$?
    gate "[ $rc = 0 ] && [ -e $P/$(echo "$KN" | head -1)/A ]" "resimPotential -encode -mant 0: the lossless A sidecars"
    for d in $C.2 $C.hb $C.rec; do cp -a $C $d; done
    (cd $C && run log.enc resimCodec2a -encode $K "${BOX[@]}"); rc=$?
    gate "[ $rc = 0 ] && [ \$(ls $P/*/R2A | wc -l) = $NK ] && [ -s $P/R2A.meta ]" "encode: $NK knots ($(grep -a 'band cells' $C/log.enc | sed 's/.*resimCodec2a: //' | cut -c1-120))"
    (cd $C.2 && run log.enc resimCodec2a -encode $K "${BOX[@]}")
    gate "[ \"$(md5dir $P R2A)\" = \"$(md5dir $C.2/constant/boundaryData/ghostCells R2A)\" ]" "deterministic: a second encode writes the same bytes"
    D=$WORK/c2a.dec; rm -rf $D
    (cd $C && run log.dec resimCodec2a -decode -out $D $K "${BOX[@]}"); rc=$?
    gate "[ $rc = 0 ] && [ \$(ls $D | grep -c '^[0-9]') = $NK ]" "decode: $NK knot frames"
    bad=0; for t in $KN; do for f in U p; do $CHK layout $D/$t/$f $P/$t/$f > /dev/null || bad=$((bad+1)); done; done
    gate "[ $bad = 0 ]" "decoded U and p keep the header and footer bytes ($bad differ)"
    bb=0; for t in $KN; do $CHK bound $D/$t/p $P/$t/p 8 > /dev/null || bb=$((bb+1)); done
    gate "[ $bb = 0 ]" "band p within the 8-bit block-float bound at every knot ($bb outside)"
    first=$(echo "$KN" | head -1); other=0; cpok=0
    for t in $KN; do for f in $(ls $P/$t); do case $f in U|p|A|R2A) ;; *) other=$((other+1)); cmp -s $P/$t/$f $D/$t/$f && cpok=$((cpok+1));; esac; done; done
    gate "[ $other = $cpok ]" "tables not coded ($other files: $(ls $P/$first | grep -v -x -e U -e p -e A -e R2A | tr '\n' ' ')) copied unchanged"
    eu=$(for t in $KN; do $CHK relerr $D/$t/U $P/$t/U; done | awk '{s+=$2} END{printf "%.3e", s/NR}')
    echo "    band U error against the store, mean over knots: $eu (A12/A13, layers 1-2, the outer layer's time mean)"
    (cd $C.rec && run log.rec resimPotential -zone ghostCells -frames all -reconstruct)
    (cd $C.hb && run log.enc resimCodec2a -encode -aBits 16 -pBits 16 -keepLayers 9 $K "${BOX[@]}" && run log.dec resimCodec2a -decode -out $D.hb -aBits 16 -pBits 16 -keepLayers 9 $K "${BOX[@]}"); rc=$?
    eh=$(for t in $KN; do $CHK relerr $D.hb/$t/U $C.rec/constant/boundaryData/ghostCells/$t/U; done | awk '{if ($2+0 > w) w = $2+0} END{printf "%.3e", w}')
    gate "[ $rc = 0 ] && lt $eh 1e-3 && lt $eh \$(awk -v e=$eu 'BEGIN{print e/10}')" "16 bits, every edge kept: decoded band U within 1e-3 of the lossless vector-potential reconstruction (worst knot $eh; < 1/10 of the default coding's error)"
    mid=$(echo "$KN" | sed -n 2p); cp $P/$mid/R2A $WORK/R2A.keep; head -c 30 $WORK/R2A.keep > $P/$mid/R2A
    (cd $C && run log.bad resimCodec2a -decode -out $WORK/c2a.bad $K "${BOX[@]}"); rc=$?; cp $WORK/R2A.keep $P/$mid/R2A
    gate "[ $rc != 0 ]" "a truncated R2A is refused (exit $rc)"
    # resimCodec3n on the band (-patch ghostCells -tables): U coded directly
    (cd $C.b3n && run log.enc resimCodec3n -encode -patch ghostCells -tables "U:3:0 p:1:0" $K && run log.chk resimCodec3n -decode -check -patch ghostCells -tables "U:3:0 p:1:0" $K); rc=$?
    eb=$(awk '/^RESIMCODEC3N_CHECK U /{print $4}' $C.b3n/log.chk)
    gate "[ $rc = 0 ] && lt ${eb:-x} 0.5" "resimCodec3n on the mode-2 band (-patch ghostCells): U knot error ${eb:-none}"
else sk "resimCodec2a: no mode-2 band case under $S2 (run mode2-band first)"; fi

echo "CODECS: $pass passed, $fail failed, $skip skipped"
[ $fail = 0 ]
