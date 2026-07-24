#!/bin/bash
#
# Copyright (C) 2024-2026 Alin-Adrian Anton <alin.anton@upt.ro>
# Part of resimFoam (GPLv3, see COPYING), built on OpenFOAM.
#
# xmgrace (Grace) plot of the 12 s validation Reynolds stress -- source vs
# winner-recipe replay -> EPS.  Plotting only (not the numerical pipeline).
#   RUN=<run dir> bash plot-xmgrace.sh        or        bash plot-xmgrace.sh <run dir>
set -u
RUN=${1:-${RUN:-.}}; V="$RUN/validation"; P="$RUN/plots"
[ -f "$V/wake-src.dat" ] || { echo "plot-xmgrace: no wake-src.dat" >&2; exit 0; }
command -v xmgrace >/dev/null 2>&1 || { echo "plot-xmgrace: xmgrace not found" >&2; exit 0; }

# x (col 1) vs UPrime2Mean_xx = <u'u'> (col 2)
awk '!/^#/ && NF>=2 {print $1, $2}' "$V/wake-src.dat" > "$P/rs-src.xy"
awk '!/^#/ && NF>=2 {print $1, $2}' "$V/wake-rep.dat" > "$P/rs-rep.xy"

cat > "$P/rs.par" <<'PAR'
@    title "12 s validation: streamwise Reynolds stress"
@    xaxis label "x (m, wake centreline)"
@    yaxis label "<u'u'>  (UPrime2Mean_xx)"
@    s0 legend "source"
@    s0 line color 1
@    s1 legend "replay (winner recipe)"
@    s1 line color 2
@    s1 line linestyle 2
@    legend on
PAR

xmgrace -nosafe -noask "$P/rs-src.xy" "$P/rs-rep.xy" -param "$P/rs.par" \
    -hardcopy -hdevice EPS -printfile "$P/reynolds-stress-xx.eps" 2>/dev/null \
  && echo "plot-xmgrace: wrote $P/reynolds-stress-xx.eps"
