# resimFoam 12 s validation -- source vs winner-recipe replay overlays.
# Copyright (C) 2024-2026 Alin-Adrian Anton <alin.anton@upt.ro>, GPLv3.
#
# Driven by run-validation.sh:  RUN=<run dir> gnuplot reynolds-stress.gp
# Reads $RUN/validation/wake-{src,rep}.dat (postProcess -func sets, raw format:
# col 1 = x; then UPrime2Mean xx xy xz yy yz zz; then UMean x y z), writes PNGs
# into the current directory ($RUN/plots).

RUN = system("printf %s \"$RUN\"")
src = RUN . "/validation/wake-src.dat"
rep = RUN . "/validation/wake-rep.dat"

set terminal pngcairo size 960,600 font ",11"
set grid
set key top right
set xlabel "x  (m, wake centreline)"

# --- streamwise Reynolds normal stress <u'u'> = UPrime2Mean_xx (column 2) ---
set output "reynolds-stress-xx.png"
set ylabel "<u'u'>   (UPrime2Mean_{xx})"
set title  "12 s validation: streamwise Reynolds stress -- source vs winner replay"
plot src using 1:2 with lines lw 2 lc rgb "black"   title "source", \
     rep using 1:2 with lines lw 2 lc rgb "red" dt 2 title "replay (winner recipe)"

# --- mean streamwise velocity UMean_x (column 8 = after the 6 stress comps) ---
set output "mean-U.png"
set ylabel "mean U_x   (UMean_{x})"
set title  "12 s validation: mean streamwise velocity -- source vs winner replay"
plot src using 1:8 with lines lw 2 lc rgb "black"   title "source", \
     rep using 1:8 with lines lw 2 lc rgb "red" dt 2 title "replay (winner recipe)"

# --- pointwise relative error in <u'u'> along the line (the gated quantity) ---
set output "reynolds-stress-error.png"
set ylabel "|replay - source| / max|source|   (<u'u'>)"
set title  "12 s validation: pointwise Reynolds-stress error"
set yrange [0:*]
mx = 1e-30
stats src using (abs($2)) name "S" nooutput
mx = (S_max > 0 ? S_max : 1)
plot "< paste " . src . " " . rep with lines lw 2 lc rgb "blue" \
     using 1:(abs($9-$2)/mx) title "relative error"
