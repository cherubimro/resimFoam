#!/usr/bin/env python3
# resimFoam 12 s validation -- publication-quality source-vs-replay plots.
# Copyright (C) 2024-2026 Alin-Adrian Anton <alin.anton@upt.ro>, GPLv3.
#
# Plotting only (not the numerical pipeline -- that stays C++/shell).  Reads
# $RUN/validation/wake-{src,rep}.dat (postProcess -func sets, raw format:
# col 0 = x; 1..6 = UPrime2Mean xx xy xz yy yz zz; 7..9 = UMean x y z) and writes
# PNG + PDF into $RUN/plots.  Prints the peak relative Reynolds-stress error.
#
#   RUN=<run dir> python3 plot.py        or        python3 plot.py <run dir>

import os
import sys

import numpy as np
import matplotlib
matplotlib.use("Agg")           # headless (cluster batch)
import matplotlib.pyplot as plt

run = sys.argv[1] if len(sys.argv) > 1 else os.environ.get("RUN", ".")
val = os.path.join(run, "validation")
out = os.path.join(run, "plots")
os.makedirs(out, exist_ok=True)

try:
    src = np.loadtxt(os.path.join(val, "wake-src.dat"))
    rep = np.loadtxt(os.path.join(val, "wake-rep.dat"))
except OSError as e:
    sys.stderr.write(f"plot.py: {e}\n")
    sys.exit(0)

if src.ndim != 2 or src.shape[1] < 8:
    sys.stderr.write("plot.py: unexpected .dat shape; check the sets column order\n")
    sys.exit(0)

x = src[:, 0]
UU_SRC, UU_REP = src[:, 1], rep[:, 1]   # UPrime2Mean_xx = <u'u'>
UX_SRC, UX_REP = src[:, 7], rep[:, 7]   # UMean_x


def _save(fig, name):
    for ext in ("png", "pdf"):
        fig.savefig(os.path.join(out, f"{name}.{ext}"), dpi=150, bbox_inches="tight")
    plt.close(fig)


def _overlay(ys, yr, ylabel, title, name):
    fig, ax = plt.subplots(figsize=(7.0, 4.5))
    ax.plot(x, ys, "k-", lw=2, label="source")
    ax.plot(rep[:, 0], yr, "r--", lw=2, label="replay (winner recipe)")
    ax.set_xlabel("x  (m, wake centreline)")
    ax.set_ylabel(ylabel)
    ax.set_title(title)
    ax.grid(True, alpha=0.3)
    ax.legend()
    _save(fig, name)


_overlay(UU_SRC, UU_REP, r"$\langle u'u' \rangle$  (UPrime2Mean$_{xx}$)",
         "12 s validation: streamwise Reynolds stress", "reynolds-stress-xx")
_overlay(UX_SRC, UX_REP, r"mean $U_x$  (UMean$_x$)",
         "12 s validation: mean streamwise velocity", "mean-U")

# The replay samples only the stations inside its own mesh (a mode-3 rim
# window has no ghost band, so the line's downstream tail falls outside it):
# difference the curves on the common stations, never by row position.
xs, xr = np.round(src[:, 0], 9), np.round(rep[:, 0], 9)
common, si, ri = np.intersect1d(xs, xr, return_indices=True)
if common.size == 0:
    sys.stderr.write("plot.py: no common sample stations; skipping error plot\n")
    sys.exit(0)
if common.size < xs.size:
    sys.stderr.write(f"plot.py: {xs.size - common.size} source stations outside"
                     " the replay mesh -- error curve covers the overlap only\n")

peak = float(np.max(np.abs(UU_SRC[si]))) or 1.0
relerr = np.abs(UU_REP[ri] - UU_SRC[si]) / peak
fig, ax = plt.subplots(figsize=(7.0, 4.5))
ax.plot(src[si, 0], relerr, "b-", lw=2)
ax.set_xlabel("x  (m)")
ax.set_ylabel(r"$|\mathrm{replay}-\mathrm{source}| / \max|\mathrm{source}|$")
ax.set_title(f"12 s validation: Reynolds-stress relative error (peak {relerr.max():.3g})")
ax.grid(True, alpha=0.3)
ax.set_ylim(bottom=0)
_save(fig, "reynolds-stress-error")

print(f"peak relative Reynolds-stress error = {relerr.max():.6g}")
