# Offline store quantization tools + solver-validated recipes

These scripts compress an EXISTING extraction store in place (block-floating-point
over 64-value blocks, or time-mean "static" replacement). Always run them on an
isolated copy of the case — each file is guarded (must live inside the case, no
symlinks/hardlinks) precisely so a shared store cannot be mutilated by accident.

| tool | operates on | what it does |
|---|---|---|
| `quantize_field.py CASE PATCH FIELD NCOMP MANT` | face tables (`boundaryData/<patch>`) | N-bit block-float per 64-value block; `MANT 1` = sign-only |
| `quantize_ghost_field.py CASE ghostCells FIELD NCOMP MANT` | mode-2 band frames | same, band layout |
| `static_field.py` | face tables | replace the series by its time mean |
| `static_gradU.py` | gradU tables | static (time-mean) gradU |

## Solver-validated winner recipes (square cylinder, sigma LES)

**mode 3 (rim face tables): `6/3/static/static` — 22.2x face / 142x window-total.**
U 6-bit, p 3-bit, and BOTH gradient time series replaced by single time-mean
fields (static gradp + static gradU): the extraction then writes no per-step
gradient data at all. Validates at +0.1/+0.7/-3.5% peak Reynolds-stress error;
the whole static ladder (6/3/1/1 at 17.7x/113x, 6/3/1/static at 20.9x/133x,
6/3/static/static) overlays within line width. Optional: layered U (6-bit
inflow / 2-bit outflow); N=100 cadence doubles ratios at -8..-10% softening.
The vector potential is a net PENALTY here (no divergence lock to protect,
more DOF than face velocity) — quantize U directly.

**mode 2 (ghost band): `A12 + p8` — 590 KB/frame = 24.2x interior at N=50.**
The band velocity is stored as a discrete vector potential A (one circulation
per edge, LSMR fit of curl A to the source band fluxes), quantized block-float
12-bit, and reconstructed as U = curl A (Green-Gauss): div U stays at machine
zero for ANY bit depth, because rounding A cannot break the telescoping d2.d1=0
cancellation. This is load-bearing, not optional: rounding U or the fluxes
directly re-injects a mass source (float32 fluxes -> div ~5e-7 = exactly the
divergence at which direct runs crash; the failure is stride-dependent and
worsens at sparser cadence). Band p carries no divergence constraint and is
quantized DIRECTLY block-float 8-bit (12-bit if conservative). Do NOT grid/dvzt-
quantize p: absolute grid steps kink the pressure BC and diverge at any step
size; block-float's proportional per-block error is what stays stable.

**Methodological trap (both modes): quantize what the solver actually reads.**
The BCs resolve tables via `fieldTableName` (and `refGradFieldName`) — a case
configured with `fieldTableName HbyA` never reads the U table, and a sweep that
quantizes U then only measures the tolerance of the fields that WERE read.
Verify the consumed table names from the BC dicts before any sweep.

**Transported-turbulence stores (k, omega — extend branch, SST-SAS):** floors are
campaign-pending; see `tutorials/swirlBandAMI/quantization/PLAN.md`. Expect
log-domain quantization to matter (k, omega span decades) and static means to
fail in precessing flows.

Entropy coding on top of block-float buys ~2% (per-block scaling whitens the
blocks) — not worth the pipeline. The runtime side (`writeFormat deltaVarint|
deltaVarintTemporal`, zstd, .dvzt keyframe consumption in the resim* BCs) is
independent of these offline tools; note dvzt loses to block-float at sparse
cadence (frames decorrelate) and is the right choice only at dense N=1 stores.
