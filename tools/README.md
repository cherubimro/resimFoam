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

**mode 3 (rim face tables):**
* Per-field floors: **U 6-bit / p 3-bit / gradp 1-bit** — composed 6/3/1/1 gives
  17.7x (face) / 113x (window-total) at <=1.3% wake error: the strict-clean pick.
* **6/3/1/static** (static time-mean gradU — 1.1% of the signal energy) validates
  at 20.9x / 133x with <=3%: the best composed ratio.
* Optional: layered U (6-bit inflow / 2-bit outflow) 20.9x at <=4.1%; every-Nth
  cadence N=100 doubles any ratio at a measured -8..-10% peak softening.

**mode 2 (ghost band):**
* **Block-float 12-bit U + 12-bit p** (direct), validated with N=50 cadence and
  cubic time interpolation: statistics indistinguishable from full precision.
* The discrete vector-potential route (quantize A, reconstruct U = curl A) keeps
  div U at machine zero for ANY bit depth and is the divergence-safe fallback;
  the direct 12-bit scheme proved stable without it.

**Transported-turbulence stores (k, omega — extend branch, SST-SAS):** floors are
campaign-pending; see `tutorials/swirlBandAMI/quantization/PLAN.md`. Expect log-domain
quantization to matter (k, omega span decades) and static means to fail in
precessing flows.

The runtime side (`writeFormat deltaVarint|deltaVarintTemporal`, zstd, and the
.dvzt keyframe/temporal-delta consumption inside the resim* boundary conditions)
is independent of these offline tools and documented in the tutorial extraction
dicts.
