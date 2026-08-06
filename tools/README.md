# Offline store quantization tools + solver-validated recipes

These utilities compress an EXISTING extraction store in place (block-floating-point
over 64-value blocks, or time-mean "static" replacement). Always run them on an
isolated copy of the case — each file is guarded (must live inside the case, no
symlinks/hardlinks) precisely so a shared store cannot be mutilated by accident.

| tool | operates on | what it does |
|---|---|---|
| `resimQuantize -case CASE -patch PATCH -field FIELD -ncomp N -mant M [-block 64]` | face tables (`-patch oldInternalFaces`) or mode-2 band frames (`-patch ghostCells`) | M-bit block-float per 64-value block; `-mant 1` = sign-only |
| `resimStatic -case CASE -field FIELD -ncomp N [-patch oldInternalFaces]` | face tables (incl. gradp/gradU) | replace the series by its time mean |

Both are OpenFOAM utilities (built by `./Allwmake`, sources in
`applications/resimQuantize` and `applications/resimStatic`; man pages in
`man/man1/`). They are bit-exact replacements for the retired Python scripts
(`quantize_field.py`, `quantize_ghost_field.py`, `static_field.py`,
`static_gradU.py`): identical block scheme, identical safety guards, identical
round-half-to-even rounding, byte-identical output on binary stores. For band
velocity prefer the divergence-safe vector-potential route (`tools/potential/`)
— see the mode-2 recipe below. `static_gradU.py`'s job is
`resimStatic -case CASE -field gradU -ncomp 3`.

## Solver-validated winner recipes (square cylinder, sigma LES)

**mode 3 (rim face tables): `6/3/static/static` — 22.2x face / 142x window-total.**
U 6-bit, p 3-bit, and BOTH gradient time series replaced by single time-mean
fields (static gradp + static gradU): the extraction then writes no per-step
gradient data at all. Validates with near/mid-wake statistics within a few
percent of the source (the far-wake u'v' overshoot is the documented
face-mode signature, not a compression artifact);
the whole static ladder (6/3/1/1 at 17.7x/113x, 6/3/1/static at 20.9x/133x,
6/3/static/static) overlays within line width. Optional: layered U (6-bit
inflow / 2-bit outflow); N=100 cadence doubles ratios at -8..-10% softening.
The vector potential is a net PENALTY here (no divergence lock to protect,
more DOF than face velocity) — quantize U directly.

    resimQuantize -case CASE -patch oldInternalFaces -field U -ncomp 3 -mant 6
    resimQuantize -case CASE -patch oldInternalFaces -field p -ncomp 1 -mant 3
    resimStatic   -case CASE -field gradp -ncomp 1
    resimStatic   -case CASE -field gradU -ncomp 3

**mode 2 (cell-layers band): `A12 + p8` — 590 KB/frame = 24.2x interior at N=50.**
The band velocity is stored as a discrete vector potential A (one circulation
per edge, LSMR fit of curl A to the source band fluxes), quantized block-float
12-bit, and reconstructed as U = curl A (Green-Gauss): div U stays at machine
zero for ANY bit depth, because rounding A cannot break the telescoping d2.d1=0
cancellation. This is load-bearing, not optional: rounding U or the fluxes
directly re-injects a mass source (float32 fluxes -> div ~5e-7 = exactly the
divergence at which direct runs crash; the failure is stride-dependent and
worsens at sparser cadence). Band p carries no divergence constraint and is
quantized DIRECTLY block-float 8-bit (12-bit if conservative). Do NOT
grid-quantize p: absolute grid steps kink the pressure BC and diverge at any
step size; block-float's proportional per-block error is what stays stable.

    resimQuantize -case CASE -patch ghostCells -field p -ncomp 1 -mant 8

**Methodological trap (both modes): quantize what the solver actually reads.**
The BCs resolve tables via `fieldTableName` (and `refGradFieldName`) — a case
configured with `fieldTableName HbyA` never reads the U table, and a sweep that
quantizes U then only measures the tolerance of the fields that WERE read.
Verify the consumed table names from the BC dicts before any sweep.

**Transported-turbulence stores (k, omega — SST-SAS):** floors are
campaign-pending; see `tutorials/swirlBandAMI/quantization/PLAN.md`. Expect
log-domain quantization to matter (k, omega span decades) and static means to
fail in precessing flows.

Entropy coding on top of block-float buys ~2% (per-block scaling whitens the
blocks) — not worth the pipeline. Stores are written `binary`; the two recipes
above are the only validated compression paths.

## Validating the winner recipes

`tools/validate-recipes.sh` exercises the three codec tools on real testcase
stores, gating each on a deterministic property of the **winner config only**
(not a mantissa sweep):

| tool / config | property gated |
|---|---|
| `resimPotential -mant 12` (A12) | `div(U)` of the reconstruction stays at machine zero (< 1e-9), and `>> ` better than direct float32 flux rounding — the divergence lock that makes A load-bearing |
| `resimQuantize` p8 / U6 / p3 | block-float is a true projection: lossy (store changes) yet idempotent (re-quantize is byte-identical) |
| `resimStatic` gradU / gradp | every frame becomes the one time-mean field (a second pass reports exactly zero fluctuation) |

Run the mode-2 and mode-3 testcases first (they produce the cell-layers-band and rim
stores), then:

```sh
sh tools/validate-recipes.sh          # exits 0 iff every gate passes
```

It is non-destructive (quantize/static run on scratch copies; potential uses the
read-only `-report` path).  `resimStatic` is deliberately NOT full-file
idempotent — a second pass shifts the mean by ~1 ULP (FP re-accumulation) and
rewrites a per-frame header — so the gate is "every frame's data equals the
time-mean", which is the property the recipe actually relies on.

## Validating the store encryption

`tools/validate-crypto.sh` exercises the optional `sodiumCrypto` sealed-box store
encryption (`applications/resimCryptoTest`). It needs a **`FOAM_USE_SODIUM=1`**
build (libsodium-dev); without it `resimCryptoTest` exits 2 and the wrapper SKIPs
(the encryption is compiled to no-ops). Gates:

| gate | check |
|---|---|
| round-trip | keygen + base64 + encrypt + decrypt recover the plaintext **byte-for-byte** |
| confidentiality | decrypt with the WRONG key is refused (hard-abort; run as a `-wrongkey` subprocess whose non-zero exit is the pass) |

```sh
export FOAM_USE_SODIUM=1 && ./Allwmake     # build with libsodium
sh tools/validate-crypto.sh                # exits 0 iff both gates pass
```

The container recipes (`container/`) build with `FOAM_USE_SODIUM=1` by default;
Spack sets it at the `Allwmake` step (see `spack/README.md`).
