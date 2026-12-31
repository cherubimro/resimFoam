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

**v1.2 -- the recipe to use with variant C (the default mode-3 rule): `6/3/static/static`.**
Variant C (`resimValue outflowMemory false`, what `resimInit -mode3BC` writes
since v1.2) makes an outflow face from the window cell and the STORED normal
gradient instead of the face's own old values. Measured on the article's
window (12 s, 3 realizations per rule, the same stores):

| store | rule | peak u'v' at x/H = 4 vs source | p' at the outlet plane / source |
|---|---|---|---|
| `6/3/static/static` | v1.1 | +1.72 % +- 0.65 | 5.05 x |
| `6/3/static/static` | variant C | +0.54 % +- 1.02 | 1.24 x |
| `6/3/1/1` | v1.1 | +0.45 % +- 0.46 | 5.31 x |
| `6/3/1/1` | variant C | +0.60 % +- 1.15 | 2.41 x |

With `6/3/static/static` variant C leaves the published quantity within the
realization spread and removes the pressure-fluctuation defect of the v1.1 rule
next to the outlet plane.

**Warning -- `6/3/1/1` with variant C.** A sign-only (1-bit) gradient per frame
is a poor outflow gradient: the outlet pressure fluctuation stays at 2.41 x the
source's, and two quantities next to the outlet come out worse than with the
v1.1 rule (mean velocity outside the wake 2.22 % against 1.37 % of the
reference velocity; largest deviation of the u'v' profile 8.06 % against
3.79 %). With variant C keep the gradients static (`resimStatic`), or keep the
v1.1 rule (`outflowMemory true`) on a `6/3/1/1` store. The 3-bit pressure
table of these recipes was validated on the square cylinder only; on the rotor
window of a turbine it was too coarse for both rules (30-33 % pressure
deviation next to the window faces): use the unquantized tables or the codecs
(`resimCodec3p`, `resimCodec3n`) there.

**mode 2 (cell-layers band): `A12 + p8` — 590 KB/frame = 24x interior at N=50.**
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
above are the validated compression paths of v1.1.

## Store codecs (v1.2)

Three codecs come with v1.2 (plain C++, built by `./Allwmake`, no PETSc; the
sources are in `applications/resimCodec`). They write coded sidecars into the
knot frames of a store (`-encode`) and decode into a regular store (`-decode
-out DIR`) that the replay reads as any other:

| codec | store | what it codes |
|---|---|---|
| `resimCodec3p` | mode 3, the v1.1 faces / variant C | the face tables of U and p at knots and nodes (hierarchical block float, 8-bit log scales, rANS, net-flux correction of U); gradU as its sign at every knot (1 bit), gradp as the time mean |
| `resimCodec2a` | mode 2, the cell-layers band | the vector potential A of `resimPotential` on the inner layers (12 / 13 bits), the band p (8 bits), the outer layer's time mean |
| `resimCodec3n` | mode 3, the internal face | U, p and the neighbour tables nbrU, nbrp (nbrk, nbromega in log space), with a per-step pressure-level table; `-decode -everyStep` restores every frame |

Without `-deltaT` the codecs take the time step from the store's
`extractionMetadata`. `resimCodec3p` keeps the gradient of the velocity only
as a sign per knot -- the `6/3/1/1` kind of gradient, see the warning above:
variant C reads exactly that gradient on its outflow faces. Its combination
with variant C is not validated yet (a test on the rotor window is running);
until then replay a `resimCodec3p` store with the v1.1 rule (`outflowMemory
true`), or keep the gradU table uncoded / static with variant C.

## Stores of windows that rotate (v1.2)

- `resimCorotCase` rewrites the vector and tensor tables of the frames
  (`U`, `gradU`, `nbrU`, ...) in the basis of the window's start time and
  links everything else. Run it on the store you mean to replay: a store
  quantized or coded afterwards must be decoded to plain tables first, and a
  compressed (`.gz`) or encrypted store is refused. Quantizing the
  co-rotating case's own tables with `resimQuantize` / `resimStatic` works as
  on any store (they are ordinary tables); note that a time mean of a vector
  table means something else in the co-rotating basis than in the fixed one.
- The optional tables of the 1.2 extractor (`extractRimFlux`: `phi` in the
  frames of `oldInternalFaces`; `extractOuterFlux`: `outerPhi` in the frames
  of `ghostCells`; `frameAngles`) are not known to the codecs
  `resimCodec3p` / `2a` / `3n`: they are left as plain tables.

## Windows given as a list of cells (v1.2)

- `cellSetPerProc.py` builds, from a list of cell labels of the undecomposed
  mesh, the per-processor cellSets of that window for a decomposed case.
  Since 1.2 `resimExtract` also reads such a list directly
  (`cellZone <name>; zoneFile "<file>";`); the script remains for making a
  cellZone on a decomposed case with `topoSet -parallel` or
  `setsToZones -parallel` (`tests/multiMotionWindow` uses it).

## Tests

The validators of the recipes, the codecs, the window tools, the opt-in
libraries and the encryption are in `tests/` (see `tests/README.md`).
