# sqc-mode2-band — cell-layers band + sponge blending (fvOptions row constraints)

Mode 2 drives the replay from a 3-layer band-cell band around the window:
`resimBandConstraint` fvOptions replace the band matrix rows each solve with

```
diag = alpha, off-diag = 0,
rhs  = alpha * ( w(d)*x_store + (1-w(d))*x_num ),   w(d) = max(minWeight, profile(d))
```

where `d` is the distance to the nearest `oldInternalFaces` face centre —
hard store-pinning at the outer band edge blending to the free interior
solution.  Statistics-faithful, not bit-exact.  Reference:
`../../resim/mode2-band/fvOptions-snippet.txt` (the production-validated
values, copied verbatim by Allrun).

## Pipeline (what Allrun does)

```
extraction/source        stock pimpleFoam 0 -> 0.03 s; resimExtract box
                         window 0.02 -> 0.03 (3 band layers, gradients);
                         probe stations for validation
extraction/store         the written 4D store (~101 band frames)
resimulation/subset      resimInit -ghostCells -nGhostLayers 3; window start
                         normalized to 0.02; fvOptions snippet installed;
                         replayed 0.02 -> 0.03 with pimpleFoamPrecise
validation/              activation greps + resimCompare -zones report +
                         probe-RMS report (source vs replay)
```

Run it:

```
COARSE=1 ./Allrun     # dx=0.003 smoke, minutes
./Allrun              # VERBATIM dx=0.001 (3.3M cells) — hours; bold warning printed
./Allclean
```

## SOLVER REQUIREMENT (the p-band trap)

**Stock `pimpleFoam` cannot run the full mode-2 recipe**: it calls
`fvOptions.constrain()` on the momentum and turbulence equations but **not on
the pressure equation**, so the `ghostP` `scalarResimBandConstraint` entry is
**silently inert** on a stock solver — you get a U-band-only replay with no
warning.  The shipped `pimpleFoamPrecise` carries the one-line
`fvOptions.constrain(pEqn)` in its pEqn, which this testcase runs, and the
verdict *requires* construction evidence for BOTH `ghostU` and `ghostP`.

Note: on a mesh carrying a `ghostCells` cellZone (any resimInit band
subset), `pimpleFoamPrecise` additionally performs its built-in per-step
cell-layers-band overwrite from the case-local store (all its PIMPLE g3/direct
flags default off, see the mode-1 README for that table).  Band overwrite +
constraint rows is the shipped band+p replay behaviour; on stock `pimpleFoam`
you get constraint rows (U only) with no overwrite.

## Verdict gates

* Source run and replay reach `End`; endpoint `0.03` present in both.
* Anti-vacuity/activation (a headerless fvOptions is silently treated as
  absent by OpenFOAM — the run proceeds unconstrained; the Allrun asserts the
  `FoamFile` header and then greps the replay log for ALL of):
  * `Selecting finite volume options type vectorResimBandConstraint`
  * `Selecting finite volume options type scalarResimBandConstraint`
  * `Source: ghostU` and `Source: ghostP`
  * `ResimBandConstraint: read N band cell mappings from ...`
  * `ResimBandConstraint: sponge ENABLED, thickness = ...`
* `resimCompare -zones` (window vs the source trajectory through
  `sourceCellMap`) runs clean and its per-zone numbers are printed: band
  cells (store-pinned) vs interior cells (free).  resimCompare reports
  max|diff| and differing-value counts per zone — it has no RMS statistic;
  the RMS numbers come from the probe report.
* Probe-RMS report at three in-window stations (p and |U|), source vs
  replay, with NaN/blow-up sanity ceilings.  On the 0.01 s window (~2% of a
  shedding cycle) the replay still tracks the source trajectory, so the
  numbers are close; over long windows mode 2 reproduces statistics, not
  trajectories — compare RMS/spectra, not fields (Runbook section 4).

---

# Complete configuration reference (mode 2)

## 1. `resimExtract` function object (source controlDict)

Installed verbatim from `../../windows/controlDict.Alltest` (window
`0.02 -> 0.03`, box `(0.10 -0.175 0.02)-(0.45 0.175 0.37)`).  Full key
table — mode-2-relevant rows first:

| key | type | default | meaning | when to change |
|---|---|---|---|---|
| `type` / `libs` | word/list | — | `resimExtract` / `(resimFoam)` | never |
| `box` | two points | REQUIRED | extraction window corners | window placement |
| `outputDir` | fileName | REQUIRED | store directory (case-relative) | here `../store` |
| `fields` | wordList | REQUIRED | rim-face tables AND per-step cell-layers-band values | `(U p nut)` |
| `extractGhostCells` | bool | false | write the band store `ghostCells/` (frames + `sourceGhostCells` + geometry) | **true — mode 2 lives on this** |
| `nGhostLayers` | label | 1 | band thickness | 3 (2 minimum for correct turbulence stress gradients; 3 = strict-0 grade) |
| `initialFields` | wordList | empty | serial-run volume IC snapshot | `(U p nut)` |
| `extractGradients` / `gradientFields` | bool/list | false | `gradp` rim tables | mode-3 needs; harmless here |
| `extractVectorGradients` / `vectorGradientFields` | bool/list | false | `gradU` rim tables | mode-3 needs |
| `extractFullGradientTensor` / `fullGradientTensorFields` | bool/list | false | full grad(U) tensor tables | far-wake studies |
| `writeFormat` | word | binary | store format | ascii = debug only |
| `writeCompression` | word | off | gzip the store | disk-bound campaigns |
| `encrypt` / `publicKey` | bool/string | false | sealed-box store encryption | secure transport |
| `timeStart` / `timeEnd` | scalar | run span | extraction time window | 0.02 / 0.03 here |
| `writeControl` / `writeInterval` | — | timeStep/1 | extraction is per-execute (every step); these do NOT thin it | leave as shipped; a sparse store needs `allowTimeInterpolation` on every consumer |

The FO force-sets `pRefPoint`(window centre)/`pRefValue 0` into the live
PIMPLE dict of the **source** run at construction (warning printed if it
overrides yours) and records it in `extractionMetadata`.

## 2. `resimInit` flags (subset build)

This testcase:
`resimInit -sourceCase ../../extraction/source -ghostCells -nGhostLayers 3 -initialFields "(U p nut)" -overwrite`

The full flag table is in `../mode1-strict0/README.md` section 3 (identical
tool).  Mode-2-relevant semantics:

* `-ghostCells` — REQUIRED: recreates the subset mesh with the band, writes
  the `ghostCells` cellZone (the fvOptions `selectionMode cellZone` target)
  and the `ghostCellMap`/`sourceCellMap` label lists.
* `-nGhostLayers 3` — must match the extraction.
* Incompatible with `-mode3BC`/`-preciseBC`/`-inletOutletBC` (rim BCs are
  zeroGradient in band mode; the band carries the data).
* `-refineLevel`/`-coarsenLevel` work in mode 2 (the band constraint
  interpolates spatially through `ghostCellMap`); `-correctMassFlux`,
  `-outletDirection`, `-outletFraction` are face-mode options, unused here.

Post-init steps the Allrun automates (all trap-guarded): start dir
`0.0199xx -> 0.02` rename + `startTime 0.02`; `timeFormat general` assert;
`uniform/time` mirror from the source `0.02/` when resimInit did not.

## 3. `resimBandConstraint` fvOptions — every parameter

Two entries (`ghostU` vector, `ghostP` scalar) from the shipped snippet.
Registered type names: `vectorResimBandConstraint`,
`scalarResimBandConstraint`.

Own keys:

| key | type | default | meaning | when to change |
|---|---|---|---|---|
| `dataDir` | fileName | REQUIRED | store root containing `ghostCells/ghostCellMap` + `ghostCells/<time>/<field>` | `"constant/boundaryData"` (case-local store) |
| `fields` | wordList | REQUIRED | field(s) whose equation rows get pinned | `(U)` / `(p)`; transported-turbulence models add `(k)`, `(omega)` entries the same way |
| `allowTimeInterpolation` | bool | **false** | false: missing exact-time frame is FATAL; true: bracketing time dirs interpolated | true whenever replay deltaT differs from / subsamples the store |
| `timeInterpolationScheme` | word | linear | `linear` or `cubic` (centripetal Catmull-Rom, needs 4 knots, falls back to linear) | `cubic` — the production snippet value |
| `sponge` | bool | **false** | off = hard Dirichlet rows (w=1, bit-exact legacy); on = distance-graded blend | **true** for mode 2 |
| `spongeThickness` | scalar (m) | 0.010 | blend range cap: `effRange = min(bandDepth, thickness)` | a few cell sizes |
| `spongeProfile` | word | **cubicHermite** | ramp vs normalized distance: `linear` (1-x), `cubicHermite` (1-3x²+2x³), `sinSq` (cos²(πx/2)) | snippet spells out `linear` — the CODE default differs, do not omit |
| `spongeMinWeight` | scalar | **0.0** | weight floor at the inner band edge (`w = max(profile, minWeight)`) | snippet uses 0.3 — again differs from the code default, spell it out |
| `singleLayerSponge` | bool | false | 1-layer bands: uniform `w = spongeMinWeight` instead of the degenerate ramp | single-layer band setups |

Inherited `cellSetOption`/`fv::option` keys:

| key | type | default | meaning | when to change |
|---|---|---|---|---|
| `selectionMode` | word | REQUIRED | `cellZone` here (also: all/cellSet/points/geometric/...) | other selections |
| `cellZone` | word | REQUIRED with cellZone mode | the zone to constrain — `ghostCells` (written by resimInit) | renamed zones |
| `active` | bool | true | master switch | disable without deleting |
| `timeStart` + `duration` | scalar | inactive | time-gate the constraint | staged forcing |
| `updateSelection` | bool | false | re-resolve the cell set on re-read | topo changes |
| `<type>Coeffs` | subdict | — | optional coeff namespacing | rarely |

Activation evidence printed at construction (all one-time; `constrain()` is
silent per step): the `Selecting finite volume options type ...` pair, the
`ghostCellMap` read line, the sponge banner + weight-bucketing histogram, and
the base-class `- selecting cells using cellZones ghostCells` line.

## 4. Solver-side flags in play

The replay runs `pimpleFoamPrecise` with an **empty PIMPLE flag set** (all
g3/direct/krylov flags at their false defaults — resimInit copies the source
fvSolution and adds `pRefPoint` at the window centre).  What remains active
on a band-zone mesh, with defaults:

| flag | default | effect in mode 2 |
|---|---|---|
| `ghostTimeInterpolation` | exact | per-step band overwrite from `constant/boundaryData/ghostCells/<time>/` (any other value: Catmull-Rom band interpolation for sparse stores) |
| `useAuxiliaryGhostFields` | true | reads `HbyA`/`rAU` band files when present; the stock-solver store here has none — silently skipped |
| `adjustGhostFlux` | false | post-overwrite OIF mass-flux rescale (pair with interpolated bands) |
| `ghostSponge` (+`ghostSpongeThickness/Profile/MinWeight`, `ghostSingleLayerSponge`) | false | solver-side overwrite sponge — independent of (and additive to) the fvOptions sponge; leave off unless you know why |
| `ghostRAUFromInterior` | false | single-layer rAU healing |
| `bitExactGhostOverwrite` | true | keeps the overwrite on the bit-exact code path |
| everything else (`directSolver`, `g3*`, `krylov*`, `canonicalAssembly`, `directFactorReuse`, `directSolverCensus`, `perIterationGhost*`) | false/true | inert without the mode-1 pipeline — full table in `../mode1-strict0/README.md` |

`nCorrectors`/`nOuterCorrectors`/`pRefPoint`/`pRefValue` come from the source
fvSolution via resimInit (1/3/window-centre/0 here).

## 5. Reference smoke numbers (COARSE=1, measured)

Subset 37,920 cells (23,120 interior + 14,800 band), replay 100 steps in
32 s (source 361 s).  `resimCompare -zones` at the endpoint vs the source
trajectory:

```
U:   band 0/44400 differing (max|diff| = 0)   interior max|diff| = 1.77e-4
p:   band 0/14800 differing (max|diff| = 0)   interior max|diff| = 1.86e-3
nut: band 0/14800 differing (max|diff| = 0)   interior max|diff| = 7.26e-8
```

The band is exactly 0 because `pimpleFoamPrecise` hard-overwrites the band
from the store at each step end (built-in band machinery) on top of the
sponge-blended constraint rows; the interior is free and drifts at the
1e-4/1e-3 level over this 0.01 s window.  Probe |U| RMS matches the source
within a few percent at all three stations on the smoke window.

## 6. Storage note

The validated compressed-store recipe for mode 2 is **A12 + p8**
(vector-potential 12-bit + band-p 8-bit, 24.2x at N=50) — offline tools and
recipes in `tools/README.md` at the repo root.
