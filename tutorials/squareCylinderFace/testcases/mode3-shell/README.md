# sqc-mode3-shell — mixed rim boundary conditions (no cell-layers band)

Mode 3 re-simulates the window with **boundary conditions on the rim only**
(`oldInternalFaces` patch): an advective, non-reflecting value table for U
(`resimValue`, relaxation toward the stored values on length `lInf`) and a
Robin pressure with per-face Dirichlet/Neumann flux blending
(`resimPressure`, from stored `p` + `gradp`).  Cheapest store (rim faces +
gradients, no band), free interior dynamics, statistics-faithful.
References: `../../resim/mode3-face/boundaryField-snippets.txt` (hand-tuning
notes and traps), `man resimInit` (the `-mode3BC` writer).

## v1.2: the rule on the window faces (`M3RULE`)

Since v1.2 `resimInit -mode3BC` writes **variant C**: the entries above, with
the velocity's outflow faces made from the window cell and the stored gradient
instead of the face's own old values (`outflowMemory false`), and with the
store's first frame as the start value of the faces. `M3RULE=<rule> ./Allrun`
selects the rule; each rule has its own activation checks:

| `M3RULE` | entries | source extraction | replay |
|---|---|---|---|
| `c` (default) | variant C (`resimValue outflowMemory false`, `resimPressure`) | v1.2 | stock `pimpleFoam` |
| `legacy` | the v1.1 entries (`resimInit -legacy`), `resimLegacy true` in the window's `controlDict` | `resimLegacy true` in the source's `controlDict` (the v1.1 store) | stock `pimpleFoam` |
| `internal` | the source's internal face (`resimInit -mode3InternalFaceBC`, `resimInternalFace`) | v1.2 (neighbour tables) | `pimpleFoamPrecise` |

The source's convection scheme is the article's since v1.2 (`div(phi,U) Gauss
limitedLinear 0.95`); `SQC_DIVU="Gauss linear" ./Allrun` runs the scheme the
v1.1 tutorial shipped with. Note for `c` and `legacy`: stock `pimpleFoam`
applies its own ddtCorr (PIMPLE `ddtCorr`, on by default), while the 12 s
validations of the article and of variant C were replayed with
`pimpleFoamPrecise` and ddtCorr off; for statistics use
`../../validation-12s`.

## Pipeline (what Allrun does)

```
extraction/source        stock pimpleFoam 0 -> 0.03 s; resimExtract box
                         window 0.02 -> 0.03 with gradient tables
                         (gradU + gradp — mode 3 REQUIRES them);
                         probe stations for validation
extraction/store         rim-face tables U p nut gradU gradp (~101 frames)
resimulation/subset      resimInit -mode3BC -lInf 0.04 (production rim BCs
                         written directly — no hand editing);
                         replayed with stock pimpleFoam over the derived
                         cubic-safe window 0.0202 -> 0.0298
validation/              BC activation greps + probe-RMS report
```

Face-mode `resimInit` behaviour the Allrun accommodates (measured):

* The window start is the store's **cubic-safe initial snapshot** — the
  extraction start plus two steps (`0.0202`), so Catmull-Rom has
  lookback knots; `endTime` is likewise trimmed two steps early (`0.0298`)
  for lookahead.  The start directory is kept exactly as derived.
* `resimInit` writes **`timeFormat fixed;`** on this path — the documented
  time-lookup trap; the Allrun resets it to `general` and asserts.
* The inherited `writeInterval 100` never fires inside the 96-step window,
  so the replay would write **no fields at all** (the anti-vacuity trap) —
  and `writeControl timeStep` fires on the ABSOLUTE time index, which the
  mirrored `uniform/time` starts at the source's value (200 here), not 0.
  The Allrun therefore sets `writeInterval` to the window END index
  (start index + steps = 296), the unique value that writes exactly the
  endpoint; the endpoint directory is then gated on.
* **The zero value-seed trap (measured on this smoke).**  resimInit writes
  `value uniform (0 0 0);` on the U rim patch.  `resimValue`'s advective
  outflow arm relaxes from the CURRENT patch value on the `lInf`/U time
  constant (~0.08 s here — 8x this whole window), so a zero seed walls off
  the outflow rim: step-1 pressure impulse of order 1e2, |U| through-flow
  collapse 0.53 → 0.21, while the run still prints `End`.  Long production
  windows amortize this as a startup transient; a short window IS the
  transient.  The Allrun drops the `value` entry from the `oldInternalFaces`
  block so the BC initializes from `patchInternalField` (the interior wake
  state) — with it, the replay tracks the source to 3-4 digits.  This is the
  same trap class as the documented k/omega `value uniform 0;` note in
  `../../resim/mode3-face/boundaryField-snippets.txt`.

Run it:

```
COARSE=1 ./Allrun     # dx=0.003 smoke, minutes
./Allrun              # VERBATIM dx=0.001 (3.3M cells) — hours; bold warning printed
./Allclean
```

Mode 3 needs **no special solver** — stock `pimpleFoam` (mixed-BC machinery
only).

## Verdict gates

* Source reaches `End` with endpoint `0.03`; replay reaches `End` with its
  endpoint (`0.0298`) written.
* Configuration evidence: `resimValue` (with `lInf`) in `0.02/U` and
  `resimPressure` in `0.02/p` of the subset.
* Activation evidence grepped in the replay log (both required — these lines
  are printed only when the BCs actually validated and loaded their tables):
  * `resim BC on patch oldInternalFaces: validated extraction metadata`
  * `resimPressure: Found N time directories`
* Gradient tables `gradU`/`gradp` present in the store (a store without them
  makes resimInit warn loudly and the advective/Robin BCs lose their
  gradient arms).
* Probe-RMS report at three in-window stations (p and |U|), source vs replay,
  plus two quantitative gates: replay |U| station means within 25% of the
  source means, and replay p fluctuation RMS below 0.05 — both sized to fail
  on the walled-rim signature above while passing the healthy replay by two
  orders of margin.  No `sourceCellMap` exists for a face-mode window
  (`resimCompare` needs a band-mode store), so field-level comparison is by
  probes; on long windows compare RMS/means/spectra, not trajectories
  (phase decorrelates over a few shedding cycles — Runbook section 4).

---

# Complete configuration reference (mode 3)

## 1. `resimExtract` function object (source controlDict)

Same shipped dict as mode 2 (`../../windows/controlDict.Alltest`).  Full
table in `../mode2-band/README.md` section 1.  The rows mode 3 stands on:

| key | value here | why mode 3 needs it |
|---|---|---|
| `fields` | `(U p nut)` | rim-face value tables (the BC data) |
| `extractGradients` | true + `gradientFields (p)` | `gradp` tables — the Neumann arm of `resimPressure` |
| `extractVectorGradients` | true + `vectorGradientFields (U)` | `gradU` tables — the `refGrad` arm of `resimValue` |
| `extractGhostCells` | true (shipped dict) | not required by mode 3 itself; keeps the store usable for modes 1-2 too |
| `writeInterval` | 1 (every step) | exact-step tables; a subsampled store needs `allowTimeInterpolation true` + `cubic` on every BC |

Trap T4 (pRef): the FO force-sets `pRefPoint` to the **window centre** in the
source PIMPLE dict and metadata; resimInit then writes the same centre into
the subset fvSolution (rim BCs fix no pressure level, so the subset needs
it).  If an energetic vortex core sits at the centre, the window gauge gets
pinned to a fluctuating negative-p point — move `pRefPoint` to a
wall-adjacent quiet point and set `pRefValue` to the source mean there
(`boundaryField-snippets.txt` has a worked example).

## 2. `resimInit` flags (subset build)

This testcase:
`resimInit -sourceCase ../../extraction/source -initialFields "(U p nut)" -overwrite -mode3BC -lInf 0.04`

Full flag table: `../mode1-strict0/README.md` section 3.  Mode-3 semantics:

| flag | meaning for mode 3 |
|---|---|
| `-mode3BC` | writes the production rim BCs directly into the initial fields (U: `resimValue` block below; p: `resimPressure` block below; all other fields: plain `resim` value tables when present in boundaryData, else zeroGradient).  Requires `-lInf`; warns loudly if `gradU`/`gradp` tables are absent.  Incompatible with `-ghostCells`, `-preciseBC`, `-inletOutletBC`. |
| `-lInf <L>` | REQUIRED, no default (the BC refuses to construct without it).  ~1 body diameter for bluff-body wakes — 0.04 here (D = 0.04 m).  TRAP: on strongly swirling flow a small `lInf` drains angular momentum — use >= 10 (effectively pure Sommerfeld). |
| `-inletOutletBC` | the *alternative* face mode: `resimInletOutlet` U (flux-switched Dirichlet/zeroGradient) + zeroGradient scalars; no gradient tables needed.  Table of its keys in section 5. |
| `-preciseBC` | the *other* alternative: `resim` U table reading `HbyA` + `resimPressure` p — needs a pimpleFoamPrecise extraction with HbyA registered. |
| `-outletDirection <v>` / `-outletFraction <f>` | split the rim into `oldInternalFaces` + a real outlet patch (pressure relief) instead of the Robin p. |
| `-correctMassFlux` | least-squares rim mass-flux correction of the stored U tables (face-area weighted). |
| `-refineLevel` / `-coarsenLevel` | multiresolution subset; the rim BCs interpolate spatially at runtime (barycentric / area-weighted). |

## 3. `resimValue` (U rim BC) — every patch-dict key

What `-mode3BC` writes (values in bold):

```
type resimValue; dataDir "constant/boundaryData"; fieldTableName U;
fixesValue true; allowTimeInterpolation true; timeInterpolationScheme cubic;
useRefGrad true; refGradFieldName gradU; lInf 0.04; value uniform (0 0 0);
```

Mechanism (as implemented): per face, with outward speed
`wSpd = max(phi/|Sf|, 0)`, `k = wSpd*dt/lInf`:
inflow faces take the stored value (pure Dirichlet); outflow faces advect the
old value out while relaxing toward the store with strength `k`
(Sommerfeld-type mixed BC), plus the stored normal gradient in the Neumann
arm when `useRefGrad` is on.

| key | type | default | meaning | when to change |
|---|---|---|---|---|
| `lInf` | scalar | **REQUIRED** | outflow relaxation length: large = transmissive, small = strong source tracking | ~1 body diameter here; >= 10 for swirl |
| `value` | field | optional | initial patch values — **the advective arm's starting memory**; absent = `patchInternalField()` (interior values, the sane seed) | drop the writer's `uniform (0 0 0)` (walled-rim trap, see above) or set a realistic profile |
| `dataDir` | fileName | constant/boundaryData | store root | non-default store |
| `fieldTableName` | word | field name | file read in each `<time>/` dir | e.g. `HbyA` for the precise variant |
| `fixesValue` | bool | true | report fixed flux to `adjustPhi` (patch excluded from global flux correction) | false to let adjustPhi correct here |
| `allowTimeInterpolation` | bool | false | false: sim time must hit a sample (else FATAL); true: interpolate | true whenever replay steps off the store grid |
| `timeInterpolationScheme` | word | linear | `linear` or `cubic` (Catmull-Rom) only | cubic for subsampled stores |
| `useRefGrad` | bool | false | inject stored `dU/dn` as the mixed-BC refGrad | on in mode 3 |
| `refGradFieldName` | word | gradU | gradient table name | non-default dumps |
| `refGradType` | word | vector | `vector` = read gradU directly; `tensor` = contract `fullGradU` with the face normal | tensor-table stores |
| `phi` | word | phi | flux field for the inflow/outflow split | multiphase/renamed flux |
| `lInflow` | scalar | GREAT (off) | always-on admit length `rIn = UInflow*dt/lInflow` — forces source admittance even under transient backflow | rim inside recirculation |
| `UInflow` | scalar | 1.0 | velocity scale of the `lInflow` term | match local speed |
| `offset` | Type | Zero | constant added to every table value | bias studies |
| `useEffectiveGrad` | bool | false | dynamic refGrad recomputed from the current interior each call (experimental) | corrector-consistency studies |
| `effectiveBlend` | scalar | 1.0 | scale of the dynamic-gradient term | with the above |
| `valueSubsampleStride` | label | 1 | interpolate the VALUE from every Nth knot while the gradient stays dense (experimental) | sparse-value sensitivity studies |
| `reportFlux` | bool | false | print a per-step `resim flux [patch] ...` mass-balance line | debugging flux budgets |
| `setAverage` | bool | false | parsed but **inert** in this BC | leave |
| `sponge*` family (18 keys: `spongeInflowWeight`, `spongeOutflowWeight`, `spongeTransitionWidth`, `spongeWeightRelax`, `spongeInflowWeightFinal`, `spongeRampTime`, `spongeInflowWeightFinal2`, `spongeRampStart2`, `spongeRampTime2`, `spongeAdaptive`, `spongeDriftTimeConst`, `spongeDriftURef`, `spongeDriftRef`, `spongeAdaptiveWMin`, `spongeAdaptiveWMax`, `spongeReportDrift`, `spongeDriftFilt`, `spongeGeometricBlend`, `spongeFlowDir`) | — | — | **parsed but INERT on `resimValue`** (dead keys that round-trip through write()); the live sponge with these names is on the `resim` (resimTable) BC | do not tune these here — they do nothing |

Keys read from `extractionMetadata`, not from the patch dict: `deltaT`
(FATAL if replay dt > extraction dt; smaller dt requires
`allowTimeInterpolation`), `adjustTimeStep` (FATAL on mismatch — extract
with a fixed step), `solver`/`openfoamVersion`/`openfoamApi` (warnings),
`boundingBox` (spatial-interpolation seed).

## 4. `resimPressure` (p rim BC) — every patch-dict key

What `-mode3BC` writes:

```
type resimPressure; dataDir "constant/boundaryData"; pressureField p;
gradientField gradp; blendingMode fluxMagnitude; dirichletWeight 0.8;
neumannWeight 0.8; transitionWidth 0.1; allowTimeInterpolation true;
timeInterpolationScheme cubic; value uniform 0;
```

Robin weight per face (as implemented), with `wDir = dirichletWeight`,
`wNeu = 1 - neumannWeight`, `phiMax = max|phi|` over the patch:

* `fluxMagnitude`: `w = wDir + (wNeu - wDir) * tanh(|phi|/phiMax / transitionWidth)`
  — stagnant faces mostly Dirichlet, high-flux faces mostly Neumann;
* `flowDirection`: signed variant — inflow toward `wDir`, outflow toward `wNeu`.

Applied as `p_f = w*p_store + (1-w)*(p_C + gradp_store*d)`.

| key | type | default | meaning | when to change |
|---|---|---|---|---|
| `value` | scalarField | **REQUIRED** | seeds field and refValue | `uniform 0` |
| `pressureField` | word | p | Dirichlet table name (NOTE: not `fieldTableName`) | renamed tables |
| `gradientField` | word | gradp | Neumann table name | renamed tables |
| `blendingMode` | word | fluxMagnitude | `fluxMagnitude` or `flowDirection` (anything else fatal) | direction-keyed blending |
| `dirichletWeight` | scalar | 0.8 | base Dirichlet fraction (stagnant/inflow end) | raise to pin p harder |
| `neumannWeight` | scalar | 0.8 | `1-` this = Dirichlet fraction at the free end | raise to free the outflow |
| `transitionWidth` | scalar | 0.1 | tanh sharpness on normalized flux | smaller = sharper switch |
| `phi` | word | phi | flux field for the weights | renamed flux |
| `dataDir` | fileName | constant/boundaryData | store root | non-default store |
| `timeInterpolationScheme` | word | **cubic** | `none`/`linear`/`cubic` (cubic needs >= 4 time dirs) | `none` for exact-step replay |
| `allowTimeInterpolation` | bool | true | parsed but **inert** here — interpolation is governed by the scheme | ignore |
| `valueSubsampleStride` | label | 1 | stride the p VALUE knots; `gradp` stays dense | compression studies |
| `interpolateGradP` | bool | false | let `gradp` ride the strided knots too | with the above |
| `refValue`/`refGradient`/`valueFraction` | fields | value/0/0.5 | mixed-BC seeds, overwritten every step | rarely |

Metadata reads (not user options): `deltaT` (warn-only here), file-header
`format` (ascii/binary auto-detected).

## 5. Alternatives on the same store

`resim` (resimTable) — plain Dirichlet value table; what `-mode3BC` writes
for extra fields present in boundaryData (e.g. k/omega on transported-model
cases).  Carries the **live** sponge family (same 18 key names that are inert
on resimValue): `spongeInflowWeight`/`spongeOutflowWeight` < 1 blend the
table value with the interior, `tanh(phi/phiMax/transitionWidth)` split or
`spongeGeometricBlend` + `spongeFlowDir` for a static split, ramps
(`spongeRampTime`, `...Final`, `...2`), temporal relax
(`spongeWeightRelax`), and the adaptive drift controller (`spongeAdaptive`,
`spongeDrift*`, `spongeAdaptiveWMin/WMax`, `spongeReportDrift`).  TRAP
(transported models): resimInit writes `value uniform 0;` — patch the k/omega
initial patch value to the interior mean or the turbulence model FPEs at
construction.

`resimInletOutlet` (via `resimInit -inletOutletBC`) — flux-switched U BC, no
gradient tables needed:

| key | type | default | meaning |
|---|---|---|---|
| `dataDir` | fileName | constant/boundaryData | store root |
| `fieldTableName` | word | field name | table file name |
| `phi` | word | phi | switch flux: outflow (phi>0) = zeroGradient, inflow = table Dirichlet |
| `fixesValue` | bool | false | adjustPhi treatment |
| `allowTimeInterpolation` | bool | true | exact-time requirement when false |
| `timeInterpolationScheme` | word | linear | `none`/`linear`/`cubic` |
| `patchType` | word | — | underlying patch type override |
| `value` | field | interior | initial values |

## 6. Reference smoke numbers (COARSE=1, measured)

Source 300 steps ~350 s serial; replay 96 steps 18 s (stock `pimpleFoam`).
With the value-seed fix in place the replay tracks the near-steady source
closely:

```
|U| station means: source 0.52598 / 0.53793 / 0.53953
                   replay 0.52597 / 0.53792 / 0.53951   (4-5 digits)
|U| station RMS:   replay 2.6e-4 / 3.3e-5 / 2.5e-6  vs source 2.7e-4 / 3.6e-5 / 8.1e-6
p   station RMS:   replay 2.5e-3 / 1.1e-3 / 1.2e-3  vs source 1.6e-4 / 3.3e-5 / 7.3e-6
```

The replay p RMS is dominated by the small remaining startup transient —
still 20x under the 0.05 gate.  For calibration, the walled-rim failure the
gates are sized against measured |U| mean 0.21 (vs 0.53) and p RMS 5.9-30.7.

## 7. Storage note

The validated compressed-store recipe for mode 3 is **6/3/static/static**
(U 6-bit, p 3-bit, both gradients as static means; 22.2x/142x) — offline
tools in `tools/README.md` at the repo root.
