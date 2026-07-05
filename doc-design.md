# resimFoam — Design Document (v0 draft, 2026-07-05)

Professional GPLv3 OpenFOAM tool: **minimal boundary-data extraction and
re-simulation of 4D flow regions of interest.** Clean-room rewrite importing only
the winning code and knobs from the spaceTimeWindow research tree. Companion paper:
*"Minimal boundary-data extraction for re-simulation of 4D flow regions of
interest."*

## 1. Mission and non-goals

- Extract, at solver cadence, the minimal boundary data of a user-defined 4D window
  (3D region × time interval) of a running simulation; later **re-simulate the
  window interior alone** — with the same or a *different* turbulence model, schemes,
  or mesh resolution — validating against the source and/or experiment.
- Two reconstruction modes:
  - **face mode** (research name: mode-3): data on the window's cut surface —
    values + normal gradients; BC-driven; ~O(100×) interior compression at the
    validated floors.
  - **band mode** (mode-2): values on a 3-layer ghost band; fvOption sponge-driven;
    lower ratio, source-exact far-wake fidelity, 96-rank-proven scaling.
- Solver-agnostic: extraction is a functionObject; face mode is pure BCs; band mode
  is an fvOption. Reference solver: stock `pimpleFoam` (incl. dynamic mesh/AMI).
- **Non-goals** (stay in the research tree, not imported): bit-exact replay
  (krylov/MUMPS/Kahan machinery), dvzt codecs, vortex/stress injection fvOptions,
  encryption, per-iteration solver dump hooks.

## 2. Repository layout

```
resimFoam/
├── COPYING (GPLv3)  README.md  CITATION.cff
├── src/resimFoam/                     → libresimFoam.so
│   ├── extraction/
│   │   ├── resimExtract/              functionObject (from spaceTimeWindowExtract)
│   │   └── extractionRegion/          box + cylinder (+ future: cellZone)
│   ├── fvPatchFields/
│   │   ├── resimValue/                value+refGrad mixed BC (from stwAdvective)
│   │   └── resimPressure/             coupled p BC (from stwCoupledPressure)
│   ├── fvOptions/
│   │   └── resimBandConstraint/       scalar+vector (from ghostCellConstraint)
│   └── interpolation/                 Catmull-Rom centripetal time interp
├── applications/
│   ├── resimInit/                     subset-case builder (from stwInitCase)
│   └── resimCheck/                    store linter (NEW, small)
├── tools/                             python, no solver deps
│   ├── quantize_field.py  static_field.py  subsample_store.py
│   ├── validate_probes.py (FFT)  validate_profiles.py (overlay)
│   └── presets: face 6/3/1/static ("6/3/0/0"), band A12+p8
├── tutorials/
│   ├── squareCylinderFace/           tiny sqc-derived regression (static mesh)
│   └── swirlBandAMI/                 tiny TSG-derived regression (rotating AMI)
└── doc/  (paper sources live with the paper, not here)
```

## 3. Dictionary interface (concrete)

Extraction (controlDict.functions):
```
resimWindow
{
    type            resimExtract;      // lib via solver linkage, see §6
    region          { type box; min (-0.08 -0.08 0.075); max (0.08 0.08 0.32); }
    // or:          { type cylinder; point1 (0 0 0.075); point2 (0 0 0.32); radius 0.08; }
    fields          ( U p k omega );
    gradientFields  ( p k omega );     // scalar ∂/∂n on faces
    vectorGradientFields ( U );        // per-component ∂/∂n
    ghostBand       true;              // band mode data (3 layers + phi)
    nGhostLayers    3;
    initialFields   ( );               // default EMPTY: ICs from checkpoints (§7.1)
    outputDir       "<path>";
    writeControl    timeStep;  writeInterval 1;
    timeStart       2.8;  timeEnd 7.2005;
}
```

Face-mode resim (0/U on the window patch):
```
type resimValue; fieldTableName U; refGradFieldName gradU;   // or staticGradU
allowTimeInterpolation true; timeInterpolationScheme cubic;
```
Band-mode resim (fvOptions):
```
bandU { type vectorResimBandConstraint; cellZone ghostCells;
        spongeProfile cubicHermite; spongeThickness <fit-to-band>; spongeMinWeight 0.3; }
bandP/bandK/bandOmega: scalar variants, same pattern.
```

## 4. Store format v1 (frozen by resimCheck)

- `constant/boundaryData/oldInternalFaces/<t>/{fields,gradients}` + `points` +
  `extractionMetadata` (regionType/box, dt, field list, timesteps).
- `constant/boundaryData/ghostCells/<t>/{U,p,k,omega,phi}` + `cellCentres`,
  `ghostInteriorFaceCentres`, `ghostInteriorFaceSf`, `sourceGhostCells`, maps.
- Binary, uncompressed, `timeFormat fixed`, uniform dt within a store (resimCheck
  enforces; N-subsampling by the offline tool only).
- Quantized stores are format-identical (dequantized f64 on disk); codecs are
  offline concerns. Static fields: single file + metadata flag.

## 5. Robustness rules (the 2026-07-05 war lessons, baked into code+CI)

1. **Never construct fvMeshSubset (or any live submesh) as a side effect.** On
   AMI-bearing parents it corrupts cyclicAMI lazy state; every later FO-context AMI
   evaluate derefs an unallocated mapDistribute. Initial-field extraction (if
   explicitly requested) reads per-rank cell lists directly.
2. All master-gathers via `globalIndex` (no hand-rolled nested-List gatherList).
3. Processor-patch exchanges exclude `processorCyclic*` (window faces never lie on
   cyclic/AMI; sizes mismatch and poison the stream).
4. Every collective is unconditional across ranks (flags that gate collectives must
   be globally reduced — enforced by review checklist).
5. CI smokes at **production-like rank counts** (the class of bug above is invisible
   serial and at 3 ranks); mpirun wrapped in `timeout` so hangs become exit-124.
6. fvc::grad from FO context on AMI meshes is allowed **only after** rule 1 (that
   was the true trigger); regression tutorial swirlBandAMI guards it forever.

## 6. Loading/linkage

Tier-1 only: document `-lresimFoam` in the solver's `Make/options` (stock pimpleFoam
users get a 5-line "make your own pimpleFoamResim" note) — retires LD_PRELOAD and
`libs()` fragility (master-only loads; duplicate-registration aborts when combined
with preload). `libs (resimFoam)` remains *supported* for quick serial use, with the
pitfalls documented.

## 7. Workflows

1. **Source run**: add resimWindow FO → per-step dual store + all checkpoints kept
   (no purgeWrite; checkpoints are the resim ICs and interior ground truth).
2. **resimInit**: build the window case from source mesh + store (box or cylinder;
   preserved-patch BC types copied verbatim — slip/wall/cyclic lessons); IC subset
   from a chosen source checkpoint.
3. **Resim**: face mode (BCs) or band mode (fvOptions); optional different LES
   model/schemes; optional refineMesh inside the window (roadmap v0.3 validation).
4. **Validate**: tools/ probe-FFT + profile overlays vs source and experiment.
5. **Compress**: offline quantizers to the preset floors; resimCheck lints the
   result; re-run resim on quantized store to certify.

## 8. Import map (research tree → resimFoam)

| import (winning) | from | leave behind |
|---|---|---|
| spaceTimeWindowExtract (+2026-07-05 fixes) | functionObjects/field | DIAG stubs, per-rank txt paths |
| extractionRegion (box) + NEW cylinder (~20 lines) | extract dir | — |
| spaceTimeWindowAdvective/CoupledPressure + Catmull-Rom | fvPatchFields | InletOutlet variant (superseded) |
| ghostCellConstraint (scalar+vector, distance sponge) | fvOptions | vortex/stress injection |
| stwInitCase (ghost layers, BC preservation) | applications | MUMPS/manual-decomp paths |
| quantizers/static/subsample/validation | diag/*.py | rd_suite, dead-idea scripts |
| — | pimpleFoamPrecise* | ALL of it (per-iter dumps, krylov, pins*) |

*pin path: keep φ in the band store (already written); pin consumption stays
research-only until a resimFoam use case demands it.

## 9. Validation & release plan

- **R1 (regression)**: sqc winners reproduced through resimFoam end-to-end
  (6/3/static/static face store → resim → 0.1386/0.1018/0.0444 ±1%; band A12+p8 →
  0.1383/0.0993/0.0400 ±1%). Store converter from legacy layout if needed.
- **R2 (showcase)**: TSG campaign — Salehi window + two-disc window, SST-SAS,
  k/ω floors swept with the same methodology; validation vs Bosioc/Petit/Bergman.
- **R3**: v1.0 tag + paper submission; tutorials shrunk to CI size.

## 10. Open design questions (to settle before coding)

1. Public names: faceMode/bandMode vs value/sponge — pick with paper terminology.
2. Store metadata: adopt a single `resimMeta` dict (versioned) replacing the two
   ad-hoc metadata files?
3. k/ω BC arm for face mode: value-only default (theory + sqc precedent) with
   gradient tables extracted-but-dormant — revisit after TSG isolation runs.
4. Cylinder region: axis-aligned only (v0) or general axis (trivial math, more dict)?
5. Tutorial mesh sizes for CI (<2 min serial each) — derive from sqc/TSG.
