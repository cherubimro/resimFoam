# tsg-mode2-band — ghost band + sponge replay on the TSG cylinder window

Mode-2 window re-simulation of the Timisoara Swirl Generator draft-tube
cone slab: ONE serial source run (full 2.7M-cell TSG, SPINNING rotor via
sliding AMI, k-omega SST-SAS) with the tutorial cylinder extraction FO
feeds a shared store; the window (~522k cells: ROI 485k + 3-layer band 37k)
replays with the four band constraints (U p k omega) + sponge blending.

`./Allrun` = extraction (shared with mode 3, cached) + resimulation +
validation. The store is rebuilt automatically when the requested window
length changes.

## Solver requirement (say it loud)

The p-band REQUIRES `pimpleFoamPrecise`: stock pimpleFoam calls
`fvOptions.constrain()` on the U and turbulence equations but NOT on the
pressure equation, so a `scalarResimBandConstraint` on p is SILENTLY INERT
on a stock solver. U/k/omega band constraints alone do work on stock
pimpleFoam. This testcase runs `pimpleFoamPrecise` (no PIMPLE g3 flags set:
it behaves as pimpleFoam plus the one-line `fvOptions.constrain(pEqn)`).

## Validation

* activation proof: 1 vector + 3 scalar `ResimBandConstraint` constructions
  in the log, ghostCellMap read, `sponge relax range` line (headerless
  fvOptions is silently ignored by OpenFOAM — the Allrun always writes the
  FoamFile header and then DEMANDS this log evidence; a run without
  activation proof is not a pass);
* `resimCompare -zones` at mid-window and endpoint: per-field max|diff| +
  rms|diff| split into band (constrained) and interior (free) cells through
  the store's sourceCellMap;
* anti-vacuity: endpoint time dir present in BOTH the source and the
  window; clean `End` in both logs;
* sanity gate: U interior rms at the endpoint < 0.5 m/s (catches
  divergence, not a physics claim — the honest numbers are printed).

## Option table

### Extraction FO keys (source controlDict; from ../../windows/extraction-cylinder.dict via sed)

| name | value here | meaning | when to change |
|---|---|---|---|
| `type` | resimExtract | packaged extraction FO; source runs stock pimpleFoam + `libs ("libresimFoam.so")` | never |
| `cylinder` | ((0 0 0.075) (0 0 0.32) 0.08) | axis point1, point2, radius — the production two-disc window (all LDV/probe stations inside); becomes cylinderPoint1/cylinderPoint2/cylinderRadius in extractionMetadata, parsed by resimInit's cylinder region reader (extend-only feature) | move/resize the window |
| `fields` | (U p k omega nut) | band + face tables per frame; k/omega are prognostic under SST-SAS (the sigma-campaign U/p set is NOT enough); nut added for IC completeness | follow the turbulence model |
| `extractGhostCells` | true | write the ghost band store | mode-2 needs it |
| `nGhostLayers` | 3 | fully-constrained band layers (the sqc floor) | never below 3 |
| `extractGradients` + `gradientFields` | true, (p k omega) | scalar normal-gradient face tables (mode-3 arm insurance — one store serves both modes) | slim if only mode-2 is wanted |
| `extractVectorGradients` + `vectorGradientFields` | true, (U) | dU_i/dn face tables (mode-3 gradU arm) | as above |
| `initialFields` | (U p k omega nut) | SERIAL extraction: FO writes the window ICs itself at the 3rd frame (cubic-safe start; consumed by mode 3). The tutorial dict ships this EMPTY for the parallel production source (fvMeshSubset/AMI hazard) | empty on parallel sources |
| `outputDir` | $TSG_RIG/shared/store | store location | with your rig |
| `writeControl`/`writeInterval` | timeStep / 1 | every-step frames | subsample offline only |
| `timeStart`/`timeEnd` | dt / 1.0 | extraction interval (whole run here) | with the window |
| `writeFormat` | binary | store format | ascii only for debugging |

### Source-run traps (automated by the Allrun)

| trap | fix |
|---|---|
| `timeFormat fixed` (reference controlDict) | sed to `general` — fixed breaks store time-dir lookups |
| `adjustTimeStep yes` | sed to `no` + fixed `deltaT 1.2e-4` (production extraction heritage; asserted) |
| `purgeWrite` | 0 — keep every checkpoint in the window |
| stock FO block of the reference controlDict | dropped; the packaged cylinder FO is injected instead |

### resimInit flags (window build)

| name | value here | meaning | when to change |
|---|---|---|---|
| `-sourceCase` | shared source | extraction case | — |
| `-ghostCells` | on | recreate subset mesh WITH the band; writes ghostCellMap + sourceCellMap + the ghostCells cellZone | mode-2 always |
| `-nGhostLayers` | 3 | band depth | match extraction |
| `-initialFields` | (U p k omega nut) | window ICs subset from the source start dir | follow field set |
| post-init seds | — | `0.00000000`->`0`, `timeFormat general`, window endTime, wall-adjacent `pRefPoint (0.054 0 0.172)` (resimInit's default sits ON the axis = rope core) | — |

### fvOptions band constraints (from ../../resim/mode2-band/fvOptions-snippet.txt via sed)

| name | default (code) | value here | meaning | when to change |
|---|---|---|---|---|
| `type` | — | vectorResimBandConstraint / scalarResimBandConstraint | matrix-row Dirichlet/blend at band cells via fvOptions.constrain() | — |
| `selectionMode`/`cellZone` | — | cellZone ghostCells | the band zone written by resimInit | — |
| `dataDir` | required | "constant/boundaryData" | store root (snippet omits it — the Allrun sed adds it) | — |
| `fields` | required | (U) / (p) / (k) / (omega) | one constraint per field (the snippet's draft `fieldName` key is sed-fixed to the implemented `fields`) | follow model |
| `sponge` | false | true | graded band forcing (false = hard Dirichlet) | false for mode-1-functional pinning |
| `spongeThickness` | 0.010 | 0.005 | ramp length, normalized over min(bandDepth, thickness); TSG disc band depth is 3-5 mm so 0.005, NOT the sqc 0.010 — confirm via the `sponge relax range` log line | fit to band depth |
| `spongeProfile` | cubicHermite | cubicHermite | ramp shape | — |
| `spongeMinWeight` | 0.0 | 0.3 | inner-seam weight | production value |
| `allowTimeInterpolation` | false | true | interpolate between frames | off for exact-frame replay |
| `timeInterpolationScheme` | linear | cubic | Catmull-Rom in time | — |

## Knobs

`LONGER=N` — window = 12*N steps of dt=1.2e-4 (default 12 steps = 1.44 ms;
the rope period is ~63 ms: this is a functional window, extend for physics).
`TSG_SOURCE_CASE`, `TSG_RIG`, `OMP_NUM_THREADS` — see ../README.md.

Runtimes: measured table in ../README.md.
