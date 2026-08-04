# tsg-mode3-shell — rim mixed BCs on the TSG cylinder-window shell

Mode-3 window re-simulation: no cell-layers band — the flow is driven purely
through mixed data BCs on the window shell. For the TSG wall-bounded
cylinder slab the shell = the two discs (`oldInternalFaces`, ~12.7k faces);
the lateral boundary is the physical cone wall (preserved source patches).
Consumes the SAME shared store as mode 2 (one extraction, two resims — the
TSG campaign design) and runs on STOCK pimpleFoam: `resimValue` /
`resimPressure` are plain fvPatchField types from libresimFoam, no solver
hooks needed.

`./Allrun` = extraction (shared, cached) + resimulation + validation.

## The usable window (cubic clipping)

The rim BCs interpolate the face tables cubically in time, so resimInit
clips the replayable window by two frames at each end:
start = 3rd frame (t=0.00036), end = frame N-2 (t=0.0012 at the default
N=12) — 7 replay steps by default. The window ICs are written BY THE
SERIAL EXTRACTION FO at exactly the 3rd frame (resimInit reuses the stored
ROI mesh and cannot re-subset ICs itself in this mode; the Allrun verifies
they exist).

## The k/omega BC arm (Experiment 0)

SST-SAS transports k and omega, so the discs need k/omega data BCs.
`-mode3BC` gives them plain `resim` value tables (variant A, value arm
only). Whether the gradient arm (`refGradFieldName gradk/gradomega`,
variant B) is required is DELIBERATELY left to measurement — the sqc
campaign's U BC also "should have worked" value-only and failed 13x until
gradU existed. The store carries gradk/gradomega either way (extraction
insurance). To run variant B, add `refGradFieldName gradk;` /
`refGradFieldName gradomega;` to the oldInternalFaces blocks of `0*/k`,
`0*/omega` after resimInit (reference:
`../../resim/mode3-face/boundaryField-snippets.txt`).

## Validation

* BC activation: types verified in the case files (U=resimValue,
  p=resimPressure, k/omega=resim tables) AND in the log
  (`resim BC on patch oldInternalFaces`, `resimPressure: Found` — the BCs
  announce the loaded store tables);
* `resimCompare` window-vs-source at mid-window and endpoint through the
  serial store's `sourceCellMap` (max|diff| + rms|diff| per field). No
  `-zones` split — mode 3 has no band; that diagnostic belongs to mode 2;
* anti-vacuity: endpoint dirs in BOTH members, clean `End`;
* sanity gate: U rms < 0.5 m/s at the endpoint.

## Option table

### resimInit flags

| name | value here | meaning | when to change |
|---|---|---|---|
| `-sourceCase` | shared source | extraction case | — |
| `-mode3BC` | on | write the production rim BCs directly (U resimValue + gradU arm, p resimPressure + gradp; other stored fields get plain resim tables) | mode-3 always |
| `-lInf` | 10 (env `M3_LINF`) | resimValue relaxation length. REQUIRED, no default. LARGE (>=10, effectively pure Sommerfeld) for strongly swirling flows — a small lInf drains angular momentum through the discs; bluff-body wakes use ~one body diameter | smaller for non-swirling windows |
| `-initialFields` | (U p k omega nut) | inert in this mode (stored mesh reused; ICs come from the FO — see above) | — |
| `-ghostCells` | OFF | contradicts -mode3BC (band vs rim driving) | never together |

### Rim BC keys written by -mode3BC (0*/U, 0*/p on oldInternalFaces)

| key | value | meaning |
|---|---|---|
| U `type resimValue` | — | advective non-reflecting value table |
| U `fieldTableName` | U | store table |
| U `useRefGrad`/`refGradFieldName` | true/gradU | gradient arm (the 13x sqc lesson) |
| U `lInf` | 10 | see -lInf |
| U+p `allowTimeInterpolation`/`timeInterpolationScheme` | true/cubic | Catmull-Rom in time |
| p `type resimPressure` | — | per-face Robin (Dirichlet/Neumann blend) |
| p `pressureField`/`gradientField` | p/gradp | store tables |
| p `blendingMode` | fluxMagnitude | per-face blend driver |
| p `dirichletWeight`/`neumannWeight`/`transitionWidth` | 0.8/0.8/0.1 | blend shape |
| k/omega `type resim` | — | plain value tables (variant A; variant B adds refGradFieldName) |

### Extraction FO / source-run traps

Identical to mode 2 (shared store) — see ../mode2-band/README.md. The
gradient tables (gradU gradp gradk gradomega) are REQUIRED here; the
shared-store builder fails hard if any is missing from the final frame.

### Solver

Stock `pimpleFoam`, serial. (Parallel face-mode: cap ~16 ranks and prefer
PCG for p — matrix-poor shell cells; serial GAMG is fine.) pRefPoint moved
off-axis as in mode 2 (resimPressure's Dirichlet arm fixes the level; the
reference is a fallback).

## Knobs

`LONGER=N` — store = 12*N frames; usable mode-3 window = frames 3..12N-2
(7 steps at N=1). `M3_LINF` — see above. `TSG_SOURCE_CASE`, `TSG_RIG`,
`OMP_NUM_THREADS` — see ../README.md.

Runtimes: measured table in ../README.md.
