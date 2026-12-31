# libresimRigidRotor — cheaper `mesh.update()` for rotor/stator cases

Opt-in extension library (no OpenFOAM core patch) built for the Francis-99
source simulation (`dynamicMultiMotionSolverFvMesh`: runner `solidBody`
rotation + guide-vane `displacementLaplacian`, cyclicAMI rotor/stator,
kOmegaSSTSAS).  Everything is selected from dictionaries; the stock classes
stay untouched.

Build: `wmake libso src/resimRigidRotor` (also run by the top-level
`Allwmake`).  Load with `libs ("libresimRigidRotor.so");` in `controlDict`.

## What costs what (16 M cells, 16 ranks, Xeon 8368Q, pimpleFoamProf)

Per time step, `mesh.update()` took 24.2 s of a 64.7 s step.  The ablation
`patchDist { updateInterval 0; }` (never recompute the wall distance after
start-up) brings `mesh.update()` to 4.4 s and the step to 45.5 s: 19.2 s per
step (30 % of the step) is **one wall-distance `meshWave` over the whole
mesh**, triggered from `fvMesh::movePoints()` → `wallDist::movePoints()`
→ `patchDistMethods::meshWave::correct()` → `patchWave` → `FaceCellWave`.
Nothing is wrong with the geometry update itself: point motion, face/cell
geometry, `meshPhi`, AMI weights and the guide-vane Laplacian together are
the remaining ~4 s.

Two properties of the case make that wave expensive:

1. The `wallDist` MeshObject is a singleton per mesh (looked up by type name
   `wallDist`, `MeshObject::New`).  The `inverseDistance (gvBlades)` motion
   diffusivity creates it first (`inverseDistanceDiffusivity::correct()` →
   `wallDist::New(mesh, "meshWave", patchSet(gvBlades))`, during mesh
   construction, before `createFields.H`), so the turbulence model's
   `wallDist::New(mesh)` returns the **same object**: in the baseline, `y`
   used by kOmegaSSTSAS is the distance to the 28 guide-vane blades only,
   not to all walls, and its options come from the fvSchemes sub-dictionary
   `patchDist` (not `wallDist`; `nRequired` is therefore off).  The log
   shows it: one `Selecting patchDistMethod meshWave` right after
   `Selecting motion diffusion: inverseDistance`, none after `Selecting RAS
   turbulence model`.  `multiMotionRigidRotorFvMesh` prints the seed patches
   of the shared object at start-up.
2. Seeded from the blades only, the information has to travel through the
   spiral casing, the runner and the whole draft tube: about 1 530
   synchronous iterations.  The active front sits on one or two ranks at a
   time, so the wall time is close to the serial time; and on every
   iteration the stock `FaceCellWave::handleAMICyclicPatches()` re-sends and
   re-interpolates **all** faces of **all six** cyclicAMI halves (6 114
   `AMIInterpolation::interpolate` calls per step, 7.9 s).

## Components

### `patchDistMethods::meshWaveFast` (fvSchemes)

Same algorithm and same propagation schedule as `meshWave`, hence the same
distance field to the bit: on the Francis-99 source (16 ranks) `verify
true` (runs the stock wave too and compares) reports 0 differing cells, 0
differing patch faces, while only 479-519 of the 6 114 AMI exchanges per
wave are performed.  Differences are only in the parallel bookkeeping
(`FaceCellWaveFast`):

* an AMI half is exchanged only when the data on its neighbour half can
  have changed since it was last sent: faces flagged by `cellToFace` on
  any rank, an accepted AMI merge into the neighbour half that this half
  has not seen yet, or an exchange into the neighbour half earlier in the
  same pass.  Re-merging an unchanged send buffer is a no-op because the
  accept rule only takes strict improvements and a face's own information
  only improves;
* one allreduce per pass (bit mask: per-AMI flags, "any changed face",
  "any changed cell") instead of two allreduces plus the AMI collectives;
  the stock termination criterion is reproduced;
* the order AMI exchange → processor exchange of the stock wave is kept:
  both append to the changed-face list, which is the processing order of
  the next `faceToCell`, and the accept-if-better-than-1 % rule makes the
  result order dependent (processor-first gave a different, equally valid,
  field in 0.04-0.08 % of the cells; `debugAMIFirst false` reproduces it);
* the phases are profiled (`wave.iterate`, `wave.faceToCell`,
  `wave.cellToFace`, `wave.procPatches`, `wave.reduce`, `wave.amiExchange`)
  and a summary is printed per update (passes, AMI exchanges
  done/possible, cell/face evaluations).

Debug entries: `verify` (compare with the stock wave every update),
`verifyStock` (two stock waves against each other: determinism),
`debugSkipAMI false` (exchange everything), `debugAMIFirst false`,
`debugDetectSkips true` (evaluate every skipped exchange without applying
it and report any that would have accepted an update).

```
// the shared object created by inverseDistance is configured by "patchDist"
patchDist { method meshWaveFast; }        // report true; verify false;
// a wallDist created by the turbulence model is configured by "wallDist"
wallDist  { method meshWaveFast; }
```

Only `correct(y)` is accelerated; with `nRequired yes` (distance and
normal) the stock `patchDataWave` of the base class is used.

### `multiMotionRigidRotorFvMesh` (dynamicMeshDict)

Drop-in for `dynamicMultiMotionSolverFvMesh` (same `...Coeffs` layout) with
two per-entry switches:

* `frozen true;` — never call the motion solver of that entry; its points
  stay put.  For the guide vanes at a fixed opening the baseline solves
  `cellDisplacement` to residual 0 in 0 iterations every step: the solve,
  the diffusivity update (`fvc::interpolate(y)`) and the 16 M-cell
  cell-to-point interpolation are pure overhead.  `checkInterval N;` runs
  the real solver every N steps and prints the displacement it would have
  produced (report only).
* `rigidGeometry true;` (solidBody entries) — installs
  `rigidRotorFvGeometryScheme`: face centres/areas and cell centres of the
  zone are the reference geometry (computed once from `points0`, the same
  reference the solver rotates) transformed with the solver's septernion;
  cell volumes stay constant; faces/cells that did not move keep their
  geometry; `meshPhi` is evaluated only for faces with a moved point.
  Round-off level differences to the stock recomputation (rotating the
  reference versus recomputing from rotated points).  Guards: eight sample
  faces are recomputed every step and must agree to `sampleTol` (1e-9,
  fatal otherwise); `rigidGeometryCoeffs { checkInterval N; }` recomputes
  everything every N steps and reports the maximum deviations.

```
dynamicFvMesh multiMotionRigidRotorFvMesh;
multiMotionRigidRotorFvMeshCoeffs
{
    gvMovement     { solver displacementLaplacian; cellZone GUIDE_VANE; frozen true; ... }
    runnerRotation { solver solidBody; cellZone RUNNER; rigidGeometry true; ... }
}
```

The profiling scopes `multiMotionRigidRotor.update`, `motionSolver.<entry>`,
`fvMesh.movePoints` and `rigidRotorGeometry.movePoints` appear under
`mesh.update()`.

## Correctness evidence (Francis-99 source, 16 M cells, 16 ranks, from t = 0.29)

| configuration | evidence |
|---|---|
| stock mesh + `patchDist { method meshWaveFast; verify true; }` | 0 differing cells / patch faces vs the stock wave, every step |
| stock mesh + `meshWaveFast`, 4 steps | U and p **bit-identical** to the stock run (`cmpdecomp.py`: all metrics 0) |
| `multiMotionRigidRotorFvMesh` (frozen GV + rigid runner) + `meshWaveFast`, 10 steps | mesh points bit-identical to the stock run (50.3 M coordinates); cell volumes differ by at most 1.3e-21 m^3 (4e-16 relative) in the 5.47 M runner cells, 0 elsewhere; `checkInterval 2` reports max dCf 3e-15 m, max dSf 3e-19 m^2 (1e-15 relative), max dV 1.4e-21 m^3; frozen-entry check: the Laplacian would move its points by 0 |
| same, U and p after 10 steps | U relRMS 3.9e-5 (normalised by max U 1.3e-5), p relRMS 1.0e-5: the round-off perturbation of the runner volumes changes the GAMG iteration counts (545 vs 564 pressure iterations over 10 steps), so the fields differ at the level of the linear-solver tolerances, not of round-off; see the report for the attribution runs |

## Limits

* `meshWaveFast` keeps the schedule of the stock wave on purpose (the
  accept-if-better-than-1 % rule makes the result schedule dependent); it
  cannot remove the serial character of the sweep.  Large savings need
  fewer waves (`patchDist { updateInterval N; }`, built into OpenFOAM:
  bounded, not round-off, deviation) or a different wall-distance set-up
  (see the report).
* `rigidGeometry`: one entry, `solidBody` solver only; any motion function
  (septernion) is supported; the zone's points must move as that solid body
  (checked); mixed faces (rigid and other points) are recomputed every
  step with the stock algorithm.
* `frozen` is the user's assertion that the region is static; use
  `checkInterval` when in doubt.
* `rigidGeometry` replaces whatever `geometry { type ...; }` fvSchemes
  would select (the stock `basic` behaviour is embedded).

## cacheMovedFaces (resimFoam 1.2, off by default)

    rigidGeometryCoeffs { cacheMovedFaces true; verifyInterval 100; }

Every update the scheme compares all points with their old positions to find
the faces that moved. A solid-body rotation moves the same points at every
step, so with `cacheMovedFaces true` the classification of the first motion is
kept and checked again every `verifyInterval` updates (0: never); a change of
the set is fatal. The results are the same; only the search is saved. It needs
a motion that never stops (a step in which nothing moves changes the set).
The key is read from the same dictionary as `sampleTol` and `checkInterval`.

## Test (v1.2)

`tests/validate-rigid-rotor.sh` runs the library against the stock classes on
the 2D rotor / guide-vane mixer of `multiMotionWindow` (20 steps, serial and on
4 ranks) and compares U, p and the points field by field; on 2026-11-30 all 14
checks passed (equal to the bit, the rigid geometry within 6e-14).
