# corotWindowRefined — a smoke test of the rotating-window tools (not the rotor tutorial)

**What this is: a test case, not a tutorial.** A 3 072-cell 2D mixer, 30
source steps, about a minute. It checks that the tools for windows that turn
with a rotor run and agree with each other (`resimCorotCase`, refinement and
coarsening of a moving window, the rules on the window faces) and it prints
PASS or FAIL against thresholds. It says little about accuracy on a real
machine. **The rotor tutorial of resimFoam is `tutorials/francis99BEP`** (the
runner-channel window, rotating and co-rotating, and the draft-tube window).
The folder keeps its place and name because the test scripts refer to it.

**Variant C drifts from the source on this case: the flux through the window
faces drifts.** Same mesh, rotating replay against the source, relative RMS of
the velocity: variant C 6.8 % after 24 steps and 14.5 % after 54; the
internal-face rule 3.0 % and 4.8 % on the same window. Measured (2026-11-23; `SRC6` tables of the test scripts):

- the replay's face fluxes move away from the source's own: 9 % of their RMS
  after the first step, 16 % after 24, 38 % after 54 (internal face 7, 7 and
  13 %). On the ring this is a net flow from the outer circle to the inner
  one (the source has none: the hub is a wall), and it accounts for the
  radial error. Half of the ring (a window with one closed surface) drifts the
  same way (16 % after 54 steps), so the ring shape is not the cause;
- variant C leaves the flux of an outflow face free and imposes on an inflow
  face the source's velocity together with a blend of its pressure and
  pressure gradient. **With the source's own flux on every face the drift is
  gone**: `SRCFLUX=1 REFINE=0 ./Allrun` (`extractRimFlux true` in the
  extraction; `inflowPressure fluxConsistent; fluxTarget source; fluxAllFaces
  true;` in the `p` entry) gives 1.1 % after 54 steps from rest (3.2 % at
  the first step) and 0.7-0.8 % for 150 steps on a developed source, below
  the internal-face rule; the flux through every face is the source's. The
  pressure gradient of these faces is the store's (`fluxPressureGradient
  table`, the default since 2026-11-24; with the earlier form, `flux`, the
  numbers were 2.6 % and 2.2-2.5 %, and the turbine windows of
  `francis99BEP` diverged). It costs one more scalar per face and frame and
  works only at the source's resolution. It is not a default;
- `inflowPressure fluxConsistent` alone (the flux of the prescribed velocity
  on the inflow faces only): 3.7 % after 24 steps, 9.7 % after 54;
- **the start from rest doubles the numbers.** With the recording started
  after 2.2 turns (`TSTART=0.402 NSTEPS=460`): variant C 0.9 % after the first
  step, 3.3 % after 24, 6.1 % after 54 (8.9 % after 150); internal face 0.7,
  2.0, 3.5 % (3.7 % after 150). The 3-4 % of the first step in the default
  run is the start from rest;
- with the solver settings of a production rotor run (backward time scheme,
  5 outer and 2 pressure correctors) on the developed source: variant C 3.0 %
  after 54 steps, internal face 2.3 %; after 150 steps 6.8 % and 4.4 %;
- the faces do not flip between inflow and outflow (120 of 192 never change);
  tying the outflow faces to the source's values does not help (7.1 %);
- `inflowPressure fluxConsistent` on a REFINED window: the pressure solver
  diverged in the first step, because the start-time flux of the window faces
  is zero there, every face counted as an inflow face and no face kept the
  pressure level (a singular matrix). Repaired: such an evaluation keeps the
  blend. With this case's loose settings (2 outer correctors, Courant number
  2, start from rest) the option still goes unstable on the refined window
  after about 12 steps; it runs with 5 outer correctors, with half the time
  step or on a developed source. `levelPin` fails on this case (not
  repaired).

Do not read the numbers of this small case as the accuracy of variant C on a
rotor.

State: run on 2026-11-23.

It exercises the three things resimFoam 1.2 added for
windows that turn with a rotor:

1. the co-rotating case is prepared with resimFoam alone (`resimCorotCase`);
2. a window **finer or coarser** than the source works with the mode-3 rule
   that is the default of 1.2 (variant C on the 1.1 window faces), on the
   rotating window and on the co-rotating one;
3. the result of the co-rotating replay is brought back to the fixed basis
   (`resimCorotCase -toAbsolute`) and compared with the rotating replay.

Mesh: the 2D mixer of `tests/multiMotionWindow` (3072 cells; the zone
`r < 0.06` rotates as a solid body behind an AMI). The window is the ring
`0.03 < r < 0.055` inside the rotating zone; the outer parts of the four
impeller blades are walls inside it.

    source $WM_PROJECT_DIR/etc/bashrc
    ./Allwmake                         # in the repository root (needs PETSc for pimpleFoamPrecise)
    cd tests/corotWindowRefined && ./Allrun

Knobs: `REFINE` (1), `COARSEN` (0), `LINF` (0.02), `NSTEPS` (30).
`NZ` (1: layers of the source mesh along the axis; with `NZ` above 1 the two
axial ends are symmetry planes), `RIN` / `ROUT` (0.03 / 0.055: the radii of the
window ring; `RIN=0.015` takes in the hub wall, a kept patch with non-uniform
values), `RULE` (`c`: variant C, or `internal`: the source's internal face),
`DT` (1e-3), `TSTART` (0.002: the source time at which the recording starts;
`TSTART=0.402 NSTEPS=460` records a developed source), `SRCFLUX` (0; 1: the
source's own flux on every window face, with `REFINE=0 RULE=c`).

**Coarsening needs a 3-D mesh.** It joins groups of eight cells (2 x 2 x 2);
the default 2-D mesh has one layer and no such group, so `COARSEN=1` is
refused there. Use `NZ=4 COARSEN=1 REFINE=0 ./Allrun`.

## The steps

| step | command | what comes out |
|---|---|---|
| source | `pimpleFoam` with `resimExtract` (`cellZone ringWin`, `frameAngles true`) | the store: U, p, gradp, gradU per frame, `pointsTime`, `frameRotating`, `frameAngles` |
| rotating window | `resimInit -sourceCase <src> -mode3BC -lInf 0.02 -startTimePoints -refineLevel 1` | the window case on a mesh refined once; U `resimValue` with `outflowMemory false` (variant C), p `resimPressure`; the points at the start time and at time zero, `dynamicMeshDict` |
| co-rotating window | `resimCorotCase -from window-rot -to window-corot` | a static mesh at the start position; the store's vector tables turned into the start-time basis; the walls `corotWallVelocity`; `constant/corotFrameProperties` |
| replays | `pimpleFoamPrecise` in both | |
| comparison | `resimCorotCase -toAbsolute`, `compare.py` | `Uabs` beside `U` in the co-rotating case; the relative RMS difference of the two replays per time |

## What to look for in the logs

- `resimValue on oldInternalFaces: the tables go through the surface recipe`
  — the window faces are not the source's faces (refined), and the window
  moves, so the store's tables are mapped by the surface recipe after the
  store's points were turned to the window position;
- in the co-rotating case: `co-rotating window (corotFrameProperties, thetaRef
  ...): the store's points, written at t = ..., are turned by ... rad`;
- `corotFrame ACTIVE` and the `COROT step` lines.

## Keys

- `spatialRecipe auto | box | surface` in the entries of U and p (default
  `auto`: the surface recipe when the window rotates or co-rotates, the 1.1
  class on a fixed window); `spatialRecipeLimiter` for scalar tables;
- `resimCorotCase -zero`: the control with a frame that does not turn — the
  result must be the fixed replay bit for bit;
- `resimCorotCase -keepLimiter`: leave `grad(U) cellLimited` as it is (the
  default turns it into `corotCellLimited`, the source's limiter evaluated in
  the fixed basis; this case has no limiter).

## Limits

- The surface recipe of the 1.1 window faces uses one layer (the face tables):
  on a stepped rim (a window cut across the mesh lines) a refined face is
  exact only for a constant field, as measured for the internal-face rule
  without its second layer. The ring of this example follows the mesh.
- Pass thresholds (relative RMS of the velocity, rotating against
  co-rotating; worst over the run / at the last time): same resolution 1 % /
  0.2 %; one refinement 1 % / 0.3 %; one coarsening 3 % / 0.6 %. Measured
  (2026-11-23): same resolution 1e-6 (variant C) and
  0.3 % / 0.02 % (internal face); one refinement 1e-6 (variant C) and 0.4 % /
  0.08 % (internal face; 0.3 % / 0.05 % with the hub wall in the window,
  `RIN=0.015`); one coarsening (`NZ=4`) 1e-6 (variant C) and 1.5 % / 0.2 %
  (internal face).
- Until 2026-11-23 the two replays differed by 2.2 % (same mesh), 4.5 % (refined,
  variant C) and 8.8 % or without bound (refined, internal face): the
  rotating replay corrected its flux after every mesh motion (`correctPhi`),
  which the co-rotating twin does not do and which on a window can only be
  done with the window faces held. A rigidly moving mode-3 window now skips
  it by default (`PIMPLE replayCorrectPhi false`); `replayCorrectPhi true`
  brings the old behaviour back.
- Against the source (same resolution only; `compareSource.py`, needs numpy):
  the rotating replay, relative RMS of the velocity over the window cells,
  worst over the run; limits 6 % (internal face) and 9 % (variant C).
  Measured (24 steps): internal face 3.3 %, flat (4.8 % after 54
  steps); variant C 6.8 % and growing (14.5 % after 54 steps); see the
  note at the top of this file for the cause. With `SRCFLUX=1` the limit is
  5 % (measured 3.2 % from rest, at the first step; 0.8 % on a developed
  source). The limits guard against regressions; they are not a statement of
  accuracy.
- The time coupling of the flux on the window faces (`PIMPLE
  replayRimDdtCorr`) is by default on only with the internal-face rule; with
  variant C and the 1.1 faces (prescribed face velocity) it is off: with it
  variant C stood at 11.5 % from the source instead of 6.8 %.
