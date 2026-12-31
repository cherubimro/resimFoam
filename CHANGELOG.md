# Changelog

## 1.2 (2026-12-31)

resimFoam 1.2 is the CPU code: the published 1.1 plus what the development
lines added since (rotating and co-rotating windows, the internal-face mode 3,
window refinement and coarsening, three store codecs) and the repairs found on
the way. Everything that changes numbers against 1.1 has a key back, except where 1.1
stopped or gave a broken result (the entries marked "No key back").

Rule of the defaults (decision of 2026-11-22): every known defect of 1.1
is repaired by default, on every window, fixed ones included; the 1.1
behaviour stays only under `resimLegacy true` / `resimInit -legacy` and the
individual keys of the table below. The replay's ddtCorr is a setting, not a
repair, and keeps its own rule.

### Reproducing 1.1

One switch per case, `system/controlDict`, top level:

    resimLegacy     true;

- in the **source** case: the extraction writes the 1.1 store (scalar normal
  gradients along the source face normal, no neighbour tables);
- `resimInit -legacy`: the 1.1 window entries (`-mode3BC`: placeholder patch
  values, the 1.1 outflow rule), the 1.1 behaviour of `resimInit` itself, and
  `resimLegacy true` in the window's `controlDict`;
- in the **window** case: the window conditions and `pimpleFoamPrecise` behave
  as 1.1 (see the table).

Measured before the merge (2026-11-20, the article's window, 100 steps, 8
processes): the development tree with the end tolerance at zero and the
replay's ddtCorr off gave the 1.1 files bit for bit (80 of 80 velocity files,
80 of 80 pressure files, 2 100 solver records). Repeated with the switch on
the merged tree (commit `d164408`) and on the commits
`aaad707` (2026-11-25) and `9e6e22d` (2026-11-26): again 80 of 80 velocity, pressure, flux and
turbulent-viscosity files identical and all 2 100 solver records
identical.

### Mode 3: three rules on the window faces

| rule | how to get it | needs |
|---|---|---|
| **variant C** (default) | `resimInit -mode3BC -lInf <L>`; in the entry of U: `outflowMemory false` | the 1.1 store (U, p, gradU, gradp) |
| 1.1 | `resimInit -mode3BC -lInf <L> -legacy` (or `-mode3LegacyBC`); `outflowMemory true` | the same |
| internal face | `resimInit -mode3BC -mode3InternalFaceBC`; `type resimInternalFace`; replay with `pimpleFoamPrecise` | the neighbour tables (`extractNeighbours`, default of the 1.2 extractor) |

- **Variant C**: an outflow face of the velocity is made from the window cell
  and the stored normal gradient, without the memory of the face's own old
  values (the 1.1 advective rule took about 90 % of an outflow face from its
  past). On the rotor window of a turbine the 1.1 rule lets the pressure next
  to the window faces drift (16.9 % after 0.1 s; variant C 3.6–3.7 %, the
  internal face 3.0 %); on the article's window variant C leaves the published
  quantity within the realization spread and removes the pressure-fluctuation
  defect at the outlet plane (5.05 x → 1.24 x the source's). Scalars
  (k, omega) keep the 1.1 treatment by default.
- **Recommended rule on rotating and co-rotating windows at the source's
  resolution: the internal face** (decision of 2026-11-26, after the
  1000-step run of `francis99BEP`: runner channel 0.6 % pressure next to the
  faces against 1.5 % with variant C, cone 4.2 % against up to 190 %).
  Variant C stays the default of `resimInit -mode3BC`.
- **Recommended store with variant C: `6/3/static/static`.** With `6/3/1/1`
  (1-bit gradients per frame) variant C is worse than 1.1 on two quantities
  next to the outlet; see `tools/README.md`.
- **Internal face** (`resimInternalFace` for U, p, k, omega): the window face
  acts as the source's internal face towards the stored value of the source
  cell outside it; the outflow face value follows the source's convection
  scheme (read from `fvSchemes`; schemes that take the gradients of both
  cells, e.g. `filteredLinear2`, need the neighbour-gradient table the
  extractor writes for them). Keys: `convectionOrder`, `spatialRecipe`,
  `snGradForm stored|mixed`, `PIMPLE rimOutflowCorrection exact|scheme|full`.

### Keys of the changes that alter numbers

| change | 1.2 default | 1.1 behaviour |
|---|---|---|
| outflow rule of the velocity (variant C) | `outflowMemory false` | `outflowMemory true`; `resimLegacy` |
| start values on the window faces (`resimInit -mode3BC`) | the store's first frame | `-mode3LegacyBC` / `-legacy` |
| scalar normal gradients (gradp ...) at extraction | along the window's outward normal | `normalGradientOrientation source`; `resimLegacy` (source case) |
| tolerance of the table search inside the table (resimValue, resimTable, resimInletOutlet) | half a replay step | `resimEndTol 0` (controlDict); `resimLegacy`; past the ends of the table half a step in every mode (2026-12-08) |
| restart guard of resimValue (Euler on the first step after a restart) | compares time indices | `resimLegacy` (the 1.1 test never fired) |
| replay ddtCorr (`pimpleFoamPrecise`) | on for an internal-face window and for the 1.1 faces on a moving (rotating / co-rotating) window; off for the 1.1 faces on a fixed window | `PIMPLE replayDdtCorr false`; `resimLegacy` |
| mode 2, flux of the band cells' faces | `PIMPLE bandFlux full` on every window, fixed and moving (the pressure part restored on every face of a band cell) | `bandFlux legacy` (the 1.1 flux, made the same on both sides of a processor face); `resimLegacy` (keeps the 1.1 processor-face mismatch); `bandFlux interface` is the milder repair |
| a stored gradp along the source face normal (a 1.1 store, or `normalGradientOrientation source`) at replay | turned to the window's outward normal when the store has `oldInternalFaces/gradpSign` (`resimPressure gradpOutward auto`) | `gradpOutward false`; `resimLegacy` |
| search radius of the coarsening recipe (`spatialInterpolation2D`) | squared, as the octree expects | `resimLegacy` |
| `resimInit -coarsenLevel`: cells grouped by position; 17 digits | yes | `-legacy` |
| `resimInit`: the source's start directory matched numerically (defect 11) | yes | `-legacy` |
| `resimInit -ghostCells`: the window's walls keep the source's wall treatment (defect 10), for every source | yes | `-legacy` |
| neighbour tables in the store | written | `extractNeighbours false`; `resimLegacy` (source case) |
| `resimInit`, no source snapshot at the usable start of a fixed window: the start moves to the first store frame that has one (development line, 2026-09-26) | yes | `-legacy`: the start stays and the initial fields are missing, as 1.1, with a warning that names the frame 1.2 would take (repaired 2026-12-01; before, `-legacy` moved the start too) |

### The window's edge: cut surfaces and boundaries of the source

The edge of a window is made of **cut surfaces** (faces that were interior
faces of the source; the store holds their data) and of **boundaries of the
source** that lie on the window's edge (kept as patches of the window; nothing
is stored for them). A window may have one cut plane, two, ... or six: the box
inside the flow is the case with six. It is given by its cut planes
(`planes ( ((point) (outward normal)) ... );`, one to six or more), as a `box`
(a side of the box that lies outside the source is no cut), a `cylinder`, a
`cellZone`, or a list of cells (`zoneFile`).

What happens to a boundary of the source that the window keeps — the correct
statement for 1.2:

> The patch and its condition are taken over only when the condition needs
> nothing from the part of the source that the window does not contain.
> `resimInit` checks this for every kept patch and every field, copies the
> non-uniform values of the condition face by face from the source at the
> window's start time, and refuses the window otherwise; a refused patch can
> be stored and replayed as a cut boundary instead.

| class of the condition | examples | 1.2 |
|---|---|---|
| local, no memory | `fixedValue`, `zeroGradient`, `noSlip`, `slip`, `symmetry`, `inletOutlet`, `totalPressure`, wall functions | kept |
| coupled | `cyclic`, `cyclicAMI`, `cyclicACMI` | kept with both halves in the window (an AMI pair: both patches whole). A conforming cyclic cut on one side: the paired faces stay cyclic, the faces that lost their pair are stored and replayed as a cut boundary (the patch `cutCoupledFaces`) |
| over the whole patch | `flowRateInletVelocity`, `fixedMean`, `fanPressure` | kept only when the window holds the whole patch |
| mapped / non-local / external files | `mapped*`, `timeVaryingMapped*`, `mappedFlowRate`, synthetic inflow generators | refused |
| with memory | `advective`, `waveTransmissive`, `turbulentInlet` | kept only with the state taken from the source at the start time |
| unknown, coded | | refused; `resimInit -allowPatchTypes "(<type>)"` declares a type local |

- A refusal names the patch, the field and the type and the two ways out: a
  larger window, or the patch as a **cut boundary**: `cutPatches (<patch>);`
  in `resimExtract` stores the source's values and normal gradients on the
  patch per frame, `resimInit -cutPatches "(<patch>)" -lInf <L>` puts the
  conditions of the cut surface on it (U `resimValue`, p `resimPressure`,
  other stored fields as tables).
- **A cyclic patch cut on one side** needs no option: `resimExtract` stores
  the faces whose cell is in the window and whose pair is not (the group
  `cutCoupledFaces`: the face value the source used, formed with the
  transformed pair cell, and its normal gradient); `resimInit` turns them
  into the patch `cutCoupledFaces` (they are the last faces of the cut
  surface) with the conditions of a cut boundary, and checks their positions
  against the store. `-lInf` is needed. `storeCutCoupledFaces false` in
  `resimExtract` stops the extraction instead. Both halves of a pair are
  treated the same way, each with its own faces.
- No patch name is special any more: 1.1 skipped a patch named `outlet`.
- `resimInit -rebuildMesh` builds the window mesh from the source also when
  the store holds one, so that the face map of the kept patches exists.
  Without the map a value list that is only a start value is zeroed and
  reported; any other is a refusal. On a **refined or coarsened** window the
  lists are carried to the new faces by the window's surface recipe (a local
  linear fit on a finer patch, the mean of the fine faces on a coarser one;
  scalars keep the bounds of their source values).
- `resimInit -legacy` copies the conditions as text, as 1.1, and prints as
  warnings what 1.2 would refuse.
- Test case: `tutorials/squareCylinderFace/testcases/plane-windows`
  (`PLANES=1`, `PLANES=2`).

Limits of these safeguards: the classification is by the name of the
condition type (a list in `resimPatchGuard.H`); a patch replayed from stored
tables gets the face conditions of mode 3 in every mode, and is not wired to
the internal-face rule or to the codecs; in modes 1 and 2 the band does not
grow through a cyclic patch (the faces without a pair are replayed from
tables instead); the stored faces of a cut cyclic are checked by position
only on a window that does not move; a window given by `zoneFile` needs the
zone in the source mesh for `resimInit`.

Guards added (they stop a run that 1.1 let go wrong in silence; no
effect on a correct case; not active with `resimLegacy`):

| what 1.1 did | 1.2 | back |
|---|---|---|
| a window that cuts a cyclic patch on one side: the unpaired faces became window faces without data | `resimExtract` stores them, `resimInit` replays them from their tables (see above) | `storeCutCoupledFaces false` (the extraction stops) |
| the pressure reference point was the geometric centre of the region (it can fall on a face between two processes, or outside the mesh) | the centre of the window cell nearest to the centroid of the window | `resimLegacy` in the source case |
| window conditions given tables with another number of faces than the patch mapped them in space, whatever the reason | accepted only with `resimWindowResolution` in the window's `controlDict` (`resimInit -refineLevel / -coarsenLevel` writes it); otherwise the run stops | add the entry by hand |
| `resimInit` replaced non-uniform value lists on the patches kept from the source by zeros, without a word | the values are copied face by face; where that is not possible, start values are zeroed with a note and anything else is refused (see above) | `-legacy` (zeros, with a warning) |

What the face tables of mode 3 hold, and the pressure weight (documented on
2026-11-22; the code is unchanged):

- the stored face value of U and p is the **linear interpolant of the two
  source cells** beside the face, whatever convection scheme the source used.
  For a centred source scheme it is the value the source itself used on the
  face; for a limited or upwind-biased scheme it is not (measured on the
  article's window with `limitedLinear 0.95`: the limiter acts on 28–37 % of
  the window faces; there the scheme's value differs from the stored one by
  3–4 % of the free-stream velocity, 0.1–0.3 % in the flux). The rule that
  uses the source's own scheme on the window faces is the internal face;
- the stored normal gradient of U is the two-point difference of the two
  cells; of p, the cell gradients interpolated to the face and projected on
  the window's outward normal;
- the weight of `resimPressure` (`blendingMode fluxMagnitude`), exactly as in
  the code: `w = w_D + (1 − w_N − w_D)·tanh(|φ̂|/Δ_w)`, `φ̂ = φ / max|φ|`, φ
  the flux through the face along the window's outward normal, the maximum
  over the whole patch; `w` is the weight of the table value (0.8 on a face
  without flow, 0.2 on a face with strong flow, with the defaults 0.8 / 0.8 /
  0.1);
- `resimExtract` writes every time step (in `execute()`): `writeInterval` of
  the function object does not thin the store.

Removed / corrected in the tutorials (hygiene): the internal working note
`tutorials/swirlBandAMI/doc-campaign-notes.md` is gone; the README, `Allrun`
and the commented extraction block of `tutorials/squareCylinderFace/case` no
longer speak of another subgrid model, of the old library name and of a
script that does not exist.

Notes on the defaults:

- **`bandFlux full` on a fixed window is new as a default and not validated
  there.** What was measured before the decision, on the article's window:
  `full` with a coded mode-2 store gave −2.35 % ± 0.35 % of the peak u'v', and
  with the dense store it was intermittently unstable; `interface` is the
  milder repair. The test list has a run of mode 2 on that window, the
  repaired flux against 1.1, to see how much the numbers move.
- `gradpOutward` is `auto` and not simply on: a store of 1.1 has no sign file,
  and the only rule without it (an axis-aligned box in a mesh whose face
  normals point along +x, +y, +z) is not right on every mesh. `gradpOutward
  true` applies that rule on request. The 1.2 extractor writes the sign file.
- `controlDict resimTimeSnap` (after a write the run continues from the
  written decimal time, as a restart does): **on by default for the replays
  of modes 2 and 3** (with it a restarted replay equals the continuous one
  byte for byte: article window, variant C, restart at step 50 of 100); off
  in mode 1 (a source and its window that write at different intervals must
  keep the same time values) and under `resimLegacy`.
- `resimInit` stops with a clear message when the source state at the
  window's start time is missing (a parallel source not reconstructed at that
  time); `-legacy` only warns, as 1.1.
- `resimExtract`: the cell of the pressure reference point is chosen by a
  rule that does not depend on the number of processes (of the cells nearest
  to the window's centroid, the smallest x, then y, then z). Before, a
  symmetric window could get another cell with 8 than with 16 processes; the
  stored pressure then differed by a constant, with no effect on a replay.
- Found by the 12 s square-cylinder campaign on the cluster (2026-12-08) and
  repaired: a replay with the table conditions of the 1.1 faces (`resimValue`,
  `resimPressure`; variant C and the 1.1 rule) to the store's last frame
  stopped on its final step: the accumulated time (34.04010000001626 after
  15 000 steps of 8e-4 from 22.0401) lies a few ulp past the frame 34.0401;
  `resimPressure` admitted only `SMALL` there, `resimValue` nothing under
  `resimLegacy`. The internal-face rule ended (half a replay step at the ends
  since 2026-11-22). Now `resimValue`, `resimTable`, `resimInletOutlet` and
  `resimPressure` admit half a replay step past either end of the table in
  every mode and read the end frame exactly (`resimPressure` clamps its time to
  the table; its one-frame end bracket, which gave the cubic spline a zero
  interval, is replaced by the end interval). Inside the table nothing
  changes: the mode-3 testcase (coarse, rules c and legacy) gives the same U,
  p, nut and phi bit for bit, and `tests/Alltest -full` passes. The five
  replays of the campaign rerun with the repair (variant C 3, the 1.1 rule 2)
  reached 34.0401 and wrote their means (2026-12-09).
- Found by `resimRimFaceCheck` on OpenFOAM 2606 (2026-12-09) and repaired: the
  internal face's outflow value for `cubic`, `limitedCubic` and
  `limitedCubicV` followed the formulas of OpenFOAM v2512, and v2606 rewrote
  them (`cubic.H`, `limitedCubic.H`, `limitedCubicV.H`: the cubic face value
  on non-uniform weights, the gradient term along the cell-centre vector).
  The rim now follows the OpenFOAM it is built against (`OPENFOAM >= 2606`);
  the v2512 branch is the old code. The check on the coarse square cylinder
  (5032 rim faces, 41 cases, four stores, one per kind of neighbour-gradient
  table): before, the three schemes differed from the library by 4e-5 to
  5e-4 of the velocity; now every scheme agrees to rounding (at most 9e-15),
  the others unchanged digit for digit, and the eight schemes a store cannot
  serve stop with the message that names the missing table.
  A short form of the check is now a job of `tests/Alltest` (the quick
  level): `tests/validate-rim-face.sh`, nine schemes, three stops, a
  control, and the pressure (`resimRimFaceCheck -faceFields "(p)"`, new:
  the rim's face value and normal gradient against the source's
  `interpolate(p)` and `snGrad(p)`), 3.5 minutes on one core; 20 of 20 on
  c1, the pressure to 8e-16 (value) and 1.3e-14 (normal gradient); with the
  library before the repair it fails on the three cubic schemes.
- Found by the first runs of the options and repaired:
  `resimOuterMap` stopped with a segmentation fault on every case (a
  reference to a patch sub-field returned by value; the same pattern removed
  from the sponge set-up of `pimpleFoamPrecise` and from the position check of
  `resimInit`); a window extracted with `cellZone` + `zoneFile` could not be
  rebuilt by `resimInit` (the zone is not in the source mesh): the extractor
  now writes the path of the list into the store and `resimInit` reads the
  same list (`-zoneFile <file>` overrides the path); the `plane-windows` test
  could fail by a broken pipe in its own check of the kept patches.
- Found and repaired (2026-11-23):
  - **A rotating mode-3 window and its co-rotating twin differed** (2.2 % of
    the velocity on the same mesh, 4.5 % on a refined window with variant C,
    8.8 % with the internal-face rule and growth without bound with the hub
    wall inside). Cause: the flux correction after the mesh motion
    (`correctPhi`: `phi = Sf & Uf` on the moved faces, then a projection),
    which the rotating replay inherited from the source's solver settings. The
    source makes that projection on its whole mesh; a window can only make it
    with its faces held, which is another operation, and the co-rotating twin
    has none. For a rigid motion the relative flux of the previous step needs
    no correction. Now skipped by default on a mode-3 window that moves
    rigidly (no sliding interface inside, cell volumes unchanged in the
    step): `PIMPLE replayCorrectPhi` (default `false` there; `true` under
    `resimLegacy`, in mode 2, with a sliding interface inside the window).
    Measured after the repair, rotating against co-rotating, first step /
    last: same mesh 0.5 % / 0.04 % (variant C), 0.3 % / 0.02 % (internal
    face); refined 1e-6 (variant C), 0.4 % / 0.08 % (internal face), 0.3 % /
    0.05 % with the hub wall; coarsened 2.0 % / 0.4 % and 1.5 % / 0.2 %.
    Against the source the two settings are equally close (same mesh,
    internal face: 3 % of the velocity with and without it).
  - **The time coupling of the flux (ddtCorr) on window faces with a
    prescribed velocity.** On a moving window with variant C or the 1.1
    faces the coupling was applied on the window faces too
    (`replayRimDdtCorr`, default `true`); it belongs to faces whose flux is
    free. Default now: on only when the U rim is the source's internal face.
    Measured on the co-rotating tutorial (same mesh, variant C, 24 steps),
    the rotating replay against its source: 11.5 % of the velocity before,
    6.8 % after; the rotating replay and its co-rotating twin then agree to
    1e-6. `PIMPLE replayRimDdtCorr true` brings the former behaviour back.
    (Fixed windows are not concerned: ddtCorr is off there for these faces.)
    The tutorial now also compares the rotating replay with the source.
  - **The short Courant-number peaks of a mode-2 replay with `bandFlux
    full`** (15 ... 1500 for one to three steps, at the same times in every
    realization). Cause, found with the new diagnostic `PIMPLE courantReport
    <threshold>`: the momentum rows of the band cells are pinned, but their
    diagonal `A` is still assembled from the fluxes of their faces, which are
    not divergence free; in a small band cell beside the outer boundary the
    diagonal crossed zero (`1/A = -0.89` against `5e-4` in the cell beside
    it), and `bandFlux full` forms the pressure part of the band faces with
    this `1/A`. Repair: `1/A` of the band cells is kept within `(0, deltaT]`
    (`PIMPLE bandRAUBound`, default `true` with `bandFlux interface` / `full`;
    not applied with `bandFlux legacy` or under `resimLegacy`).
  - **A window that holds a whole moving zone** (for instance a slab between
    two planes in the stationary parts, the rotor and both sides of its
    sliding interface inside) was refused by `resimExtract` ("only partly
    inside the moving zone"). It is accepted now when every cell of the zone
    is in the window and no cut face touches a cell of the zone; the window is
    then a fixed window whose inside moves. `resimInit -rebuildMesh
    -startTimePoints` keeps the interface patches, copies the source's
    `dynamicMeshDict` and writes the zone and the start-time / zero-time
    points. A cut through a moving zone or across its sliding interface stays
    refused, with the three alternatives in the message. Not for refined or
    coarsened windows yet (refused by `resimInit`).
- Kept off by default, with the reason: variant C for scalars
  (never run for k / omega; only the velocity's outflow memory is a proven
  defect).
- Two 1.1 behaviours of the mode-2 band: the band velocity is not pinned
  again after the pressure correction — now an option, `PIMPLE bandRepinU
  true` (off by default: on the square-cylinder window W1, one 12-second
  replay, it gave the same stresses as without it to the last digit printed);
  the band pressure is pinned hard also with a dense store — kept as the
  default; a soft pin is an option, `PIMPLE bandSoftPressure <lambda>` (the
  band rows stay in the pressure equation with a penalty, following the
  sponge weight; off under `resimLegacy`). Measured once on W1 (12 seconds,
  one replay): it does not bring the stresses closer to the source, so it
  stays off.

Without a key (no numerical change, or only where 1.1 failed): the global
decision of `adjustGhostFlux` (no hang on a rank without band cells); a
resumed recording keeps the first run's subset mesh; binary fields and patch
value lists at `-coarsenLevel`; `dynamicMeshDict` copied only to a window that
moves; typed stubs for vector patch values copied from the source; the
recursion of the rigid-rotor geometry on a mesh read with moved points.

### New

- **Rotating windows** (the window mesh moves with the source's zone):
  `relativeFlux` / `relativeFluxStateAware` of `resimValue` (written by
  `resimInit` for a window that moves), the ddtCorr coupling on the window
  faces, `resimInit` prepares a rigidly rotating window (start-time points,
  time-zero points, the motion's cellZone); `resimExtract` detects the
  rotation also in multi-motion sources, and a fixed window of a rotating
  source stays a fixed window (no frame block).
- **Co-rotating windows** (`corotFrame`, `corotWallVelocity`,
  `corotCellLimited`; `constant/corotFrameProperties`): the absolute velocity
  in the basis that rotates with the rotor, on a fixed mesh; a frame with
  omega = 0 is exactly the fixed replay. `resimValue relativeFlux` now also
  works there.
- **`resimCorotCase`**: the co-rotating case of a rotating window,
  prepared with resimFoam alone — `resimCorotCase -from <rotating window
  case> -to <new case>`: the static mesh at the start position, the store's
  vector and tensor tables turned into the start-time basis (hard links for
  the rest), `corotWallVelocity` walls, `grad(U) corotCellLimited`,
  `corotFrameProperties` with the motion's omega verbatim. `-zero`: the
  omega = 0 control. `-toAbsolute`: the velocity of a finished co-rotating
  replay back in the fixed basis (field `Uabs`). The entrainment flux of the
  frame is written with the state (`corotMeshPhi`), so a restart continues
  its history.
- **Refinement and coarsening with the 1.1 window faces and variant C on
  rotating and co-rotating windows**: `resimValue`, `resimPressure`
  and the `resim` tables take the store through the surface recipe, with the
  store's points turned to the window position (`spatialRecipe auto | box |
  surface`, default `auto`: surface when the window rotates or co-rotates,
  the 1.1 class on a fixed window; `spatialRecipeLimiter`). The same path
  makes these conditions work on a rotating or co-rotating window that is
  decomposed. The internal-face conditions turn the store's points on a
  co-rotating window too.
- **Refinement and coarsening** of a window (`resimInit -refineLevel /
  -coarsenLevel`, `-coarsenGroup`): the internal-face conditions take the
  store through a spatial recipe (`spatialRecipe surface | surfaceFaces | box |
  auto`), also for rims that are not boxes, for rotating windows (the store
  records the time of its points) and in parallel.
- **Extractor**: neighbour tables `nbr<field>`, `nbrDistance`, `nbrPoints`,
  neighbour-gradient tables, `pointsTime`; windows given as `cellZone`.
  Added later: `zoneFile` (the window as a list of cell labels, with `cellZone
  <name>`), `gradpSign` (once), and three optional tables, off by default:
  `frameAngles true` (`frameRotating`, `frameAngles`: the rotating motion and
  the angle of every frame, for any omega), `extractRimFlux true` (the
  source's face flux on the window faces), `extractOuterFlux true` (the flux
  on the outer faces of the ghost band).
- **Options ported from the development line, all off
  by default**: `resimPressure fluxTarget source` (the target of
  the flux-consistent inflow faces is the stored source flux), `fluxAllFaces`
  (that flux on every face, one reference face), `levelPin` (no reference
  face, the level from the pressure table); the source's flux on the outer
  faces of a mode-2 band (`resimOuterMap` writes the map, `pimpleFoamPrecise`
  imposes the flux when the map exists; now also on several processes);
  `rigidGeometryCoeffs { cacheMovedFaces true; verifyInterval 100; }` of
  `libresimRigidRotor`.
- **Codecs**: `resimCodec3p`, `resimCodec2a`, `resimCodec3n` (see
  `tools/README.md`); they take the time step from the store.
- **Examples, one feature each** (`tutorials/examples`, index in
  `tutorials/README.md`): mode 3 variant C, the internal face, the 1.1 rule;
  mode 2; mode 1 strict 0; a refined and a coarsened window; a plane-bounded
  window; a rotating and a co-rotating window (the 2D mixer); the store
  codecs; an encrypted store; the warm start and the outer flux. Each
  `Allrun` writes out its settings and ends with PASS or FAIL; the square
  cylinder at the coarse size, minutes each. The tests moved to `tests/`
  (the validators and the test cases `corotWindowRefined`,
  `multiMotionWindow`); `swirlBandAMI` and `francis99BEP` stay as case
  studies. All twelve run (2026-11-30): 12 of 12 pass,
  4 to 5 minutes each in parallel; the moved tests pass too.
- Repair (2026-11-30): `resimInit -coarsenLevel`
  on a box window whose cells are not of one size (the square cylinder's
  window) guessed a 34 x 20 x 34 lattice from the ratios of its sides
  (72 % off), left coarse cells without a fine cell and stopped with a
  floating-point exception (0 / 0). Such a window is now coarsened by
  groups of eight cells, like a window of any shape; a lattice cell
  without a fine cell stops with a message. `-legacy` keeps the 1.1 path.
- The codecs (`resimCodec3p`, `3n`, `2a`) report the errors of the codec
  core (a damaged sidecar, an ASCII table, a frame of another size) as an
  OpenFOAM error with exit code 1; they ended with an abort and a core dump.
  Checked on 2026-12-01 (3p and 3n on an ASCII table: FOAM FATAL
  ERROR with the reason, exit 1, no core).
- `resimQuantize` and `resimStatic` refuse a store frame whose FoamFile
  header declares `format ascii` (decision of 2026-11-30): its text was
  read as raw doubles and the table rewritten as garbage, in silence, as the
  Python reference tools did. Binary frames and raw headerless bodies are read
  as before. Compiled and checked on 2026-12-01 (`Test-storeTables`:
  a small and a realistic ASCII frame refused, a raw body read; the unit
  tests 111 of 111).
- **Unit tests** (`tests/unit`, run on 2026-11-30 and 2026-12-01:
  111 of 111 pass): `spatialInterpolation2D` (exact on the same faces, linear fields on
  finer and coarser faces, no mixing between box faces), the nine copies of
  the time interpolation between frames (eight are the same formula, equal to
  the bit), `resimGroupCoarsen` (volume and integrals conserved, linear fields
  exact at the coarse centroids, a uniform and a graded block, two levels),
  `corotFrame` (theta(t) the exact integral of omega, orthonormal rotations,
  the entrainment flux closes every cell), `resimStoreTables.H` (the frame
  reader / writer, `numpyPairwiseSum` equal to the bit to numpy, the block
  quantizer, the file guards) and `resimCompare` (the readers, the strict-0
  statistics). `tests/unit/Allrun` builds and runs them; they need only
  `libresimFoam`.
- **Tests of the codecs** (2026-11-30): unit tests
  of the codec core (`applications/resimCodec/test/unitCodecCore.C`, plain
  C++, 52 checks: byte buffers, rANS, block float, sign and residual coding,
  Catmull-Rom prediction, frame I/O, the store's time step, damaged inputs)
  and `tests/validate-codecs.sh` (37 checks of the three codecs on the
  stores of the square-cylinder testcases: deterministic coding, error
  bounds, the net flux of 3p exact with the correction (6e-17) and off
  without it, the null control of 3n exact, 16 bits close to lossless, the
  decoded store replayed). All pass. Repair found by the unit tests: a
  coded stream with fewer values than asked was read past its end before
  the size check (`getCoded`); it is now refused.
- **System tests of four parts no testcase used** (2026-11-30): `tests/validate-window-tools.sh` (13 checks, all pass, on the
  square-cylinder testcases). `resimWindowPhi`: all 117 260 faces of the
  mode-2 window found in the source, no orientation disagreement, the mapped
  flux has the source's continuity on the same cells (8.2e-17), the window
  replays from it. `resimOuterMap` (the mode-2 store extracted with
  `extractOuterFlux true`): 4064 of 4064 outer faces mapped by position, no
  store face twice; with the map the replay's flux on those faces is the
  store's outer flux exactly. `resimInletOutlet` (`resimInit
  -inletOutletBC`) and `resimUpwindValue` (nut in the source's neighbour
  cell, from the internal-face store): after the replay every inflow face
  carries the store's value and every outflow face its cell's value, face
  by face (5032 faces each).
- **System tests of the opt-in libraries** (2026-11-30): `tests/validate-rigid-rotor.sh` (14 checks, all pass) on the 2D
  rotor / guide-vane mixer of `multiMotionWindow`, each variant against the
  same case with the stock classes, 20 steps: `meshWaveFast` 0 cells
  different from `meshWave` at every update, serial and on 4 ranks (24 of
  66 AMI exchanges done), two stock waves agree (`verifyStock`), U, p and
  the points equal to the bit; `movingWallVelocityFast` equal to the bit
  with Euler and backward; `multiMotionRigidRotorFvMesh` (frozen guide-vane
  entry, rigid rotor geometry with `cacheMovedFaces`): the points equal to
  the bit, the geometry within 5e-15 of a full recomputation, the frozen
  entry would not move, U and p within 6e-14 of the stock run.
- **One command for every test** (2026-12-01, 8 cores): `tests/Alltest` (the quick level) and `tests/Alltest -full` (with
  the four square-cylinder testcases and the validators of the recipes, the
  codecs and the window tools); 13 of 13 jobs pass in 5 minutes. New
  `tests/validate-mode1-options.sh` (26 checks, all pass): `PIMPLE
  directFactorReuse false` and `directSolverCensus true` leave the mode-1
  replay the same to the bit (270 factorizations without reuse = 180 + 90
  reused with it), and the `resimCompare` options never run before (explicit
  `-time`, the default fields, `-chain -zones`, an ASCII source, a change of
  1e-13 found, nine refusals with exit 2).
- **The container recipe** (`container/resimFoam.def`, 2026-12-01):
  its sections run natively on `ubuntu:24.04` (Apptainer has no user namespace there): `%post` builds OpenFOAM 2606 (apt, `2606.0~rc2-1`), PETSc
  3.25.3 and resimFoam 1.2 in 13 minutes; `%test` passes; `tests/Alltest
  -full` under `%environment` / `%runscript`, as a user other than the
  builder, passes 13 of 13 jobs. OpenFOAM 2606 had already run 1.2 on
  earlier runs (from dl.openfoam.com); the others ran v2512. The tests now find the
  libraries in `FOAM_LIBBIN` too, where the image relocates them. The `.sif`
  itself was not built.
- **The reproduction of 1.1 checked again** (2026-12-01, 16 cores, commit `94495dd`, OpenFOAM v2512): v1.1 against v1.2 with
  `resimLegacy true` on the same case, and against v1.2 on the window made
  by `resimInit -legacy`: identical, 80 of 80 files of U, p, phi and nut
  and all 2 100 solver records, both times; the codecs `resimQuantize` and
  `resimStatic`: 1 224 files, 0 different. New check of the start of a
  window when the source has no snapshot at the usable start but one at a
  later store frame: v1.1 and v1.2 `-legacy` keep the usable start (the
  windows differ only by the `resimLegacy` line of `controlDict`), v1.2
  without `-legacy` moves the start to that frame. `tests/Alltest -full`
  on the same build: 13 of 13 after the repair below.
- Repair found by that run: the codec unit tests read a
  destroyed string in 1 run of 20 (a `ByteReader` made from a temporary
  keeps a dangling reference; the decoder then took a size from freed
  memory and the test was killed for memory). `ByteReader` now refuses a
  temporary at compile time; the codecs themselves always pass a named
  string and were not affected. The decoder also refuses a frequency table
  with more than 65 536 symbols or a frequency that would wrap the 32-bit
  sum (a damaged file could otherwise write outside the table). Checked: the
  unit tests 200 times in a row (52 checks, all pass), a temporary does not
  compile, the codecs rebuilt, `tests/validate-codecs.sh` 37 of 37.
- **A 1.2 store read by 1.1** (2026-12-01, 8 cores,
  commit `a0506fd`, OpenFOAM v2512): the coarse square-cylinder testcases,
  each source run once by v1.1 and once by v1.2 (`SQC_DIVU="Gauss linear"`,
  the source scheme of the 1.1 tutorial: the two sources are then the same
  run, byte for byte), and v1.1 replaying from the 1.2 store with its own
  testcase script. v1.1 reads every 1.2 store tried (mode 2, mode 2 with
  `extractOuterFlux`, mode 3 for rule c and for the internal face) and
  passes its testcase gates; the 1.2 tables it does not know (the
  neighbour tables, `pointsTime`, `gradpSign`, the outer-face flux) are
  ignored. Mode 2: the replay is the same as from the 1.1 store, byte for
  byte. Mode 3: it is not, because 1.2 stores gradp along the window's
  outward normal (half of the rim faces change sign; the store says so with
  `normalGradientOrientation outward` and `gradpSign`), and 1.1 knows
  neither key, so its `resimPressure` takes those faces with the other sign.
  A store for 1.1 is extracted with `resimLegacy true`: that store
  differs from the 1.1 one only in `extractionMetadata` and an extra
  `pointsTime`, and v1.1 replays from it byte for byte as from its own.
  The `pRefPoint` of the 1.2 metadata (the centre of the window cell
  nearest to the window's centroid; 1.1 wrote the geometric centre of the
  region) reaches the window's `fvSolution` but left these replays
  unchanged.
- **Libraries (opt-in)**: `libresimRigidRotor` (cheaper `mesh.update()` of
  rotor / stator sources), `libresimFastBC` (`movingWallVelocityFast`).
- **Utilities**: `resimWindowPhi`, `resimCoarsenMesh`, `resimRimFaceCheck`,
  `resimRecipeTest`, `resimCorotCase`, `resimOuterMap`, `resimRotorFrame`
  (a store recorded in the fixed frame turned into the co-rotating frame,
  from the store's `frame` block; see Known limits).
- Options and keys not named elsewhere in this list: `resimInit
  -mode3AdvectiveBC`, `-startTimePoints`, `-noStartTimePoints`,
  `-coarsenMinCos`, `-rotatingFrameBCs` (the relative rotating-frame path of
  `pimpleFoamPrecise`, `constant/rotatingFrameProperties`,
  `createRotatingFrame.H`); `resimPressure blendFlux relative|absolute`,
  `gradientMode auto|compact|table`; `resimInternalFace` for scalars
  `limiter auto|on|off`; `resimExtract extractGradSign`,
  `extractNeighbourGradients`, `extractNeighbourPoints`; `PIMPLE
  replayStartNut` defaults to `auto` (`IC` under `resimLegacy`). In parallel
  the 1.1 faces always take the mapping path, except under `resimLegacy`.
- `pimpleFoamPrecise`: `PIMPLE replayStartNut`, `replayDdtCorrSteps`,
  `replayRimDdtCorr`, `ddtCorrForm`, `fullFlux` (= `bandFlux full`);
  `controlDict resimTimeSnap` (on by default in modes 2 and 3).
- Test case `multiMotionWindow` (extraction on a multi-motion source);
  tutorial `squareCylinderFace` with the article's convection scheme
  (`Gauss limitedLinear 0.95`; `SQC_DIVU="Gauss linear"` restores the 1.1
  tutorial) and `M3RULE=c|legacy|internal` in `mode3-shell`;
  test case `corotWindowRefined` (a co-rotating window, refined once, on the small 2D
  mixer): a SMOKE TEST of the rotating-window tools with pass thresholds, not
  the rotor tutorial -- that is `francis99BEP`. On it variant C drifts from
  the source (6.8 % after 24 steps, 14.5 % after 54; internal face 3.0 % and
  4.8 %): the flux through the window faces drifts away from the source's. With the source's flux on every face (`SRCFLUX=1`:
  `extractRimFlux`, `fluxTarget source`, `fluxAllFaces`) variant C stays at
  2-2.6 %; a source recorded after 2.2 turns instead of from rest (`TSTART`)
  halves the numbers. No default was changed for it.
- `francis99BEP` run once as a short probe (2026-11-24: 250 recorded source
  steps on a 16-million-cell source, both windows, CPU only; steps, times
  and numbers in its `README.md`). On it the source's flux on every face
  (`fluxTarget source`, `fluxAllFaces`) diverged on all three windows: the
  fluxes were the source's, the pressure next to the faces was wrong from
  the first step.
- Repair (changes numbers of `fluxAllFaces`): the pressure
  gradient of the flux faces was derived from the flux, (phiHbyA_b -
  target)/(rAU |Sf|), with a phiHbyA_b that holds only the face velocity;
  on a face cut through the flow this is the small difference between the
  source's flux and its interpolated velocity, not the pressure gradient of
  the flow, and the face pressure (hence grad p of the cells next to the
  faces) was wrong. Now the gradient is the store's (the gradp table) and
  `pimpleFoamPrecise` sets phiHbyA_b = target + rAU |Sf| gradp, so that the
  flux is still the source's. New key of `resimPressure`:
  `fluxPressureGradient table` (default with `fluxAllFaces`) | `flux` (the
  old form; also under `resimLegacy`). Runner channel of `francis99BEP`:
  stable over 198 steps, rotating and co-rotating (1.7 % pressure next to
  the faces, flux equal to the source's); the old form diverges also with 5
  outer correctors, with Euler and when started from a settled state.
  `corotWindowRefined SRCFLUX=1`: 3.2 % at the first step from rest, 1.1 %
  after 54 steps; 0.7-0.8 % for 150 steps on a developed source (old form
  2.6 % and 2.2-2.5 %); limit 5 %. Cone window of `francis99BEP`:
  the growth of variant C in the last third of the probe is gone (velocity
  next to the faces 1.5 % against 3.0 %; internal face 1.4 %). User manual
  PDF rebuilt (58 pages).
- `francis99BEP`, 1000 recorded source steps (2026-11-25; numbers
  in its `README.md`). After 988 steps, velocity / pressure next to the
  faces: runner channel, variant C 4.9 / 1.5 %, internal face 4.9 / 0.6 %,
  variant C with the source's flux on every face 4.7 / 2.9 % (rotating =
  co-rotating in all three); cone, variant C 3.8 / 67 % (up to 190 % on
  the way), internal face 1.4 / 4.2 %, with the source's flux 1.4 / 14.7 %
  (7.5 % with the mean removed). The internal face is the most accurate
  rule on both windows and stays flat. Mode 2 on the cone (analysed on
  2026-11-26) holds for about 200 steps, then leaves the source between
  steps 200 and 500 and stays off: velocity 27.6 %, pressure next to the
  band 1775 % at step 990. Cause found on 2026-11-27, and the replay holds
  with ddtCorr in the band replay (2026-11-27 and 2026-11-28; see Known limits).
- Repair (2026-11-30): `resimInit` on a fixed
  window (mode 3) moved the start to the first store frame with a source
  snapshot also when the store itself held the initial fields at the usable
  start (a serial extraction with `initialFields`): the controlDict started
  at the later frame while the fields stayed at the first one, so the
  window started without fields (`swirlBandAMI` mode-3 testcase). It now
  keeps the start when the store holds the fields there, as the
  rotating-frame branch already did. No key back: only the broken case
  changes.
- `tutorials/swirlBandAMI/testcases` (2026-11-30): modes 1, 2 and
  3 pass on the swirl generator (2.7 million cells, kOmegaSSTSAS, from the
  validated case's state at 0.233 s): mode 1 exact at every step; modes 2
  and 3 replay 12 and 7 steps; the rms velocity difference from the source
  in the window is 0.0066 and 0.0071 m/s at the end (the throat velocity is
  3.82 m/s).
- `tutorials/francis99BEP/Allrun`: the whole tutorial in one script, stage
  by stage (fetch, case, develop on request, state, record, windows, replay,
  check), with `bin/compare.py` and six gates. Run end to end once
  (2026-11-29; 100 recorded steps, from the state at 0.305 s, 2 h on 32
  processors): all six gates passed, from step 50 on: runner channel,
  internal face 2.9 / 0.4 %, variant C 2.9 / 1.4 % (co-rotating the same),
  cone, internal face 0.6 / 5.4 %, mode 2 0.7 / 0.7 %.
- `resimCodec3p`: the order check compares the store's face
  centres with the face centroids of the case patch (it used point averages
  and rejected the right order on the runner channel of `francis99BEP`, a
  difference of 8.8e-5 m). On a rotating store with `frameAngles` the
  net-flux correction can use the face normals turned to the angle of every
  frame, but only with `-fluxCorrection`: the default stays off on every
  moving window. Measured with it on (8 node bits, runner channel, 970
  steps): 10.4 % pressure next to the faces against 1.6 % from the uncoded
  knots. Repeated on 2026-11-26 with the correction off (the default):
  the same 10.4 % (velocity 5.15 % against 5.14 %), so the correction is
  not the cause; the loss comes from the coding of the gradient tables.
  Compiled on 2026-11-26.
- Verification of 2026-11-26 (commit `9e6e22d`): the v1.2 tree builds;
  the 1.1 reproduction under
  `resimLegacy` is bit for bit (above); the test cases `corotWindowRefined`,
  `multiMotionWindow` (13 of 13 checks) and `squareCylinderFace` pass; user
  manual PDF rebuilt (58 pages). `multiMotionWindow` takes the library
  under test from `RESIM_LIB` when it is set: on an image that sets it to an
  older build the test fails at the first step, so the script now prints
  the library it uses.
- Repair of 2026-11-24: `resimInit` leaves out of the window's
  `dynamicMeshDict` the motion entries whose cellZone has no cell in the
  window (a rotor-channel window of a source with a guide-vane entry and a
  runner entry stopped with "No matching cellZones"); `-legacy` copies the
  file as before.
- Repairs of 2026-11-23: `resimPressure inflowPressure fluxConsistent` no longer
  makes every window face a flux face (a singular pressure matrix in the first
  step of a refined window: the evaluation keeps the blend; not with
  `resimLegacy`); `resimInit` no longer takes the rim flux table `phi` of
  `extractRimFlux` for a cell field (it stopped with a read error, so
  `fluxTarget source` could not be used with a window made by `resimInit`;
  not with `-legacy`).
- Repair (2026-11-27; compiled and used the same day in the runs
  where `resimInit` made the cone windows from the BEP source that
  writes by time): `resimInit` read the
  source's `writeInterval` as an integer whatever its `writeControl`, and
  stopped on a source that writes by time (`writeControl runTime`,
  `writeInterval 0.02`: the BEP case of `francis99BEP`). It now reads a
  number: steps with `writeControl timeStep` (unchanged), seconds converted
  to steps of the store's `deltaT` with `runTime`, `adjustable` and
  `adjustableRunTime` (0.02 s at 2e-5 s: 1000), and 1 for the other
  controls. No key back: for a source that writes by steps nothing changes,
  and the old code only stopped on the others.
- Mode 2, 2026-11-27: `pimpleFoamPrecise` prints which band fields are held
  by a `ResimBandConstraint` of `system/fvOptions`, says when U and p of
  the band are held only by the overwrite after the pressure correction,
  and warns when a transported turbulence field (`k`, `omega`, `nuTilda`,
  `epsilon`) has no constraint: it then runs free in the band cells although
  the store has it. A message only (none under `resimLegacy`); no number
  changes. The closing text of `resimInit -ghostCells` says the same and
  names the recipe file.
- Mode 2 on the cone of `francis99BEP`, analysed on 2026-11-27 from the
  fields (no new run). The replays of 2026-11-24 to 2026-11-27 ran
  without `system/fvOptions`, so not with the mode-2 recipe of the
  `squareCylinderFace` and `swirlBandAMI` tutorials (one constraint per band
  field, with the sponge). U and p of the band stayed on the store exactly
  (32 417 of 32 417 cells at every written time); k and omega of the band
  did not (k 2 % off after 10 steps, 23 % after 250; 31 % in the band under
  the runner). The replay leaves the source in one place: the three thin
  cell layers (0.9 to 1.1 mm thick, 5.7 mm wide, next to cells of 7.7 mm)
  between the bottom band and the next mesh block, within 6 cm of the axis.
  An odd-even pattern across those layers grows there from the first steps
  by a factor 2.2 to 3 every 40 steps (largest pressure error 0.14, 0.31,
  0.74, 2.1, 6.3, 19 m2/s2 at steps 60 to 260); the flux through the cut
  faces there goes from 0.25 % to 41 % off the source's, against 0.1 to
  0.2 % elsewhere. Outside that region the window is at 1.2 % of velocity
  at step 300 and 1.6 % at step 600. The logs of 2026-11-25 show the same rise
  of the largest Courant number for variant C (no ddtCorr, flux free on
  outflow faces) and none for the internal face (ddtCorr on) nor for
  variant C with the source's flux on every face. Shown by the runs of
  2026-11-27 and 2026-11-28: ddtCorr in the band replay (`PIMPLE
  replayDdtCorrSteps`) removes it; the band constraints alone do not (see
  Known limits).
- **Documentation revised for 1.2** (2026-12-02, after an independent
  check of the documentation against the code): the user manual says that
  most of it is the 1.1 text and that Section 16 holds where they differ;
  its components, installation, region and `resimInit` option tables name
  the 1.2 pieces; the mode-3 chapter points to variant C and the internal
  face; Section 16 has the complete table of changed defaults, which solver
  replays what, how 1.1 reads a 1.2 store and a reference table of the new
  keys with their defaults (PDF 62 pages). `README.md`: what needs
  `pimpleFoamPrecise` (hence PETSc), the 1.2 components, the clone branch,
  python3 with numpy for the tests, the container state. Man pages:
  `pimpleFoamPrecise.1` gains the window replay keys, `resimInit.1` the
  start under `-legacy` and the true default of `-startTimePoints`,
  `resimExtract.1` the missing keys; `man/README.md` lists every page.
  Help and error texts no longer name development stages, unshipped
  scripts or options of other solvers. No change of behaviour. Compiled and checked the same day (8 cores, OpenFOAM v2512; the pages it generated replace the 1.1 copy in `doc/man1`, and the pages of resimStatic and resimQuantize now say that an ASCII table is refused): `Allwmake` without errors,
  the new help texts printed, `doc/make-manpages.sh` generates the pages
  of the codecs too, `tests/Alltest` (quick level) 5 passed, encryption
  skipped (no libsodium in that build).
- **Documentation, second pass** (2026-12-03, after a third independent
  check): the manual says that a rotating window is tested only with
  `pimpleFoamPrecise`, drops a key that `resimUpwindValue` does not have
  and names `RESIM_OPDUMP_STEPS`; `resimExtract.1` says that `writeInterval`
  does not thin the store; `resimInit.1` names both OpenFOAM versions;
  `tools/README.md` describes `cellSetPerProc.py`; `AUTHORS` and this file
  call `multiMotionWindow` and `corotWindowRefined` test cases; the clone
  lines say that the branch name is set at publication; `CITATION.cff`
  names 1.2. Text changes in the code: the note of `resimInit -help` (the
  window shapes of 1.2, the outflow rule of `-mode3BC`), two texts that
  named an unshipped script (now `resimRotorFrame`), the log line of the
  outer flux without its development stage (the two tests that look for
  it follow), the co-rotating frame's log and error text, and header comments (ASCII frames are refused; the window
  shapes). No change of behaviour. Compiled and checked the
  same day (8 cores, OpenFOAM v2512): `Allwmake` without errors (no new
  warning), the new texts in the help and in the binaries and none of the
  old ones (11 of 11 checks), `doc/man1/resimInit.1` regenerated (the other
  13 generated pages unchanged), `tests/Alltest` (quick level) 5 passed,
  encryption skipped, and the example `warmStartOuterFlux` passes with the
  changed log line of the outer flux.
- **The Apptainer image of 1.2** (2026-12-04): built from
  `container/resimFoam.def` on a cluster node (23 minutes, 919 MB,
  OpenFOAM `2606.0~rc2-1`); `apptainer test` passes and `tests/Alltest
  -full` inside the image passes 13 of 13 jobs, the encryption and the 37
  codec checks included. Two fixes came out of it. The test case
  `mode3-shell` took the first store frame with `ls | head -1` under
  `set -o pipefail`; when `head` exits before `ls` has written its whole
  list (107 frames), `ls` dies of SIGPIPE and the script stops after the
  source run without a message. It happened once under the twelve jobs of
  `tests/Alltest`; it now reads the list with `sed -n 1p`. The line is the
  same in 1.1. And `container/README.md` warns that a resimFoam build in the
  host home (`~/OpenFOAM/<user>-v2606`) comes before the image's tools,
  because Apptainer mounts the home: run the image with an empty `--home`.
- **The Spack route of 1.2** (2026-12-05): `spack/spack.yaml` with the
  release Spack 1.2.2 on a cluster node (Debian 13, gcc 14.2), the system
  OpenFOAM 2606 and Open MPI 5.0.7 as externals: PETSc 3.25.3 with
  sequential MUMPS 5.9.1 and pthreads OpenBLAS 0.3.34 built in 14 minutes,
  resimFoam built against it, `tests/Alltest -full` 13 of 13. The package
  repository must be pinned to `v2026.10.1`: the one Spack 1.2.2 fetches by
  default has no PETSc 3.25.3 (`spack/README.md`).
- **The Docker image of 1.2** (2026-12-05): `container/Dockerfile` built
  with rootless Podman on a cluster node (21 minutes, 3.26 GB);
  `tests/Alltest -full` inside it passes 13 of 13. Two defects of the
  `Dockerfile`, both in 1.1, fixed: the `ENTRYPOINT` sourced OpenFOAM's
  `etc/bashrc` with the user's command as its arguments, and the bashrc
  sources every argument that is a file, so `docker run ... ./Allrun` ran
  `Allrun` twice (now once, as the `.def` has done since 2026-08-03); and
  `mpirun` refused to run as root, the image's default user, so every
  parallel run stopped (`OMPI_ALLOW_RUN_AS_ROOT` and its confirmation are
  now set in the image).
- **Strict-0 at production resolution inside the 1.2 `.sif`** (2026-12-06,
  the cluster node): `mode1-strict0` with `TEND=0.001` at dx=0.001 (3.3 M
  cells): exact 0.0 on every U, p and nut value (455,394 / 151,798 /
  151,798), pair and chain gates, 89 minutes, peak 11.2 GB.
- Repair of 2026-12-19: `resimInit -mode3BC` writes
  `allowTimeInterpolation true` and `timeInterpolationScheme cubic` on
  every store table of the window faces, not only on U and p. Before, the
  `resim` entries of nut (and k, omega) had no time interpolation, so a
  replay at a smaller `deltaT` than the store's, or on a rarefied store,
  stopped at its first step ("Time step mismatch ...
  allowTimeInterpolation=false"); the tutorials avoided it by dropping nut
  from strided stores or setting the key with `foamDictionary`. At the
  store's own `deltaT` every step still reads its own frame, so those
  replays do not change. Modes 1 and 2 keep the exact-frame entries (the
  guard of a strict-0 replay); `-legacy` writes the 1.1 entries. No key
  back: only the case that stopped changes. Checked on the coarse
  square-cylinder testcases with the old and the new `resimInit`: every
  testcase passes with both; the mode-1, mode-2 and legacy windows are
  written byte for byte as before, and the mode-3 windows (rule c,
  internal face) differ only in the two lines of the nut tables; at half
  the store's `deltaT` the mode-3 replays (rule c, internal face) now
  reach their end, where they stopped at step 0 (legacy still stops, as
  in 1.1); `tests/Alltest -full`: 13 passed, 0 failed, 1 skipped (the
  encryption, not built).

### Known limits

- Coverage of the code by the shipped tests (measured once with an external setup; the method is not yet part of the repository;
  2026-11-30, gcov/lcov, v1.2 built with `--coverage -O0`; the tests of
  `squareCylinderFace` at the coarse size, the four variants of
  `corotWindowRefined`, `multiMotionWindow`, `tests/validate-recipes.sh`,
  `tests/validate-codecs.sh`, the codec unit tests and
  `tests/validate-window-tools.sh`, `tests/validate-rigid-rotor.sh`, the unit
  tests of `tests/unit`): 51.4 % of the lines, 29.1 % of the branches, 51.2 %
  of the functions (41.1 / 22.5 / 35.4 % before the tests of 2026-11-30; the
  five runs merged, the line numbers of the files changed since moved
  to the present sources). The codecs: core 98.5 % of the lines, 3n 100 %,
  2a 93.6 %, 3p 71.9 % (its rotating-window branch is not reached);
  `resimWindowPhi` 85 %, `resimUpwindValue` 68 %, `resimOuterMap` 59 %,
  `resimInletOutlet` 38 % (its spatial interpolation onto other faces is
  not reached); `libresimRigidRotor` 83-85 %, `movingWallVelocityFast`
  79 %. Not reached by any shipped test: the encryption (not built without
  `FOAM_USE_SODIUM`) and the three test tools (`resimCoarsenMesh`,
  `resimRecipeTest`, `resimRimFaceCheck`).
- Coded stores and the pressure inside the window (the square
  cylinder at the coarse size, 100 steps, against the replay from the plain
  store): the velocity at the probes stays at 8e-5 (3n, `-everyStep`) and
  7.5e-4 (3p, knots every 5 steps) of the plain replay's rms; the pressure
  does not: rms difference 7.4e-3 m2/s2 (3n, largest 0.049) and 0.051
  (3p, largest 0.42), against a probe pressure rms of 1.8e-3 and
  0.5 |U|^2 = 0.14. From the true knots with the same interpolation
  (`-exactKnots`) the difference is 1.1e-5: the coding of the pressure
  tables makes it, not the time interpolation. Same direction as on the
  runner channel of `francis99BEP`. Use the coded stores where the
  velocity is what is read.
- A coarsened window (`-coarsenLevel 1`, the square cylinder, example
  `windowResolution`) keeps the velocity at the probes (means within 0.1 %
  of the source) but its pressure is noisy: fluctuation 0.08 m2/s2 at a
  probe where the source has 9e-5 (the refined window: 3e-3).
- The time interpolation of the pressure condition (`resimPressure`) is a
  Hermite cubic, not the Barry-Goldman form of the other eight copies: the
  same values for evenly spaced frames (the usual store), different ones for
  unevenly spaced frames (up to 0.7 on values of order 1 with gaps varying
  10:1 in the unit test). Not changed: the condition is on the `-legacy`
  path, which reproduces 1.1.
- On a refined window the faces of the outer half-cell ring of a box face lie
  outside the hull of the store's face centres: there the barycentric recipe
  is not exact for a linear field (0.021 in the unit test, about a third of
  the field's change across one store face); inside it is exact.
- The codecs take up to 24 mantissa bits (`-nodeBits`, `-remainder`) or 30
  (`-aBits`, `-pBits`), but the rANS table holds at most 65536 distinct
  values: above 16 bits a large table stops the encode with an exception.

- The surface recipe of the 1.1 faces (variant C included) uses one layer,
  the face tables: on a stepped rim a refined face is exact only for a
  constant field. A fixed window keeps the 1.1 box class unless
  `spatialRecipe surface` is set; `resimInletOutlet` and `resimUpwindValue`
  are not wired to the recipe.
- `resimPressure fluxTarget source` needs a window on the source's faces (a
  face flux cannot be interpolated to a finer or coarser face).
- `resimCorotCase` does not read compressed or encrypted stores.
- `resimRotorFrame` only turns the store: a replay in the co-rotating frame
  from it needs a Coriolis source term (`rotatingFrameForce`, an fvOption of
  a development line) that 1.2 does not ship; such a replay is not tested
  (`multiMotionWindow` checks only that the store is read).
- A mode-3 store written by 1.2 with the default settings is read by 1.1,
  but the replay is not the 1.1 result: 1.1 does not know
  `normalGradientOrientation` and applies gradp as stored, so on half of the
  rim faces it has the opposite sign to the one in 1.1's own store (1.2
  stores it along the window's outward normal, 1.1 along the source face
  normal). A store meant for 1.1 is extracted with `resimLegacy true`
  (mode 3, coarse test case). The coded stores (`resimCodec3p`,
  `resimCodec3n`, `resimCodec2a`) were not tried with 1.1: the coded
  sidecars are a 1.2 format, a decoded store is an ordinary store.
  Encryption is the 1.1 format, unchanged.
- `resimCodec3p` with variant C is not validated (the codec keeps gradU as a
  sign). On the runner channel of `francis99BEP` the decoded 8-bit store
  gave 10.4 % pressure next to the faces after 970 steps, with the
  correction on or off (uncoded knots: 1.6 %).
- Mode 2 on the cone of `francis99BEP` holds only with the time coupling of
  the flux in the band replay (`PIMPLE replayDdtCorrSteps 1000000`): 1.32 %
  velocity and 1.24 % pressure after 600 steps (2026-11-27), 1.48 % and
  1.69 % at step 990 over the whole store (2026-11-28). With the
  default (ddtCorr off in the band replay) it leaves the source after about
  200 steps through an odd-even instability in the thin cell layers next to
  the bottom band at the axis, with or without the band constraints of
  `system/fvOptions` (velocity 25–35 % at step 600), and with any of the
  three forms of the band flux. The default stays off: on the
  square-cylinder window W1 of the article (15 000 steps, three
  realizations each, 2026-11-27) ddtCorr in the band replay moves the
  stresses further from the source, mean |replay - source| over the nine
  measures 2.62 % against 1.62 % without it, beyond two standard errors at 5
  of 9 measures (largest: peak u'u' at x/D 2.02, -4.3 percentage points).
  Set it on windows where the band sits on thin cell layers, as on the cone.
- `resimInit -ghostCells` does not write `system/fvOptions`: the band
  constraints of mode 2 are copied by hand from
  `tutorials/squareCylinderFace/resim/mode2-band/fvOptions-snippet.txt`
  (plus one entry per transported turbulence field). The sponge thickness
  of that file is a length in metres (0.010), set for its two tutorials.
- `resimPressure levelPin`, and `inflowPressure fluxConsistent` on its own
  (without `fluxTarget source` and `fluxAllFaces`), are experimental:
  neither has a validated run; `levelPin` stops at the first step on
  `corotWindowRefined`, `fluxConsistent` alone stops on its refined window
  with 2 outer correctors and Courant number 2 from rest. The source's flux
  on every face (`fluxConsistent` + `fluxTarget source` + `fluxAllFaces` +
  `fluxPressureGradient table`) does not use `levelPin`.
