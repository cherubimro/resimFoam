# francis99BEP — window replay on the Francis-99 turbine at the best efficiency point

**Status: run with v1.2 on the CPU** (32 virtual CPUs):
a short probe (2026-11-23/24: 250 recorded source steps, 0.30 → 0.305 s),
a longer recording (2026-11-25: 1000 recorded source steps, 0.305 → 0.325 s,
about 1/9 of a runner turn), the replays of mode 2 on the cone from that
store (2026-11-26 to 11-28), and `Allrun` end to end with 100 recorded steps
(2026-11-29, all six gates passed). Everything below under "Steps" was executed as
written; the numbers under "Measured" are from these runs. Both show that the
whole chain works on the CPU and give the deviation from the source step by
step; neither is long enough for statistics. The tutorial is not part of any
public material until the packaging is decided (see "Open points").

## What it is

A high-head Francis turbine (the Francis-99 model runner of NTNU) simulated
with the public OpenFOAM set-up of Salehi and Nilsson on their mesh, at the
best efficiency point (BEP), with three windows:

| window | kind | replays |
|---|---|---|
| `dtCone` | fixed box below the runner, clipped by the draft-tube cone | mode 2 (band), mode 3 (variant C; internal face) |
| `runnerChannel` | one blade channel, the cellZone `RU_CHANNEL4`, moving with the runner | **rotating** window (the window mesh rotates), mode 2 and mode 3 |
| `runnerChannel` | the same store | **co-rotating** window (fixed mesh, `constant/corotFrameProperties`), mode 2 and mode 3 |

## The data and their licences

| what | where | licence |
|---|---|---|
| The CFD case: mesh (16 million cells), set-up, the guide-vane point boundary condition `F99GVRotatingBC` | "Replication Data for: OpenFOAM® for Francis turbine transients", Harvard Dataverse, <https://doi.org/10.7910/DVN/31JGOM>, version 1.0, released 2021-11-17. Files: `CaseCodes_ID26.tar.bz2` (743 155 589 bytes, MD5 `b98f6f749b364c2a6ed8f88104c9e192`), `README.txt` (MD5 `c18e16197c5f508e187cb025b6501da8`) | **CC0 1.0** (public domain dedication; SPDX `CC0-1.0`), as stated in the dataset record (read 2026-11-22) |
| The paper that describes the case | S. Salehi, H. Nilsson, "OpenFOAM for Francis turbine transients", OpenFOAM Journal 1 (2021) 47–61, <https://doi.org/10.51560/ofj.v1.26> | the journal's licence; cite it when the case is used |
| The turbine geometry and the measurements (pressure sensors, LDA lines in the draft tube) of the first Francis-99 workshop | "Francis-99 workshop 1: Steady state operation", DataverseNO, <https://doi.org/10.18710/HKQ2RF>, version 1.0, published 2026-02-23 | **CC0 1.0**, as stated in the dataset record |

CC0 asks for no attribution, but the sources above are to be cited wherever
results of this tutorial are shown. Nothing of these datasets is stored in the
resimFoam repository: `./Allfetch <directory>` downloads the case and checks
the MD5 sums of the record.

## Size — read this first

The mesh has **15.97 million cells** (2 GB, binary). This is not a workstation
tutorial:

- the source run needs a cluster or a large node. Measured: 64.7 s per step on
  16 ranks (Xeon 8368Q); 55–66 s per step on 32 ranks of a 32-virtual-CPU
  cloud node (EPYC 9655P, 16 cores), with the three extractions below. The
  development to 0.30 s is 15 000 steps of 2e-5 s; the full recording planned
  for this tutorial (0.1 s) is another 5 000;
- memory: about 45 GB for the source on 32 ranks; reconstructPar and
  decomposePar of one state peak at 17–20 GB;
- the stores are small: the extractor writes a frame at **every** step (the
  `writeInterval` of the function object does not thin the frames), 3.4 MB
  per frame for either window with all tables (250 frames: 0.85 GB each);
- the window replays are small: the runner channel has 90 263 cells
  (1.2–1.7 s per step, serial), the cone window 294 874 (about 1 s per step on
  6 ranks).

## The BEP settings

The published case is a load rejection that starts **from** the best
efficiency point: its table `constant/BC.csv` holds the BEP inlet state
(flow rate 0.19959 m³/s through the inlet velocity 2.288 m/s, k, omega) and a
fixed guide-vane opening for 0 ≤ t ≤ 3.0 s; the guide vanes start to close at
t = 3.01 s. The runner turns at −34.8287 rad/s (332.6 rpm) about z. The BEP
run stays inside the first interval and changes three things against the
published set-up (`bep/applyBEP.sh` applies them; everything else — mesh,
`fvSchemes`, `dynamicMeshDict`, turbulence model kOmegaSSTSAS, `BC.csv` — is
the published one):

| file | published | BEP run |
|---|---|---|
| `system/controlDict` | `deltaT 1e-5`, `endTime 14`, write every 0.1 s | `deltaT 2e-5`; development to `0.305`, then recording to `0.405`; write every 0.02 s (0.01 s while recording, `purgeWrite 0`); `libresimFoam.so` and the window extraction added (`bep/controlDict.bep`, `bep/FOresimExtract`) |
| `system/fvSolution` | `nOuterCorrectors 10` | `nOuterCorrectors 3` |
| `system/decomposeParDict` | 320 subdomains | the rank count of the machine |

Reference values of our development run with these settings (0 → 0.305 s,
OpenFOAM v2512, 72 / 96 ranks), against the workshop measurements at BEP:
runner torque 629.3 N·m (measured about 616–620: +1.5 … 2 %), head from the
total-pressure difference 12.03 m (measured 11.94 m), mass balance 0.008 %,
torque drift over the last thirds below 0.2 %, blade-passing peak at the
vaneless probe 165.4 Hz (30 × the rotation frequency = 166.3 Hz).

## One script: `Allrun`

`./Allrun` runs the steps below stage by stage (`fetch case state record
windows replay check`; `./Allrun record windows` runs only those) and ends with
the gates: `ALLRUN PASS` when all six pass. The development from rest
(`develop`, about 250 hours on 32 ranks) runs only when asked; the usual start
is a developed state, `STATE=<dir> ./Allrun`, with `<dir>/processor*/0.305`.
The settings are environment variables: `F99_RUN` (work directory, about
200 GB), `NP`, `NPW` (ranks of each cone replay, 6), `T0` (0.305), `NREC`
(recorded steps, 1000: about 17 hours on 32 ranks). `bin/compare.py` compares
one replay with its source and applies a gate; `bin/recpts.py` writes the
undecomposed points of the moving mesh at a time.

The gate is the largest deviation from step 50 on (the start pulse left out):
velocity, then pressure next to the window faces. Measured in brackets (1000
steps, 2026-11-25 and 2026-11-28):

| case | window, rule | gate | measured |
|---|---|---|---|
| `ch-i` | runner channel, rotating mesh, internal face | 5.5 %, 1.0 % | 4.9 %, 0.63 % |
| `co-i` | the same, co-rotating frame on a fixed mesh | 5.5 %, 1.0 % | 4.9 %, 0.63 % |
| `ch-c` | runner channel, rotating, variant C | 5.5 %, 3.0 % | 4.9 %, 2.2 % |
| `co-c` | the same, co-rotating | 5.5 %, 3.0 % | 4.9 %, 2.2 % |
| `dt-i` | draft-tube cone, internal face | 2.0 %, 7.0 % | 1.4 %, 5.4 % |
| `dt-m2` | cone, mode 2 with `replayDdtCorrSteps 1000000` | 2.0 %, 2.5 % | 1.5 %, 1.5 % |
| `dt-c` | cone, variant C | no gate (reported) | 5.8 %, 254 % |

The numbers above come from the stages run one by one with test scripts
(1000 steps). `Allrun` was then run end to end once, with `NREC=100` and
`NPW=6`, from the state at 0.305 s, on 32 processors (2026-11-29). It took
2 h: the record took 111 min at 67 s per step, writes included, and the seven
replays took 2 min side by side. All six gates passed, measured from step 50
to step 80 (mode 3) or 100 (mode 2):

| case | velocity, pressure next to the window faces |
|---|---|
| `ch-i`, `co-i` | 2.88 %, 0.42 % |
| `ch-c`, `co-c` | 2.92 %, 1.37 % |
| `dt-i` | 0.56 %, 5.36 % |
| `dt-m2` | 0.66 %, 0.67 % |
| `dt-c` (no gate) | 0.62 %, 25 % |

The co-rotating windows give the numbers of their rotating twins to the
second decimal.

## Steps (as run)

1. `./Allfetch <dir>` — download, check, unpack (75 s). Build the guide-vane
   condition: in `<dir>/code/F99GVRotatingBC` remove the stale `Make/linux*`
   directories of the archive first, then `wmake` (it builds
   `libmyRotatingBC.so`).
2. `bep/applyBEP.sh <dir>/case <bepCase>` — the BEP case. Copy
   `windows/ru_channel4.txt` to `<bepCase>/constant/ru_channel4.txt`: the
   extractor makes the cellZone of the runner window from this list itself
   (`zoneFile`; 90 263 cells of one blade channel, a 24° sector, labels of the
   undecomposed published mesh). No `topoSet` is needed.
3. The developed state. The probe started from a state of our development run
   at 0.30 s (decomposed on 72 ranks): `reconstructPar -time 0.3` (27 s), the
   state moved into the BEP case, `decomposePar -time 0.3` on 32 ranks (82 s).
   On a moving mesh check that `0.3/polyMesh/points` exists before
   decomposing: the runner has turned, and the restart needs the points of
   that time on every rank. The restart is continuous (Courant numbers and
   pressure residuals of the first steps as before the stop).
4. The source run with the recording: in `system/controlDict` `endTime 0.305`,
   `writeControl timeStep`, `writeInterval 50`, `purgeWrite 0`; in
   `system/FOresimExtract` `enabled true`, `timeStart 0.3`, `timeEnd 0.305`.
   `mpirun -np 32 pimpleFoam -parallel`. The written states (every 50 steps)
   are the possible start states of the windows. For the comparison with the
   source the probe also wrote U and p of the whole domain every 10 steps (a
   `writeObjects` function object) and, for mode 2 on the cone, the same box
   once more as a band-only store.
5. The source state at the window start, undecomposed:
   `reconstructPar -time 0.301` (72 s; again with `0.301/polyMesh/points`).
   A mode-3 window starts at the first frame that has a source state and two
   frames before it: here 0.301 (the store begins at 0.30002).
6. Windows with `resimInit`, run inside a copy of the store, with
   `-sourceCase <bepCase> -initialFields "(U p k omega nut)"` (10–60 s each on
   the 16-million-cell source). The inlet table of the source is named
   relative to the working directory: copy `constant/BC.csv` into the store's
   `constant` first.
   - `dtCone`: `-mode3BC -lInf 10` (variant C), or with
     `-mode3InternalFaceBC`, or `-ghostCells -nGhostLayers 3` (mode 2, from
     the band store; it starts at 0.30; add `system/fvOptions` with the
     band constraints by hand, see open point 5);
   - `runnerChannel`, rotating: `-mode3BC -lInf 10 -startTimePoints -zoneFile
     <bepCase>/constant/ru_channel4.txt`, with or without
     `-mode3InternalFaceBC`. `resimInit` keeps only the runner's motion entry
     in the window's `dynamicMeshDict` (the guide-vane entry has no cell in
     the window);
   - `runnerChannel`, co-rotating: `resimCorotCase -from <rotating case> -to
     <new case>`.
7. Replays with `pimpleFoamPrecise` (`deltaT 2e-5`, the source's schemes and 3
   outer correctors; the cone window on 6 ranks after `decomposePar`), then
   `resimCorotCase -toAbsolute` in the co-rotating cases.

## Measured (1000 steps, 2026-11-25)

The source restarted from its state at 0.305 s (32 ranks, 60 s per step,
16.7 h for the 1000 steps), recording both windows at every step, with the
source's flux on the faces (`extractRimFlux true`). The replays start at
0.3052 s (mode 2 at 0.305 s) and run 988 steps (1.2–2.2 s per step: the
runner channel serial, the cone on 6 ranks). Deviation from the source after
100 / 500 / 988 steps, same measures as in the probe below:

| window, rule | velocity | pressure next to the faces | flux through the faces |
|---|---|---|---|
| runner channel, variant C (rotating = co-rotating) | 3.87 / 4.66 / 4.86 % | 1.37 / 1.63 / 1.47 % | 0.89 / 1.18 / 1.26 % |
| runner channel, internal face (rotating = co-rotating) | 3.82 / 4.66 / 4.90 % | 0.60 / 0.58 / 0.61 % | 0.47 / 0.68 / 0.73 % |
| runner channel, variant C with the source's flux on every face (rotating = co-rotating) | 3.83 / 4.56 / 4.74 % | 1.79 / 2.10 / 2.89 % (19.5 % after 10 steps) | 0 (equal to the source's) |
| cone, variant C | 1.95 / 5.56 / 3.81 % | 43 / 190 / 67 % | 1.94 / 5.58 / 3.99 % |
| cone, internal face | 1.03 / 1.30 / 1.37 % | 4.2 / 4.1 / 4.2 % | 0.16 / 0.25 / 0.34 % |
| cone, variant C with the source's flux on every face | 1.09 / 1.37 / 1.44 % | 7.3 / 14.0 / 14.7 % (mean removed: 7.2 / 7.2 / 7.5 %) | 0 (equal to the source's) |
| cone, mode 2 as first run (no ddtCorr in the replay; band cells left out; at step 100 / 500 / 990) | 0.71 / 22.0 / 27.6 % | 9 / 1788 / 1775 % | — |
| cone, mode 2 with `PIMPLE replayDdtCorrSteps 1000000` (2026-11-27, 600 steps; at step 160 / 310 / 600) | 0.87 / 1.12 / 1.32 % | 1.3 / 1.4 / 1.2 % (next to the band 0.8 / 1.1 / 1.4 %) | — |
| cone, mode 2 with `replayDdtCorrSteps 1000000`, the whole store (2026-11-28, 1000 steps; at step 260 / 510 / 990) | 1.07 / 1.28 / 1.48 % | 1.1 / 1.2 / 1.7 % (next to the band 0.9 / 1.3 / 1.5 %) | — |
| the same with the band constraints of `system/fvOptions` | 1.01 / 1.17 / 1.30 % | 1.8 / 1.8 / 2.1 % (next to the band 2.8 / 2.7 / 2.8 %) | — |

- The internal face is the most accurate rule on both windows and its
  deviations stay flat over the 1000 steps.
- Plain variant C holds on the runner channel and does not hold on the cone:
  there its pressure next to the faces swings up to 190 % of the (small)
  pressure fluctuation of the cone.
- Variant C with the source's flux on every face keeps the velocity on the
  cone as close as the internal face does. Its pressure next to the faces
  still grows slowly in its mean level (14.7 % at the end); with the mean
  removed it is flat at 7.5 %. On the runner channel it starts with a
  pressure pulse (19.5 % after 10 steps) and ends slightly worse than plain
  variant C.
- The codec `resimCodec3p`, 8 node bits, knots every 5 steps, nodes every 15,
  runner channel, variant C, 970 steps (after 100 / 500 / 970 steps):

  | store | velocity | pressure next to the faces | flux through the faces |
  |---|---|---|---|
  | knots only, not coded | 3.14 / 4.40 / 4.85 % | 1.40 / 1.90 / 1.59 % | 0.77 / 1.35 / 1.25 % |
  | coded, net-flux correction off (the default) | 3.18 / 4.69 / 5.15 % | 5.2 / 9.3 / 10.4 % | 1.47 / 3.09 / 3.18 % |
  | coded, net-flux correction on (`-fluxCorrection`) | 3.18 / 4.71 / 5.14 % | 5.2 / 9.2 / 10.4 % | 1.47 / 3.13 / 3.03 % |

  The correction changes nothing measurable; the loss comes from the coding
  itself (the codec keeps the velocity gradient as a sign with a block
  scale by design, 96 % error on that table, and the pressure gradient with
  7–9 % error), which variant C uses on the faces. The velocity stays close;
  the pressure next to the faces does not. The correction stays off by
  default on every moving window. The 8-bit coded store is therefore not
  recommended with variant C on this window; with the uncoded knots
  (`resimCodec3p` not used) the run reproduces the plain replay exactly.
- Mode 2 on the cone, as first run (ddtCorr off in the band replay, the
  default), does not hold: close to the source for about 200 steps, then it
  leaves it between steps 200 and 500 (velocity 22 %, pressure 1800 % of
  the cone's small pressure fluctuation) through an odd-even instability in
  the thin cell layers next to the bottom band at the axis, and stays there.
  With the time coupling of the flux on (`PIMPLE replayDdtCorrSteps
  1000000`, as in the source) it holds and stays flat: 1.32 % velocity and
  1.24 % pressure after 600 steps, the most accurate rule measured on this
  window (mode 3, internal face: 1.4 % and 4.2 %). Measured on 2026-11-27,
  five cases side by side: the band constraints of the other tutorials
  (`system/fvOptions`, with or without the sponge, or on k and omega only)
  change nothing without ddtCorr (velocity 25–35 % at step 600); with
  ddtCorr and the constraints: 1.21 % and 1.79 %. The three forms of the band
  flux (`bandFlux full`, `legacy`, `interface`) give the same numbers to four
  digits (2026-11-27). Over the whole store (1000 steps, 2026-11-28) it
  stays flat: 1.48 % velocity and 1.69 % pressure at step 990, the largest
  Courant number 0.14 throughout. **Use mode 2 on this window with
  `replayDdtCorrSteps 1000000` in the `PIMPLE` dictionary.**

## Measured (the probe of 2026-11-23/24)

Deviation of the replay from the source over the window cells, 198 steps
(0.301 → 0.30496 s), every 10 steps; the three numbers are after 10 / 100 /
190 steps. "Pressure next to the faces": RMS of the pressure difference over
the cells that touch a window face (and no wall), relative to the RMS of the
source's pressure fluctuation over the same cells.

| window, rule | velocity | pressure next to the faces | flux through the faces |
|---|---|---|---|
| runner channel, variant C (rotating = co-rotating) | 0.96 / 3.17 / 3.67 % | 1.95 / 1.40 / 1.45 % | 0.51 / 0.73 / 0.85 % |
| runner channel, internal face (rotating = co-rotating) | 0.91 / 3.12 / 3.62 % | 0.60 / 0.44 / 0.60 % | 0.33 / 0.36 / 0.41 % |
| cone, variant C | 0.18 / 0.75 / 1.58 % | 69 / 20 / 56 % | 0.17 / 0.40 / 1.51 % |
| cone, internal face | 0.09 / 0.68 / 0.95 % | 6.1 / 4.9 / 4.5 % | 0.08 / 0.11 / 0.14 % |
| cone, variant C with the source's flux on every face (2026-11-25) | 0.17 / 0.73 / 1.00 % | 34 / 16 / 9.9 % | 2e-7 |
| cone, mode 2 (250 steps from 0.30, band cells included; after 30 / 130 / 250 steps) | 0.28 / 0.81 / 2.23 % | 15 / 7 / 52 % (all cells) | — |

- The rotating and the co-rotating replay of the runner channel agree to the
  printed digits with both rules.
- The pressure fluctuation in the cone is small (RMS 0.31 m²/s², against 5.5
  in the runner channel): the same absolute deviation is an 18 times larger
  percentage there. Variant C and mode 2 nevertheless grow in the last third
  of the probe on the cone; the internal face does not.
- **Variant C with the source's flux on every face** (`inflowPressure
  fluxConsistent; fluxTarget source; fluxAllFaces true;` in the pressure
  entry). As first run (the pressure gradient of the faces derived from the
  flux) it diverged on all three windows: on a face cut through the flow that
  gradient is nearly zero instead of the flow's. Since 2026-11-24 the
  gradient of these faces is the store's (`fluxPressureGradient table`, the
  default; `flux` is the old form). Runner channel, 198 steps, rotating =
  co-rotating: velocity 0.94 / 3.14 / 3.63 %, pressure next to the faces
  17.6 / 1.78 / 1.71 % (a larger start pulse than plain variant C, gone
  after about 60 steps), flux through the faces equal to the source's
  (2e-6). On the runner channel it is not better than plain variant C in
  this short probe. On the cone it stops the growth that variant C shows in
  the last third (row above: the velocity next to the faces ends at 1.5 %
  against 3.0 %, the internal face 1.4 %); its pressure next to the faces
  falls from the start pulse until about step 130 and then stays near 10 %
  (internal face 4.5 %).
- The codec `resimCodec3p` on the runner-channel store, knots every 5
  steps: 2.0 MB (8 node bits) or 1.8 MB (6 bits) for U, p, gradU, gradp of
  241 frames, against 203 MB plain (41 MB for the knots alone). Replays of
  variant C over 180 steps on stores that hold only the knots (the `resim`
  entries of k and omega then need `allowTimeInterpolation true`, which
  `resimInit -mode3BC` writes on every table since 2026-12-19):

  | store | velocity | pressure next to the faces | flux through the faces |
  |---|---|---|---|
  | plain, every step (the table above, at 180 steps) | 3.6 % | 1.4 % | 0.8 % |
  | plain, knots only | 3.63 % | 1.37 % | 0.79 % |
  | decoded, 8 bits | 3.68 % | 2.80 % | 1.19 % |
  | decoded, 6 bits | 3.69 % | 5.19 % (growing) | 1.43 % |

  Keeping one frame in five costs nothing here; the coding doubles the
  pressure deviation next to the faces with 8 bits. In this probe the codec
  reported on the rotating window that the tables were not in the order of
  the patch faces (the order was right: it compared the store's face centres
  with point averages of the faces); since 2026-11-25 it compares them with
  the face centroids.
- A replay cannot use a time step larger than the store's (the velocity
  entry refuses it).

Settings that matter on these windows:

- mode 3: **the internal face (`-mode3InternalFaceBC`) is the recommended
  rule on these windows** (rotating, co-rotating and fixed, at the source's
  resolution): the most accurate on both and flat over 1000 steps. Variant C
  stays the default of `-mode3BC` (it needs no neighbour tables) and holds
  on the runner channel, not on the cone;
- mode 2 on a rotating window uses the corrected band flux (`PIMPLE bandFlux
  full`, the default on a rotating mesh); not run in the probe;
- do not use the square-cylinder store recipe `6/3/static/static` here: its
  3-bit pressure table is too coarse for this flow (use the unquantized
  tables or `resimCodec3n`).

## Open points

1. **Packaging.** With a 16-million-cell source the tutorial cannot be
   self-contained. Shipped here: the download script, the BEP settings, the
   extraction dictionary and the cell list. Alternatives: (a) also publish a
   developed state (5.4 GB per state, plus the decomposed mesh) so that the
   development is skipped; (b) publish the two stores of the probe (0.85 GB
   each), so that the replays run without the source.
2. `Allrun` was run end to end once, with a 100-step record (2026-11-29, all
   gates passed). The default 1000-step record (about 19 h on 32 processors)
   was run only stage by stage.
3. The gates of `Allrun` are set from one 1000-step run each, with a margin;
   a second recording would show how much they move.
4. Not run: mode 2 on the runner channel; windows finer or coarser than the
   source.
5. Mode 2 on the cone holds only with ddtCorr in the replay
   (`replayDdtCorrSteps 1000000`, see "Measured"). It is not the default of
   mode 2: on the square-cylinder window of the article it moves the
   stresses from 1.62 % to 2.62 % off the source (mean of nine measures,
   three realizations each, 2026-11-27). The first mode-2 numbers
   of this file were also measured WITHOUT band constraints: `resimInit -ghostCells` does not write `system/fvOptions`,
   and the probe did not add it, so only U and p of the band were held (by
   the solver's overwrite) and k and omega of the band ran free. That is
   not the mode-2 recipe of the other tutorials
   (`../squareCylinderFace/resim/mode2-band/fvOptions-snippet.txt`: one
   `ResimBandConstraint` per band field, here U, p, k and omega). The
   replay parts from the source through an odd-even instability in the
   three thin cell layers next to the bottom band at the axis (analysis of
   2026-11-27, `CHANGELOG.md`); elsewhere it stays at 1.2 to 1.6 % of
   velocity over 600 steps. With the constraints and without ddtCorr it
   still leaves the source (2026-11-27).
