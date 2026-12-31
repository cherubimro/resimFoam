# TSG testcases — turnkey per-mode exercises of the cylinder window

Three self-contained test cases for the resimFoam TSG (Timisoara Swirl
Generator) exemplification: k-omega SST-SAS on the full 2.7M-cell TSG
machine, CYLINDRICAL extraction window (`cylinder (p1 p2 R)` in the FO,
`cylinderPoint1/cylinderPoint2/cylinderRadius` in the metadata, resimInit's
cylinder region parsing) over
the draft-tube cone slab z in [0.075, 0.32], R 0.08 — the production
two-disc window containing every LDV/probe validation station. Extraction
runs at the production-heritage FIXED deltaT 1.2e-4 (adjustTimeStep no).

Each mode directory is turnkey: `./Allrun` goes extraction -> resimulation
-> validation and prints a verdict block
`TESTCASE tsg-<mode>: PASS/FAIL (reason + numbers)`; `./Allclean` removes
its rig products (`-all` also drops the shared ones). Heavy data never
touches the repo — it goes to `$TSG_RIG`.

## Mode map

| mode | drives the window by | solver (window) | rotor (source) | verdict |
|---|---|---|---|---|
| [mode1-strict0](mode1-strict0/) | 3-cell-layer band, reduced MUMPS direct solves, congruent pair | pimpleFoamPrecise (PETSc+MUMPS) | FROZEN (static congruence) | resimCompare -chain HARD gate: exact 0.0 — PASSES (first SST-SAS strict-0 pair, fresh end-to-end gate 2026-07-25: the wall-distance-shadowing blocker is closed by `sourceWallDist`; see mode1-strict0/README RESOLVED and the binary-image congruence law) |
| [mode2-band](mode2-band/) | 3-cell-layer band + sponge via fvOptions constraints (U p k omega) | pimpleFoamPrecise (p-band needs constrain(pEqn); stock lacks it) | spinning (sliding AMI) | activation proof + resimCompare -zones rms report |
| [mode3-shell](mode3-shell/) | mixed data BCs on the two discs (resimValue+gradU, resimPressure+gradp, k/omega tables) | stock pimpleFoam | spinning (sliding AMI) | BC activation proof + resimCompare rms report |

Modes 2 and 3 share ONE store (the TSG campaign design: one extraction,
two resims); it is cached in `$TSG_RIG/shared` and rebuilt when the window
length changes. Mode 1 builds its own dedicated dump store.

## Knobs

| env | default | meaning |
|---|---|---|
| `TSG_SOURCE_CASE` | none: must be set | TSRsetup-lineage case: full TSG mesh + a reconstructed developed checkpoint (U p k omega nut). The staging step copies plain mesh files, aligns rotor phase to the checkpoint, and rebases to a fresh t=0 state |
| `TSG_RIG` | none: must be set | rig/scratch dir for all heavy data (df-guarded before big runs) |
| `LONGER` | 1 | TIME-WINDOW multiplier — the sizing knob. The TSG mesh stays native (2.7M source / ~522k window); the default window is sized for an hour-class serial run per mode |
| `OMP_NUM_THREADS` | 1 (modes 2/3), 4 (mode 1) | ALWAYS pinned explicitly by the scripts — unset lets OpenBLAS grab every core; mode 1 additionally asserts equal width across the pair |
| `M3_LINF` | 10 | mode-3 U-BC relaxation length (large = Sommerfeld; swirl keeps it large) |

Default windows: modes 2/3 extract 12 steps (1.44 ms; mode-3 usable replay
= frames 3..10 after cubic clipping); mode 1 runs a 3-step congruent pair
(the step-1 Euler-degenerate ddt state, the first full backward step, and
one settled step — the three step-1-law regimes).

Run with resimFoam 1.2 on 2026-11-30 (32 virtual CPUs, OpenFOAM
v2512, `OMP_NUM_THREADS=1` for all three): `TSG_SOURCE_CASE` = the validated
TSG case `timisoaraSwirlGeneratorVal` (kOmegaSSTSAS; its 36-rank state at
0.233052 s reconstructed with `reconstructPar`). All three PASS: mode 1 exact
0.0 at every step (42 min), mode 2 (25 min, of which 23 for the serial source
run with the extraction), mode 3 (80 s with the shared store). In the mode-2
band, U and p stay on the store exactly; k and omega follow it through the
sponge (minWeight 0.3), so they differ from the source there by design.

## Measured runtimes (serial, this workstation: 8-core, 30 GB RAM)

Filled from the acceptance runs (LONGER=1):

| stage | cells | s/step | total |
|---|---|---|---|
| source run + extraction (modes 2/3, rotor on) | 2,703,588 | ~170 | 2078 s (12 steps + store) |
| resimInit (band, mode 2) | 2.7M -> 522,164 | — | ~65 s |
| mode-2 window replay (12 steps) | 522,164 | ~10 | ~125 s |
| mode-3 window replay (7 steps, stock) | 485,525 | ~22 | ~160 s (incl. init + store copy) |
| mode-1 dump (frozen rotor, 3 steps) | 2,703,588 | ~70 (OMP=4) | 210 s |
| mode-1 subset member (MUMPS direct) | 522,164 | ~406 (OMP=4) | 1218 s |
| mode-1 re-run member (reduced direct + exterior) | 2,703,588 | ~473 (OMP=4) | 1420 s |
| **mode-2 Allrun total** | | | 2272 s first run (partly co-loaded), 189 s with cached store |
| **mode-3 Allrun total (store cached)** | | | 169 s (add the ~35 min source stage if it builds the store) |
| **mode-1 Allrun total** | | | ~2950 s (~49 min) |

The first of modes 2/3 to run pays the shared extraction; the other reuses
it (Allclean keeps the shared store unless called with `-all`).

## Trap automation (baked into every Allrun)

* `OMP_NUM_THREADS` pinned and exported everywhere; pair-equal in mode 1.
* `timeFormat general` asserted (resimInit emits `fixed` + a
  `0.00000000` start dir — renamed/sedded; `fixed` breaks store time-dir
  lookups).
* fixed `deltaT 1.2e-4`, `adjustTimeStep no` asserted on every member.
* `uniform/time` mirror symmetry checked (present in window start iff
  present in source start).
* `*_0`/`phi` both-or-neither across pair members — over ALL old-time
  fields (k_0, omega_0, nut_0 included: the SST-SAS extension).
* anti-vacuity: endpoint time dir demanded in BOTH members + activation
  greps (a headerless fvOptions is silently ignored — the scripts write
  the FoamFile header AND require the constraint's log lines).
* store completeness: frame count == window steps, gradient tables
  present, `sourceCellMap` present.
* `df` guard before the heavy stages.

## Source case note

The TSG mesh is a Fluent import — it cannot be regenerated from the repo.
The case is the OpenFOAM Sig Turbomachinery *Timisoara Swirl Generator*
(<https://openfoamwiki.net/index.php/Sig_Turbomachinery_/_Timisoara_Swirl_Generator>;
formally: Petit et al., Int. J. of Fluid Machinery and Systems
4(1):199-208, 2011, doi:10.5293/IJFMS.2011.4.1.199).
`TSG_SOURCE_CASE` must point at a TSRsetup-lineage case (2,703,588 cells)
holding a reconstructed developed checkpoint with U p k omega nut. The
staging step (`common/lib.sh: prepare_source_base`) rebases it to a clean
t=0 serial state: plain (non-.gz) mesh files, checkpoint `polyMesh/points`
(rotor phase aligned with the fields), no `*_0`/`phi`/`uniform` (fresh
backward-ddt state), production `fvSchemes`/`fvSolution`/properties.
