# squareCylinderFace — end-to-end runbook

resimFoam 4D window on the UFR2-02 square cylinder (LES, sigma model), cubic
(box) window. `case/` is the self-generating source case (parametric
blockMesh); `windows/` holds the extraction configuration; `resim/` holds the
per-mode re-simulation configurations.

## One command

`./Alltest` (in this directory, after `./Allwmake` at the repo root) runs the
whole functional matrix from nothing — extraction, `resimInit`, mode-2 with an
activation check, mode-3 — in ~10-20 serial minutes. The steps below are the
same flow, by hand.

## 0. Build

```sh
./Allwmake            # repo root: libresimFoam + resimInit + pimpleFoamPrecise
# pimpleFoamPrecise needs PETSc: export PETSC_DIR=... PETSC_ARCH=... first if
# not at the defaults in applications/pimpleFoamPrecise/Make/options
```

## 1. Source run with extraction

```sh
cd case
./Allrun              # generates blockMeshDict (perl), blockMesh, runs solver
```

Before running, append the functionObject block from
`../windows/extraction-box.dict` to `system/controlDict` `functions{}`
(a full reference controlDict is `../windows/source-controlDict.reference`).
For a quick functional test shorten the run: `endTime 0.3;`, extraction
`timeStart 0.2; timeEnd 0.3;`.

The extraction writes into `outputDir` (default `../sqc-subset`): rim-face
tables (`boundaryData/oldInternalFaces/`), the cell-layers band store
(`boundaryData/ghostCells/`), gradients, initial fields and geometry/maps.

## 2. Build the subset case

```sh
cd ../sqc-subset
resimInit -sourceCase ../case -ghostCells -nGhostLayers 3 -overwrite \
          -initialFields "(U p nut)"
```

Useful variants: `-mode3BC -lInf <~1 body diameter>` (writes the production
mode-3 rim BCs directly — no hand editing), `-preciseBC` (HbyA velocity + resimPressure rim),
`-inletOutletBC` (resimInletOutlet for U), `-refineLevel N` / `-coarsenLevel N`
(multiresolution), `-outletDirection`/`-outletFraction`, `-correctMassFlux`.

Checks after resimInit (traps):
* `startTime` = source IC time (one deltaT before the first stored frame);
* `timeFormat general;` in controlDict (`fixed` breaks time-dir lookups);
* pRefPoint was force-set to the window centre by the extraction — move it to
  a wall-adjacent quiet point if a vortex core sits there (see mode-3 notes).

## 3. Re-simulate

* **mode-1 functional** (band Dirichlet replay): `system/fvOptions` from
  `resim/mode2-band/fvOptions-snippet.txt` with `sponge false;` — stock
  `pimpleFoam`.
* **mode-1 strict-0** (bit-exact): congruent pair with `pimpleFoamPrecise` —
  full recipe in `resim/mode1-ghost/strict0-recipe.md`.
* **mode-2** (band + sponge): `resim/mode2-band/fvOptions-snippet.txt` —
  stock `pimpleFoam` constrains U/k/omega; the p-band needs
  `pimpleFoamPrecise` (stock pEqn lacks `fvOptions.constrain(pEqn)` — see
  the snippet's solver caveat).
* **mode-3** (mixed rim BCs, no band): `resimInit -mode3BC -lInf <L>`
  writes the production rim BCs directly (needs gradU/gradp in the store);
  `resim/mode3-face/boundaryField-snippets.txt` stays as the hand-tuning
  reference — stock `pimpleFoam`.

```sh
cd ../sqc-subset && pimpleFoam   # (or pimpleFoamPrecise for strict-0)
```

## 4. Verify

* mode-1 strict-0: numpy/field compare through `sourceCellMap` → 0.0.
* mode-2/3: replays statistics, not trajectories (phase decorrelates over a
  few shedding cycles). Compare probe RMS/means and spectra against the
  source at matching stations; Courant should sit in the source regime.

## Storage quantization (offline)

Solver-validated compression recipes for the extracted stores (mode-3: **6/3/static/static** — U 6-bit, p 3-bit, both gradients as static means, 22.2x/142x; mode-2: **A12 + p8** — vector-potential 12-bit + band-p 8-bit, 24.2x at N=50) live with the tools: ../../tools/README.md.
