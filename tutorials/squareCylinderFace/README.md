# squareCylinderFace — resimFoam 4D window tutorial (box window)

Space-time window extraction and re-simulation on the UFR2-02 square-cylinder
LES benchmark (sigma model): a cubic (box) window downstream of the cylinder
is extracted from a source run and re-simulated standalone in three modes:

| mode | mechanism | fidelity |
|---|---|---|
| 1 | ghost-cell band replay; strict-0 variant = congruent direct-solve pair | bit-exact (0.0) |
| 2 | 3-layer ghost band + sponge blending (fvOptions) | statistics |
| 3 | mixed rim BCs (advective U + Robin p), no band | statistics |

Layout:

* `case/` — self-generating source case (parametric perl + blockMesh, ~100k cells)
* `windows/extraction-box.dict` — the `resimExtract` functionObject block
* `windows/source-controlDict.reference` — full reference source controlDict
* `resim/mode1-ghost/` — strict-0 recipe (minimal store {U,p,nut}×3 layers)
* `resim/mode2-band/` — band-constraint fvOptions snippet
* `resim/mode3-face/` — rim boundaryField snippets
* `Runbook.md` — end-to-end commands

Branch scope: `main` supports the box window on this case class. This branch
additionally carries the cylindrical window and the Francis-turbine swirl
example (k-omega SST-SAS) — see `tutorials/swirlBandAMI`.
