# Tutorials

## Examples — one feature each, ready to run

Small cases, each configured for one feature of resimFoam 1.2 and run with
`./Allrun` in a few minutes on one core (resimFoam built, OpenFOAM sourced).
Every `Allrun` writes out the settings that make the feature, prints its
steps and ends with `PASS` or `FAIL`; its README says what to look at. All
twelve passed on 2026-11-30 (resimFoam 1.2 built with
libsodium, OpenFOAM v2512).

| example | feature | case | time |
|---|---|---|---|
| [`examples/mode3VariantC`](examples/mode3VariantC) | mode 3, variant C: the default rule on the window faces | square cylinder | 5 min |
| [`examples/mode3InternalFace`](examples/mode3InternalFace) | mode 3, the internal face (`-mode3InternalFaceBC`) | square cylinder | 6 min |
| [`examples/mode3Legacy`](examples/mode3Legacy) | mode 3 of resimFoam 1.1, bit for bit (`-legacy`) | square cylinder | 5 min |
| [`examples/mode2Band`](examples/mode2Band) | mode 2: the band of cells around the window | square cylinder | 6 min |
| [`examples/mode1Strict0`](examples/mode1Strict0) | mode 1: the exact replay (difference 0.0) | square cylinder | 10 min |
| [`examples/windowResolution`](examples/windowResolution) | a window finer and coarser than the source (`-refineLevel`, `-coarsenLevel`) | square cylinder | 10 min |
| [`examples/planeWindow`](examples/planeWindow) | a window bounded by cut planes, keeping the source's own boundaries | square cylinder | 6 min |
| [`examples/rotatingWindow`](examples/rotatingWindow) | a window that turns with a rotor | 2D mixer | 2 min |
| [`examples/corotatingWindow`](examples/corotatingWindow) | the same window on a static mesh in the rotating frame (`resimCorotCase`) | 2D mixer | 3 min |
| [`examples/storeCodecs`](examples/storeCodecs) | the store codecs `resimCodec3p`, `resimCodec3n`, then the replay from the decoded store | square cylinder | 10 min |
| [`examples/encryptedStore`](examples/encryptedStore) | an encrypted store (libsodium build) | square cylinder | 5 min |
| [`examples/warmStartOuterFlux`](examples/warmStartOuterFlux) | the source's flux at the start (`resimWindowPhi`) and on the band's outer faces (`resimOuterMap`) | square cylinder | 7 min |

The square-cylinder examples run the case of `squareCylinderFace` at its
coarse size (115 000 cells; `COARSE=0 ./Allrun` runs the full size, hours);
the mixer is `examples/common/mixer2D`. The steps they share are in
`examples/common/lib.sh`.

## Case studies — validated campaigns on large sources

| tutorial | what it is | needs |
|---|---|---|
| [`squareCylinderFace`](squareCylinderFace) | the square-cylinder LES of the 1.1 article: modes 1, 2 and 3 (`testcases/`, with the knobs `M3RULE`, `REFINE`, `PLANES`, `STRIDE`) and the 12 s validation | hours at the full size |
| [`swirlBandAMI`](swirlBandAMI) | the Timisoara swirl generator (cylindrical windows, kOmegaSSTSAS, LDV-validated source) | the validated source case (2.7 million cells) |
| [`francis99BEP`](francis99BEP) | the Francis-99 turbine at the best efficiency point: rotating and co-rotating windows on the runner, the cone and the draft tube | the source case (`Allfetch`), 32 processors |

## Tests

Test cases and validators are in `../tests` (see `../tests/README.md`).
