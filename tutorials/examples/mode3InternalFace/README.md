# Mode 3, the internal face (the new rule of 1.2)

Each window face is computed as the source computed it, as an internal face between the window
cell and the source's cell outside (the neighbour tables `nbrU`, `nbrp`, `nbrnut`, `nbrDistance`,
`nbrPoints` that `resimExtract` 1.2 records by default). The recommended rule on rotating and
co-rotating windows.

Case: the square cylinder of `tutorials/squareCylinderFace` at the coarse size (115 000 cells; `COARSE=0`: the full size, hours), the source 0 -> 0.03 s recording a window 0.02 -> 0.03 s.

## The settings that make the example

- `resimInit ... -mode3BC -lInf 0.04 -mode3InternalFaceBC`
- replay: `pimpleFoamPrecise` (it gives the face flux of the pressure equation to the condition)

## Run

    source <OpenFOAM>/etc/bashrc        # resimFoam built: ./Allwmake at the repository root
    ./Allrun                            # about 6 minutes on one core; ./Allclean removes what it wrote

`Allrun` prints each step and ends with `PASS` or `FAIL`; the logs are next to the cases it writes
(`log.*`). The probes of the replay are compared with the source at three points of the window (`../common/probes.dict`).
