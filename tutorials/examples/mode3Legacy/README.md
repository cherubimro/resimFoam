# Mode 3 of resimFoam 1.1 (`-legacy`)

The published rule, bit for bit: the source records as 1.1 did (`resimLegacy true` in its
controlDict: no neighbour tables, the scalar normal gradients along the face normal) and
`resimInit -legacy` writes the 1.1 entries (`outflowMemory true`) and `resimLegacy true` into the
window's controlDict.

Case: the square cylinder of `tutorials/squareCylinderFace` at the coarse size (115 000 cells; `COARSE=0`: the full size, hours), the source 0 -> 0.03 s recording a window 0.02 -> 0.03 s.

## The settings that make the example

- source controlDict: `resimLegacy true;`
- `resimInit ... -mode3BC -lInf 0.04 -legacy`
- replay: stock `pimpleFoam`

## Run

    source <OpenFOAM>/etc/bashrc        # resimFoam built: ./Allwmake at the repository root
    ./Allrun                            # about 5 minutes on one core; ./Allclean removes what it wrote

`Allrun` prints each step and ends with `PASS` or `FAIL`; the logs are next to the cases it writes
(`log.*`). The probes of the replay are compared with the source at three points of the window (`../common/probes.dict`).
