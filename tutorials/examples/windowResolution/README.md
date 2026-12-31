# A window finer or coarser than the source

From one store, the window is built once refined (each cell cut in eight) and once coarsened
(groups of 2 x 2 x 2 cells joined). The face conditions read the store through the surface recipe:
the tables are interpolated onto the finer or coarser faces at run time.

Case: the square cylinder of `tutorials/squareCylinderFace` at the coarse size (115 000 cells; `COARSE=0`: the full size, hours), the source 0 -> 0.03 s recording a window 0.02 -> 0.03 s.

## The settings that make the example

- `resimInit ... -mode3BC -lInf 0.04 -refineLevel 1`
- `resimInit ... -mode3BC -lInf 0.04 -coarsenLevel 1`
- replay: stock `pimpleFoam`

## Run

    source <OpenFOAM>/etc/bashrc        # resimFoam built: ./Allwmake at the repository root
    ./Allrun                            # about 10 minutes on one core; ./Allclean removes what it wrote

`Allrun` prints each step and ends with `PASS` or `FAIL`; the logs are next to the cases it writes
(`log.*`). The probes of the replay are compared with the source at three points of the window (`../common/probes.dict`).
