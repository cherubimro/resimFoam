# Mode 3, variant C (the default rule of 1.2)

The window has no band: its faces carry the store's tables. `resimInit -mode3BC` writes
`resimValue` on the faces of U and `resimPressure` (a Robin condition with the stored pressure
gradient) on those of p. Variant C: on an outflow face the velocity comes from the window cell
(`outflowMemory false`), on an inflow face from the store.

Case: the square cylinder of `tutorials/squareCylinderFace` at the coarse size (115 000 cells; `COARSE=0`: the full size, hours), the source 0 -> 0.03 s recording a window 0.02 -> 0.03 s.

## The settings that make the example

- `resimInit -initialFields "(U p nut)" -overwrite -mode3BC -lInf 0.04`
- replay: stock `pimpleFoam`

## Run

    source <OpenFOAM>/etc/bashrc        # resimFoam built: ./Allwmake at the repository root
    ./Allrun                            # about 5 minutes on one core; ./Allclean removes what it wrote

`Allrun` prints each step and ends with `PASS` or `FAIL`; the logs are next to the cases it writes
(`log.*`). The probes of the replay are compared with the source at three points of the window (`../common/probes.dict`).
