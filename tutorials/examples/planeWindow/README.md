# A window bounded by cut planes

The window is given by its cut planes, not a box: with one plane (`PLANES=1`, the default here)
it is everything downstream of x = 0.10, and keeps the source's outlet, side and lower/upper
patches with their conditions (`resimInit -rebuildMesh` classifies them and copies their values
face by face). `PLANES=2` gives a slab between x = 0.10 and x = 0.45.

Case: the square cylinder of `tutorials/squareCylinderFace` at the coarse size (115 000 cells; `COARSE=0`: the full size, hours), the source 0 -> 0.03 s recording a window 0.02 -> 0.03 s.

## The settings that make the example

- source: `planes ( ((0.10 0 0) (-1 0 0)) );` in the resimExtract dictionary
- `resimInit ... -mode3BC -lInf 0.04 -rebuildMesh`
- replay: stock `pimpleFoam`

## Run

    source <OpenFOAM>/etc/bashrc        # resimFoam built: ./Allwmake at the repository root
    ./Allrun                            # about 6 minutes on one core; ./Allclean removes what it wrote

`Allrun` prints each step and ends with `PASS` or `FAIL`; the logs are next to the cases it writes
(`log.*`). The probes of the replay are compared with the source at three points of the window (`../common/probes.dict`).
