# A co-rotating window

The rotating window of `rotatingWindow`, replayed instead on a static mesh in the frame that
turns with the rotor: `resimCorotCase` writes that case (the mesh at the start position, the
store's vector tables in the start-time basis, `corotWallVelocity`, `corotFrameProperties`) and
`pimpleFoamPrecise` adds the frame terms. `resimCorotCase -toAbsolute` turns the result back into
the fixed basis; it is compared with the rotating replay.

Case: the 2D mixer of `../common/mixer2D` (3072 cells), 30 source steps.

## The settings that make the example

- the rotating window as in `rotatingWindow`
- `resimCorotCase -from <rotating window> -to <co-rotating case>`
- replay: `pimpleFoamPrecise` (log: `corotFrame ACTIVE`)
- `resimCorotCase -toAbsolute`

## Run

    source <OpenFOAM>/etc/bashrc        # resimFoam built: ./Allwmake at the repository root
    ./Allrun                            # about 3 minutes on one core; ./Allclean removes what it wrote

`Allrun` prints each step and ends with `PASS` or `FAIL`; the logs are next to the cases it writes
(`log.*`). The comparison is printed at the end.
