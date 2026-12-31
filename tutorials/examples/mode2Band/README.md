# Mode 2, the band

The window keeps three layers of source cells around it (the band, cellZone `ghostCells`); the
band constraints (`./fvOptions`) hold U and p of the band cells to the store, time-interpolated,
with a 1 cm sponge. `resimCompare -zones` reports the band and the interior separately.

Case: the square cylinder of `tutorials/squareCylinderFace` at the coarse size (115 000 cells; `COARSE=0`: the full size, hours), the source 0 -> 0.03 s recording a window 0.02 -> 0.03 s.

## The settings that make the example

- source: `extractGhostCells true; nGhostLayers 3;` (in `windows/controlDict.Alltest`)
- `resimInit -ghostCells -nGhostLayers 3 -initialFields "(U p nut)" -overwrite`
- `system/fvOptions`: `vectorResimBandConstraint` (U), `scalarResimBandConstraint` (p)
- replay: `pimpleFoamPrecise`

## Run

    source <OpenFOAM>/etc/bashrc        # resimFoam built: ./Allwmake at the repository root
    ./Allrun                            # about 6 minutes on one core; ./Allclean removes what it wrote

`Allrun` prints each step and ends with `PASS` or `FAIL`; the logs are next to the cases it writes
(`log.*`). The probes of the replay are compared with the source at three points of the window (`../common/probes.dict`).
