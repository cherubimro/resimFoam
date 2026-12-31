# A warm start and the outer flux of a mode-2 window

`resimWindowPhi` writes the source's face flux at the start time into the window (the replay
starts with the source's corrected flux, not with the flux of U); `resimOuterMap` maps the band's
outer faces onto the store's outer-flux table, and `pimpleFoamPrecise` then imposes the source's
flux on those faces.

Case: the square cylinder of `tutorials/squareCylinderFace` at the coarse size (115 000 cells; `COARSE=0`: the full size, hours), the source 0 -> 0.03 s recording a window 0.02 -> 0.03 s.

## The settings that make the example

- source: `extractOuterFlux true;` in the resimExtract dictionary
- `resimWindowPhi -sourceCase ../../extraction/source`
- `resimOuterMap` (writes `constant/boundaryData/ghostOuterMap`)
- replay: `pimpleFoamPrecise`

## Run

    source <OpenFOAM>/etc/bashrc        # resimFoam built: ./Allwmake at the repository root
    ./Allrun                            # about 7 minutes on one core; ./Allclean removes what it wrote

`Allrun` prints each step and ends with `PASS` or `FAIL`; the logs are next to the cases it writes
(`log.*`). The probes of the replay are compared with the source at three points of the window (`../common/probes.dict`).
