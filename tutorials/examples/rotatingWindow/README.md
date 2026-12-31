# A rotating window

The window is a ring inside the rotor of a 2D mixer (the case in `../common/mixer2D`); it turns
with the rotor. The source records its rotation (`frameAngles true`); `resimInit` prepares the
rigidly moving window from it, and the replay moves the window mesh as the source moved it. The
internal face, the recommended rule on rotating windows. Then the replay against the source cell by
cell.

Case: the 2D mixer of `../common/mixer2D` (3072 cells), 30 source steps.

## The settings that make the example

- source: `cellZone ringWin; frameAngles true;` in the resimExtract dictionary
- `resimInit -mode3BC -mode3InternalFaceBC -lInf 0.02 -startTimePoints`
- replay: `pimpleFoamPrecise`

## Run

    source <OpenFOAM>/etc/bashrc        # resimFoam built: ./Allwmake at the repository root
    ./Allrun                            # about 2 minutes on one core; ./Allclean removes what it wrote

`Allrun` prints each step and ends with `PASS` or `FAIL`; the logs are next to the cases it writes
(`log.*`). The comparison is printed at the end.
