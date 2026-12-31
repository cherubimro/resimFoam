# The store codecs

Two codecs of 1.2 on the mode-3 store, each followed by the replay from the decoded store:
`resimCodec3p` (variant C: U, p, gradU, gradp at knots every 5 steps; the replay interpolates in
time between them) and `resimCodec3n` (the internal face: U, p and the neighbour tables;
`-decode -everyStep` restores every frame). The sizes and the coding error of every table are
printed. The velocity follows the source closely; the pressure next to the faces is noisier than
from the plain store (CHANGELOG, Known limits), so it is reported, not gated. `resimCodec2a` (the
band of mode 2) is exercised by `tests/validate-codecs.sh`.

Case: the square cylinder of `tutorials/squareCylinderFace` at the coarse size (115 000 cells; `COARSE=0`: the full size, hours), the source 0 -> 0.03 s recording a window 0.02 -> 0.03 s.

## The settings that make the example

- `resimCodec3p -encode -knot 5 -node 25 -maxStep 100 -nodeBits 8 -remainder 6`, then `-decode -out <dir>`
- the face entries of the window: `allowTimeInterpolation true`
- `resimCodec3n -encode ...`, `-decode -check`, `-decode -everyStep -out <dir>`

## Run

    source <OpenFOAM>/etc/bashrc        # resimFoam built: ./Allwmake at the repository root
    ./Allrun                            # about 10 minutes on one core; ./Allclean removes what it wrote

`Allrun` prints each step and ends with `PASS` or `FAIL`; the logs are next to the cases it writes
(`log.*`). The probes of the replay are compared with the source at three points of the window (`../common/probes.dict`).
