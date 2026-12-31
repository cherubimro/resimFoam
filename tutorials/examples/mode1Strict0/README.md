# Mode 1, the exact replay (strict 0)

A replay that reproduces the source exactly (difference 0.0 on U, p and nut at every step): the
source and the window both run `pimpleFoamPrecise` with direct (MUMPS) solves, and the window takes
the source's band values at every step. `resimCompare` checks the pair and the chain.

Case: the square cylinder of `tutorials/squareCylinderFace` at the coarse size (115 000 cells; `COARSE=0`: the full size, hours), the source 0 -> 0.03 s recording a window 0.02 -> 0.03 s.

## The settings that make the example

- `pimpleFoamPrecise` with MUMPS (PETSc) for the source member and the window
- this example: 30 steps (`TEND=0.003`; the testcase: 100)

## Run

    source <OpenFOAM>/etc/bashrc        # resimFoam built: ./Allwmake at the repository root
    ./Allrun                            # about 10 minutes on one core; ./Allclean removes what it wrote

`Allrun` prints each step and ends with `PASS` or `FAIL`; the logs are next to the cases it writes
(`log.*`). The probes of the replay are compared with the source at three points of the window (`../common/probes.dict`).
