# multiMotionWindow — resimExtract on a `dynamicMultiMotionSolverFvMesh` source

Gated testcase (verdict line `TESTCASE multiMotionWindow: PASS/FAIL`) for
the multi-zone rotation detection of `resimExtract`, the layout of the
rotor / guide-vane turbine sources: one `solidBody rotatingMotion` zone
(the runner), one `displacementLaplacian` zone (the guide vanes), static
remainder.  Mesh: the 2D mixer of `explicitAMIMixer2D` (3072 cells, rotor
zone `r<0.06` behind an AMI, scale 0.1), 6 source steps of `pimpleFoam`,
`omega -34.8287433552476` (15 significant digits — the
header records it at max_digits10, i.e. `-34.828743355247603`, the same
double).

    source $WM_PROJECT_DIR/etc/bashrc        # OpenFOAM v2512
    wmake libso src/resimFoam; wmake applications/resimRotorFrame
    cd tests/multiMotionWindow && ./Allrun      # ~2 min serial + 4 ranks

Knobs: `RESIM_LIB` (dir of the library under test, default
`$FOAM_USER_LIBBIN`), `BASE_LIB` (dir of a baseline library: (d) then
compares the stores byte for byte), `NP` (ranks for (e), 2 or 4),
`ROTORFRAME` (the `resimRotorFrame` binary).

| gate | window | expectation |
|---|---|---|
| (a)  | `cellZone rotorWin` (inside the rotor) | frame block: omega bit-exact, `theta0 == (t-0)*omega` as `rotatingMotion` forms it, axis/origin, `cellZone rotor`; `resimRotorFrame` consumes the store |
| (a2) | + explicit matching `frame{}` | accepted (bit-exact) |
| (a3) | + explicit `omega -34.83` | `FatalIOError` |
| (b)  | `cylinder` in the static stator | no frame block, no error |
| (c1) | `cellZone straddle2` (rotor + baffleRing) | `FatalError`: spans several motion entries |
| (c2) | `cellZone straddle1` (rotor + static) | `FatalError`: only partly inside |
| (c3) | `cellZone bandLeave` (band leaves its zone) | `FatalError`: ghost band leaves the zone |
| (d)  | legacy top-level `solidBody` layout | header byte-identical to the multi layout and to `BASE_LIB` (whole store `diff -r` empty) |
| (e)  | (a) and (c2) on `NP` ranks | same frame block, same census as serial |

`tools/cellSetPerProc.py` builds the per-processor cellSets of a window given
as a list of cell labels of the undecomposed mesh; since 1.2 `resimExtract`
also reads such a list directly (`cellZone <name>; zoneFile "<file>";`).
