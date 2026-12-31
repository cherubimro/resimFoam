# tests — the validators and test cases of resimFoam 1.2

Tests, not examples (the examples are in `tutorials/examples/`). Each script
prints PASS / FAIL / SKIP lines and a summary line, and exits 0 only when
every check passes.

## All of them with one command: `tests/Alltest`

```sh
tests/Alltest          # quick: unit tests, rigid rotor, encryption, multiMotionWindow,
                       #        corotWindowRefined, the mode-1 options, the rim face
                       #        (~5 min on 8 cores)
tests/Alltest -full    # and the four square-cylinder testcases at the coarse size, then
                       # the validators of the recipes, the codecs and the window tools
```

Every job runs in its own copy of `tests/`, `tutorials/` and the sources under
`WORK` (default `$TMPDIR/resim-alltest-<pid>`), so the repository is not
written; `-j N` sets the jobs at once (default: the cores, at most 8). The
summary lists every job with PASS, FAIL or SKIP; the exit status is 0 only
when none failed. On 2026-12-01 (8 cores) `tests/Alltest -full` ran
13 jobs in 5 minutes, all passed. They need OpenFOAM sourced, resimFoam built (`./Allwmake`)
and python3 with numpy; the paths of the testcase stores they read are
environment variables, documented at the head of each script.

| test | what it checks | needs |
|---|---|---|
| `unit/` (`unit/Allrun`) | unit tests of six parts: `spatialInterpolation2D`, the nine copies of the time interpolation, `resimGroupCoarsen`, `corotFrame`, `resimStoreTables.H`, `resimCompare` | `libresimFoam` built (no PETSc); small blocks made by `blockMesh` |
| `validate-recipes.sh` | the winner recipes of 1.1: `resimPotential -mant 12`, `resimQuantize`, `resimStatic` | the mode-2 and mode-3 testcases of `squareCylinderFace` |
| `validate-codecs.sh` | the unit tests of the codec core (`applications/resimCodec/test`) and `resimCodec3p`, `3n`, `2a` | the mode-2 and mode-3 (rule c and internal) testcases |
| `validate-window-tools.sh` | `resimWindowPhi`, `resimOuterMap`, `resimInletOutlet`, `resimUpwindValue`, face by face | the same, the mode-2 one with `extractOuterFlux true` |
| `validate-rigid-rotor.sh` | `libresimRigidRotor`, `libresimFastBC` against the stock classes | nothing (the 2D mixer of `tutorials/examples/common/mixer2D`) |
| `validate-crypto.sh` | the store encryption (round trip, wrong key refused) | a build with `FOAM_USE_SODIUM=1` |
| `validate-mode1-options.sh` | `PIMPLE directFactorReuse false` and `directSolverCensus true` (the replay the same to the bit), the `resimCompare` options and refusals | `pimpleFoamPrecise`; runs the example `mode1Strict0` (about a minute) |
| `validate-rim-face.sh` | the exact outflow face value of the internal-face rim (`resimInternalFace`) against OpenFOAM's own convection scheme on the same face of the source (`resimRimFaceCheck`), nine schemes, three stops and a control; the pressure's face value and normal gradient against the source's interpolation and `snGrad` | `resimRimFaceCheck`; runs its own coarse square cylinder (about 4 min on one core) |
| `corotWindowRefined/` | the rotating-window tools: a co-rotating window, refined or coarsened, against the rotating replay | `pimpleFoamPrecise` |
| `multiMotionWindow/` | the rotation detection of `resimExtract` on a multi-motion source | nothing |

`codec-check.py`, `window-check.py` and `rim-face-cmp.py` are the frame and
face comparisons the scripts use. Results of the runs of 2026-11-30: `CHANGELOG.md`.

## Validating the codecs (v1.2)

`tests/validate-codecs.sh` builds and runs the unit tests of the codec core
(`applications/resimCodec/test/unitCodecCore.C`, plain C++, no OpenFOAM) and
checks `resimCodec3p`, `resimCodec3n` and `resimCodec2a` on the stores of the
square-cylinder testcases, each on a property, not a golden file: the coding
is deterministic; the decoded tables keep the store's header and footer
bytes; tables not coded are copied unchanged; the block-float error bounds
hold (node p of 3p, band p of 2a); gradU of 3p keeps every sign and gradp is
the time mean; the net flux of the decoded 3p velocity equals the true one
with the correction on (and not without it); the lossless-knot null control
of 3n is exact; 16 bits come close to lossless (2a: to the lossless
vector-potential reconstruction); `-everyStep` writes every frame; damaged
sidecars and other knot options are refused; the window replays from the
decoded 3p and 3n stores (the probe deviations from the plain replay are
printed, the pressure ones with the coded tables are large, see the
CHANGELOG). Run the testcases first (the two mode-3 rules in two copies):

```sh
( cd tutorials/squareCylinderFace/testcases/mode2-band  && COARSE=1 ./Allrun )
( cd tutorials/squareCylinderFace/testcases/mode3-shell && COARSE=1 ./Allrun )
cp -a tutorials/squareCylinderFace/testcases/mode3-shell /some/m3i
( cd /some/m3i && COARSE=1 M3RULE=internal ./Allrun )
M3I=/some/m3i bash tests/validate-codecs.sh     # exits 0 iff every check passes
```

On 2026-11-30 (32 cores): 51 unit checks and 37 codec checks pass (52 unit checks since 2026-12-01),
about 5 minutes after the testcases (6 to 7 minutes each, side by side).

## System tests of the window tools (v1.2)

`tests/validate-window-tools.sh` checks four parts that no testcase uses, on
the windows of the square-cylinder testcases, face by face
(`tests/window-check.py` reads the replays, written in ASCII with 17 digits):

| part | property |
|---|---|
| `resimWindowPhi` | every window face found in the source, no orientation disagreement, the mapped flux has the source's continuity on the same cells; the window replays from it |
| `resimOuterMap` | every outer face mapped by position, no store face twice; with the map the replay's flux on the outer faces is the store's outer flux exactly |
| `resimInletOutlet` (`resimInit -inletOutletBC`) | after the replay an inflow face carries the store's value, an outflow face its cell's value |
| `resimUpwindValue` (nut from the neighbour tables) | the same, by valueFraction 0 / 1, which follows the sign of phi |

It needs the mode-2 testcase extracted with `extractOuterFlux true`, the
mode-3 testcase (rule c) and a copy of it run with `M3RULE=internal`; the
commands are at the head of the script. On 2026-11-30: 13 of 13 pass,
7 minutes after the testcases. `-inletOutletBC` sets p and nut to zero
gradient on the rim: the pressure there is not the source's (the probes
differ from the rule-c replay by 1.7 times the pressure fluctuation).

## Validating the winner recipes

`tests/validate-recipes.sh` exercises the three recipe tools on real testcase
stores, gating each on a deterministic property of the **winner config only**
(not a mantissa sweep):

| tool / config | property gated |
|---|---|
| `resimPotential -mant 12` (A12) | `div(U)` of the reconstruction stays at machine zero (< 1e-9), and `>> ` better than direct float32 flux rounding — the divergence lock that makes A load-bearing |
| `resimQuantize` p8 / U6 / p3 | block-float is a true projection: lossy (store changes) yet idempotent (re-quantize is byte-identical) |
| `resimStatic` gradU / gradp | every frame becomes the one time-mean field (a second pass reports exactly zero fluctuation) |

Run the mode-2 and mode-3 testcases first (they produce the cell-layers-band and rim
stores), then:

```sh
sh tests/validate-recipes.sh          # exits 0 iff every gate passes
```

It is non-destructive (quantize/static run on scratch copies; potential uses the
read-only `-report` path).  `resimStatic` is deliberately NOT full-file
idempotent — a second pass shifts the mean by ~1 ULP (FP re-accumulation) and
rewrites a per-frame header — so the gate is "every frame's data equals the
time-mean", which is the property the recipe actually relies on.

## Validating the store encryption

`tests/validate-crypto.sh` exercises the optional `sodiumCrypto` sealed-box store
encryption (`applications/resimCryptoTest`). It needs a **`FOAM_USE_SODIUM=1`**
build (libsodium-dev); without it `resimCryptoTest` exits 2 and the wrapper SKIPs
(the encryption is compiled to no-ops). Gates:

| gate | check |
|---|---|
| round-trip | keygen + base64 + encrypt + decrypt recover the plaintext **byte-for-byte** |
| confidentiality | decrypt with the WRONG key is refused (hard-abort; run as a `-wrongkey` subprocess whose non-zero exit is the pass) |

```sh
export FOAM_USE_SODIUM=1 && ./Allwmake     # build with libsodium
sh tests/validate-crypto.sh                # exits 0 iff both gates pass
```

The container recipes (`container/`) build with `FOAM_USE_SODIUM=1` by default;
Spack sets it at the `Allwmake` step (see `spack/README.md`).

## The options of the mode-1 pipeline

`tests/validate-mode1-options.sh` runs the example `mode1Strict0` (30 steps,
the coarse size) when it has not been run, then checks what no example sets.
Without the factor reuse every MUMPS call factors again and the replay is
the same to the bit at its end (U, p, nut, phi); with the census on, one line
per call names the reused calls and the MUMPS statistics are printed, the
replay again the same to the bit; the calls of the two runs agree (on
2026-12-01: 270 factorizations without reuse = 180 + 90 reused with it).
For `resimCompare`: an explicit `-time`, the default fields `(U p)`,
`-chain -zones`, the ASCII reader (the re-run converted to ASCII with 17
digits compares exactly 0.0 against the binary window), a pressure changed
by 1e-13 is found (exit 1), and nine refusals with exit 2 (a time or a field
that is not there, `-dump` without `-chain`, `-chain` without `-dump` or with
a dump that is not there, `-writeSourceZone` without `-window`, no
`-source`, a case that is not there, a window with no `sourceCellMap`).
26 of 26 pass.

## The rim face (internal-face rule of mode 3)

`tests/validate-rim-face.sh` runs the tutorial square cylinder at dx 0.003
(115k cells) for 30 steps from rest, then four 7-step sources that extract
every step, one per kind of neighbour-gradient table the store can hold
(none, `nbrGradMagSqrU`, `nbrGradU`, `nbrGaussGradU`), and a window from each
store with `resimInit -mode3BC -mode3InternalFaceBC`.  At the window's start
time `resimRimFaceCheck` gives, on every outflow face of the rim, the
window's face value and the face value of `div(phi,U)`'s scheme on the same
face of the source.  Nine schemes must agree to rounding (below 1e-12 of the
largest value): limitedLinear 0.95, linearUpwind, vanLeer, QUICK,
filteredLinear2 1 0, limitedCubic 1, filteredLinear2V 1 0, limitedCubicV 1,
cubic.  Three that the store cannot serve must stop with the message naming
what is missing (cubic and filteredLinear on the store without tables,
midPoint), and the window with linear against the source with upwind must
differ.  The pressure has no convection scheme: it enters the solver
through its face value (the Gauss gradient) and its normal gradient (the
Laplacian), so on every rim face these two are compared with the source's
`interpolate(p)` and `snGrad(p)` on the same face (`resimRimFaceCheck
-faceFields "(p)"`).  The cubic family follows the OpenFOAM it is
built against (v2606 changed its face value); this is the test that finds
such a change.  The complete set (33 schemes) ran on 2026-12-09 on
OpenFOAM v2606: all at rounding (largest 9e-15).  The short test on
2026-12-09 (c1, OpenFOAM v2606, one core, 3.5 min): 20 of 20 pass, the
velocity at most 3.4e-14 of the largest value, the pressure's face value
8e-16 and its normal gradient 1.3e-14; with the library before the cubic
repair it fails on cubic, limitedCubic and limitedCubicV (4e-5 to 5e-4)
and passes the rest.
