# Third-party notices

resimFoam is free software licensed under the **GNU General Public License v3**
(see [`COPYING`](COPYING)), Copyright (C) 2024-2026 Alin-Adrian Anton
<alin.anton@upt.ro>.  It builds on OpenFOAM and links several numerical
libraries.  Their copyrights and licenses are acknowledged below; all are
compatible with resimFoam's GPLv3.

## OpenFOAM — the base framework (GPLv3)

resimFoam is an OpenFOAM application: it compiles against the OpenFOAM libraries
and follows OpenFOAM's runtime conventions.  OpenFOAM (ESI / OpenCFD line,
<https://www.openfoam.com>) is distributed under the GNU General Public License
v3 — the same license as resimFoam.

A subset of files are **derivatives of OpenFOAM source** (copied and then
modified) and therefore retain OpenFOAM's copyright *in addition to* resimFoam's:

- `applications/pimpleFoamPrecise/` — `pimpleFoamPrecise.C`, `pEqn.H`, `UEqn.H`,
  `createFields.H`, `correctPhi.H`, `setRDeltaT.H` derive from OpenFOAM's
  `pimpleFoam` solver and its includes:

  > Copyright (C) 2011-2017 OpenFOAM Foundation
  > Copyright (C) 2019 OpenCFD Ltd.

All other resimFoam source files are original work: they use OpenFOAM base
classes and the runtime-selection framework (the mandatory boundary-condition,
fvOption and functionObject scaffolding) but are not copied from OpenFOAM.

## Linked libraries

These are **linked** at build/run time (via PETSc), not copied into the resimFoam
sources, so they do not affect resimFoam's file-level copyright — but their
notices are retained here as their permissive licenses require.

| library | role in resimFoam | license | copyright holders |
|---|---|---|---|
| **PETSc** | direct/iterative linear solves (`directSolve.H`) | BSD-2-Clause | (C) 1991-2025 UChicago Argonne, LLC and the PETSc Developers and Contributors |
| **MUMPS** | sparse direct factorization (the strict-0 path) | CeCILL-C | (C) 1991-2026 CERFACS, CNRS, ENS Lyon, INP Toulouse, Inria, Univ. Bordeaux |
| **OpenBLAS** | dense BLAS kernels | BSD-3-Clause | OpenBLAS contributors; GotoBLAS (C) 2009-2010 The University of Texas at Austin |
| **ScaLAPACK** | dense parallel LA (a MUMPS dependency) | BSD-3-Clause (modified) | (C) 1992-2025 Univ. of Tennessee, UC Berkeley, Univ. of Colorado Denver, and NAG Ltd |
| **libsodium** | *optional* store encryption, compile-gated by `FOAM_USE_SODIUM` | ISC | (C) 2013-2025 Frank Denis and contributors |

All five are permissive (BSD / ISC) or explicitly GPL-compatible (MUMPS's
CeCILL-C), so linking them into GPLv3 resimFoam is compliant.  The full license
texts ship with each library in its own distribution.

libsodium is optional: the sealed-box encryption in
`src/resimFoam/codec/sodiumCrypto.{H,C}` compiles to no-ops unless the build sets
`FOAM_USE_SODIUM` (and links `-lsodium`).
