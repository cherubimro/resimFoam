# libresimFastBC — movingWallVelocityFast

Drop-in replacement for the stock `movingWallVelocity` boundary condition
(OpenFOAM v2512) found while profiling the Francis-99 time step
(`applications/pimpleFoamStepProf`): `movingWallVelocity::Uwall()` calls
`fvc::meshPhi(U)`, which for the `backward` ddt scheme builds a complete
surfaceScalarField of the mesh (`coefftn_0*mesh.phi() - coefft0_00*mesh.phi().oldTime()`,
48.7 M faces here) and then slices the patch out of it.  `updateCoeffs()`
runs for every patch of the field at each `U.correctBoundaryConditions()`
(6 per step) and at the construction of the first `fvMatrix` of U after it
(`fvMatrix` constructor; 3 per step, inside `fvm::ddt(U)`).  With 32
`movingWallVelocity` patches per rank that is 288 full-mesh surface fields
per step: 10.5 s (`U.correctBoundaryConditions`) + 5.3 s (`fvm::ddt(U)`) of
a 133.6 s step in the measurement run (16 ranks), about 12 % of the step
and 30 % of the explicit work.

`movingWallVelocityFast` evaluates the same per-face expression on the patch
slices of `mesh.phi()` and `mesh.phi().oldTime()` with the coefficients of
`backwardDdtScheme` (`deltaT0 = GREAT` while `timeIndex < 2`), or takes the
slice of `mesh.phi()` for `Euler`; for any other ddt scheme it falls back to
the stock full-field evaluation.  The values are therefore identical to the
bit for the two handled schemes.

Build: `wmake libso src/resimFastBC`.  Use: `libs ("libresimFastBC.so");` in
`controlDict` and `type movingWallVelocityFast;` instead of
`type movingWallVelocity;` in the `U` (and `U_0`) files, nothing else.

## Test (v1.2)

`tests/validate-rigid-rotor.sh` runs the library against the stock classes on
the 2D rotor / guide-vane mixer of `multiMotionWindow` (20 steps, serial and on
4 ranks) and compares U, p and the points field by field; on 2026-11-30 all 14
checks passed (equal to the bit, the rigid geometry within 6e-14).
