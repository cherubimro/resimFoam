# UFR2-02: Flow Around a Square Cylinder

LES simulation of flow around a square cylinder at Re = 22,000.

## Acknowledgments

The mesh generation script (`system/blockMeshDict (#eval parametrized)`) and case setup are based on the original work by **Niklas Nordin** for the ERCOFTAC Classic Collection Database.

## Test Case Description

This is ERCOFTAC UFR2-02 / Case 043 from the Classic Collection Database:
- **Geometry**: Square cylinder (D = 0.04 m) in cross-flow
- **Reynolds number**: Re = 22,000 (based on cylinder width and inlet velocity)
- **Inlet velocity**: U = 0.54 m/s
- **Kinematic viscosity**: nu = 9.82e-7 m²/s
- **Domain**: 1.36 m (L) × 0.56 m (W) × 0.392 m (H)

## Reference

Lyn, D.A., Einav, S., Rodi, W., Park, J.-H. (1995)
*"A laser-Doppler velocimetry study of ensemble-averaged characteristics of the turbulent near wake of a square cylinder"*
J. Fluid Mech. 304, 285-319

## Running the Case

```bash
# Build resimFoam first (from the repository root)
./Allwmake

# Then run the case
cd tutorials/squareCylinderFace/case
./Allrun
```

## Mesh Generation

The mesh is made by `blockMesh` from the parametrized dictionary checked in
at `system/blockMeshDict` (the parameters are `#eval` expressions at its top;
no script is needed):

- D = 0.04 (cylinder width)
- H1 = 0.392 (domain height)
- L1 = 0.4 (inlet to cylinder centre)
- L2 = 1.36 (total domain length)
- W = 0.56 (domain width)
- delta = 0.001 (cell size next to the cylinder)

## Using the window extraction

This directory is only the source case. The turnkey chains (extraction,
`resimInit`, replay, checks) for the three modes are in `../testcases/`, and
the one-command functional test is `../Alltest`. By hand:

1. add a `resimExtract` function object to `system/controlDict` (the
   commented block there; `../windows/extraction-box.dict` is the one the
   test cases use);
2. run the source with the extraction enabled;
3. in the store directory: `resimInit -sourceCase <this case> ...` (see
   `resimInit -help` and `../testcases/README.md` for the mode-specific
   options);
4. run the replay (`pimpleFoam`, or `pimpleFoamPrecise` where needed).

## Turbulence Model

- LES with the sigma subgrid-scale model (`constant/turbulenceProperties`)
- Cube root volume delta
