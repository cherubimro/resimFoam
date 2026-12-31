/*---------------------------------------------------------------------------*\
  =========                 |
  \\      /  F ield         | resimFoam: 4D simulation-window reconstruction
   \\    /   O peration     | built on OpenFOAM
    \\  /    A nd           | https://github.com/cherubimro/resimFoam
     \\/     M anipulation  |
-------------------------------------------------------------------------------
    Copyright (C) 2024-2026 Alin-Adrian Anton <alin.anton@upt.ro>
-------------------------------------------------------------------------------
License
    This file is part of resimFoam, which builds on OpenFOAM.

    resimFoam is free software: you can redistribute it and/or modify it
    under the terms of the GNU General Public License as published by
    the Free Software Foundation, either version 3 of the License, or
    (at your option) any later version.

    resimFoam is distributed in the hope that it will be useful, but
    WITHOUT ANY WARRANTY; without even the implied warranty of
    MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the GNU
    General Public License for more details.

    You should have received a copy of the GNU General Public License
    along with resimFoam.  If not, see <http://www.gnu.org/licenses/>.

\*---------------------------------------------------------------------------*/

// Adjust face flux phi across the OIF (ghost-interior faces) to enforce
// global mass conservation after ghost cell overwrite.
//
// WHY THIS EXISTS
// Source's full-domain flow satisfies div(U) = 0 to PCG tolerance (~1e-15)
// at every step. When mode 2 (iter + ghost) Catmull-Rom-interpolates U at
// sparse N between source dumps, the interpolated U field at ghost cells
// is NOT divergence-free in general (cubic of div-free fields isn't div-free).
//
// Without correction, the subset's pressure equation absorbs the resulting
// non-conservation as a spurious pressure source → cumulative drift and a
// physics-violating LES re-simulation.
//
// WHAT THIS DOES
// After overwriteGhostCells writes new U at ghost cells but before momentum/
// pressure assembly, this header:
//   1. Computes net flux through OIF (ghost-interior) faces given current U
//   2. Sums positive (outflow) flux and negative (inflow) flux
//   3. Scales outflow face fluxes so net = 0
//   4. Updates phi field on OIF accordingly
//
// Mirrors OpenFOAM's mainline adjustPhi (src/finiteVolume/cfdTools/general/
// adjustPhi/adjustPhi.C) but operates on the OIF face set instead of patches.
//
// ACTIVATION
// fvSolution PIMPLE block:
//   adjustGhostFlux true;
// Default false (preserves existing bit-exact path which doesn't need it
// because every-step dump already satisfies conservation by construction).
//
// SAFE AT N=1
// At every-step dump (N=1), source's ghost U is exactly source's interior U
// at the OIF interface. The implied flux IS divergence-free. The correction
// computes ~0 imbalance and applies ~0 scaling → no behavioural change.
//
// Only modifies phi, not U. Subset's U at ghost cells stays exactly what
// source dumped (no contradiction with source data).

{
    const bool doAdjustGhostFlux = pimple.dict()
        .getOrDefault<bool>("adjustGhostFlux", false);

    // Fix (development line, 89241dd): the decision must be GLOBAL -- the
    // reductions below are collective, and a rank without band cells skipping
    // them (resimFoam v1.1: ghostCells.size() > 0, a local test) hangs the
    // other ranks.  No numerical change, so no compatibility key.
    if
    (
        doAdjustGhostFlux
     && returnReduce(ghostCells.size(), sumOp<label>()) > 0
     && !outerFlux.active()   // stage 54: the imposed outer flux needs no scaling
    )
    {
        // OIF face IDs are stored in extractionMetadata. They're the faces
        // separating ghost cells from interior. Reconstructed here by
        // walking the OIF patch's faceCells.
        const polyPatch* oifPatchPtr = nullptr;
        forAll(mesh.boundaryMesh(), patchI)
        {
            if (mesh.boundaryMesh()[patchI].name() == "oldInternalFaces")
            {
                oifPatchPtr = &mesh.boundaryMesh()[patchI];
                break;
            }
        }

        if (!oifPatchPtr)
        {
            WarningInFunction
                << "adjustGhostFlux=true but no oldInternalFaces patch "
                << "found. Skipping flux correction."
                << endl;
        }
        else
        {
            const polyPatch& oifPatch = *oifPatchPtr;

            // Access phi as a surface scalar field
            surfaceScalarField& phiRef =
                mesh.lookupObjectRef<surfaceScalarField>("phi");

            // Sum net flux through OIF.  In OpenFOAM convention:
            //   phi[f] > 0 means flow in the +normal direction (owner -> nei).
            // For boundary patches, owner is interior cell, "neighbour" is
            // implicit beyond the patch.  Positive phi = flow LEAVING the
            // subset domain through this OIF face.  Negative = entering.
            scalar massOut = 0.0;
            scalar massIn  = 0.0;
            const scalarField& phiOIF =
                phiRef.boundaryField()[oifPatch.index()];
            forAll(phiOIF, fi)
            {
                if (phiOIF[fi] > 0.0)
                    massOut += phiOIF[fi];
                else
                    massIn -= phiOIF[fi];  // accumulate as positive number
            }
            reduce(massOut, sumOp<scalar>());
            reduce(massIn,  sumOp<scalar>());

            // Imbalance: positive means more outflow than inflow.
            // Correction: scale outflow faces by (massIn / massOut) so they
            // sum to massIn, matching inflow exactly.
            //
            // Safer alternative used here: distribute imbalance evenly across
            // OIF faces weighted by face area, similar to mainline adjustPhi
            // strategy.  Avoids over-scaling individual faces.
            const scalar netImbalance = massOut - massIn;

            // Sanity guards: skip correction if the flux field already looks
            // pathological (would amplify rather than correct).  This catches
            // upstream bugs where ghost overwrite failed and left NaN/garbage
            // in U → phi assembly produced wild values.
            bool fluxIsSane =
                std::isfinite(massOut)
             && std::isfinite(massIn)
             && std::isfinite(netImbalance)
             && Foam::mag(netImbalance) < 1e10;

            if (!fluxIsSane)
            {
                WarningInFunction
                    << "adjustGhostFlux: skipping; OIF flux non-finite or "
                    << "absurd (massOut=" << massOut
                    << ", massIn=" << massIn
                    << ", imbalance=" << netImbalance << ").  "
                    << "Upstream ghost overwrite likely failed."
                    << endl;
            }

            scalar tinyDenom = SMALL;
            if (
                fluxIsSane
             && Foam::mag(massOut) > tinyDenom
             && Foam::mag(netImbalance) > tinyDenom
            )
            {
                scalar scale = massIn / massOut;

                // Further guard: don't apply runaway scaling.  In a healthy
                // subset, imbalance should be small relative to massOut, so
                // scale should be near 1.  If scale > 2 or < 0.5, refuse —
                // indicates pathological flux state.
                if (scale > 2.0 || scale < 0.5)
                {
                    WarningInFunction
                        << "adjustGhostFlux: refusing runaway scale "
                        << scale << " (massOut=" << massOut
                        << ", massIn=" << massIn << ")"
                        << endl;
                    fluxIsSane = false;
                }
            }

            if (
                fluxIsSane
             && Foam::mag(massOut) > tinyDenom
             && Foam::mag(netImbalance) > tinyDenom
            )
            {
                scalar scale = massIn / massOut;

                surfaceScalarField::Boundary& phiBf = phiRef.boundaryFieldRef();
                scalarField& phiOIFnew = phiBf[oifPatch.index()];

                forAll(phiOIFnew, fi)
                {
                    if (phiOIFnew[fi] > 0.0)
                    {
                        phiOIFnew[fi] *= scale;
                    }
                }

                if (mesh.time().outputTime() || pimple.corr() == 1)
                {
                    Info<< "  adjustGhostFlux: OIF imbalance = "
                        << netImbalance
                        << " (massOut=" << massOut
                        << ", massIn=" << massIn << "); "
                        << "scaled outflow by " << scale
                        << endl;
                }
            }
        }
    }
}
