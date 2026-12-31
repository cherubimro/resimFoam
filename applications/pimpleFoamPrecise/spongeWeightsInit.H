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

// spongeWeightsInit.H — variant B sponge weight init.
//
// Distance metric: NEAREST OIF face-centre distance (not bounding box).
//   The OIF patch sits on the box surface separating ghost shell from
//   the interior region.  A ghost cell at layer 1 (touching an OIF face)
//   has distance ≈ Δx/2.  A ghost cell at layer 3 has distance ≈ 2.5·Δx.
//   So sponge thickness should be a few cell widths (e.g. 0.010 m for
//   3.4 mm cells → spans about 3 layers cleanly).
//
// Relaxation: cubic Hermite  f(x) = 1 - 3x² + 2x³ for x∈[0,1]
//   f(0)=1, f'(0)=0  (smooth at outer edge, full source)
//   f(1)=0, f'(1)=0  (smooth at inner edge, full subset)

scalarField ghostSpongeWeight;
bool ghostSpongeActive = false;

if (useGhostCells && pimple.dict().getOrDefault<bool>("ghostSponge", false))
{
    ghostSpongeActive = true;

    const scalar spongeThickness =
        pimple.dict().getOrDefault<scalar>("ghostSpongeThickness", 0.010);
    const word spongeProfile =
        pimple.dict().getOrDefault<word>("ghostSpongeProfile", "cubicHermite");
    const scalar spongeMinWeight =
        pimple.dict().getOrDefault<scalar>("ghostSpongeMinWeight", 0.0);

    // Mode-3 single-layer ghost (2026-06-19): see GhostCellConstraint.C. When
    // true, all ghost cells get a uniform w = ghostSpongeMinWeight instead of
    // the degenerate range-normalized ramp (which collapses to w=1 hard
    // Dirichlet for a single layer). Default false ⇒ mode-2 unchanged.
    const bool singleLayerSponge =
        pimple.dict().getOrDefault<bool>("ghostSingleLayerSponge", false);

    Info<< "Sponge mode ACTIVE: thickness = " << spongeThickness
        << " m, profile = " << spongeProfile
        << ", minWeight = " << spongeMinWeight
        << ", singleLayer = " << singleLayerSponge << endl;

    const label oifPatchID = mesh.boundaryMesh().findPatchID("oldInternalFaces");
    if (oifPatchID < 0)
    {
        FatalErrorInFunction
            << "ghostSponge enabled but 'oldInternalFaces' patch not found"
            << exit(FatalError);
    }
    const polyPatch& oifPatch = mesh.boundaryMesh()[oifPatchID];
    // (a copy: polyPatch::faceCentres() returns a sub-field by value; a reference to it dangles)
    const vectorField localOifFaceCentres(oifPatch.faceCentres());

    // Parallel: gather all OIF face centres globally so each rank can
    // compute the true minimum distance, not just to its local OIF subset.
    List<vectorField> allOifFaces(Pstream::nProcs());
    allOifFaces[Pstream::myProcNo()] = localOifFaceCentres;
    Pstream::gatherList(allOifFaces);
    // gather-to-master then broadcast the full list to all ranks (was the
    // deprecated scatterList; a no-op single-process, so strict-0 unaffected).
    Pstream::broadcastList(allOifFaces);

    // Flatten the per-rank lists into one big global list.
    label nGlobalOif = 0;
    for (const vectorField& v : allOifFaces) nGlobalOif += v.size();
    vectorField oifFaceCentres(nGlobalOif);
    {
        label idx = 0;
        for (const vectorField& v : allOifFaces)
        {
            forAll(v, j) oifFaceCentres[idx++] = v[j];
        }
    }

    Info<< "Sponge: " << oifFaceCentres.size()
        << " OIF face centres (global)" << endl;

    const labelList& ghostCells = mesh.cellZones()["ghostCells"];
    const vectorField& cellCentres = mesh.cellCentres();

    // Pass 1: compute distance from each ghost cell to nearest OIF face.
    scalarField distToOIF(ghostCells.size());
    scalar maxDist = 0, minDist = GREAT;
    forAll(ghostCells, i)
    {
        const point& cc = cellCentres[ghostCells[i]];
        scalar dMin2 = GREAT;
        forAll(oifFaceCentres, f)
        {
            const vector d = oifFaceCentres[f] - cc;
            const scalar d2 = magSqr(d);
            if (d2 < dMin2) dMin2 = d2;
        }
        distToOIF[i] = Foam::sqrt(dMin2);
        if (distToOIF[i] > maxDist) maxDist = distToOIF[i];
        if (distToOIF[i] < minDist) minDist = distToOIF[i];
    }
    reduce(maxDist, maxOp<scalar>());
    reduce(minDist, minOp<scalar>());

    // Empirical normalization: outermost ghost cell (smallest distance) → w=1,
    // innermost ghost cell (largest distance) → w=0.  Use the actual observed
    // distance RANGE rather than user-supplied thickness — the 3-layer ghost
    // shell is typically only a few mm thick, much less than the default 10mm
    // thickness param assumed.
    //
    // The spongeThickness param now CLAMPS the effective range: if (maxDist -
    // minDist) > spongeThickness, only the inner spongeThickness portion of
    // the shell gets blended; outer parts get w=1.
    const scalar effRange = min(maxDist - minDist, spongeThickness);
    Info<< "Sponge effective relax range: " << effRange << " m (observed "
        << minDist << " → " << maxDist << ", thickness cap "
        << spongeThickness << ")" << endl;

    // Mode-3 single-layer: uniform partial-Dirichlet weight, skip the ramp.
    if (singleLayerSponge)
    {
        ghostSpongeWeight.setSize(ghostCells.size(), spongeMinWeight);
        Info<< "Sponge: singleLayerSponge ON ⇒ uniform w = "
            << spongeMinWeight << " over "
            << returnReduce(ghostCells.size(), sumOp<label>())
            << " ghost cells" << endl;
    }
    else
    {
    ghostSpongeWeight.setSize(ghostCells.size());
    label nLayer1 = 0, nMid = 0, nLayer3 = 0;
    forAll(ghostCells, i)
    {
        // x = 0 at outermost ghost (smallest dist), x = 1 at innermost.
        scalar x = 0.0;
        if (effRange > SMALL)
        {
            x = min((distToOIF[i] - minDist) / effRange, 1.0);
        }
        scalar w = 1.0;
        if (spongeProfile == "linear")
        {
            w = 1.0 - x;
        }
        else if (spongeProfile == "cubicHermite")
        {
            w = 1.0 - 3.0*x*x + 2.0*x*x*x;
        }
        else if (spongeProfile == "sinSq")
        {
            const scalar c = Foam::cos(constant::mathematical::pi * x / 2.0);
            w = c * c;
        }
        else
        {
            FatalErrorInFunction
                << "Unknown ghostSpongeProfile: " << spongeProfile
                << exit(FatalError);
        }
        // Bias floor: same semantics as GhostCellConstraint spongeMinWeight.
        if (w < spongeMinWeight) w = spongeMinWeight;
        ghostSpongeWeight[i] = w;

        if (w > 0.90)      ++nLayer1;
        else if (w > 0.40) ++nMid;
        else               ++nLayer3;
    }

    reduce(nLayer1, sumOp<label>());
    reduce(nMid,    sumOp<label>());
    reduce(nLayer3, sumOp<label>());

    Info<< "Sponge ghost-to-OIF distance: min = " << minDist
        << " m, max = " << maxDist << " m" << endl;
    Info<< "Sponge weight bucketing (global, over "
        << (nLayer1 + nMid + nLayer3) << " ghost cells):" << nl
        << "  layer-1 (w > 0.90):           " << nLayer1 << nl
        << "  mid     (0.40 < w <= 0.90):   " << nMid << nl
        << "  layer-3 (w <= 0.40):          " << nLayer3 << endl;
    }
}
else if (useGhostCells)
{
    // Sponge OFF: weights all 1.0 ⇒ identical to legacy hard Dirichlet.
    const labelList& ghostCells = mesh.cellZones()["ghostCells"];
    ghostSpongeWeight.setSize(ghostCells.size(), 1.0);
}
