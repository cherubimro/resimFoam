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

#include "ResimBandConstraint.H"
#include "fvMesh.H"
#include "fvMatrices.H"
#include "IFstream.H"
#include "ListOps.H"
#include "labelIOList.H"
#include "polyMesh.H"
#include "polyPatch.H"
#include "mathematicalConstants.H"

// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

template<class Type>
Foam::fv::ResimBandConstraint<Type>::ResimBandConstraint
(
    const word& name,
    const word& modelType,
    const dictionary& dict,
    const fvMesh& mesh
)
:
    fv::cellSetOption(name, modelType, dict, mesh),
    dataDir_(),
    ghostCellMap_(),
    cachedValues_(),
    cachedTimeName_(),
    allowTimeInterpolation_(false),
    timeInterpolationScheme_("linear"),
    sponge_(false),
    spongeThickness_(0.010),
    spongeProfile_("cubicHermite"),
    spongeMinWeight_(0.0),
    singleLayerSponge_(false),
    spongeWeight_(),
    unitDiagDirichlet_(false)
{
    read(dict);
}


// * * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * //

template<class Type>
bool Foam::fv::ResimBandConstraint<Type>::read(const dictionary& dict)
{
    if (fv::cellSetOption::read(dict))
    {
        coeffs_.readEntry("dataDir", dataDir_);

        // Read field names
        coeffs_.readEntry("fields", fieldNames_);

        // Phase-2: time interpolation options (default: legacy exact-time)
        allowTimeInterpolation_ = coeffs_.getOrDefault<bool>(
            "allowTimeInterpolation", false
        );
        timeInterpolationScheme_ = coeffs_.getOrDefault<word>(
            "timeInterpolationScheme", "linear"
        );

        if (allowTimeInterpolation_)
        {
            Info<< "    ResimBandConstraint: time interp enabled, scheme = "
                << timeInterpolationScheme_ << endl;
        }

        // Sponge mode (variant B graded ghost-shell forcing).
        // Default off ⇒ legacy hard Dirichlet, bit-exact preserved.
        sponge_ = coeffs_.getOrDefault<bool>("sponge", false);
        spongeThickness_ = coeffs_.getOrDefault<scalar>(
            "spongeThickness", 0.010
        );
        spongeProfile_ = coeffs_.getOrDefault<word>(
            "spongeProfile", "cubicHermite"
        );
        spongeMinWeight_ = coeffs_.getOrDefault<scalar>(
            "spongeMinWeight", 0.0
        );
        singleLayerSponge_ = coeffs_.getOrDefault<bool>(
            "singleLayerSponge", false
        );

        // Strict-0 Dirichlet-row normalization (see header). Only
        // meaningful with the hard-Dirichlet (sponge off) constraint.
        unitDiagDirichlet_ = coeffs_.getOrDefault<bool>(
            "unitDiagDirichlet", false
        );
        if (unitDiagDirichlet_)
        {
            Info<< "    ResimBandConstraint: unitDiagDirichlet ENABLED "
                << "(strict-0 row normalization: diag=1, source=value)"
                << endl;
        }

        if (sponge_)
        {
            Info<< "    ResimBandConstraint: sponge ENABLED, thickness = "
                << spongeThickness_ << " m, profile = "
                << spongeProfile_
                << ", minWeight = " << spongeMinWeight_ << endl;
        }

        fv::option::resetApplied();

        // Read ghost cell map: data index -> cell index
        fileName mapPath = dataDir_ / "ghostCells" / "ghostCellMap";
        if (isFile(mapPath))
        {
            IFstream mapIs(mapPath);
            // Skip FoamFile header if present
            token firstToken(mapIs);
            if (firstToken.isWord() && firstToken.wordToken() == "FoamFile")
            {
                // Read and discard the header dictionary
                dictionary headerDict(mapIs);
            }
            else
            {
                mapIs.putBack(firstToken);
            }
            mapIs >> ghostCellMap_;

            Info<< "    ResimBandConstraint: read " << ghostCellMap_.size()
                << " ghost cell mappings from " << mapPath << endl;
        }
        else
        {
            // If no map file, use identity mapping (data[i] -> cells_[i])
            Info<< "    ResimBandConstraint: no ghostCellMap found, "
                << "using identity mapping (cells_ order)" << endl;
        }

        // Build per-local-ghost-cell -> data index mapping.
        // ghostCellMap_[dataIdx] holds the SERIAL subset-mesh cell index.
        // cells_ from cellSetOption holds LOCAL cell indices on this rank.
        // In parallel: compose via cellProcAddressing (local -> serial).
        // In serial: cellProcAddressing is identity, so direct lookup.
        //
        // This mirrors the parallel mapping pattern at
        // pimpleFoamPrecise.C:654-696 — without it, in parallel the
        // constrain() loop treats the file's serial indices as local
        // indices, producing wrong/missing Dirichlet constraints and
        // long-term drift that triggers wake-cell blow-up at 970 steps.
        if (ghostCellMap_.size() > 0)
        {
            // Build inverse: serial cell index -> data index
            Map<label> serialToData;
            forAll(ghostCellMap_, di)
            {
                serialToData.insert(ghostCellMap_[di], di);
            }

            ghostDataIndex_.setSize(cells_.size());

            if (Pstream::parRun())
            {
                // Read cellProcAddressing: local cell -> serial cell
                labelIOList cellProcAddr
                (
                    IOobject
                    (
                        "cellProcAddressing",
                        mesh_.facesInstance(),
                        polyMesh::meshSubDir,
                        mesh_,
                        IOobject::MUST_READ,
                        IOobject::NO_WRITE
                    )
                );

                label nMissing = 0;
                forAll(cells_, i)
                {
                    label localCell = cells_[i];
                    label serialCell = cellProcAddr[localCell];
                    auto iter = serialToData.find(serialCell);
                    if (iter.good())
                    {
                        ghostDataIndex_[i] = iter.val();
                    }
                    else
                    {
                        ghostDataIndex_[i] = -1;
                        nMissing++;
                    }
                }

                Info<< "    ResimBandConstraint: built parallel mapping for "
                    << cells_.size() << " local ghost cells";
                if (nMissing)
                {
                    Info<< " (WARNING: " << nMissing
                        << " local ghost cells not in ghostCellMap)";
                }
                Info<< endl;
            }
            else
            {
                // Serial: local cell index == serial cell index
                label nMissing = 0;
                forAll(cells_, i)
                {
                    auto iter = serialToData.find(cells_[i]);
                    if (iter.good())
                    {
                        ghostDataIndex_[i] = iter.val();
                    }
                    else
                    {
                        ghostDataIndex_[i] = -1;
                        nMissing++;
                    }
                }
                if (nMissing)
                {
                    Info<< "    ResimBandConstraint: WARNING " << nMissing
                        << " local ghost cells not in ghostCellMap" << endl;
                }
            }
        }

        // Sponge weight init (uniform 1.0 when sponge_ is false ⇒ bit-exact
        // equivalent to legacy hard Dirichlet at constrain()).
        if (sponge_)
        {
            buildSpongeWeights();
        }
        else
        {
            spongeWeight_.setSize(cells_.size(), 1.0);
        }

        return true;
    }

    return false;
}


template<class Type>
void Foam::fv::ResimBandConstraint<Type>::readGhostData
(
    const word& timeName
) const
{
    fileName ghostDir = dataDir_ / "ghostCells" / timeName;

    cachedValues_.clear();

    // Helper lambda to read one field file (binary or ASCII) into a Field.
    // CRITICAL: read FoamFile header dict and inspect "format" entry. When
    // format=binary, set the stream to binary mode BEFORE reading the list
    // (otherwise binary bytes get misparsed as ASCII tokens → FATAL).
    auto readFieldFile = [](const fileName& path) -> Field<Type>
    {
        IFstream is(path);
        if (!is.good()) return Field<Type>();
        token firstToken(is);
        if (firstToken.isWord() && firstToken.wordToken() == "FoamFile")
        {
            dictionary headerDict(is);
            word fmt = headerDict.getOrDefault<word>("format", "ascii");
            if (fmt == "binary")
            {
                is.format(IOstreamOption::BINARY);
            }
        }
        else
        {
            is.putBack(firstToken);
        }
        return Field<Type>(is);
    };

    for (const word& fieldName : fieldNames_)
    {
        fileName fieldPath = ghostDir / fieldName;

        if (isFile(fieldPath))
        {
            // Fast path: exact-time file exists, just read it
            Field<Type> values = readFieldFile(fieldPath);
            cachedValues_.set(fieldName, values);
            continue;
        }

        // Exact file missing.  Try time-interp fallback if enabled.
        if (!allowTimeInterpolation_)
        {
            FatalErrorInFunction
                << "Ghost cell data file not found: " << fieldPath << nl
                << "    Ensure resimExtract was run with "
                << "extractGhostCells enabled, OR set "
                << "allowTimeInterpolation true in the fvOption" << nl
                << exit(FatalError);
        }

        // Phase-2: scan time dirs under dataDir_/ghostCells/ and
        // Catmull-Rom interpolate to current simulation time.
        fileName scanBase = dataDir_ / "ghostCells";
        if (!isDir(scanBase))
        {
            FatalErrorInFunction
                << "ResimBandConstraint: scan base does not exist: "
                << scanBase << nl
                << exit(FatalError);
        }

        fileNameList allDirs = readDir(scanBase, fileName::DIRECTORY);
        DynamicList<word> numericDirs;
        DynamicList<scalar> numericTimes;
        forAll(allDirs, di)
        {
            const fileName& d = allDirs[di];
            scalar v;
            if (readScalar(d, v))
            {
                numericDirs.append(d);
                numericTimes.append(v);
            }
        }

        if (numericDirs.empty())
        {
            FatalErrorInFunction
                << "ResimBandConstraint: no time dirs found under "
                << scanBase << " for time-interp" << nl
                << exit(FatalError);
        }

        // Sort by numeric time
        labelList sortIdx = Foam::sortedOrder(numericTimes);
        scalarList sortedTimes(numericTimes.size());
        wordList sortedDirs(numericDirs.size());
        forAll(sortIdx, i)
        {
            sortedTimes[i] = numericTimes[sortIdx[i]];
            sortedDirs[i] = numericDirs[sortIdx[i]];
        }

        // Bracket: i1 = largest with t ≤ tNow, i2 = smallest with t ≥ tNow.
        // i0 = i1-1 (clamped), i3 = i2+1 (clamped).
        scalar tNow = mesh_.time().value();
        label i0 = -1, i1 = -1, i2 = -1, i3 = -1;
        forAll(sortedTimes, i)
        {
            if (sortedTimes[i] <= tNow + SMALL) i1 = i;
            if (i2 < 0 && sortedTimes[i] >= tNow - SMALL) i2 = i;
        }
        if (i1 < 0) i1 = 0;
        if (i2 < 0) i2 = sortedTimes.size() - 1;
        if (i2 < i1) i2 = i1;
        i0 = (i1 > 0) ? (i1 - 1) : i1;
        i3 = (i2 < sortedTimes.size() - 1) ? (i2 + 1) : i2;

        // Read at the 4 bracket times
        Field<Type> g0 = readFieldFile(scanBase / sortedDirs[i0] / fieldName);
        Field<Type> g1 = readFieldFile(scanBase / sortedDirs[i1] / fieldName);
        Field<Type> g2 = readFieldFile(scanBase / sortedDirs[i2] / fieldName);
        Field<Type> g3 = readFieldFile(scanBase / sortedDirs[i3] / fieldName);

        if (g1.size() == 0 || g2.size() == 0)
        {
            FatalErrorInFunction
                << "ResimBandConstraint: bracket dump missing field "
                << fieldName << " for time-interp at " << tNow << nl
                << "    Tried " << (scanBase / sortedDirs[i1] / fieldName)
                << " and " << (scanBase / sortedDirs[i2] / fieldName) << nl
                << exit(FatalError);
        }

        const scalar t0 = sortedTimes[i0];
        const scalar t1 = sortedTimes[i1];
        const scalar t2 = sortedTimes[i2];
        const scalar t3 = sortedTimes[i3];
        const bool haveCubic =
            (timeInterpolationScheme_ == "cubic")
         && (i0 != i1) && (i2 != i3)
         && (g0.size() > 0) && (g3.size() > 0);

        const label N = g1.size();
        Field<Type> values(N);
        for (label k = 0; k < N; k++)
        {
            if (haveCubic)
            {
                values[k] = catmullRomCentripetal(
                    g0[k], g1[k], g2[k], g3[k],
                    t0, t1, t2, t3, tNow
                );
            }
            else
            {
                values[k] = linearInterp(g1[k], g2[k], t1, t2, tNow);
            }
        }
        cachedValues_.set(fieldName, values);
    }

    cachedTimeName_ = timeName;
}


// Centripetal Catmull-Rom (Barry-Goldman 1988); ported from
// resimTableFvPatchField.C and phase2InterpHelpers.H.
template<class Type>
Type Foam::fv::ResimBandConstraint<Type>::catmullRomCentripetal
(
    const Type& p0, const Type& p1, const Type& p2, const Type& p3,
    scalar t0, scalar t1, scalar t2, scalar t3, scalar t
) const
{
    const scalar dt01 = Foam::sqrt(Foam::mag(t1 - t0));
    const scalar dt12 = Foam::sqrt(Foam::mag(t2 - t1));
    const scalar dt23 = Foam::sqrt(Foam::mag(t3 - t2));
    const scalar eps = SMALL;
    const scalar k0 = 0.0;
    const scalar k1 = k0 + Foam::max(dt01, eps);
    const scalar k2 = k1 + Foam::max(dt12, eps);
    const scalar k3 = k2 + Foam::max(dt23, eps);
    const scalar alpha = (t - t1) / (t2 - t1 + eps);
    const scalar u = k1 + alpha * (k2 - k1);

    Type A1 = (k1 - u)/(k1 - k0 + eps) * p0
            + (u - k0)/(k1 - k0 + eps) * p1;
    Type A2 = (k2 - u)/(k2 - k1 + eps) * p1
            + (u - k1)/(k2 - k1 + eps) * p2;
    Type A3 = (k3 - u)/(k3 - k2 + eps) * p2
            + (u - k2)/(k3 - k2 + eps) * p3;
    Type B1 = (k2 - u)/(k2 - k0 + eps) * A1
            + (u - k0)/(k2 - k0 + eps) * A2;
    Type B2 = (k3 - u)/(k3 - k1 + eps) * A2
            + (u - k1)/(k3 - k1 + eps) * A3;
    return (k2 - u)/(k2 - k1 + eps) * B1
         + (u - k1)/(k2 - k1 + eps) * B2;
}


template<class Type>
Type Foam::fv::ResimBandConstraint<Type>::linearInterp
(
    const Type& a, const Type& b,
    scalar ta, scalar tb, scalar t
) const
{
    if (Foam::mag(tb - ta) < SMALL) return a;
    scalar alpha = (t - ta) / (tb - ta);
    return a*(1.0 - alpha) + b*alpha;
}


// Build per-local-ghost-cell sponge weight from distance to nearest
// oldInternalFaces (OIF) face centre, then apply chosen relax profile.
// Parallel-safe: gathers global OIF face centres so each rank computes
// the true minimum distance, not just to its local OIF subset.
template<class Type>
void Foam::fv::ResimBandConstraint<Type>::buildSpongeWeights()
{
    const label oifPatchID =
        mesh_.boundaryMesh().findPatchID("oldInternalFaces");
    if (oifPatchID < 0)
    {
        FatalErrorInFunction
            << "sponge enabled but 'oldInternalFaces' patch not found"
            << exit(FatalError);
    }
    const polyPatch& oifPatch = mesh_.boundaryMesh()[oifPatchID];
    // Value copy: faceCentres() returns a SubField temporary (dangling-ref
    // warning otherwise).
    const vectorField localOifFaceCentres(oifPatch.faceCentres());

    // Gather global OIF face centres across all ranks.
    List<vectorField> allOifFaces(Pstream::nProcs());
    allOifFaces[Pstream::myProcNo()] = localOifFaceCentres;
    Pstream::gatherList(allOifFaces);
    // gather-to-master then broadcast the full list to all ranks (was the
    // deprecated scatterList; a no-op single-process, so strict-0 unaffected).
    Pstream::broadcastList(allOifFaces);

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

    Info<< "    ResimBandConstraint: sponge sees " << oifFaceCentres.size()
        << " OIF face centres (global)" << endl;

    const vectorField& cellCentres = mesh_.cellCentres();

    // Pass 1: distance from each local ghost cell to nearest OIF face.
    scalarField distToOIF(cells_.size());
    scalar maxDist = 0, minDist = GREAT;
    forAll(cells_, i)
    {
        const point& cc = cellCentres[cells_[i]];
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

    // Empirical normalization: outermost ghost cell (smallest dist) → w=1,
    // innermost ghost cell (largest dist) → w=0.  Use the actual observed
    // range, but cap effective range at user-supplied spongeThickness_.
    const scalar effRange = min(maxDist - minDist, spongeThickness_);
    Info<< "    ResimBandConstraint: sponge relax range = " << effRange
        << " m (observed " << minDist << " → " << maxDist
        << ", thickness cap " << spongeThickness_ << ")" << endl;

    // Mode-3 single-layer ghost: the range-normalized ramp degenerates when
    // all ghost cells are equidistant from the OIF (effRange ~ 0 ⇒ w=1 hard
    // Dirichlet). Set a uniform partial-Dirichlet weight (spongeMinWeight_)
    // so the single layer blends source with interior instead of reflecting.
    if (singleLayerSponge_)
    {
        spongeWeight_.setSize(cells_.size(), spongeMinWeight_);
        Info<< "    ResimBandConstraint: singleLayerSponge ON ⇒ uniform "
            << "w = spongeMinWeight = " << spongeMinWeight_
            << " over " << returnReduce(cells_.size(), sumOp<label>())
            << " ghost cells" << endl;
        return;
    }

    spongeWeight_.setSize(cells_.size());
    label nLayer1 = 0, nMid = 0, nLayer3 = 0;
    forAll(cells_, i)
    {
        scalar x = 0.0;
        if (effRange > SMALL)
        {
            x = min((distToOIF[i] - minDist) / effRange, 1.0);
        }
        scalar w = 1.0;
        if (spongeProfile_ == "linear")
        {
            w = 1.0 - x;
        }
        else if (spongeProfile_ == "cubicHermite")
        {
            w = 1.0 - 3.0*x*x + 2.0*x*x*x;
        }
        else if (spongeProfile_ == "sinSq")
        {
            const scalar c = Foam::cos(constant::mathematical::pi * x / 2.0);
            w = c * c;
        }
        else
        {
            FatalErrorInFunction
                << "Unknown spongeProfile: " << spongeProfile_
                << " (must be linear, cubicHermite, or sinSq)"
                << exit(FatalError);
        }
        // Bias floor: no cell gets a weight below spongeMinWeight_.
        // With minWeight=0 (default) this is a no-op; with minWeight>0
        // the inner cells that would have been fully free retain at least
        // that fraction of source clamp — tightens the sponge.
        if (w < spongeMinWeight_) w = spongeMinWeight_;
        spongeWeight_[i] = w;

        if (w > 0.90)      ++nLayer1;
        else if (w > 0.40) ++nMid;
        else               ++nLayer3;
    }

    reduce(nLayer1, sumOp<label>());
    reduce(nMid,    sumOp<label>());
    reduce(nLayer3, sumOp<label>());

    Info<< "    ResimBandConstraint: sponge weight bucketing (global, over "
        << (nLayer1 + nMid + nLayer3) << " ghost cells):" << nl
        << "      layer-1 (w > 0.90):           " << nLayer1 << nl
        << "      mid     (0.40 < w <= 0.90):   " << nMid << nl
        << "      layer-3 (w <= 0.40):          " << nLayer3 << endl;
}


template<class Type>
void Foam::fv::ResimBandConstraint<Type>::constrain
(
    fvMatrix<Type>& eqn,
    const label fieldi
)
{
    const word timeName = mesh_.time().timeName();

    // Read ghost data if not cached for this timestep
    if (cachedTimeName_ != timeName)
    {
        readGhostData(timeName);
    }

    const word& fieldName = fieldNames_[fieldi];

    if (!cachedValues_.found(fieldName))
    {
        WarningInFunction
            << "No ghost data for field " << fieldName
            << " at time " << timeName << endl;
        return;
    }

    const Field<Type>& ghostValues = cachedValues_[fieldName];

    // Build cell values list for setValues.
    if (ghostCellMap_.size() > 0)
    {
        // Use prebuilt parallel-safe mapping ghostDataIndex_ (built in
        // read() once cells_ is populated).  ghostDataIndex_[i] is the
        // data-file index for the i-th cell in cells_.  This avoids the
        // older serial-only path that treated ghostCellMap_ values as
        // local cell indices (broken in parallel — see read() comment).
        if (ghostDataIndex_.size() != cells_.size())
        {
            FatalErrorInFunction
                << "ghostDataIndex_ size (" << ghostDataIndex_.size()
                << ") does not match cells_ size (" << cells_.size()
                << ") — read() must run before constrain()." << nl
                << exit(FatalError);
        }

        // Sponge blend at setValues: pin ghost row to
        //     w * ghostValues[di] + (1 - w) * currentField[cells_[i]]
        // When sponge_ is off, spongeWeight_ is uniform 1.0, so the blend
        // collapses to legacy hard Dirichlet bit-exactly.  When sponge_
        // is on, the outermost ghost layer (w≈1) is full source, and
        // the inner layers gradually defer to subset's own PIMPLE state,
        // smoothing the ghost-interior interface.
        const Field<Type>& psi = eqn.psi().primitiveField();

        List<Type> cellValues(cells_.size(), pTraits<Type>::zero);
        forAll(cells_, i)
        {
            const label di = ghostDataIndex_[i];
            Type srcVal = pTraits<Type>::zero;
            if (di >= 0 && di < ghostValues.size())
            {
                srcVal = ghostValues[di];
            }
            // di < 0 means this local ghost cell has no entry in the
            // source ghostCellMap (e.g., mesh changed since extraction);
            // legacy behaviour pins to zero — preserve that here.

            const scalar w = spongeWeight_[i];
            cellValues[i] = w * srcVal + (1.0 - w) * psi[cells_[i]];
        }

        // v1.2 (PIMPLE bandSoftPressure <lambda>, default 0 = the
        // hard pin of resimFoam v1.1): the band pressure is held by a
        // penalty instead of eliminated rows.  The row of a band cell keeps
        // its off-diagonal coefficients and gets (1 + lambda) times its
        // diagonal and lambda*diag*value in the source: lambda -> infinity
        // is the hard pin, lambda = 0 a free cell.  Only for the field p.
        scalar softLambda = 0;
        if
        (
            fieldName == "p"
         && !mesh_.time().controlDict().getOrDefault<Switch>("resimLegacy", false)
         && mesh_.solutionDict().found("PIMPLE")
        )
        {
            softLambda = mesh_.solutionDict().subDict("PIMPLE")
                .getOrDefault<scalar>("bandSoftPressure", 0);
        }
        if (softLambda > 0)
        {
            // With the sponge on, the sponge weight w of the cell sets the
            // strength: lambda*w/(1 - w) (w = 1, the outermost layer: hard
            // pin as before; smaller w towards the interior: softer), and
            // the target is the stored value itself, not the blend with the
            // current field that the hard pin uses.
            scalarField& Dsoft = eqn.diag();
            Field<Type>& Ssoft = eqn.source();
            const Field<Type>& psiSoft = eqn.psi().primitiveField();
            DynamicList<label> hardCells;
            DynamicList<Type> hardValues;
            forAll(cells_, i)
            {
                const label c = cells_[i];
                const scalar w = spongeWeight_[i];
                scalar lam = softLambda;
                Type target = cellValues[i];
                if (sponge_)
                {
                    if (w > 1 - 1e-6)
                    {
                        hardCells.append(c);
                        hardValues.append(cellValues[i]);
                        continue;
                    }
                    lam = softLambda*w/(1 - w);
                    if (w > SMALL)
                    {
                        target = (cellValues[i] - (1.0 - w)*psiSoft[c])/w;
                    }
                }
                const scalar l = lam*Dsoft[c];
                Dsoft[c] += l;
                Ssoft[c] += l*target;
            }
            if (hardCells.size())
            {
                eqn.setValues(labelList(hardCells), List<Type>(hardValues));
            }
        }
        else
        {
            eqn.setValues(cells_, cellValues);
        }

        // Strict-0: normalize the Dirichlet rows so the solve returns the
        // pinned value exactly ((diag*v)/diag costs 1 ULP through a diag
        // that differs between congruent-pair members). setValues has
        // already zeroed the rows' off-diagonals and boundary coeffs.
        if (unitDiagDirichlet_ && !sponge_)
        {
            scalarField& D = eqn.diag();
            Field<Type>& S = eqn.source();
            forAll(cells_, i)
            {
                D[cells_[i]] = 1.0;
                S[cells_[i]] = cellValues[i];
            }
        }
    }
    else
    {
        // Identity mapping: ghostValues[i] corresponds to cells_[i]
        if (ghostValues.size() != cells_.size())
        {
            FatalErrorInFunction
                << "Ghost data size (" << ghostValues.size()
                << ") does not match ghost cell count (" << cells_.size()
                << ") for field " << fieldName << nl
                << exit(FatalError);
        }

        const Field<Type>& psi = eqn.psi().primitiveField();

        List<Type> cellValues(ghostValues.size());
        forAll(ghostValues, i)
        {
            const scalar w = spongeWeight_[i];
            cellValues[i] = w * ghostValues[i] + (1.0 - w) * psi[cells_[i]];
        }

        // v1.2 (PIMPLE bandSoftPressure <lambda>, default 0 = the
        // hard pin of resimFoam v1.1): the band pressure is held by a
        // penalty instead of eliminated rows.  The row of a band cell keeps
        // its off-diagonal coefficients and gets (1 + lambda) times its
        // diagonal and lambda*diag*value in the source: lambda -> infinity
        // is the hard pin, lambda = 0 a free cell.  Only for the field p.
        scalar softLambda = 0;
        if
        (
            fieldName == "p"
         && !mesh_.time().controlDict().getOrDefault<Switch>("resimLegacy", false)
         && mesh_.solutionDict().found("PIMPLE")
        )
        {
            softLambda = mesh_.solutionDict().subDict("PIMPLE")
                .getOrDefault<scalar>("bandSoftPressure", 0);
        }
        if (softLambda > 0)
        {
            // With the sponge on, the sponge weight w of the cell sets the
            // strength: lambda*w/(1 - w) (w = 1, the outermost layer: hard
            // pin as before; smaller w towards the interior: softer), and
            // the target is the stored value itself, not the blend with the
            // current field that the hard pin uses.
            scalarField& Dsoft = eqn.diag();
            Field<Type>& Ssoft = eqn.source();
            const Field<Type>& psiSoft = eqn.psi().primitiveField();
            DynamicList<label> hardCells;
            DynamicList<Type> hardValues;
            forAll(cells_, i)
            {
                const label c = cells_[i];
                const scalar w = spongeWeight_[i];
                scalar lam = softLambda;
                Type target = cellValues[i];
                if (sponge_)
                {
                    if (w > 1 - 1e-6)
                    {
                        hardCells.append(c);
                        hardValues.append(cellValues[i]);
                        continue;
                    }
                    lam = softLambda*w/(1 - w);
                    if (w > SMALL)
                    {
                        target = (cellValues[i] - (1.0 - w)*psiSoft[c])/w;
                    }
                }
                const scalar l = lam*Dsoft[c];
                Dsoft[c] += l;
                Ssoft[c] += l*target;
            }
            if (hardCells.size())
            {
                eqn.setValues(labelList(hardCells), List<Type>(hardValues));
            }
        }
        else
        {
            eqn.setValues(cells_, cellValues);
        }

        // Strict-0 Dirichlet-row normalization (see above).
        if (unitDiagDirichlet_ && !sponge_)
        {
            scalarField& D = eqn.diag();
            Field<Type>& S = eqn.source();
            forAll(cells_, i)
            {
                D[cells_[i]] = 1.0;
                S[cells_[i]] = cellValues[i];
            }
        }
    }
}


// ************************************************************************* //
