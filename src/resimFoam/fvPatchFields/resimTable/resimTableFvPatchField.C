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

#include "resimTableFvPatchField.H"
#include "Time.H"
#include "IFstream.H"
#include "dictionary.H"
#include "foamVersion.H"
#include "token.H"
#include "IOstreamOption.H"
#include "pTraits.H"
#include "volFields.H"
#include "surfaceFields.H"
#include "primitivePatchInterpolation.H"
#include "resimMetadataString.H"
#include "resimLegacy.H"
#include "Pstream.H"
#include <type_traits>

// * * * * * * * * * * * * * Private Member Functions  * * * * * * * * * * * //

template<class Type>
void Foam::resimTableFvPatchField<Type>::findSampleTimes() const
{
    const fileName dataPath
    (
        this->db().time().globalPath()
      / dataDir_
      / this->patch().name()
    );

    // Get list of time directories
    fileNameList timeDirs = Foam::readDir(dataPath, fileName::DIRECTORY);

    // Convert to instants and sort
    DynamicList<instant> times;

    for (const fileName& dir : timeDirs)
    {
        scalar timeValue = 0;
        if (readScalar(dir, timeValue))
        {
            times.append(instant(timeValue, dir));
        }
    }

    // Sort by time value
    Foam::stableSort(times);

    sampleTimes_.transfer(times);

    if (sampleTimes_.empty())
    {
        FatalErrorInFunction
            << "No time directories found in " << dataPath << nl
            << "    Patch: " << this->patch().name() << nl
            << exit(FatalError);
    }

    DebugInfo
        << "Found " << sampleTimes_.size() << " sample times in "
        << dataPath << endl;
}


template<class Type>
Foam::Field<Type> Foam::resimTableFvPatchField<Type>::readFieldData
(
    const instant& timeDir
) const
{
    const fileName baseDir
    (
        this->db().time().globalPath()
      / dataDir_
      / this->patch().name()
      / timeDir.name()
    );

    // Standard OpenFOAM format (FoamFile ascii/binary, or raw field data)
    const fileName dataPath = baseDir / fieldTableName_;

    IFstream is(dataPath);

    if (!is.good())
    {
        FatalErrorInFunction
            << "Cannot open file " << dataPath << nl
            << exit(FatalError);
    }

    // Check if file has FoamFile header (supports both ASCII and binary formats)
    // Peek at first token to detect header
    token firstToken(is);

    if (firstToken.isWord() && firstToken.wordToken() == "FoamFile")
    {
        // File has FoamFile header - read header dictionary content
        dictionary headerDict;
        headerDict.read(is, false);  // Read sub-dictionary content (without leading '{')

        // Parse format from header and set stream format (critical for binary)
        if (headerDict.found("format"))
        {
            const word formatStr = headerDict.get<word>("format");
            if (formatStr == "binary")
            {
                is.format(IOstreamOption::BINARY);
            }
            else
            {
                is.format(IOstreamOption::ASCII);
            }
        }

        // Read field data (format now determined by header)
        Field<Type> data(is);

        // Check if spatial interpolation is needed
        if
    (
        data.size() != this->patch().size()
        // (several processes: every process takes this branch, so that the
        //  collective parts of the recipe run on all of them, also on one
        //  that happens to hold the whole patch)
     || (Pstream::parRun() && !resimLegacy::on(this->db().time()))
    )
        {
            // Initialize spatial interpolation if not done
            initSpatialInterpolation();
            if (faceRecipe_.use())
            {
                // v1.2: the surface recipe (a rotating or co-rotating window)
                return faceRecipe_.interpolate(data)();
            }
            if (data.size() == this->patch().size())
            {
                return data;
            }

            if (spatialInterpPtr_.valid() && spatialInterpPtr_->needsInterpolation())
            {
                // Apply spatial interpolation
                return spatialInterpPtr_->interpolate(data)();
            }
            else
            {
                FatalErrorInFunction
                    << "Field size " << data.size()
                    << " does not match patch size " << this->patch().size() << nl
                    << "    File: " << dataPath << nl
                    << "    Patch: " << this->patch().name() << nl
                    << "    Spatial interpolation not available (missing points file?)" << nl
                    << exit(FatalError);
            }
        }

        return data;
    }

    // No header - put token back and read raw field data (backwards compatibility)
    is.putBack(firstToken);
    Field<Type> data(is);

    // Check if spatial interpolation is needed
    if
    (
        data.size() != this->patch().size()
        // (several processes: every process takes this branch, so that the
        //  collective parts of the recipe run on all of them, also on one
        //  that happens to hold the whole patch)
     || (Pstream::parRun() && !resimLegacy::on(this->db().time()))
    )
    {
        // Initialize spatial interpolation if not done
        initSpatialInterpolation();
        if (faceRecipe_.use())
        {
            // v1.2: the surface recipe (a rotating or co-rotating window)
            return faceRecipe_.interpolate(data)();
        }
        if (data.size() == this->patch().size())
        {
            return data;
        }

        if (spatialInterpPtr_.valid() && spatialInterpPtr_->needsInterpolation())
        {
            // Apply spatial interpolation
            return spatialInterpPtr_->interpolate(data)();
        }
        else
        {
            FatalErrorInFunction
                << "Field size " << data.size()
                << " does not match patch size " << this->patch().size() << nl
                << "    File: " << dataPath << nl
                << "    Patch: " << this->patch().name() << nl
                << "    Spatial interpolation not available (missing points file?)" << nl
                << exit(FatalError);
        }
    }

    return data;
}


template<class Type>
void Foam::resimTableFvPatchField<Type>::checkTable()
{
    if (sampleTimes_.empty())
    {
        findSampleTimes();
        sampleTimeIndex0_ = -1;
        sampleTimeIndex1_ = -1;
        sampleTimeIndex2_ = -1;
        sampleTimeIndex3_ = -1;
    }

    const scalar currentTime = this->db().time().value();

    // Find bracketing times (i1 <= currentTime <= i2)
    label i1 = -1;
    label i2 = -1;

    // End-of-window float tolerance (half a replay step): the solver's
    // ACCUMULATED time can exceed the parsed last sample time by one ulp
    // ("0.0006 > 0.0006"), which used to kill the final frame of the window.
    // Within the window the tolerance is inert (frame spacing >= deltaT).
    // v1.2: inside the table the fraction is controlDict resimEndTol (default 0.5; 0 with
    // resimLegacy true = the v1.1 search, bit for bit)
    const scalar endTol =
        resimLegacy::endTolFraction(this->db().time())
       *this->db().time().deltaTValue();

    for (label i = 0; i < sampleTimes_.size(); ++i)
    {
        if (sampleTimes_[i].value() <= currentTime + endTol)
        {
            i1 = i;
        }
        if (sampleTimes_[i].value() >= currentTime - endTol && i2 < 0)
        {
            i2 = i;
        }
    }

    // v1.2 (2026-12-08): the ends of the table take the half-step tolerance of
    // resimInternalFace in every mode, resimLegacy included: the accumulated
    // time a hair past the last frame (or before the first) reads that frame
    // instead of stopping the run on its final step (the 12 s square-cylinder
    // replays to 34.0401 stopped on step 15 000).  Inside the table nothing
    // changes; with resimLegacy the v1.1 search above stays bit for bit.
    {
        const scalar tol = 0.5*this->db().time().deltaTValue();
        if (i2 < 0 && currentTime - sampleTimes_.last().value() <= tol)
        {
            i2 = sampleTimes_.size() - 1;
        }
        if (i1 < 0 && sampleTimes_.first().value() - currentTime <= tol)
        {
            i1 = 0;
        }
    }

    // Strict time bounds - NO extrapolation allowed
    if (i1 < 0)
    {
        FatalErrorInFunction
            << "Current time " << currentTime
            << " is before first available sample time "
            << sampleTimes_[0].value() << nl
            << "    Patch: " << this->patch().name() << nl
            << "    This BC requires boundary data to be pre-computed" << nl
            << "    (run resimExtract first)" << nl
            << exit(FatalError);
    }
    if (i2 < 0)
    {
        FatalErrorInFunction
            << "Current time " << currentTime
            << " is after last available sample time "
            << sampleTimes_.last().value() << nl
            << "    Patch: " << this->patch().name() << nl
            << "    This BC requires boundary data to be pre-computed" << nl
            << "    (ensure extraction covers full simulation time)" << nl
            << exit(FatalError);
    }

    // Determine indices for interpolation
    // For linear: need i1, i2
    // For cubic: need i0, i1, i2, i3 (clamp at boundaries)
    label i0 = max(i1 - 1, label(0));
    label i3 = min(i2 + 1, sampleTimes_.size() - 1);

    // Load data if indices changed
    if (i0 != sampleTimeIndex0_)
    {
        sampleTimeIndex0_ = i0;
        sampledValues0_ = readFieldData(sampleTimes_[i0]);
        DebugInfo << "Loaded time[0] data: " << sampleTimes_[i0].name() << endl;
    }

    if (i1 != sampleTimeIndex1_)
    {
        sampleTimeIndex1_ = i1;
        sampledValues1_ = readFieldData(sampleTimes_[i1]);
        DebugInfo << "Loaded time[1] data: " << sampleTimes_[i1].name() << endl;
    }

    if (i2 != sampleTimeIndex2_)
    {
        sampleTimeIndex2_ = i2;
        sampledValues2_ = readFieldData(sampleTimes_[i2]);
        DebugInfo << "Loaded time[2] data: " << sampleTimes_[i2].name() << endl;
    }

    if (i3 != sampleTimeIndex3_)
    {
        sampleTimeIndex3_ = i3;
        sampledValues3_ = readFieldData(sampleTimes_[i3]);
        DebugInfo << "Loaded time[3] data: " << sampleTimes_[i3].name() << endl;
    }
}


template<class Type>
void Foam::resimTableFvPatchField<Type>::validateMetadata() const
{
    if (metadataValidated_)
    {
        return;
    }

    const fileName metadataPath
    (
        this->db().time().globalPath()
      / dataDir_
      / this->patch().name()
      / "extractionMetadata"
    );

    IFstream is(metadataPath);

    if (!is.good())
    {
        WarningInFunction
            << "No extraction metadata found at " << metadataPath << nl
            << "    Cannot validate time settings." << nl
            << "    Ensure extraction was done with compatible time settings." << endl;

        metadataValidated_ = true;
        return;
    }

    // Read metadata dictionary
    dictionary metadata(is);

    const Time& runTime = this->db().time();

    // Validate OpenFOAM version (warning only, not fatal)
    if (metadata.found("openfoamApi"))
    {
        const label extractionApi = metadata.get<label>("openfoamApi");
        const label currentApi = foamVersion::api;

        if (extractionApi != currentApi)
        {
            WarningInFunction
                << "OpenFOAM API version mismatch between extraction and reconstruction!" << nl
                << "    Extraction openfoamApi: " << extractionApi << nl
                << "    Current openfoamApi:    " << currentApi << nl
                << "    Patch: " << this->patch().name() << nl
                << "    This may cause compatibility issues." << endl;
        }
    }

    // Validate solver name (warning only, not fatal)
    if (metadata.found("solver"))
    {
        const word extractionSolver = metadata.get<word>("solver");
        const word currentSolver = runTime.controlDict().getOrDefault<word>
        (
            "application",
            word("unknown")
        );

        if (extractionSolver != currentSolver && extractionSolver != "unknown")
        {
            WarningInFunction
                << "Solver mismatch between extraction and reconstruction!" << nl
                << "    Extraction solver: " << extractionSolver << nl
                << "    Current solver:    " << currentSolver << nl
                << "    Patch: " << this->patch().name() << nl
                << "    Ensure the same solver is used for accuracy." << endl;
        }
    }

    // Validate deltaT
    //
    // Three regimes:
    //  - Exact match: always fine.
    //  - currentDeltaT > extractionDeltaT: FATAL. Subset steps past source
    //    samples → extrapolation, which is undefined behaviour outside the
    //    extracted window.
    //  - currentDeltaT < extractionDeltaT AND allowTimeInterpolation_: ALLOWED.
    //    Subset steps land between source dumps; cubic Catmull-Rom (or linear)
    //    interp handles the gap, identical to the sparse-N case in reverse.
    //  - currentDeltaT < extractionDeltaT AND !allowTimeInterpolation_: FATAL.
    //    Legacy bit-exact mode requires exact-time file reads.
    if (metadata.found("deltaT"))
    {
        const scalar extractionDeltaT = metadata.get<scalar>("deltaT");
        const scalar currentDeltaT = runTime.deltaTValue();
        const scalar tol = SMALL * extractionDeltaT;

        if (currentDeltaT > extractionDeltaT + tol)
        {
            FatalErrorInFunction
                << "Time step exceeds extraction deltaT — forbids time"
                << " extrapolation past source samples." << nl
                << "    Extraction deltaT: " << extractionDeltaT << nl
                << "    Current deltaT:    " << currentDeltaT << nl
                << "    Patch: " << this->patch().name() << nl << nl
                << "    Please set deltaT <= " << extractionDeltaT
                << " in system/controlDict" << nl
                << exit(FatalError);
        }
        else if (mag(extractionDeltaT - currentDeltaT) > tol)
        {
            if (!allowTimeInterpolation_)
            {
                FatalErrorInFunction
                    << "Time step mismatch between extraction and reconstruction"
                    << " (with allowTimeInterpolation=false)." << nl
                    << "    Extraction deltaT: " << extractionDeltaT << nl
                    << "    Current deltaT:    " << currentDeltaT << nl
                    << "    Patch: " << this->patch().name() << nl << nl
                    << "    Either set deltaT = " << extractionDeltaT
                    << " in system/controlDict," << nl
                    << "    or set allowTimeInterpolation = true on this patch"
                    << " (cubic interp between source samples)." << nl
                    << exit(FatalError);
            }
            // currentDeltaT < extractionDeltaT with interp enabled: OK.
        }
    }

    // Validate adjustTimeStep
    if (metadata.found("adjustTimeStep"))
    {
        const bool extractionAdjustTimeStep = metadata.get<bool>("adjustTimeStep");
        const bool currentAdjustTimeStep =
            runTime.controlDict().getOrDefault<Switch>("adjustTimeStep", false);

        if (extractionAdjustTimeStep != currentAdjustTimeStep)
        {
            FatalErrorInFunction
                << "adjustTimeStep mismatch between extraction and reconstruction!" << nl
                << "    Extraction adjustTimeStep: " << extractionAdjustTimeStep << nl
                << "    Current adjustTimeStep:    " << currentAdjustTimeStep << nl
                << "    Patch: " << this->patch().name() << nl << nl
                << "    The resim BC requires identical time settings." << nl
                << "    Please set adjustTimeStep = "
                << (extractionAdjustTimeStep ? "yes" : "no")
                << " in system/controlDict" << nl
                << exit(FatalError);
        }

        // If adjustTimeStep is enabled, warn that this may cause issues
        if (extractionAdjustTimeStep)
        {
            WarningInFunction
                << "Extraction was done with adjustTimeStep = yes" << nl
                << "    This may cause temporal interpolation if time steps don't match exactly." << nl
                << "    For best accuracy, use fixed time step (adjustTimeStep = no)." << endl;
        }
    }

    // Report successful validation
    Info<< "resim BC on patch " << this->patch().name()
        << ": validated extraction metadata" << nl;

    if (metadata.found("openfoamVersion"))
    {
        Info<< "    openfoamVersion = " << resimMetadataString(metadata, "openfoamVersion") << nl;
    }
    if (metadata.found("solver"))
    {
        Info<< "    solver = " << metadata.get<word>("solver") << nl;
    }
    Info<< "    deltaT = " << runTime.deltaTValue() << endl;

    metadataValidated_ = true;
}


template<class Type>
void Foam::resimTableFvPatchField<Type>::initSpatialInterpolation() const
{
    if (spatialInterpInitialized_)
    {
        return;
    }

    spatialInterpInitialized_ = true;

    // v1.2: a window that rotates or co-rotates (or spatialRecipe
    // surface): the surface recipe on the store's points turned to the
    // window position; a fixed window and resimLegacy: the v1.1 class below
    if
    (
        faceRecipe_.init
        (
            this->patch(),
            this->db().time().globalPath()/dataDir_/this->patch().name(),
            "resim"
        )
    )
    {
        return;
    }

    // Read source points from boundaryData/<patchName>/points
    const fileName pointsPath
    (
        this->db().time().globalPath()
      / dataDir_
      / this->patch().name()
      / "points"
    );

    if (!isFile(pointsPath))
    {
        // No points file - assume same resolution, no spatial interpolation needed
        DebugInfo
            << "No points file found at " << pointsPath << nl
            << "    Assuming same resolution - no spatial interpolation" << endl;
        return;
    }

    // Read source points
    IFstream is(pointsPath);
    if (!is.good())
    {
        WarningInFunction
            << "Cannot read points file " << pointsPath << nl
            << "    Assuming same resolution - no spatial interpolation" << endl;
        return;
    }

    // writeSubsetMesh emits points with a FoamFile header; Field<vector>(Istream&)
    // delegates to List::readList which expects raw `<size>(` as the first token
    // and fatals on the FoamFile word. Peel the header (if present) before
    // delegating to the List reader.
    {
        token firstTok(is);
        if (firstTok.isWord() && firstTok.wordToken() == "FoamFile")
        {
            // Consume the entire header dictionary "{ ... }"
            dictionary headerDict(is);

            // Honour the header's format: binary stores write binary points
            if (headerDict.found("format"))
            {
                is.format
                (
                    headerDict.get<word>("format") == "binary"
                  ? IOstreamOption::BINARY
                  : IOstreamOption::ASCII
                );
            }
        }
        else
        {
            // Not a FoamFile-headered file; rewind to re-read from the start.
            is.stdStream().clear();
            is.stdStream().seekg(0);
        }
    }

    vectorField srcPoints(is);

    // Get target points (current patch face centers)
    const vectorField tgtPoints(this->patch().Cf());

    // Check if interpolation is needed
    if (srcPoints.size() == tgtPoints.size())
    {
        // Same number of points - check if they're identical
        bool identical = true;
        const scalar tol = 1e-10;

        forAll(srcPoints, i)
        {
            if (mag(srcPoints[i] - tgtPoints[i]) > tol)
            {
                identical = false;
                break;
            }
        }

        if (identical)
        {
            DebugInfo
                << "Source and target points are identical - no spatial interpolation" << endl;
            return;
        }
    }

    // Need interpolation - read bounding box from metadata
    const fileName metadataPath
    (
        this->db().time().globalPath()
      / dataDir_
      / this->patch().name()
      / "extractionMetadata"
    );

    if (isFile(metadataPath))
    {
        IFstream metaIs(metadataPath);
        if (metaIs.good())
        {
            dictionary metadata(metaIs);
            if (metadata.found("boundingBox"))
            {
                boundingBox_ = metadata.get<boundBox>("boundingBox");
            }
        }
    }

    // If no bounding box from metadata, compute from source points
    if (boundingBox_.empty())
    {
        boundingBox_ = boundBox(srcPoints);
        boundingBox_.grow(1e-4 * boundingBox_.mag());
    }

    // Create spatial interpolation
    spatialInterpPtr_.reset
    (
        new spatialInterpolation2D
        (
            srcPoints,
            tgtPoints,
            boundingBox_,
            resimLegacy::on(this->db().time())   // the v1.1 search radius
        )
    );

    // Report interpolation mode
    if (spatialInterpPtr_->needsInterpolation())
    {
        Info<< "resim BC on patch " << this->patch().name()
            << ": spatial interpolation initialized" << nl
            << "    Source points: " << srcPoints.size() << nl
            << "    Target points: " << tgtPoints.size() << nl
            << "    Mode: "
            << (spatialInterpPtr_->isRefinement() ? "BARYCENTRIC (refinement)"
                                                   : "AREA_WEIGHTED (coarsening)")
            << endl;
    }
}


template<class Type>
Type Foam::resimTableFvPatchField<Type>::catmullRomCentripetal
(
    const Type& p0,
    const Type& p1,
    const Type& p2,
    const Type& p3,
    scalar t0,
    scalar t1,
    scalar t2,
    scalar t3,
    scalar t
) const
{
    // Centripetal Catmull-Rom spline interpolation
    // Handles non-uniform time spacing correctly (important for adaptive dt)
    //
    // Reference: Barry & Goldman (1988) "A recursive evaluation algorithm
    //            for a class of Catmull-Rom splines"
    //
    // The centripetal parameterization uses alpha=0.5 for the knot sequence,
    // which prevents cusps and self-intersections with non-uniform data.
    //
    // Knot parameterization with alpha=0.5 (centripetal):
    //   For 1D time data, |t_{i+1} - t_i|^0.5 simplifies since time is monotonic

    // Compute knot intervals using centripetal parameterization
    // For time values (1D), the "distance" is just the time difference
    const scalar dt01 = Foam::sqrt(Foam::mag(t1 - t0));
    const scalar dt12 = Foam::sqrt(Foam::mag(t2 - t1));
    const scalar dt23 = Foam::sqrt(Foam::mag(t3 - t2));

    // Avoid division by zero for duplicate times
    const scalar eps = SMALL;

    // Knot values (cumulative)
    const scalar k0 = 0.0;
    const scalar k1 = k0 + max(dt01, eps);
    const scalar k2 = k1 + max(dt12, eps);
    const scalar k3 = k2 + max(dt23, eps);

    // Map input time t to knot parameter u
    // t is in [t1, t2], map to u in [k1, k2]
    const scalar alpha = (t - t1) / (t2 - t1 + eps);
    const scalar u = k1 + alpha * (k2 - k1);

    // Barry-Goldman pyramid algorithm for Catmull-Rom evaluation
    // First level interpolations
    const Type A1 = (k1 - u)/(k1 - k0 + eps) * p0 + (u - k0)/(k1 - k0 + eps) * p1;
    const Type A2 = (k2 - u)/(k2 - k1 + eps) * p1 + (u - k1)/(k2 - k1 + eps) * p2;
    const Type A3 = (k3 - u)/(k3 - k2 + eps) * p2 + (u - k2)/(k3 - k2 + eps) * p3;

    // Second level interpolations
    const Type B1 = (k2 - u)/(k2 - k0 + eps) * A1 + (u - k0)/(k2 - k0 + eps) * A2;
    const Type B2 = (k3 - u)/(k3 - k1 + eps) * A2 + (u - k1)/(k3 - k1 + eps) * A3;

    // Final interpolation
    const Type C = (k2 - u)/(k2 - k1 + eps) * B1 + (u - k1)/(k2 - k1 + eps) * B2;

    return C;
}


// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

template<class Type>
Foam::resimTableFvPatchField<Type>::resimTableFvPatchField
(
    const fvPatch& p,
    const DimensionedField<Type, volMesh>& iF
)
:
    fixedValueFvPatchField<Type>(p, iF),
    dataDir_("constant/boundaryData"),
    fieldTableName_(iF.name()),
    setAverage_(false),
    offset_(Zero),
    fixesValue_(true),
    allowTimeInterpolation_(false),
    timeInterpolationScheme_(timeInterpScheme::LINEAR),
    reportFlux_(false),
    spongeInflowWeight_(1.0),
    spongeOutflowWeight_(1.0),
    spongeTransitionWidth_(0.1),
    phiName_("phi"),
    spongeWeightRelax_(1.0),
    spongeWeightsPrev_(),
    spongeInflowWeightFinal_(1.0),
    spongeRampTime_(0.0),
    spongeInflowWeightFinal2_(1.0),
    spongeRampStart2_(0.0),
    spongeRampTime2_(0.0),
    spongeAdaptive_(false),
    spongeDriftTimeConst_(0.5),
    spongeDriftURef_(1.0),
    spongeDriftRef_(0.1),
    spongeAdaptiveWMin_(0.3),
    spongeAdaptiveWMax_(0.7),
    spongeReportDrift_(false),
    spongeDriftFilt_(0.0),
    spongeDriftLastT_(-GREAT),
    spongeGeometricBlend_(false),
    spongeFlowDir_(1, 0, 0),
    sampleTimes_(),
    sampleTimeIndex0_(-1),
    sampleTimeIndex1_(-1),
    sampleTimeIndex2_(-1),
    sampleTimeIndex3_(-1),
    sampledValues0_(),
    sampledValues1_(),
    sampledValues2_(),
    sampledValues3_(),
    metadataValidated_(false),
    spatialInterpPtr_(nullptr),
    boundingBox_(),
    spatialInterpInitialized_(false)
{}


template<class Type>
Foam::resimTableFvPatchField<Type>::resimTableFvPatchField
(
    const fvPatch& p,
    const DimensionedField<Type, volMesh>& iF,
    const dictionary& dict
)
:
    fixedValueFvPatchField<Type>(p, iF, dict, IOobjectOption::MUST_READ),
    dataDir_(dict.getOrDefault<fileName>("dataDir", "constant/boundaryData")),
    fieldTableName_(dict.getOrDefault<word>("fieldTableName", iF.name())),
    setAverage_(dict.getOrDefault("setAverage", false)),
    offset_(dict.getOrDefault<Type>("offset", Zero)),
    fixesValue_(dict.getOrDefault("fixesValue", true)),
    allowTimeInterpolation_(dict.getOrDefault("allowTimeInterpolation", false)),
    timeInterpolationScheme_(timeInterpScheme::LINEAR),
    reportFlux_(dict.getOrDefault("reportFlux", false)),
    spongeInflowWeight_(dict.getOrDefault<scalar>("spongeInflowWeight", 1.0)),
    spongeOutflowWeight_(dict.getOrDefault<scalar>("spongeOutflowWeight", 1.0)),
    spongeTransitionWidth_(dict.getOrDefault<scalar>("spongeTransitionWidth", 0.1)),
    phiName_(dict.getOrDefault<word>("phi", "phi")),
    spongeWeightRelax_(dict.getOrDefault<scalar>("spongeWeightRelax", 1.0)),
    spongeWeightsPrev_(),
    spongeInflowWeightFinal_
    (
        dict.getOrDefault<scalar>
        (
            "spongeInflowWeightFinal",
            dict.getOrDefault<scalar>("spongeInflowWeight", 1.0)
        )
    ),
    spongeRampTime_(dict.getOrDefault<scalar>("spongeRampTime", 0.0)),
    spongeInflowWeightFinal2_
    (
        dict.getOrDefault<scalar>
        (
            "spongeInflowWeightFinal2",
            dict.getOrDefault<scalar>
            (
                "spongeInflowWeightFinal",
                dict.getOrDefault<scalar>("spongeInflowWeight", 1.0)
            )
        )
    ),
    spongeRampStart2_(dict.getOrDefault<scalar>("spongeRampStart2", 0.0)),
    spongeRampTime2_(dict.getOrDefault<scalar>("spongeRampTime2", 0.0)),
    spongeAdaptive_(dict.getOrDefault("spongeAdaptive", false)),
    spongeDriftTimeConst_(dict.getOrDefault<scalar>("spongeDriftTimeConst", 0.5)),
    spongeDriftURef_(dict.getOrDefault<scalar>("spongeDriftURef", 1.0)),
    spongeDriftRef_(dict.getOrDefault<scalar>("spongeDriftRef", 0.1)),
    spongeAdaptiveWMin_(dict.getOrDefault<scalar>("spongeAdaptiveWMin", 0.3)),
    spongeAdaptiveWMax_(dict.getOrDefault<scalar>("spongeAdaptiveWMax", 0.7)),
    spongeReportDrift_(dict.getOrDefault("spongeReportDrift", false)),
    spongeDriftFilt_(dict.getOrDefault<scalar>("spongeDriftFilt", 0.0)),
    spongeDriftLastT_(-GREAT),
    spongeGeometricBlend_(dict.getOrDefault("spongeGeometricBlend", false)),
    spongeFlowDir_(dict.getOrDefault<vector>("spongeFlowDir", vector(1, 0, 0))),
    sampleTimes_(),
    sampleTimeIndex0_(-1),
    sampleTimeIndex1_(-1),
    sampleTimeIndex2_(-1),
    sampleTimeIndex3_(-1),
    sampledValues0_(),
    sampledValues1_(),
    sampledValues2_(),
    sampledValues3_(),
    metadataValidated_(false),
    spatialInterpPtr_(nullptr),
    boundingBox_(),
    spatialInterpInitialized_(false),
    faceRecipe_(dict, pTraits<Type>::nComponents == 1)
{
    // Parse time interpolation scheme
    const word schemeStr = dict.getOrDefault<word>("timeInterpolationScheme", "linear");
    if (schemeStr == "cubic")
    {
        timeInterpolationScheme_ = timeInterpScheme::CUBIC;
    }
    else if (schemeStr != "linear")
    {
        FatalIOErrorInFunction(dict)
            << "Unknown timeInterpolationScheme: " << schemeStr << nl
            << "    Valid options: linear, cubic" << nl
            << exit(FatalIOError);
    }

    // Note: value is already read by parent fixedValueFvPatchField constructor
    // with IOobjectOption::MUST_READ - do NOT read it again here as compound
    // tokens can only be transferred once
}


template<class Type>
Foam::resimTableFvPatchField<Type>::resimTableFvPatchField
(
    const resimTableFvPatchField<Type>& ptf,
    const fvPatch& p,
    const DimensionedField<Type, volMesh>& iF,
    const fvPatchFieldMapper& mapper
)
:
    fixedValueFvPatchField<Type>(ptf, p, iF, mapper),
    dataDir_(ptf.dataDir_),
    fieldTableName_(ptf.fieldTableName_),
    setAverage_(ptf.setAverage_),
    offset_(ptf.offset_),
    fixesValue_(ptf.fixesValue_),
    allowTimeInterpolation_(ptf.allowTimeInterpolation_),
    timeInterpolationScheme_(ptf.timeInterpolationScheme_),
    reportFlux_(ptf.reportFlux_),
    spongeInflowWeight_(ptf.spongeInflowWeight_),
    spongeOutflowWeight_(ptf.spongeOutflowWeight_),
    spongeTransitionWidth_(ptf.spongeTransitionWidth_),
    phiName_(ptf.phiName_),
    spongeWeightRelax_(ptf.spongeWeightRelax_),
    spongeWeightsPrev_(ptf.spongeWeightsPrev_),
    spongeInflowWeightFinal_(ptf.spongeInflowWeightFinal_),
    spongeRampTime_(ptf.spongeRampTime_),
    spongeInflowWeightFinal2_(ptf.spongeInflowWeightFinal2_),
    spongeRampStart2_(ptf.spongeRampStart2_),
    spongeRampTime2_(ptf.spongeRampTime2_),
    spongeAdaptive_(ptf.spongeAdaptive_),
    spongeDriftTimeConst_(ptf.spongeDriftTimeConst_),
    spongeDriftURef_(ptf.spongeDriftURef_),
    spongeDriftRef_(ptf.spongeDriftRef_),
    spongeAdaptiveWMin_(ptf.spongeAdaptiveWMin_),
    spongeAdaptiveWMax_(ptf.spongeAdaptiveWMax_),
    spongeReportDrift_(ptf.spongeReportDrift_),
    spongeDriftFilt_(ptf.spongeDriftFilt_),
    spongeDriftLastT_(ptf.spongeDriftLastT_),
    spongeGeometricBlend_(ptf.spongeGeometricBlend_),
    spongeFlowDir_(ptf.spongeFlowDir_),
    sampleTimes_(ptf.sampleTimes_),
    sampleTimeIndex0_(-1),
    sampleTimeIndex1_(-1),
    sampleTimeIndex2_(-1),
    sampleTimeIndex3_(-1),
    sampledValues0_(),
    sampledValues1_(),
    sampledValues2_(),
    sampledValues3_(),
    metadataValidated_(ptf.metadataValidated_),
    spatialInterpPtr_(nullptr),
    boundingBox_(),
    spatialInterpInitialized_(false),
    faceRecipe_(ptf.faceRecipe_)
{}


template<class Type>
Foam::resimTableFvPatchField<Type>::resimTableFvPatchField
(
    const resimTableFvPatchField<Type>& ptf
)
:
    // 2-arg copy ctor: the single-arg fixedValueFvPatchField(ptf) is deprecated
    // in v2606 ("2026-03: soon = delete"); pass the internal field explicitly.
    fixedValueFvPatchField<Type>(ptf, ptf.internalField()),
    dataDir_(ptf.dataDir_),
    fieldTableName_(ptf.fieldTableName_),
    setAverage_(ptf.setAverage_),
    offset_(ptf.offset_),
    fixesValue_(ptf.fixesValue_),
    allowTimeInterpolation_(ptf.allowTimeInterpolation_),
    timeInterpolationScheme_(ptf.timeInterpolationScheme_),
    reportFlux_(ptf.reportFlux_),
    spongeInflowWeight_(ptf.spongeInflowWeight_),
    spongeOutflowWeight_(ptf.spongeOutflowWeight_),
    spongeTransitionWidth_(ptf.spongeTransitionWidth_),
    phiName_(ptf.phiName_),
    spongeWeightRelax_(ptf.spongeWeightRelax_),
    spongeWeightsPrev_(ptf.spongeWeightsPrev_),
    spongeInflowWeightFinal_(ptf.spongeInflowWeightFinal_),
    spongeRampTime_(ptf.spongeRampTime_),
    spongeInflowWeightFinal2_(ptf.spongeInflowWeightFinal2_),
    spongeRampStart2_(ptf.spongeRampStart2_),
    spongeRampTime2_(ptf.spongeRampTime2_),
    spongeAdaptive_(ptf.spongeAdaptive_),
    spongeDriftTimeConst_(ptf.spongeDriftTimeConst_),
    spongeDriftURef_(ptf.spongeDriftURef_),
    spongeDriftRef_(ptf.spongeDriftRef_),
    spongeAdaptiveWMin_(ptf.spongeAdaptiveWMin_),
    spongeAdaptiveWMax_(ptf.spongeAdaptiveWMax_),
    spongeReportDrift_(ptf.spongeReportDrift_),
    spongeDriftFilt_(ptf.spongeDriftFilt_),
    spongeDriftLastT_(ptf.spongeDriftLastT_),
    spongeGeometricBlend_(ptf.spongeGeometricBlend_),
    spongeFlowDir_(ptf.spongeFlowDir_),
    sampleTimes_(ptf.sampleTimes_),
    sampleTimeIndex0_(ptf.sampleTimeIndex0_),
    sampleTimeIndex1_(ptf.sampleTimeIndex1_),
    sampleTimeIndex2_(ptf.sampleTimeIndex2_),
    sampleTimeIndex3_(ptf.sampleTimeIndex3_),
    sampledValues0_(ptf.sampledValues0_),
    sampledValues1_(ptf.sampledValues1_),
    sampledValues2_(ptf.sampledValues2_),
    sampledValues3_(ptf.sampledValues3_),
    metadataValidated_(ptf.metadataValidated_),
    spatialInterpPtr_(nullptr),
    boundingBox_(ptf.boundingBox_),
    spatialInterpInitialized_(false),
    faceRecipe_(ptf.faceRecipe_)
{}


template<class Type>
Foam::resimTableFvPatchField<Type>::resimTableFvPatchField
(
    const resimTableFvPatchField<Type>& ptf,
    const DimensionedField<Type, volMesh>& iF
)
:
    fixedValueFvPatchField<Type>(ptf, iF),
    dataDir_(ptf.dataDir_),
    fieldTableName_(ptf.fieldTableName_),
    setAverage_(ptf.setAverage_),
    offset_(ptf.offset_),
    fixesValue_(ptf.fixesValue_),
    allowTimeInterpolation_(ptf.allowTimeInterpolation_),
    timeInterpolationScheme_(ptf.timeInterpolationScheme_),
    reportFlux_(ptf.reportFlux_),
    spongeInflowWeight_(ptf.spongeInflowWeight_),
    spongeOutflowWeight_(ptf.spongeOutflowWeight_),
    spongeTransitionWidth_(ptf.spongeTransitionWidth_),
    phiName_(ptf.phiName_),
    spongeWeightRelax_(ptf.spongeWeightRelax_),
    spongeWeightsPrev_(ptf.spongeWeightsPrev_),
    spongeInflowWeightFinal_(ptf.spongeInflowWeightFinal_),
    spongeRampTime_(ptf.spongeRampTime_),
    spongeInflowWeightFinal2_(ptf.spongeInflowWeightFinal2_),
    spongeRampStart2_(ptf.spongeRampStart2_),
    spongeRampTime2_(ptf.spongeRampTime2_),
    spongeAdaptive_(ptf.spongeAdaptive_),
    spongeDriftTimeConst_(ptf.spongeDriftTimeConst_),
    spongeDriftURef_(ptf.spongeDriftURef_),
    spongeDriftRef_(ptf.spongeDriftRef_),
    spongeAdaptiveWMin_(ptf.spongeAdaptiveWMin_),
    spongeAdaptiveWMax_(ptf.spongeAdaptiveWMax_),
    spongeReportDrift_(ptf.spongeReportDrift_),
    spongeDriftFilt_(ptf.spongeDriftFilt_),
    spongeDriftLastT_(ptf.spongeDriftLastT_),
    spongeGeometricBlend_(ptf.spongeGeometricBlend_),
    spongeFlowDir_(ptf.spongeFlowDir_),
    sampleTimes_(ptf.sampleTimes_),
    sampleTimeIndex0_(ptf.sampleTimeIndex0_),
    sampleTimeIndex1_(ptf.sampleTimeIndex1_),
    sampleTimeIndex2_(ptf.sampleTimeIndex2_),
    sampleTimeIndex3_(ptf.sampleTimeIndex3_),
    sampledValues0_(ptf.sampledValues0_),
    sampledValues1_(ptf.sampledValues1_),
    sampledValues2_(ptf.sampledValues2_),
    sampledValues3_(ptf.sampledValues3_),
    metadataValidated_(ptf.metadataValidated_),
    spatialInterpPtr_(nullptr),
    boundingBox_(ptf.boundingBox_),
    spatialInterpInitialized_(false),
    faceRecipe_(ptf.faceRecipe_)
{}


// * * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * //

template<class Type>
void Foam::resimTableFvPatchField<Type>::autoMap
(
    const fvPatchFieldMapper& m
)
{
    fixedValueFvPatchField<Type>::autoMap(m);

    // Clear cached data - will reload on next updateCoeffs
    sampledValues0_.clear();
    sampledValues1_.clear();
    sampledValues2_.clear();
    sampledValues3_.clear();
    sampleTimeIndex0_ = -1;
    sampleTimeIndex1_ = -1;
    sampleTimeIndex2_ = -1;
    sampleTimeIndex3_ = -1;
}


template<class Type>
void Foam::resimTableFvPatchField<Type>::rmap
(
    const fvPatchField<Type>& ptf,
    const labelList& addr
)
{
    fixedValueFvPatchField<Type>::rmap(ptf, addr);

    // Clear cached data
    sampledValues0_.clear();
    sampledValues1_.clear();
    sampledValues2_.clear();
    sampledValues3_.clear();
    sampleTimeIndex0_ = -1;
    sampleTimeIndex1_ = -1;
    sampleTimeIndex2_ = -1;
    sampleTimeIndex3_ = -1;
}


template<class Type>
void Foam::resimTableFvPatchField<Type>::updateCoeffs()
{
    if (this->updated())
    {
        return;
    }

    // Validate extraction metadata (once)
    validateMetadata();

    // Load/check sample times and data
    checkTable();

    const scalar currentTime = this->db().time().value();

    // Compute interpolated values
    Field<Type>& patchValues = *this;

    // Get bracketing times t1 and t2 (currentTime is between them)
    const scalar t1 = sampleTimes_[sampleTimeIndex1_].value();
    const scalar t2 = sampleTimes_[sampleTimeIndex2_].value();

    if (sampleTimeIndex1_ == sampleTimeIndex2_)
    {
        // No interpolation needed - exact time match or at boundary
        patchValues = sampledValues1_ + offset_;
    }
    else
    {
        // Time does not exactly match a sample time
        // Check if interpolation is allowed
        if (!allowTimeInterpolation_)
        {
            // Use tolerance based on deltaT (1% of timestep interval)
            const scalar timeTol = 0.01 * (t2 - t1);

            // Check if we're close enough to t1 or t2 to consider it a match
            const bool closeToT1 = (mag(currentTime - t1) <= timeTol);
            const bool closeToT2 = (mag(currentTime - t2) <= timeTol);

            if (!closeToT1 && !closeToT2)
            {
                FatalErrorInFunction
                    << "Current time " << currentTime
                    << " does not match any available sample time." << nl
                    << "    Nearest lower sample: " << t1 << nl
                    << "    Nearest upper sample: " << t2 << nl
                    << "    Patch: " << this->patch().name() << nl << nl
                    << "    Time interpolation is disabled (allowTimeInterpolation = false)." << nl
                    << "    This BC requires exact timestep matching with the extraction." << nl << nl
                    << "    Options:" << nl
                    << "      1. Ensure reconstruction uses identical deltaT as extraction" << nl
                    << "      2. Set allowTimeInterpolation = true in the BC configuration" << nl
                    << "         to permit linear interpolation between available timesteps" << nl
                    << exit(FatalError);
            }

            // Close enough to t1 or t2 - use the nearest without interpolation
            if (closeToT2)
            {
                patchValues = sampledValues2_ + offset_;
            }
            else
            {
                patchValues = sampledValues1_ + offset_;
            }
        }
        else
        {
            // Temporal interpolation is allowed
            const scalar alpha = (currentTime - t1) / (t2 - t1 + SMALL);

            // Check if cubic interpolation is possible and requested
            // Cubic requires 4 distinct points; if i0==i1 or i2==i3, fall back to linear
            const bool useCubic =
                (timeInterpolationScheme_ == timeInterpScheme::CUBIC)
             && (sampleTimeIndex0_ != sampleTimeIndex1_)
             && (sampleTimeIndex2_ != sampleTimeIndex3_);

            if (useCubic)
            {
                // Centripetal Catmull-Rom cubic spline interpolation (per-face)
                // Get all 4 time values for proper non-uniform spacing handling
                const scalar t0 = sampleTimes_[sampleTimeIndex0_].value();
                const scalar t3 = sampleTimes_[sampleTimeIndex3_].value();

                patchValues.setSize(sampledValues1_.size());

                forAll(patchValues, facei)
                {
                    patchValues[facei] = catmullRomCentripetal
                    (
                        sampledValues0_[facei],
                        sampledValues1_[facei],
                        sampledValues2_[facei],
                        sampledValues3_[facei],
                        t0, t1, t2, t3,
                        currentTime
                    ) + offset_;
                }

                DebugInfo
                    << "Cubic time interpolation (centripetal): t=" << currentTime
                    << " using t0=" << t0 << " t1=" << t1
                    << " t2=" << t2 << " t3=" << t3 << endl;
            }
            else
            {
                // Linear temporal interpolation
                patchValues =
                    (1.0 - alpha) * sampledValues1_
                  + alpha * sampledValues2_
                  + offset_;

                DebugInfo
                    << "Linear time interpolation: t=" << currentTime
                    << " between " << t1 << " and " << t2
                    << " alpha=" << alpha << endl;
            }
        }
    }

    // SPONGE 2026-06-10: absorbing blend with the interior solution.
    // Hard Dirichlet from source data reflects outgoing vortices; the
    // resulting mismatch energy accumulates in the (matrix-poor) boundary
    // cells and grows exponentially (observed on sqc-sides mode-3: Courant
    // 3.5 -> 87 within 50 steps). Blending the prescribed value toward the
    // interior (zero-gradient) value at OUTFLOW faces lets fluctuations
    // exit, mirroring the mode-2 ghost-cell sponge fix. Inflow faces keep
    // (mostly) the source value so the driving signal still enters.
    // Defaults (both weights 1.0) preserve the legacy hard-Dirichlet path.
    if (spongeOutflowWeight_ < 1.0 || spongeInflowWeight_ < 1.0)
    {
        const auto* phiPtr =
            this->db().objectRegistry::template cfindObject<surfaceScalarField>
            (
                phiName_
            );

        if (phiPtr)
        {
            const scalarField& phip =
                phiPtr->boundaryField()[this->patch().index()];

            scalar phiMax = max(mag(phip));
            reduce(phiMax, maxOp<scalar>());
            phiMax = max(phiMax, SMALL);

            const Field<Type> internalValues(this->patchInternalField());

            // Temporal relaxation state (suppresses per-step weight
            // flip-flop at flux-reversal faces; see spongeWeightRelax)
            const bool relaxW =
                (spongeWeightRelax_ < 1.0)
             && (spongeWeightsPrev_.size() == patchValues.size());
            const bool initPrev =
                (spongeWeightRelax_ < 1.0)
             && (spongeWeightsPrev_.size() != patchValues.size());
            if (initPrev)
            {
                spongeWeightsPrev_.setSize(patchValues.size());
            }

            // Cold-start ramp: effective inflow weight slides linearly from
            // spongeInflowWeight (anchored) to spongeInflowWeightFinal
            // (absorbing) over spongeRampTime seconds measured from the
            // extraction window start (restart-invariant)
            scalar wInEff = spongeInflowWeight_;
            if (spongeRampTime_ > SMALL && !sampleTimes_.empty())
            {
                const scalar t0 = sampleTimes_.first().value();
                const scalar frac =
                    min(max((currentTime - t0)/spongeRampTime_, 0.0), 1.0);
                wInEff =
                    spongeInflowWeight_
                  + frac*(spongeInflowWeightFinal_ - spongeInflowWeight_);
            }

            // Second ramp segment: re-firm the inflow anchor for the late,
            // drift-prone phase (empirical tolerance map: soft weights are
            // required while the window flow develops, firm weights once
            // phase drift vs the source would otherwise accumulate)
            if (spongeRampTime2_ > SMALL && !sampleTimes_.empty())
            {
                const scalar t0 = sampleTimes_.first().value();
                const scalar frac2 =
                    min
                    (
                        max
                        (
                            (currentTime - t0 - spongeRampStart2_)
                           /spongeRampTime2_,
                            0.0
                        ),
                        1.0
                    );
                wInEff = wInEff + frac2*(spongeInflowWeightFinal2_ - wInEff);
            }

            // ADAPTIVE drift-feedback weight (portable across windows):
            // measure patch-mean normalized mismatch between the interior
            // and the source, EMA-filter it (so vortex transients stay
            // absorbed and only secular drift firms the anchor), map to a
            // weight, and take the max with the ramped weight so the
            // cold-start anchor is preserved.
            if (spongeAdaptive_)
            {
                const scalarField magSf(this->patch().magSf());
                const scalar sumSf = max(gSum(magSf), SMALL);
                const scalar D =
                    Foam::sqrt
                    (
                        gSum(magSqr(patchValues - internalValues)*magSf)
                       /sumSf
                    )/max(spongeDriftURef_, SMALL);

                // advance the EMA once per timestep (updateCoeffs runs
                // multiple times per step inside PIMPLE)
                if (currentTime > spongeDriftLastT_ + SMALL)
                {
                    const scalar dt = this->db().time().deltaTValue();
                    const scalar a =
                        min(dt/max(spongeDriftTimeConst_, SMALL), 1.0);
                    spongeDriftFilt_ += a*(D - spongeDriftFilt_);
                    spongeDriftLastT_ = currentTime;

                    if (spongeReportDrift_ && Pstream::master())
                    {
                        Info<< "spongeAdaptive[" << this->patch().name()
                            << "] t=" << currentTime
                            << " D=" << D
                            << " Dfilt=" << spongeDriftFilt_
                            << " wInAdapt="
                            << spongeAdaptiveWMin_
                             + (spongeAdaptiveWMax_ - spongeAdaptiveWMin_)
                              *min(spongeDriftFilt_/max(spongeDriftRef_, SMALL), 1.0)
                            << endl;
                    }
                }

                const scalar wInAdapt =
                    spongeAdaptiveWMin_
                  + (spongeAdaptiveWMax_ - spongeAdaptiveWMin_)
                   *min(spongeDriftFilt_/max(spongeDriftRef_, SMALL), 1.0);

                wInEff = max(wInEff, wInAdapt);
            }

            // Geometric blend support: outward-normal projection on the
            // mean-flow direction. s=-1 upstream face (admit), +1 downstream
            // (absorb), ~0 lateral (midpoint). Static, feedback-free.
            vectorField nHat;
            if (spongeGeometricBlend_)
            {
                const vector fd =
                    spongeFlowDir_/max(mag(spongeFlowDir_), SMALL);
                nHat = this->patch().nf()();
                forAll(nHat, fi)
                {
                    nHat[fi] = vector(nHat[fi] & fd, 0, 0);
                }
            }

            forAll(patchValues, facei)
            {
                scalar s;
                if (spongeGeometricBlend_)
                {
                    s = nHat[facei].x();
                }
                else
                {
                    // Normalized signed flux: + = outflow, - = inflow
                    const scalar phiNorm = phip[facei] / phiMax;
                    s = Foam::tanh(phiNorm / spongeTransitionWidth_);
                }

                // s=-1 (strong inflow)  -> w = wInEff
                // s=+1 (strong outflow) -> w = spongeOutflowWeight_
                scalar w =
                    0.5
                   *(
                        (wInEff + spongeOutflowWeight_)
                      + (spongeOutflowWeight_ - wInEff)*s
                    );

                if (relaxW)
                {
                    w = (1.0 - spongeWeightRelax_)*spongeWeightsPrev_[facei]
                      + spongeWeightRelax_*w;
                }
                if (relaxW || initPrev)
                {
                    spongeWeightsPrev_[facei] = w;
                }

                patchValues[facei] =
                    w*patchValues[facei]
                  + (1.0 - w)*internalValues[facei];
            }
        }
    }

    // Report flux through patch (vector fields only, i.e., velocity)
    // This reports BEFORE adjustPhi, showing the BC's prescribed flux contribution
    // and the total mesh flux imbalance that adjustPhi will need to correct
    if (reportFlux_)
    {
        if constexpr (std::is_same_v<Type, vector>)
        {
            // Compute flux through this patch: phi = U & Sf (face area vector)
            const vectorField& Sf = this->patch().Sf();
            const scalarField flux(patchValues & Sf);
            const scalar thisNetFlux = gSum(flux);
            const scalar thisInFlux = gSum(neg(flux) * flux);   // negative = into domain
            const scalar thisOutFlux = gSum(pos(flux) * flux);  // positive = out of domain

            // Compute total mesh flux from ALL boundary patches
            // This shows the imbalance that adjustPhi will correct
            const fvMesh& mesh = this->patch().boundaryMesh().mesh();
            const volVectorField& U =
                mesh.template lookupObject<volVectorField>(this->internalField().name());

            scalar totalMeshFlux = 0;
            scalar fixedFlux = 0;      // Flux from patches where fixesValue=true
            scalar adjustableFlux = 0; // Flux from patches where fixesValue=false

            forAll(U.boundaryField(), patchi)
            {
                const fvPatchVectorField& Up = U.boundaryField()[patchi];
                const vectorField& pSf = Up.patch().Sf();
                const scalar patchFlux = gSum(Up & pSf);
                totalMeshFlux += patchFlux;

                if (Up.fixesValue())
                {
                    fixedFlux += patchFlux;
                }
                else
                {
                    adjustableFlux += patchFlux;
                }
            }

            Info<< "resim flux [" << this->patch().name() << "]"
                << " t=" << this->db().time().value()
                << " thisPatch=" << thisNetFlux
                << " (in=" << thisInFlux << " out=" << thisOutFlux << ")"
                << " | MESH TOTAL=" << totalMeshFlux
                << " (fixed=" << fixedFlux
                << " adjustable=" << adjustableFlux << ")"
                << " | adjustPhi will correct: " << -totalMeshFlux
                << endl;
        }
    }

    fixedValueFvPatchField<Type>::updateCoeffs();
}


template<class Type>
void Foam::resimTableFvPatchField<Type>::write(Ostream& os) const
{
    fixedValueFvPatchField<Type>::write(os);

    os.writeEntry("dataDir", dataDir_);
    faceRecipe_.write(os);

    if (fieldTableName_ != this->internalField().name())
    {
        os.writeEntry("fieldTableName", fieldTableName_);
    }

    if (setAverage_)
    {
        os.writeEntry("setAverage", setAverage_);
    }

    if (mag(offset_) > SMALL)
    {
        os.writeEntry("offset", offset_);
    }

    if (!fixesValue_)
    {
        os.writeEntry("fixesValue", fixesValue_);
    }

    if (allowTimeInterpolation_)
    {
        os.writeEntry("allowTimeInterpolation", allowTimeInterpolation_);

        // Only write scheme if interpolation is enabled (otherwise irrelevant)
        if (timeInterpolationScheme_ == timeInterpScheme::CUBIC)
        {
            os.writeEntry("timeInterpolationScheme", "cubic");
        }
        // Don't write "linear" - it's the default
    }

    if (reportFlux_)
    {
        os.writeEntry("reportFlux", reportFlux_);
    }

    if (spongeInflowWeight_ < 1.0 || spongeOutflowWeight_ < 1.0)
    {
        os.writeEntry("spongeInflowWeight", spongeInflowWeight_);
        os.writeEntry("spongeOutflowWeight", spongeOutflowWeight_);
        os.writeEntry("spongeTransitionWidth", spongeTransitionWidth_);
        os.writeEntry("phi", phiName_);
        if (spongeWeightRelax_ < 1.0)
        {
            os.writeEntry("spongeWeightRelax", spongeWeightRelax_);
        }
        if (spongeRampTime_ > SMALL)
        {
            os.writeEntry("spongeInflowWeightFinal", spongeInflowWeightFinal_);
            os.writeEntry("spongeRampTime", spongeRampTime_);
        }
        if (spongeRampTime2_ > SMALL)
        {
            os.writeEntry("spongeInflowWeightFinal2", spongeInflowWeightFinal2_);
            os.writeEntry("spongeRampStart2", spongeRampStart2_);
            os.writeEntry("spongeRampTime2", spongeRampTime2_);
        }
        if (spongeGeometricBlend_)
        {
            os.writeEntry("spongeGeometricBlend", spongeGeometricBlend_);
            os.writeEntry("spongeFlowDir", spongeFlowDir_);
        }
        if (spongeAdaptive_)
        {
            os.writeEntry("spongeAdaptive", spongeAdaptive_);
            os.writeEntry("spongeDriftTimeConst", spongeDriftTimeConst_);
            os.writeEntry("spongeDriftURef", spongeDriftURef_);
            os.writeEntry("spongeDriftRef", spongeDriftRef_);
            os.writeEntry("spongeAdaptiveWMin", spongeAdaptiveWMin_);
            os.writeEntry("spongeAdaptiveWMax", spongeAdaptiveWMax_);
            os.writeEntry("spongeDriftFilt", spongeDriftFilt_);
            if (spongeReportDrift_)
            {
                os.writeEntry("spongeReportDrift", spongeReportDrift_);
            }
        }
    }
}


// ************************************************************************* //
