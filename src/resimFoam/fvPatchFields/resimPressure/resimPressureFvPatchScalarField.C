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

#include "resimPressureFvPatchField.H"
#include "addToRunTimeSelectionTable.H"
#include "fvPatchFieldMapper.H"
#include "volFields.H"
#include "surfaceFields.H"
#include "fvcMeshPhi.H"
#include "resimLegacy.H"
#include "Switch.H"
#include "PstreamReduceOps.H"
#include "IFstream.H"
#include "Time.H"
#include <iostream>

// * * * * * * * * * * * * * * Static Data Members * * * * * * * * * * * * * //

namespace Foam
{
    makePatchTypeField
    (
        fvPatchScalarField,
        resimPressureFvPatchScalarField
    );
}


// * * * * * * * * * * * * * Private Member Functions  * * * * * * * * * * * //

void Foam::resimPressureFvPatchScalarField::findSampleTimes() const
{
    if (!sampleTimes_.empty())
    {
        return;
    }

    // Construct the boundaryData path
    fileName boundaryPath = dataDir_ / patch().name();

    // Find all time directories
    fileNameList timeDirs = readDir(boundaryPath, fileName::DIRECTORY);

    DynamicList<instant> times;
    for (const fileName& dir : timeDirs)
    {
        scalar timeValue;
        if (readScalar(dir, timeValue))
        {
            times.append(instant(timeValue, dir));
        }
    }

    // Sort by time value
    sampleTimes_.transfer(times);
    std::sort
    (
        sampleTimes_.begin(),
        sampleTimes_.end(),
        [](const instant& a, const instant& b)
        {
            return a.value() < b.value();
        }
    );

    if (sampleTimes_.empty())
    {
        FatalErrorInFunction
            << "No time directories found in " << boundaryPath << nl
            << exit(FatalError);
    }

    // Initialize time indices
    sampleTimeIndex0_ = -1;
    sampleTimeIndex1_ = -1;
    sampleTimeIndex2_ = -1;
    sampleTimeIndex3_ = -1;
    gradTimeIndex0_ = -1;
    gradTimeIndex1_ = -1;
    gradTimeIndex2_ = -1;
    gradTimeIndex3_ = -1;

    Info<< "resimPressure: Found "
        << sampleTimes_.size() << " time directories" << nl
        << "    Time range: " << sampleTimes_.first().value()
        << " to " << sampleTimes_.last().value() << endl;
}


Foam::scalarField
Foam::resimPressureFvPatchScalarField::readPressureData
(
    const instant& timeDir
) const
{
    fileName dataPath = dataDir_ / patch().name() / timeDir.name();

    // Standard OpenFOAM format (FoamFile ascii/binary)
    fileName filePath = dataPath / pressureFieldName_;
    if (isFile(filePath))
    {
        IFstream is(filePath);
        if (!is.good())
        {
            FatalErrorInFunction
                << "Cannot open file " << filePath << nl
                << exit(FatalError);
        }

        // Parse FoamFile header if present (handles binary format)
        token t(is);
        if (t.isWord() && t.wordToken() == "FoamFile")
        {
            dictionary headerDict;
            headerDict.read(is, false);
            if (headerDict.found("format"))
            {
                const word formatStr = headerDict.get<word>("format");
                if (formatStr == "binary")
                {
                    is.format(IOstreamOption::BINARY);
                }
            }
        }
        else
        {
            is.putBack(t);
        }

        scalarField data(is);
        return data;
    }

    FatalErrorInFunction
        << "Cannot find pressure data file for time " << timeDir.name() << nl
        << "Searched for: " << pressureFieldName_ << nl
        << "in directory: " << dataPath << nl
        << exit(FatalError);

    return scalarField();
}


namespace
{
    // stage 44: a FoamFile scalar / label list (ascii or binary), or the plain list
    Foam::scalarField readResimList(const Foam::fileName& f)
    {
        using namespace Foam;
        IFstream is(f);
        if (!is.good()) FatalErrorInFunction << "Cannot open file " << f << nl << exit(FatalError);
        token t(is);
        if (t.isWord() && t.wordToken() == "FoamFile")
        {
            dictionary headerDict;
            headerDict.read(is, false);
            if (headerDict.getOrDefault<word>("format", "ascii") == "binary") is.format(IOstreamOption::BINARY);
        }
        else
        {
            is.putBack(t);
        }
        return scalarField(is);
    }
}


bool Foam::resimPressureFvPatchScalarField::useCompactGradient() const
{
    if (compactState_ >= 0) return compactState_ == 1;
    if (inflowMode_ != "blend" && inflowMode_ != "fluxConsistent")
    {
        FatalErrorInFunction << "inflowPressure " << inflowMode_ << " (blend, fluxConsistent)" << exit(FatalError);
    }
    if (gradientMode_ != "auto" && gradientMode_ != "compact" && gradientMode_ != "table")
    {
        FatalErrorInFunction << "gradientMode " << gradientMode_ << " (auto, compact, table)" << exit(FatalError);
    }
    const fileName pd = dataDir_/patch().name();
    const fileName mf = pd/"upwindCell", df = pd/"bandDistance";
    const bool haveBand = isFile(mf) && isFile(df) && isDir(dataDir_/"ghostCells");
    if (gradientMode_ == "compact" && !haveBand)
    {
        FatalErrorInFunction << "gradientMode compact needs " << mf << ", " << df
            << " (a map that no tool of this repository writes) and the band frames " << dataDir_/"ghostCells" << exit(FatalError);
    }
    compactState_ = ((gradientMode_ == "compact") || (gradientMode_ == "auto" && haveBand)) ? 1 : 0;
    if (compactState_ == 1)
    {
        const scalarField m(readResimList(mf));
        bandMap_.setSize(m.size());
        forAll(m, i) bandMap_[i] = label(m[i] + 0.5);
        bandDist_ = readResimList(df);
        if (bandDist_.size() != bandMap_.size() || min(bandDist_) <= 0)
        {
            FatalErrorInFunction << "band map / distance sizes " << bandMap_.size() << " / " << bandDist_.size()
                << " or a non-positive band distance" << exit(FatalError);
        }
        Info<< "resimPressure " << patch().name() << ": the rim normal gradient compact (band cell - face)/dN from "
            << dataDir_/"ghostCells" << " (" << bandMap_.size() << " faces)" << endl;
    }
    else
    {
        bool oriented = false;
        const fileName md = pd/"extractionMetadata";
        if (isFile(md))
        {
            IFstream is(md);
            const dictionary meta(is);
            oriented = meta.getOrDefault<word>("normalGradientOrientation", "source") == "outward";
        }
        if (!oriented)
        {
            WarningInFunction << "resimPressure " << patch().name() << ": the stored " << gradientFieldName_
                << " is along the source face normal (a store before the oriented extraction); the faces whose source"
                   " normal points into the window get the wrong sign. Use gradpOutward true (an axis-aligned box) or"
                   " re-extract." << endl;
        }
    }
    return compactState_ == 1;
}


Foam::scalarField
Foam::resimPressureFvPatchScalarField::readGradientData
(
    const instant& timeDir
) const
{
    fileName dataPath = dataDir_ / patch().name() / timeDir.name();

    if (useCompactGradient())
    {
        // stage 44: the compact source gradient, outward by construction
        const scalarField pf(readPressureData(timeDir));
        const scalarField pb(readResimList(dataDir_/"ghostCells"/timeDir.name()/pressureFieldName_));
        if (pf.size() != bandMap_.size())
        {
            FatalErrorInFunction << "the p table has " << pf.size() << " faces, the band map " << bandMap_.size() << exit(FatalError);
        }
        scalarField g(pf.size());
        forAll(g, i)
        {
            const label c = bandMap_[i];
            if (c < 0 || c >= pb.size())
            {
                FatalErrorInFunction << "band cell " << c << " of face " << i << " outside the frame " << timeDir.name()
                    << " (" << pb.size() << " cells)" << exit(FatalError);
            }
            g[i] = (pb[c] - pf[i])/bandDist_[i];
        }
        return g;
    }

    // Standard OpenFOAM format (FoamFile ascii/binary)
    fileName filePath = dataPath / gradientFieldName_;
    if (isFile(filePath))
    {
        IFstream is(filePath);
        if (!is.good())
        {
            FatalErrorInFunction
                << "Cannot open file " << filePath << nl
                << exit(FatalError);
        }

        // Parse FoamFile header if present (handles binary format)
        token t(is);
        if (t.isWord() && t.wordToken() == "FoamFile")
        {
            dictionary headerDict;
            headerDict.read(is, false);
            if (headerDict.found("format"))
            {
                const word formatStr = headerDict.get<word>("format");
                if (formatStr == "binary")
                {
                    is.format(IOstreamOption::BINARY);
                }
            }
        }
        else
        {
            is.putBack(t);
        }

        scalarField data(is);
        return data;
    }

    FatalErrorInFunction
        << "Cannot find gradient data file for time " << timeDir.name() << nl
        << "Searched for: " << gradientFieldName_ << nl
        << "in directory: " << dataPath << nl
        << exit(FatalError);

    return scalarField();
}


void Foam::resimPressureFvPatchScalarField::checkTable()
{
    const scalar t = this->db().time().value();

    // Find sample times if not already done
    findSampleTimes();

    // Check if we need to update cached data
    // Find bracketing times for current t
    label newIndex1 = -1;
    label newIndex2 = -1;

    for (label i = 0; i < sampleTimes_.size() - 1; ++i)
    {
        if (t >= sampleTimes_[i].value() && t <= sampleTimes_[i+1].value())
        {
            newIndex1 = i;
            newIndex2 = i + 1;
            break;
        }
    }

    // The ends of the table.  v1.2 (2026-12-08): the half-step tolerance of
    // resimInternalFace in every mode (v1.1: SMALL, so the accumulated time a
    // few ulp past the last frame stopped the run on its final step, as the
    // 12 s square-cylinder replays to 34.0401 did).  The end reads the first
    // or the last interval of the table, and updateCoeffs clamps the time to
    // the table, so the weight is exactly 0 or 1 there: the end frame's values
    // bit for bit, on the linear and on the cubic path (v1.1's one-frame
    // bracket gave the same values on the linear path; on the cubic one it
    // divided by a zero interval).  A one-frame table keeps (0, 0).  Inside
    // the table nothing changes.
    if (newIndex1 < 0)
    {
        const label N = sampleTimes_.size();
        const scalar tol = max(0.5*this->db().time().deltaTValue(), SMALL);
        if (t <= sampleTimes_.first().value() && sampleTimes_.first().value() - t <= tol)
        {
            newIndex1 = 0;
            newIndex2 = min(label(1), N - 1);
        }
        else if (t >= sampleTimes_.last().value() && t - sampleTimes_.last().value() <= tol)
        {
            newIndex1 = max(N - 2, label(0));
            newIndex2 = N - 1;
        }
        else
        {
            FatalErrorInFunction
                << "Time " << t << " is outside the extraction window ["
                << sampleTimes_.first().value() << ", "
                << sampleTimes_.last().value() << "]" << nl
                << "Extrapolation is not allowed." << nl
                << exit(FatalError);
        }
    }

    // For cubic interpolation, we need 4 points
    label newIndex0 = max(0, newIndex1 - 1);
    label newIndex3 = min(sampleTimes_.size() - 1, newIndex2 + 1);

    const label Np = sampleTimes_.size();
    const label stride = max(valueSubsampleStride_, label(1));
    const bool cubic =
        (timeInterpolationScheme_ == timeInterpScheme::CUBIC && Np >= 4);

    // ---- PRESSURE VALUE: bracket strided by valueSubsampleStride_ ----
    label vi1 = (newIndex1 / stride) * stride;
    label vi2;
    if (newIndex1 == newIndex2 && (newIndex1 % stride) == 0)
    {
        vi1 = newIndex1;
        vi2 = newIndex1;
    }
    else
    {
        vi2 = min(vi1 + stride, Np - 1);
    }
    const label vi0 = max(0, vi1 - stride);
    const label vi3 = min(Np - 1, vi2 + stride);

    if (vi1 != sampleTimeIndex1_ || vi2 != sampleTimeIndex2_)
    {
        if (cubic) sampledPressure0_ = readPressureData(sampleTimes_[vi0]);
        sampledPressure1_ = readPressureData(sampleTimes_[vi1]);
        if (vi2 != vi1)
            sampledPressure2_ = readPressureData(sampleTimes_[vi2]);
        else
            sampledPressure2_ = sampledPressure1_;
        if (cubic) sampledPressure3_ = readPressureData(sampleTimes_[vi3]);
        sampleTimeIndex0_ = vi0;
        sampleTimeIndex1_ = vi1;
        sampleTimeIndex2_ = vi2;
        sampleTimeIndex3_ = vi3;
    }

    // ---- GRADIENT gradp: DENSE (exact per step) unless interpolateGradP_ ----
    label gi0, gi1, gi2, gi3;
    if (interpolateGradP_)
    {
        // experiment 3: gradp follows the strided value knots and interpolates
        gi0 = sampleTimeIndex0_;
        gi1 = sampleTimeIndex1_;
        gi2 = sampleTimeIndex2_;
        gi3 = sampleTimeIndex3_;
    }
    else
    {
        // dense bracket -> exact gradp at source deltaT (alpha_g == 0)
        gi1 = newIndex1;
        gi2 = newIndex2;
        gi0 = max(0, gi1 - 1);
        gi3 = min(Np - 1, gi2 + 1);
    }

    if (gi1 != gradTimeIndex1_ || gi2 != gradTimeIndex2_)
    {
        if (cubic) sampledGradient0_ = readGradientData(sampleTimes_[gi0]);
        sampledGradient1_ = readGradientData(sampleTimes_[gi1]);
        if (gi2 != gi1)
            sampledGradient2_ = readGradientData(sampleTimes_[gi2]);
        else
            sampledGradient2_ = sampledGradient1_;
        if (cubic) sampledGradient3_ = readGradientData(sampleTimes_[gi3]);
        gradTimeIndex0_ = gi0;
        gradTimeIndex1_ = gi1;
        gradTimeIndex2_ = gi2;
        gradTimeIndex3_ = gi3;
    }
}


void Foam::resimPressureFvPatchScalarField::validateMetadata() const
{
    if (metadataValidated_)
    {
        return;
    }

    // Try to read extraction metadata
    fileName metadataPath = dataDir_ / patch().name() / "extractionMetadata";

    if (isFile(metadataPath))
    {
        IFstream is(metadataPath);
        if (is.good())
        {
            dictionary metaDict(is);

            // Validate deltaT match
            scalar extractedDeltaT = metaDict.getOrDefault<scalar>("deltaT", 0);
            scalar currentDeltaT = this->db().time().deltaTValue();

            if (extractedDeltaT > 0 && mag(extractedDeltaT - currentDeltaT) > 1e-10)
            {
                WarningInFunction
                    << "Time step mismatch: extraction used deltaT = " << extractedDeltaT
                    << ", current simulation uses deltaT = " << currentDeltaT << nl
                    << "This may cause interpolation artifacts" << endl;
            }
        }
    }

    metadataValidated_ = true;
}


void Foam::resimPressureFvPatchScalarField::initSpatialInterpolation() const
{
    if (spatialInterpInitialized_)
    {
        return;
    }

    // Read source points from boundaryData
    fileName pointsPath = dataDir_ / patch().name() / "points";

    if (isFile(pointsPath))
    {
        IFstream is(pointsPath);
        if (is.good())
        {
            // Skip FoamFile header if present
            token t(is);
            if (t.isWord() && t.wordToken() == "FoamFile")
            {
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
                is.putBack(t);
            }

            vectorField sourcePoints(is);

            // Get target face centers
            const vectorField& targetPoints = patch().Cf();

            // v1.2: a window that rotates or co-rotates (or
            // spatialRecipe surface): the surface recipe on the store's
            // points turned to the window position (resimFaceRecipe.H)
            // (several processes: asked on every process, the recipe has
            //  collective parts)
            if
            (
                (
                    sourcePoints.size() != targetPoints.size()
                 || (Pstream::parRun() && !resimLegacy::on(this->db().time()))
                )
             && faceRecipe_.init(patch(), dataDir_/patch().name(), "resimPressure")
            )
            {
                spatialInterpInitialized_ = true;
                return;
            }

            // Check if spatial interpolation is needed
            if (sourcePoints.size() != targetPoints.size())
            {
                // Compute bounding box from source points
                boundBox bb(sourcePoints);
                boundingBox_ = bb;

                // Initialize spatial interpolation
                spatialInterpPtr_.reset
                (
                    new spatialInterpolation2D
                    (
                        sourcePoints,
                        targetPoints,
                        bb,
                        resimLegacy::on(this->db().time())   // the v1.1 search radius
                    )
                );

                Info<< "resimPressure: Spatial interpolation enabled" << nl
                    << "    Source points: " << sourcePoints.size() << nl
                    << "    Target points: " << targetPoints.size() << endl;
            }
        }
    }

    spatialInterpInitialized_ = true;
}


const Foam::scalarField&
Foam::resimPressureFvPatchScalarField::gradSign() const
{
    if (gradSignState_ >= 0)
    {
        return gradSign_;
    }
    gradSignState_ = 0;
    gradSign_.clear();

    const fileName pd = dataDir_/patch().name();
    word orient("source");
    {
        const fileName md = pd/"extractionMetadata";
        if (isFile(md))
        {
            IFstream is(md);
            const dictionary meta(is);
            orient = meta.getOrDefault<word>("normalGradientOrientation", "source");
        }
    }
    if (orient == "outward")
    {
        if (opt_.gradpOutward == 1)
        {
            WarningInFunction << "resimPressure " << patch().name() << ": gradpOutward ignored, the store's "
                << gradientFieldName_ << " is already along the window's outward normal" << endl;
        }
        return gradSign_;
    }

    const fileName sf = pd/"gradpSign";
    const bool haveFile = isFile(sf);
    if (opt_.gradpOutward == 2)
    {
        // auto: only with the store's own signs, and not as resimFoam v1.1
        if (resimLegacy::on(this->db().time()))
        {
            return gradSign_;
        }
        if (!haveFile)
        {
            Info<< "resimPressure " << patch().name() << ": the stored " << gradientFieldName_
                << " is along the source face normal and the store has no sign file " << sf
                << ": used as stored (gradpOutward true turns it by the axis-aligned box rule)" << endl;
            return gradSign_;
        }
    }
    gradSign_.setSize(patch().size());
    gradSign_ = scalar(1);
    label nNeg = 0, nOff = 0;
    if (haveFile)
    {
        // +1 where the window cell is the source owner of the face, -1 where it is the neighbour
        scalarField sg(readResimList(sf));
        if (sg.size() != patch().size())
        {
            initSpatialInterpolation();
            if (faceRecipe_.use())
            {
                sg = faceRecipe_.fromParent(sg);
            }
            else if (spatialInterpPtr_.valid())
            {
                sg = spatialInterpPtr_->interpolate(sg);
            }
            else
            {
                FatalErrorInFunction << "gradpOutward: " << sf << " has " << sg.size() << " entries, the patch "
                    << patch().size() << " faces, and no spatial interpolation" << exit(FatalError);
            }
        }
        forAll(sg, i)
        {
            if (sg[i] < 0) { gradSign_[i] = scalar(-1); ++nNeg; }
        }
    }
    else
    {
        // no sign file (a store of resimFoam v1.1): the rule of an axis-aligned box cut out of a mesh whose face
        // normals (owner -> neighbour) point along +x, +y, +z: outward on the max faces, inward on the min faces
        const vectorField nf(patch().nf());
        forAll(nf, i)
        {
            int a = 0;
            for (int k = 1; k < 3; ++k) if (mag(nf[i][k]) > mag(nf[i][a])) a = k;
            if (mag(nf[i][a]) < 1 - 1e-6) ++nOff;
            if (nf[i][a] < 0) { gradSign_[i] = scalar(-1); ++nNeg; }
        }
    }
    label nAll = patch().size();
    reduce(nNeg, sumOp<label>());
    reduce(nOff, sumOp<label>());
    reduce(nAll, sumOp<label>());
    if (nOff > 0)
    {
        FatalErrorInFunction << "resimPressure " << patch().name() << ": gradpOutward without the store's sign file "
            << sf << " works only on an axis-aligned box; " << nOff << " of the " << nAll
            << " faces are not axis-aligned. Re-extract (v1.2 writes gradp outward and the sign file) or use"
               " gradientMode compact." << exit(FatalError);
    }
    gradSignState_ = 1;
    Info<< "resimPressure " << patch().name() << ": gradpOutward -- the stored " << gradientFieldName_
        << " (source face orientation) turned to the outward normal on " << nNeg << " of " << nAll << " faces ("
        << (haveFile ? "the store's gradpSign" : "the axis-aligned box rule") << ")" << endl;
    return gradSign_;
}


bool Foam::resimPressureFvPatchScalarField::readRimScalars
(
    const instant& timeDir,
    const word& name,
    scalarField& out
) const
{
    const fileName f = dataDir_/patch().name()/timeDir.name()/name;
    if (!isFile(f))
    {
        return false;
    }
    out = readResimList(f);
    return true;
}


const Foam::scalarField&
Foam::resimPressureFvPatchScalarField::sourceFluxTable()
{
    fluxTab_.clear();
    findSampleTimes();
    const label N = sampleTimes_.size();
    if (N == 0)
    {
        return fluxTab_;
    }
    const scalar t = this->db().time().value();

    // the frames around t (the ends: the nearest frame)
    label i1 = -1, i2 = -1;
    for (label i = 0; i < N - 1; ++i)
    {
        if (t >= sampleTimes_[i].value() && t <= sampleTimes_[i + 1].value())
        {
            i1 = i; i2 = i + 1;
            break;
        }
    }
    if (i1 < 0)
    {
        i1 = i2 = (t <= sampleTimes_.first().value()) ? 0 : N - 1;
    }
    const bool cubic = (timeInterpolationScheme_ == timeInterpScheme::CUBIC && N >= 4 && i1 != i2);
    const label i0 = max(label(0), i1 - 1), i3 = min(N - 1, i2 + 1);

    if (fluxFrames_.empty())
    {
        fluxFrames_.setSize(4);
        fluxFrameIdx_.setSize(4);
        fluxFrameIdx_ = -1;
    }
    // a frame of the table by its index (four kept); nullptr when the frame has no phi file
    bool missing = false;
    auto frame = [&](const label idx) -> const scalarField*
    {
        forAll(fluxFrameIdx_, k)
        {
            if (fluxFrameIdx_[k] == idx) return &fluxFrames_[k];
        }
        // the slot that holds none of the frames wanted now
        label slot = -1;
        for (label n = 0; n < 4; ++n)
        {
            const label k = (fluxFrameNext_ + n) % 4;
            const label have = fluxFrameIdx_[k];
            if (have != i0 && have != i1 && have != i2 && have != i3) { slot = k; break; }
        }
        if (slot < 0) slot = fluxFrameNext_ % 4;
        fluxFrameNext_ = (slot + 1) % 4;
        fluxFrameIdx_[slot] = -1;
        if (!readRimScalars(sampleTimes_[idx], "phi", fluxFrames_[slot]))
        {
            missing = true;
            return nullptr;
        }
        fluxFrameIdx_[slot] = idx;
        return &fluxFrames_[slot];
    };

    const scalarField* f1 = frame(i1);
    const scalarField* f2 = (i2 != i1) ? frame(i2) : f1;
    const scalarField* f0 = cubic ? frame(i0) : nullptr;
    const scalarField* f3 = cubic ? frame(i3) : nullptr;
    if (missing || !f1 || !f2 || (cubic && (!f0 || !f3)))
    {
        if (fluxMiss_++ < 3)
        {
            Info<< "resimPressure " << patch().name() << ": fluxTarget source -- no rim flux table "
                << dataDir_/patch().name()/"<time>"/"phi" << " around t = " << t
                << " (resimExtract extractRimFlux true writes it): the velocity target for this step" << endl;
        }
        return fluxTab_;
    }

    const scalar t1 = sampleTimes_[i1].value(), t2 = sampleTimes_[i2].value();
    scalarField tab(f1->size());
    if (cubic)
    {
        const scalar t0 = sampleTimes_[i0].value(), t3 = sampleTimes_[i3].value();
        forAll(tab, k)
        {
            tab[k] = catmullRomCentripetal((*f0)[k], (*f1)[k], (*f2)[k], (*f3)[k], t0, t1, t2, t3, t);
        }
    }
    else
    {
        scalar alpha = 0;
        if (mag(t2 - t1) > SMALL) alpha = (t - t1)/(t2 - t1);
        tab = (1 - alpha)*(*f1) + alpha*(*f2);
    }

    // onto the patch faces.  A face flux is a quantity per face: it can be taken over only face by face (the same
    // mesh; several processes: every face of the process from its own source face), never interpolated or averaged
    label nDiff = (tab.size() != patch().size()) ? 1 : 0;
    reduce(nDiff, sumOp<label>());
    if (nDiff > 0)
    {
        initSpatialInterpolation();
        bool subset = false;
        if (faceRecipe_.use())
        {
            subset = (faceRecipe_.recipe().mode == "subset");
        }
        else if (spatialInterpPtr_.valid())
        {
            subset = true;
            const List<scalarList>& ww = spatialInterpPtr_->weights();
            forAll(ww, k)
            {
                if (ww[k].size() != 1 || ww[k][0] != scalar(1)) { subset = false; break; }
            }
        }
        else if (tab.size() == patch().size())
        {
            subset = true;      // this process holds the whole patch
        }
        reduce(subset, andOp<bool>());
        if (!subset)
        {
            FatalErrorInFunction << "resimPressure " << patch().name() << ": fluxTarget source on a window whose faces"
                " are not the source's faces (refined or coarsened): the rim flux table is a flux per source face and"
                " cannot be interpolated. Use fluxTarget velocity." << exit(FatalError);
        }
        if (tab.size() != patch().size())
        {
            if (faceRecipe_.use())
            {
                tab = faceRecipe_.fromParent(tab);
            }
            else
            {
                tab = spatialInterpPtr_->interpolate(tab);
            }
        }
    }
    fluxTab_.transfer(tab);
    return fluxTab_;
}


Foam::scalar Foam::resimPressureFvPatchScalarField::levelOffset() const
{
    const scalarField pc(this->patchInternalField());
    const scalarField& rv = this->refValue();
    scalar s = 0;
    label n = pc.size();
    forAll(pc, i)
    {
        s += pc[i] - rv[i];
    }
    reduce(s, sumOp<scalar>());
    reduce(n, sumOp<label>());
    return (n > 0) ? s/scalar(n) : scalar(0);
}


void Foam::resimPressureFvPatchScalarField::reportLevel(const scalar off)
{
    if (levelReport_++ < 3 || levelReport_ % 400 == 0)
    {
        Info<< "resimPressure " << patch().name() << ": levelPin -- p shifted by " << -off
            << " (rim owner cells against the table)" << endl;
    }
}


Foam::tmp<Foam::scalarField>
Foam::resimPressureFvPatchScalarField::computeBlendingWeights() const
{
    // Get flux field
    const surfaceScalarField& phi =
        this->db().lookupObject<surfaceScalarField>(phiName_);

    // Get patch flux (stage 42: + the mesh flux with blendFlux absolute on a moving patch)
    scalarField phip(phi.boundaryField()[patch().index()]);
    if (blendAbsolute_ && patch().boundaryMesh().mesh().moving())
    {
        const volVectorField& U = this->db().lookupObject<volVectorField>("U");
        phip += fvc::meshPhi(U)().boundaryField()[patch().index()];
    }

    // Compute blending weight for each face
    auto tweights = tmp<scalarField>::New(patch().size());
    scalarField& weights = tweights.ref();

    // Get reference flux magnitude for normalization
    scalar phiMax = max(mag(phip));
    reduce(phiMax, maxOp<scalar>());
    phiMax = max(phiMax, SMALL);

    if (blendingMode_ == blendingMode::FLUX_MAGNITUDE)
    {
        // Flux magnitude mode (recommended):
        // Dirichlet at stagnant faces (zero flux), Neumann at active flow faces
        forAll(weights, facei)
        {
            // Normalized flux magnitude (0 = no flow, 1 = max flow)
            scalar phiMagNorm = mag(phip[facei]) / phiMax;

            // Smooth transition based on flux magnitude using tanh
            scalar transition = Foam::tanh(phiMagNorm / transitionWidth_);

            // At zero flux: weight = dirichletWeight_ (high Dirichlet)
            // At high flux: weight = 1 - neumannWeight_ (low Dirichlet / high Neumann)
            scalar wDir = dirichletWeight_;
            scalar wNeu = 1.0 - neumannWeight_;

            weights[facei] = wDir + (wNeu - wDir) * transition;
            weights[facei] = max(0.0, min(1.0, weights[facei]));
        }
    }
    else // blendingMode::FLOW_DIRECTION
    {
        // Flow direction mode (original):
        // Dirichlet at inflow, Neumann at outflow
        forAll(weights, facei)
        {
            // Normalized flux: positive = outflow, negative = inflow
            scalar phiNorm = phip[facei] / phiMax;

            // Smooth transition using tanh
            // At strong inflow (phi < -transitionWidth_): weight -> dirichletWeight_
            // At strong outflow (phi > transitionWidth_): weight -> 1 - neumannWeight_
            scalar transition = Foam::tanh(phiNorm / transitionWidth_);

            // Map from [-1, 1] to [dirichletWeight_, 1-neumannWeight_]
            scalar wDir = dirichletWeight_;        // Weight at inflow
            scalar wNeu = 1.0 - neumannWeight_;    // Weight at outflow

            weights[facei] = 0.5 * ((wDir + wNeu) - (wDir - wNeu) * transition);
            weights[facei] = max(0.0, min(1.0, weights[facei]));
        }
    }

    return tweights;
}


Foam::scalar
Foam::resimPressureFvPatchScalarField::catmullRomCentripetal
(
    scalar p0,
    scalar p1,
    scalar p2,
    scalar p3,
    scalar t0,
    scalar t1,
    scalar t2,
    scalar t3,
    scalar t
) const
{
    // Centripetal Catmull-Rom spline interpolation
    // Handles non-uniform time spacing correctly

    // Compute segment lengths using centripetal parameterization
    // For scalar time values, this reduces to simple differences
    scalar dt01 = Foam::sqrt(mag(t1 - t0));
    scalar dt12 = Foam::sqrt(mag(t2 - t1));
    scalar dt23 = Foam::sqrt(mag(t3 - t2));

    // Avoid division by zero
    dt01 = max(dt01, SMALL);
    dt12 = max(dt12, SMALL);
    dt23 = max(dt23, SMALL);

    // Compute tangents
    scalar m1 = (p2 - p0) / (dt01 + dt12) * dt12;
    scalar m2 = (p3 - p1) / (dt12 + dt23) * dt12;

    // Compute interpolation parameter
    scalar s = (t - t1) / (t2 - t1);

    // Hermite basis functions
    scalar s2 = s * s;
    scalar s3 = s2 * s;

    scalar h00 = 2*s3 - 3*s2 + 1;
    scalar h10 = s3 - 2*s2 + s;
    scalar h01 = -2*s3 + 3*s2;
    scalar h11 = s3 - s2;

    // Interpolate
    return h00*p1 + h10*m1 + h01*p2 + h11*m2;
}


// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

Foam::resimPressureFvPatchScalarField::
resimPressureFvPatchScalarField
(
    const fvPatch& p,
    const DimensionedField<scalar, volMesh>& iF
)
:
    mixedFvPatchScalarField(p, iF),
    // PARALLEL FIX 2026-06-10: time().path() returns per-processor path in
    // parallel runs (case/processor0/...), but boundaryData lives at the
    // global case path. Use globalPath() so reads succeed on all ranks.
    dataDir_(this->db().time().globalPath()/"constant"/"boundaryData"),
    pressureFieldName_("p"),
    gradientFieldName_("gradp"),
    phiName_("phi"),
    blendAbsolute_(false),
    inflowMode_("blend"),
    fluxGrad_(),
    fluxGradSet_(false),
    gradientMode_("table"),
    compactState_(-1),
    bandMap_(),
    bandDist_(),
    dirichletWeight_(0.8),
    neumannWeight_(0.8),
    transitionWidth_(0.1),
    blendingMode_(blendingMode::FLUX_MAGNITUDE),
    allowTimeInterpolation_(true),
    timeInterpolationScheme_(timeInterpScheme::CUBIC),
    sampleTimes_(),
    sampleTimeIndex0_(-1),
    sampleTimeIndex1_(-1),
    sampleTimeIndex2_(-1),
    sampleTimeIndex3_(-1),
    valueSubsampleStride_(1),
    interpolateGradP_(false),
    gradTimeIndex0_(-1),
    gradTimeIndex1_(-1),
    gradTimeIndex2_(-1),
    gradTimeIndex3_(-1),
    sampledPressure0_(),
    sampledPressure1_(),
    sampledPressure2_(),
    sampledPressure3_(),
    sampledGradient0_(),
    sampledGradient1_(),
    sampledGradient2_(),
    sampledGradient3_(),
    metadataValidated_(false),
    spatialInterpPtr_(),
    boundingBox_(),
    spatialInterpInitialized_(false)
{
    this->refValue() = 0;
    this->refGrad() = 0;
    this->valueFraction() = 0.5;
}


Foam::resimPressureFvPatchScalarField::
resimPressureFvPatchScalarField
(
    const fvPatch& p,
    const DimensionedField<scalar, volMesh>& iF,
    const dictionary& dict
)
:
    mixedFvPatchScalarField(p, iF),
    // PARALLEL FIX 2026-06-10: use globalPath() — see comment at default ctor.
    dataDir_
    (
        dict.getOrDefault<fileName>
        (
            "dataDir",
            this->db().time().globalPath()/"constant"/"boundaryData"
        )
    ),
    pressureFieldName_(dict.getOrDefault<word>("pressureField", "p")),
    gradientFieldName_(dict.getOrDefault<word>("gradientField", "gradp")),
    phiName_(dict.getOrDefault<word>("phi", "phi")),
    blendAbsolute_(dict.getOrDefault<word>("blendFlux", "relative") == "absolute"),
    inflowMode_(dict.getOrDefault<word>("inflowPressure", "blend")),
    fluxGrad_(),
    fluxGradSet_(false),
    gradientMode_(dict.getOrDefault<word>("gradientMode", "table")),
    compactState_(-1),
    bandMap_(),
    bandDist_(),
    dirichletWeight_(dict.getOrDefault<scalar>("dirichletWeight", 0.8)),
    neumannWeight_(dict.getOrDefault<scalar>("neumannWeight", 0.8)),
    transitionWidth_(dict.getOrDefault<scalar>("transitionWidth", 0.1)),
    blendingMode_(blendingMode::FLUX_MAGNITUDE),
    allowTimeInterpolation_(dict.getOrDefault<bool>("allowTimeInterpolation", true)),
    timeInterpolationScheme_(timeInterpScheme::CUBIC),
    sampleTimes_(),
    sampleTimeIndex0_(-1),
    sampleTimeIndex1_(-1),
    sampleTimeIndex2_(-1),
    sampleTimeIndex3_(-1),
    valueSubsampleStride_(dict.getOrDefault<label>("valueSubsampleStride", 1)),
    interpolateGradP_(dict.getOrDefault<bool>("interpolateGradP", false)),
    gradTimeIndex0_(-1),
    gradTimeIndex1_(-1),
    gradTimeIndex2_(-1),
    gradTimeIndex3_(-1),
    sampledPressure0_(),
    sampledPressure1_(),
    sampledPressure2_(),
    sampledPressure3_(),
    sampledGradient0_(),
    sampledGradient1_(),
    sampledGradient2_(),
    sampledGradient3_(),
    metadataValidated_(false),
    spatialInterpPtr_(),
    boundingBox_(),
    spatialInterpInitialized_(false),
    faceRecipe_(dict, false)
{
    // v1.2: options off by default (see the header)
    {
        // auto (default) | true | false
        const word go(dict.getOrDefault<word>("gradpOutward", "auto"));
        opt_.gradpOutward = (go == "auto") ? 2 : (Switch(go) ? 1 : 0);
    }
    {
        const word ft(dict.getOrDefault<word>("fluxTarget", "velocity"));
        if (ft != "velocity" && ft != "source")
        {
            FatalIOErrorInFunction(dict) << "fluxTarget " << ft << " (velocity, source)" << exit(FatalIOError);
        }
        opt_.fluxSource = (ft == "source");
    }
    opt_.fluxAll = dict.getOrDefault<Switch>("fluxAllFaces", false);
    opt_.levelPin = dict.getOrDefault<Switch>("levelPin", false);
    {
        // v1.2: with fluxAllFaces the gradient of the flux faces is the store's by default
        // (table); the gradient derived from the flux (flux: the earlier form, which diverged on
        // the turbine windows) stays under this key and under resimLegacy
        const word fg
        (
            dict.getOrDefault<word>
            (
                "fluxPressureGradient",
                (opt_.fluxAll && !resimLegacy::on(this->db().time())) ? "table" : "flux"
            )
        );
        if (fg != "flux" && fg != "table")
        {
            FatalIOErrorInFunction(dict) << "fluxPressureGradient " << fg << " (flux, table)" << exit(FatalIOError);
        }
        opt_.fluxGradTable = (fg == "table");
        if (opt_.fluxGradTable && !opt_.fluxAll)
        {
            FatalIOErrorInFunction(dict) << "fluxPressureGradient table needs fluxAllFaces" << exit(FatalIOError);
        }
    }
    if (opt_.fluxSource && inflowMode_ != "fluxConsistent")
    {
        FatalIOErrorInFunction(dict) << "fluxTarget source needs inflowPressure fluxConsistent" << exit(FatalIOError);
    }
    if (opt_.fluxAll && !opt_.fluxSource)
    {
        FatalIOErrorInFunction(dict) << "fluxAllFaces needs inflowPressure fluxConsistent and fluxTarget source"
            << exit(FatalIOError);
    }
    if (opt_.levelPin && !opt_.fluxAll)
    {
        FatalIOErrorInFunction(dict) << "levelPin needs fluxAllFaces" << exit(FatalIOError);
    }

    // Read blending mode
    const word modeStr = dict.getOrDefault<word>("blendingMode", "fluxMagnitude");
    if (modeStr == "flowDirection")
    {
        blendingMode_ = blendingMode::FLOW_DIRECTION;
    }
    else if (modeStr == "fluxMagnitude")
    {
        blendingMode_ = blendingMode::FLUX_MAGNITUDE;
    }
    else
    {
        FatalIOErrorInFunction(dict)
            << "Unknown blending mode: " << modeStr << nl
            << "Valid modes are: flowDirection, fluxMagnitude" << nl
            << exit(FatalIOError);
    }

    // Read time interpolation scheme
    const word schemeStr = dict.getOrDefault<word>("timeInterpolationScheme", "cubic");
    if (schemeStr == "none")
    {
        timeInterpolationScheme_ = timeInterpScheme::NONE;
    }
    else if (schemeStr == "linear")
    {
        timeInterpolationScheme_ = timeInterpScheme::LINEAR;
    }
    else if (schemeStr == "cubic")
    {
        timeInterpolationScheme_ = timeInterpScheme::CUBIC;
    }
    else
    {
        FatalIOErrorInFunction(dict)
            << "Unknown time interpolation scheme: " << schemeStr << nl
            << "Valid schemes are: none, linear, cubic" << nl
            << exit(FatalIOError);
    }

    // Initialize mixed BC values
    fvPatchScalarField::operator=(scalarField("value", dict, p.size()));

    this->refValue() = *this;
    this->refGrad() = 0;
    this->valueFraction() = 0.5;

    if (dict.found("refValue"))
    {
        this->refValue() = scalarField("refValue", dict, p.size());
    }

    if (dict.found("refGradient"))
    {
        this->refGrad() = scalarField("refGradient", dict, p.size());
    }

    if (dict.found("valueFraction"))
    {
        this->valueFraction() = scalarField("valueFraction", dict, p.size());
    }
}


Foam::resimPressureFvPatchScalarField::
resimPressureFvPatchScalarField
(
    const resimPressureFvPatchScalarField& ptf,
    const fvPatch& p,
    const DimensionedField<scalar, volMesh>& iF,
    const fvPatchFieldMapper& mapper
)
:
    mixedFvPatchScalarField(ptf, p, iF, mapper),
    dataDir_(ptf.dataDir_),
    pressureFieldName_(ptf.pressureFieldName_),
    gradientFieldName_(ptf.gradientFieldName_),
    phiName_(ptf.phiName_),
    blendAbsolute_(ptf.blendAbsolute_),
    inflowMode_(ptf.inflowMode_),
    fluxGrad_(),
    fluxGradSet_(false),
    gradientMode_(ptf.gradientMode_),
    compactState_(-1),
    bandMap_(),
    bandDist_(),
    dirichletWeight_(ptf.dirichletWeight_),
    neumannWeight_(ptf.neumannWeight_),
    transitionWidth_(ptf.transitionWidth_),
    blendingMode_(ptf.blendingMode_),
    allowTimeInterpolation_(ptf.allowTimeInterpolation_),
    timeInterpolationScheme_(ptf.timeInterpolationScheme_),
    sampleTimes_(ptf.sampleTimes_),
    sampleTimeIndex0_(ptf.sampleTimeIndex0_),
    sampleTimeIndex1_(ptf.sampleTimeIndex1_),
    sampleTimeIndex2_(ptf.sampleTimeIndex2_),
    sampleTimeIndex3_(ptf.sampleTimeIndex3_),
    valueSubsampleStride_(ptf.valueSubsampleStride_),
    interpolateGradP_(ptf.interpolateGradP_),
    gradTimeIndex0_(ptf.gradTimeIndex0_),
    gradTimeIndex1_(ptf.gradTimeIndex1_),
    gradTimeIndex2_(ptf.gradTimeIndex2_),
    gradTimeIndex3_(ptf.gradTimeIndex3_),
    sampledPressure0_(),
    sampledPressure1_(),
    sampledPressure2_(),
    sampledPressure3_(),
    sampledGradient0_(),
    sampledGradient1_(),
    sampledGradient2_(),
    sampledGradient3_(),
    metadataValidated_(ptf.metadataValidated_),
    spatialInterpPtr_(),
    boundingBox_(ptf.boundingBox_),
    spatialInterpInitialized_(false),
    faceRecipe_(ptf.faceRecipe_),
    opt_(ptf.opt_)
{}


Foam::resimPressureFvPatchScalarField::
resimPressureFvPatchScalarField
(
    const resimPressureFvPatchScalarField& ptf
)
:
    // 2-arg copy ctor: single-arg mixedFvPatchScalarField(ptf) is deprecated in v2606.
    mixedFvPatchScalarField(ptf, ptf.internalField()),
    dataDir_(ptf.dataDir_),
    pressureFieldName_(ptf.pressureFieldName_),
    gradientFieldName_(ptf.gradientFieldName_),
    phiName_(ptf.phiName_),
    blendAbsolute_(ptf.blendAbsolute_),
    inflowMode_(ptf.inflowMode_),
    fluxGrad_(),
    fluxGradSet_(false),
    gradientMode_(ptf.gradientMode_),
    compactState_(-1),
    bandMap_(),
    bandDist_(),
    dirichletWeight_(ptf.dirichletWeight_),
    neumannWeight_(ptf.neumannWeight_),
    transitionWidth_(ptf.transitionWidth_),
    blendingMode_(ptf.blendingMode_),
    allowTimeInterpolation_(ptf.allowTimeInterpolation_),
    timeInterpolationScheme_(ptf.timeInterpolationScheme_),
    sampleTimes_(ptf.sampleTimes_),
    sampleTimeIndex0_(ptf.sampleTimeIndex0_),
    sampleTimeIndex1_(ptf.sampleTimeIndex1_),
    sampleTimeIndex2_(ptf.sampleTimeIndex2_),
    sampleTimeIndex3_(ptf.sampleTimeIndex3_),
    valueSubsampleStride_(ptf.valueSubsampleStride_),
    interpolateGradP_(ptf.interpolateGradP_),
    gradTimeIndex0_(ptf.gradTimeIndex0_),
    gradTimeIndex1_(ptf.gradTimeIndex1_),
    gradTimeIndex2_(ptf.gradTimeIndex2_),
    gradTimeIndex3_(ptf.gradTimeIndex3_),
    sampledPressure0_(ptf.sampledPressure0_),
    sampledPressure1_(ptf.sampledPressure1_),
    sampledPressure2_(ptf.sampledPressure2_),
    sampledPressure3_(ptf.sampledPressure3_),
    sampledGradient0_(ptf.sampledGradient0_),
    sampledGradient1_(ptf.sampledGradient1_),
    sampledGradient2_(ptf.sampledGradient2_),
    sampledGradient3_(ptf.sampledGradient3_),
    metadataValidated_(ptf.metadataValidated_),
    spatialInterpPtr_(),
    boundingBox_(ptf.boundingBox_),
    spatialInterpInitialized_(ptf.spatialInterpInitialized_),
    faceRecipe_(ptf.faceRecipe_),
    opt_(ptf.opt_)
{}


Foam::resimPressureFvPatchScalarField::
resimPressureFvPatchScalarField
(
    const resimPressureFvPatchScalarField& ptf,
    const DimensionedField<scalar, volMesh>& iF
)
:
    mixedFvPatchScalarField(ptf, iF),
    dataDir_(ptf.dataDir_),
    pressureFieldName_(ptf.pressureFieldName_),
    gradientFieldName_(ptf.gradientFieldName_),
    phiName_(ptf.phiName_),
    blendAbsolute_(ptf.blendAbsolute_),
    inflowMode_(ptf.inflowMode_),
    fluxGrad_(),
    fluxGradSet_(false),
    gradientMode_(ptf.gradientMode_),
    compactState_(-1),
    bandMap_(),
    bandDist_(),
    dirichletWeight_(ptf.dirichletWeight_),
    neumannWeight_(ptf.neumannWeight_),
    transitionWidth_(ptf.transitionWidth_),
    blendingMode_(ptf.blendingMode_),
    allowTimeInterpolation_(ptf.allowTimeInterpolation_),
    timeInterpolationScheme_(ptf.timeInterpolationScheme_),
    sampleTimes_(ptf.sampleTimes_),
    sampleTimeIndex0_(ptf.sampleTimeIndex0_),
    sampleTimeIndex1_(ptf.sampleTimeIndex1_),
    sampleTimeIndex2_(ptf.sampleTimeIndex2_),
    sampleTimeIndex3_(ptf.sampleTimeIndex3_),
    valueSubsampleStride_(ptf.valueSubsampleStride_),
    interpolateGradP_(ptf.interpolateGradP_),
    gradTimeIndex0_(ptf.gradTimeIndex0_),
    gradTimeIndex1_(ptf.gradTimeIndex1_),
    gradTimeIndex2_(ptf.gradTimeIndex2_),
    gradTimeIndex3_(ptf.gradTimeIndex3_),
    sampledPressure0_(ptf.sampledPressure0_),
    sampledPressure1_(ptf.sampledPressure1_),
    sampledPressure2_(ptf.sampledPressure2_),
    sampledPressure3_(ptf.sampledPressure3_),
    sampledGradient0_(ptf.sampledGradient0_),
    sampledGradient1_(ptf.sampledGradient1_),
    sampledGradient2_(ptf.sampledGradient2_),
    sampledGradient3_(ptf.sampledGradient3_),
    metadataValidated_(ptf.metadataValidated_),
    spatialInterpPtr_(),
    boundingBox_(ptf.boundingBox_),
    spatialInterpInitialized_(ptf.spatialInterpInitialized_),
    faceRecipe_(ptf.faceRecipe_),
    opt_(ptf.opt_)
{}


// * * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * //

void Foam::resimPressureFvPatchScalarField::autoMap
(
    const fvPatchFieldMapper& m
)
{
    mixedFvPatchScalarField::autoMap(m);

    // Clear cached data - will be reloaded
    sampledPressure0_.clear();
    sampledPressure1_.clear();
    sampledPressure2_.clear();
    sampledPressure3_.clear();
    sampledGradient0_.clear();
    sampledGradient1_.clear();
    sampledGradient2_.clear();
    sampledGradient3_.clear();

    spatialInterpInitialized_ = false;
}


void Foam::resimPressureFvPatchScalarField::rmap
(
    const fvPatchScalarField& ptf,
    const labelList& addr
)
{
    mixedFvPatchScalarField::rmap(ptf, addr);

    // Unused but kept for potential future use
    // const resimPressureFvPatchScalarField& tiptf =
    //     refCast<const resimPressureFvPatchScalarField>(ptf);

    // Clear cached data
    sampledPressure0_.clear();
    sampledPressure1_.clear();
    sampledPressure2_.clear();
    sampledPressure3_.clear();
    sampledGradient0_.clear();
    sampledGradient1_.clear();
    sampledGradient2_.clear();
    sampledGradient3_.clear();

    spatialInterpInitialized_ = false;
}


void Foam::resimPressureFvPatchScalarField::updateCoeffs()
{
    if (this->updated())
    {
        return;
    }

    if(false)std::cerr << "DIAG-A patch=" << this->patch().name()
              << " t=" << this->db().time().value() << " entry"
              << std::endl;

    // Validate metadata on first call
    validateMetadata();
    if(false)std::cerr << "DIAG-A1 patch=" << this->patch().name() << " after validateMetadata" << std::endl;

    // Initialize spatial interpolation if needed
    initSpatialInterpolation();
    if(false)std::cerr << "DIAG-A2 patch=" << this->patch().name() << " after initSpatialInterpolation" << std::endl;

    // Update sample data
    checkTable();
    if(false)std::cerr << "DIAG-A3 patch=" << this->patch().name() << " after checkTable" << std::endl;

    // v1.2: a copy of this patch field carries the "initialized" flag
    // but not the interpolation; tables of another size than the patch then
    // need it built again (not with resimLegacy: resimFoam v1.1 as it was)
    if
    (
        sampledPressure1_.size() != patch().size()
     && !spatialInterpPtr_.valid()
     && !faceRecipe_.use()
     && !resimLegacy::on(this->db().time())
    )
    {
        spatialInterpInitialized_ = false;
        initSpatialInterpolation();
    }

    // v1.2 (2026-12-08): the time clamped to the table (checkTable admits
    // half a replay step outside it): the end frame read exactly, as the
    // other table conditions and resimInternalFace do.  Inside the table t
    // is unchanged.
    const scalar t =
        min
        (
            max(this->db().time().value(), sampleTimes_.first().value()),
            sampleTimes_.last().value()
        );

    if(false)std::cerr << "DIAG-B patch=" << this->patch().name()
              << " t=" << t
              << " idx0=" << sampleTimeIndex0_
              << " idx1=" << sampleTimeIndex1_
              << " idx2=" << sampleTimeIndex2_
              << " idx3=" << sampleTimeIndex3_
              << " sampleTimes=" << sampleTimes_.size()
              << std::endl;

    // Get interpolation times
    // Pressure VALUE uses the (possibly strided) bracket; gradp uses its own
    // bracket -- DENSE (exact per step) unless interpolateGradP_ is set.
    scalar t1 = sampleTimes_[sampleTimeIndex1_].value();
    scalar t2 = sampleTimes_[sampleTimeIndex2_].value();
    scalar t1g = sampleTimes_[gradTimeIndex1_].value();
    scalar t2g = sampleTimes_[gradTimeIndex2_].value();

    // Interpolate pressure values.
    // BUGFIX 2026-06-10: when a spatial interpolation is applied later, the
    // temporal-interp output must be sized to the SOURCE field (sampled* size,
    // e.g. 35504) so the spatial-interp's source-indexed kernel can read it
    // correctly. Without spatial interp, we still need patch().size() because
    // the assumption is one-to-one source/target correspondence.
    const label tempSize =
        (spatialInterpPtr_.valid() || faceRecipe_.use())
      ? sampledPressure1_.size() : patch().size();
    scalarField interpolatedPressure(tempSize);
    scalarField interpolatedGradient(tempSize);

    // ----- PRESSURE VALUE (strided bracket) -----
    if (timeInterpolationScheme_ == timeInterpScheme::CUBIC
        && sampleTimes_.size() >= 4
        && sampleTimeIndex0_ >= 0
        && sampleTimeIndex3_ < sampleTimes_.size())
    {
        scalar t0 = sampleTimes_[sampleTimeIndex0_].value();
        scalar t3 = sampleTimes_[sampleTimeIndex3_].value();

        forAll(interpolatedPressure, facei)
        {
            interpolatedPressure[facei] = catmullRomCentripetal
            (
                sampledPressure0_[facei],
                sampledPressure1_[facei],
                sampledPressure2_[facei],
                sampledPressure3_[facei],
                t0, t1, t2, t3, t
            );
        }
    }
    else
    {
        scalar alpha = 0;
        if (mag(t2 - t1) > SMALL)
        {
            alpha = (t - t1) / (t2 - t1);
        }
        interpolatedPressure = (1 - alpha) * sampledPressure1_ + alpha * sampledPressure2_;
    }

    // ----- GRADIENT gradp (DENSE bracket -> exact; strided if interpolateGradP_) -----
    if (timeInterpolationScheme_ == timeInterpScheme::CUBIC
        && sampleTimes_.size() >= 4
        && gradTimeIndex0_ >= 0
        && gradTimeIndex3_ < sampleTimes_.size())
    {
        scalar t0g = sampleTimes_[gradTimeIndex0_].value();
        scalar t3g = sampleTimes_[gradTimeIndex3_].value();

        forAll(interpolatedGradient, facei)
        {
            interpolatedGradient[facei] = catmullRomCentripetal
            (
                sampledGradient0_[facei],
                sampledGradient1_[facei],
                sampledGradient2_[facei],
                sampledGradient3_[facei],
                t0g, t1g, t2g, t3g, t
            );
        }
    }
    else
    {
        scalar alphaG = 0;
        if (mag(t2g - t1g) > SMALL)
        {
            alphaG = (t - t1g) / (t2g - t1g);
        }
        interpolatedGradient = (1 - alphaG) * sampledGradient1_ + alphaG * sampledGradient2_;
    }

    // DIAG-Y: print raw (post-temporal, pre-spatial) sample sizes + bracket-1 min/max
    if(false)std::cerr << "DIAG-Y " << this->patch().name()
              << " sP0=" << sampledPressure0_.size()
              << " sP1=" << sampledPressure1_.size()
              << " sP2=" << sampledPressure2_.size()
              << " sP3=" << sampledPressure3_.size()
              << " interpPre=" << interpolatedPressure.size();
    if (sampledPressure1_.size() > 0)
    {
        if(false)std::cerr << " sP1=[" << min(sampledPressure1_)
                  << "," << max(sampledPressure1_) << "]";
    }
    if (interpolatedPressure.size() > 0)
    {
        if(false)std::cerr << " p_pre=[" << min(interpolatedPressure)
                  << "," << max(interpolatedPressure) << "]";
    }
    if(false)std::cerr << std::endl;

    // Apply spatial interpolation if needed
    if (faceRecipe_.use())
    {
        // v1.2: the surface recipe (a rotating or co-rotating window)
        interpolatedPressure = faceRecipe_.interpolate(interpolatedPressure);
        interpolatedGradient = faceRecipe_.interpolate(interpolatedGradient);
    }
    else if (spatialInterpPtr_.valid())
    {
        interpolatedPressure = spatialInterpPtr_->interpolate(interpolatedPressure);
        interpolatedGradient = spatialInterpPtr_->interpolate(interpolatedGradient);
    }

    // v1.2 (gradpOutward, off by default): a store whose gradient is
    // along the source face normal, turned to the window's outward normal
    if (opt_.gradpOutward != 0 && !useCompactGradient())
    {
        const scalarField& sg = gradSign();
        if (sg.size() == interpolatedGradient.size())
        {
            interpolatedGradient *= sg;
        }
    }

    // Compute blending weights based on flux direction
    tmp<scalarField> tweights = computeBlendingWeights();
    const scalarField& weights = tweights();

    // Set mixed BC coefficients
    // refValue = Dirichlet value (extracted pressure)
    // refGrad = Neumann value (extracted gradient)
    // valueFraction = blending weight (1 = pure Dirichlet, 0 = pure Neumann)

    this->refValue() = interpolatedPressure;
    this->refGrad() = interpolatedGradient;
    this->valueFraction() = weights;

    // Stage 45: flux-consistent inflow. On the faces where the rim U is
    // Dirichlet (the relative flux <= 0, the criterion of resimValue) the
    // pressure is Neumann with the gradient that makes the face flux equal
    // to U_b & Sf (fixedFluxPressure); set per assembly by pEqn.H through
    // setFluxGradient. The outflow faces keep the blend.
    if (inflowMode_ == "fluxConsistent" && (!fluxGradSet_ || fluxGrad_.size() != patch().size()))
    {
        // an evaluation outside the pressure assembly (no gradient yet): the blend
        WarningInFunction
            << "inflowPressure fluxConsistent on " << patch().name()
            << ": no flux gradient from the solver at t = " << this->db().time().value()
            << " (the blend is used for this evaluation)" << endl;
    }
    else if (inflowMode_ == "fluxConsistent" && opt_.fluxAll && !fluxGradFromSource_)
    {
        // stage 47: a step without the source's flux table: the blend on every face
    }
    else if (inflowMode_ == "fluxConsistent")
    {
        const surfaceScalarField& phi =
            this->db().lookupObject<surfaceScalarField>(phiName_);
        const scalarField& phip = phi.boundaryField()[patch().index()];
        const scalarField& magSf = patch().magSf();
        // stage 47 (fluxAllFaces): the source flux on EVERY face; without
        // levelPin one reference face keeps the pressure table (Dirichlet):
        // the strongest outflow face of the first step that has the table
        const bool allFaces = opt_.fluxAll && fluxGradFromSource_;
        if (allFaces && !opt_.levelPin && refFace_ == -1 && fluxTab_.size() == patch().size())
        {
            scalar mx = -GREAT;
            label im = -1;
            forAll(fluxTab_, facei)
            {
                if (fluxTab_[facei] > mx) { mx = fluxTab_[facei]; im = facei; }
            }
            const scalar gmx = returnReduce(mx, maxOp<scalar>());
            label owner = (im >= 0 && mx == gmx) ? label(Pstream::myProcNo()) : labelMax;
            reduce(owner, minOp<label>());
            refFace_ = (owner == label(Pstream::myProcNo())) ? im : -2;
            Info<< "resimPressure " << patch().name() << ": fluxAllFaces reference face (table flux "
                << gmx << ") on process " << owner << endl;
        }
        // v1.2: without fluxAllFaces at least one face must keep the
        // blend, or the pressure of the window has no level (every rim face
        // Neumann: a singular matrix; the pressure solver diverged in the
        // first step of a window whose start-time rim flux is zero, as on a
        // refined window, where every face counted as inflow).  An evaluation
        // at which every face would be an inflow face keeps the blend on
        // every face.  Not with resimLegacy.
        bool everyFaceInflow = false;
        if (!allFaces && !resimLegacy::on(this->db().time()))
        {
            label nWould = 0;
            forAll(phip, facei)
            {
                if (phip[facei]/magSf[facei] <= SMALL) ++nWould;
            }
            const label gWould = returnReduce(nWould, sumOp<label>());
            const label gSize = returnReduce(patch().size(), sumOp<label>());
            everyFaceInflow = (gSize > 0 && gWould == gSize);
            if (everyFaceInflow)
            {
                static label lastTold = -1;
                if (lastTold != this->db().time().timeIndex())
                {
                    lastTold = this->db().time().timeIndex();
                    Info<< "resimPressure " << patch().name()
                        << ": inflowPressure fluxConsistent: every face is an inflow face at t = "
                        << this->db().time().value()
                        << " (no flux through the faces yet); the blend is kept for this evaluation,"
                        << " so that the pressure keeps its level" << endl;
                }
            }
        }
        label nIn = 0;
        forAll(phip, facei)
        {
            if (everyFaceInflow) break;
            if (allFaces)
            {
                if (!opt_.levelPin && facei == refFace_)
                {
                    this->valueFraction()[facei] = 1.0;
                    continue;
                }
                // fluxPressureGradient table: the store's gradient stays (set above)
                if (!opt_.fluxGradTable) this->refGrad()[facei] = fluxGrad_[facei];
                this->valueFraction()[facei] = 0.0;
                ++nIn;
                continue;
            }
            if (phip[facei]/magSf[facei] <= SMALL)
            {
                this->refGrad()[facei] = fluxGrad_[facei];
                this->valueFraction()[facei] = 0.0;
                ++nIn;
            }
        }
        if (debug)
        {
            Info<< "resimPressure " << patch().name() << ": flux-consistent inflow faces "
                << nIn << " of " << patch().size() << endl;
        }
    }

    // DIAG 2026-06-10: print per-rank min/max safely (avoid gMin on empty patches).
    if (patch().size() > 0)
    {
        scalar pMin = min(interpolatedPressure);
        scalar pMax = max(interpolatedPressure);
        scalar gMin_ = min(interpolatedGradient);
        scalar gMax_ = max(interpolatedGradient);
        scalar wMin = min(weights);
        scalar wMax = max(weights);
        if(false)std::cerr << "DIAG-Z " << this->patch().name()
                  << " t=" << this->db().time().value()
                  << " size=" << patch().size()
                  << " p=[" << pMin << "," << pMax << "]"
                  << " gp=[" << gMin_ << "," << gMax_ << "]"
                  << " w=[" << wMin << "," << wMax << "]"
                  << std::endl;
    }
    else
    {
        if(false)std::cerr << "DIAG-Z " << this->patch().name()
                  << " t=" << this->db().time().value()
                  << " size=0 (empty patch on this rank)"
                  << std::endl;
    }

    mixedFvPatchScalarField::updateCoeffs();
}


void Foam::resimPressureFvPatchScalarField::write
(
    Ostream& os
) const
{
    mixedFvPatchScalarField::write(os);

    os.writeEntry("dataDir", dataDir_);
    os.writeEntry("pressureField", pressureFieldName_);
    os.writeEntry("gradientField", gradientFieldName_);
    os.writeEntry("phi", phiName_);
    if (blendAbsolute_) os.writeEntry("blendFlux", word("absolute"));
    os.writeEntryIfDifferent<word>("gradientMode", "table", gradientMode_);
    os.writeEntryIfDifferent<word>("inflowPressure", "blend", inflowMode_);
    faceRecipe_.write(os);
    if (opt_.gradpOutward != 2) os.writeEntry("gradpOutward", Switch(opt_.gradpOutward == 1));
    if (opt_.fluxSource) os.writeEntry("fluxTarget", word("source"));
    if (opt_.fluxAll) os.writeEntry("fluxAllFaces", Switch(true));
    if (opt_.levelPin) os.writeEntry("levelPin", Switch(true));
    if (opt_.fluxAll) os.writeEntry("fluxPressureGradient", word(opt_.fluxGradTable ? "table" : "flux"));

    // Write blending mode
    word modeStr;
    switch (blendingMode_)
    {
        case blendingMode::FLOW_DIRECTION:
            modeStr = "flowDirection";
            break;
        case blendingMode::FLUX_MAGNITUDE:
            modeStr = "fluxMagnitude";
            break;
    }
    os.writeEntry("blendingMode", modeStr);

    os.writeEntry("dirichletWeight", dirichletWeight_);
    os.writeEntry("neumannWeight", neumannWeight_);
    os.writeEntry("transitionWidth", transitionWidth_);
    os.writeEntry("allowTimeInterpolation", allowTimeInterpolation_);

    word schemeStr;
    switch (timeInterpolationScheme_)
    {
        case timeInterpScheme::NONE:
            schemeStr = "none";
            break;
        case timeInterpScheme::LINEAR:
            schemeStr = "linear";
            break;
        case timeInterpScheme::CUBIC:
            schemeStr = "cubic";
            break;
    }
    os.writeEntry("timeInterpolationScheme", schemeStr);

    if (valueSubsampleStride_ != 1)
    {
        os.writeEntry("valueSubsampleStride", valueSubsampleStride_);
    }
    if (interpolateGradP_)
    {
        os.writeEntry("interpolateGradP", interpolateGradP_);
    }
}


// ************************************************************************* //
