/*---------------------------------------------------------------------------*\
  =========                 |
  \\      /  F ield         | OpenFOAM: The Open Source CFD Toolbox
   \\    /   O peration     |
    \\  /    A nd           | www.openfoam.com
     \\/     M anipulation  |
-------------------------------------------------------------------------------
    Copyright (C) 2024 OpenFOAM Foundation
-------------------------------------------------------------------------------
License
    This file is part of OpenFOAM.
\*---------------------------------------------------------------------------*/

#include "resimValueFvPatchField.H"
#include "Time.H"
#include "IFstream.H"
#include "dictionary.H"
#include "foamVersion.H"
#include "token.H"
#include "IOstreamOption.H"
#include "deltaVarintCodec.H"
#include "deltaVarintTemporalCodec.H"
#include "zstdWrapper.H"
#include <fstream>
#include "pTraits.H"
#include "volFields.H"
#include "surfaceFields.H"
#include "primitivePatchInterpolation.H"
#include <type_traits>

// * * * * * * * * * * * * * Private Member Functions  * * * * * * * * * * * //

template<class Type>
void Foam::resimValueFvPatchField<Type>::findSampleTimes() const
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
Foam::Field<Type> Foam::resimValueFvPatchField<Type>::readFieldData
(
    const instant& timeDir
) const
{
    return readFieldDataNamed(timeDir, fieldTableName_);
}


template<class Type>
Foam::Field<Type>
Foam::resimValueFvPatchField<Type>::readFieldDataNamed
(
    const instant& timeDir,
    const word& fieldName
) const
{
    const fileName baseDir
    (
        this->db().time().globalPath()
      / dataDir_
      / this->patch().name()
      / timeDir.name()
    );

    // Delta-varint-TEMPORAL codec (.dvzt[.zstd]) — preferred over the
    // spatial-only .dvz below when present. Keeps EVERY timestep (full
    // fidelity, no sparse-sampling loss) while compressing the temporal stream;
    // the right tool for gradU/gradp which can't tolerate temporal subsampling.
    // Decoded with prevField=nullptr (keyframe), matching the
    // resimPressure consumer. NOTE: for BC random-access
    // reads each file must be self-contained, so extract with
    // dvztKeyframeInterval=1 (every file a keyframe); delta frames would need
    // the previous decoded step, which this read path does not carry.
#ifdef FOAM_USE_ZSTD
    {
        const fileName dvztZstdPath = baseDir / (fieldName + "."
            + deltaVarintTemporalCodec::fileExtension() + "."
            + zstdWrapper::fileExtension);
        if (isFile(dvztZstdPath))
        {
            std::vector<uint8_t> buf = zstdWrapper::decompressFromFile(dvztZstdPath);
            Field<Type> data;
            if constexpr (std::is_same_v<Type, scalar>)
                data = deltaVarintTemporalCodec::decodeScalar(buf);
            else if constexpr (std::is_same_v<Type, vector>)
                data = deltaVarintTemporalCodec::decodeVector(buf);
            else
                FatalErrorInFunction
                    << "dvzt codec supports scalar/vector only" << nl
                    << exit(FatalError);
            if (data.size() != this->patch().size())
            {
                initSpatialInterpolation();
                if (spatialInterpPtr_.valid() && spatialInterpPtr_->needsInterpolation())
                    return spatialInterpPtr_->interpolate(data)();
                FatalErrorInFunction
                    << "dvzt field size " << data.size() << " != patch size "
                    << this->patch().size() << " (" << dvztZstdPath << ")" << nl
                    << exit(FatalError);
            }
            return data;
        }
    }
#endif
    {
        const fileName dvztPath = baseDir / (fieldName + "."
            + deltaVarintTemporalCodec::fileExtension());
        if (isFile(dvztPath))
        {
            Field<Type> data;
            if constexpr (std::is_same_v<Type, scalar>)
                data = deltaVarintTemporalCodec::readScalar(dvztPath);
            else if constexpr (std::is_same_v<Type, vector>)
                data = deltaVarintTemporalCodec::readVector(dvztPath);
            else
                FatalErrorInFunction
                    << "dvzt codec supports scalar/vector only" << nl
                    << exit(FatalError);
            if (data.size() != this->patch().size())
            {
                initSpatialInterpolation();
                if (spatialInterpPtr_.valid() && spatialInterpPtr_->needsInterpolation())
                    return spatialInterpPtr_->interpolate(data)();
                FatalErrorInFunction
                    << "dvzt field size " << data.size() << " != patch size "
                    << this->patch().size() << " (" << dvztPath << ")" << nl
                    << exit(FatalError);
            }
            return data;
        }
    }

#ifdef FOAM_USE_ZSTD
    // Check for zstd-compressed delta-varint file (.dvz.zstd)
    const fileName dvzZstdPath = baseDir / (fieldName + "."
        + deltaVarintCodec::fileExtension() + "." + zstdWrapper::fileExtension);

    if (isFile(dvzZstdPath))
    {
        std::vector<uint8_t> buf = zstdWrapper::decompressFromFile(dvzZstdPath);
        Field<Type> data;

        if constexpr (std::is_same_v<Type, scalar>)
        {
            data = deltaVarintCodec::decodeScalar(buf);
        }
        else if constexpr (std::is_same_v<Type, vector>)
        {
            data = deltaVarintCodec::decodeVector(buf);
        }
        else
        {
            FatalErrorInFunction
                << "Delta-varint codec only supports scalar and vector fields" << nl
                << "    File: " << dvzZstdPath << nl
                << "    Type: " << pTraits<Type>::typeName << nl
                << exit(FatalError);
        }

        if (data.size() != this->patch().size())
        {
            initSpatialInterpolation();

            if (spatialInterpPtr_.valid() && spatialInterpPtr_->needsInterpolation())
            {
                return spatialInterpPtr_->interpolate(data)();
            }
            else
            {
                FatalErrorInFunction
                    << "Field size " << data.size()
                    << " does not match patch size " << this->patch().size() << nl
                    << "    File: " << dvzZstdPath << nl
                    << "    Patch: " << this->patch().name() << nl
                    << "    Spatial interpolation not available (missing points file?)" << nl
                    << exit(FatalError);
            }
        }

        return data;
    }
#endif

    // Check for delta-varint compressed file first (.dvz extension)
    const fileName dvzPath = baseDir / (fieldName + "." + deltaVarintCodec::fileExtension());

    if (isFile(dvzPath))
    {
        // Read using delta-varint codec
        // Use type traits to determine scalar vs vector
        Field<Type> data;

        if constexpr (std::is_same_v<Type, scalar>)
        {
            data = deltaVarintCodec::readScalar(dvzPath);
        }
        else if constexpr (std::is_same_v<Type, vector>)
        {
            data = deltaVarintCodec::readVector(dvzPath);
        }
        else
        {
            FatalErrorInFunction
                << "Delta-varint codec only supports scalar and vector fields" << nl
                << "    File: " << dvzPath << nl
                << "    Type: " << pTraits<Type>::typeName << nl
                << exit(FatalError);
        }

        // Check if spatial interpolation is needed
        if (data.size() != this->patch().size())
        {
            // Initialize spatial interpolation if not done
            initSpatialInterpolation();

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
                    << "    File: " << dvzPath << nl
                    << "    Patch: " << this->patch().name() << nl
                    << "    Spatial interpolation not available (missing points file?)" << nl
                    << exit(FatalError);
            }
        }

        return data;
    }

    // Fall back to standard OpenFOAM format
    const fileName dataPath = baseDir / fieldName;

    IFstream is(dataPath);

    if (!is.good())
    {
        FatalErrorInFunction
            << "Cannot open file " << dataPath << nl
            << "    (also checked for " << dvzPath << ")" << nl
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
        if (data.size() != this->patch().size())
        {
            // Initialize spatial interpolation if not done
            initSpatialInterpolation();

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
    if (data.size() != this->patch().size())
    {
        // Initialize spatial interpolation if not done
        initSpatialInterpolation();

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
Foam::tensorField
Foam::resimValueFvPatchField<Type>::readTensorFieldNamed
(
    const instant& timeDir,
    const word& fieldName
) const
{
    // Option A (mode-3.5, far-wake): read the full gradient tensor (fullGradU).
    // The extractor writes it via writeField<tensor> (standard OpenFOAM format,
    // ascii or binary; the delta-varint codec only handles scalar/vector, so a
    // tensor never takes the .dvz path). Mirror the standard-format branch of
    // readFieldDataNamed, including the spatial-interpolation size fallback.
    const fileName baseDir
    (
        this->db().time().globalPath()
      / dataDir_
      / this->patch().name()
      / timeDir.name()
    );

    const fileName dataPath = baseDir / fieldName;

    IFstream is(dataPath);
    if (!is.good())
    {
        FatalErrorInFunction
            << "Cannot open tensor file " << dataPath << nl
            << "    (refGradType tensor expects a '" << fieldName
            << "' tensorField file)" << nl
            << exit(FatalError);
    }

    tensorField data;

    token firstToken(is);
    if (firstToken.isWord() && firstToken.wordToken() == "FoamFile")
    {
        dictionary headerDict;
        headerDict.read(is, false);
        if (headerDict.found("format"))
        {
            const word formatStr = headerDict.get<word>("format");
            is.format
            (
                formatStr == "binary"
              ? IOstreamOption::BINARY
              : IOstreamOption::ASCII
            );
        }
        data = tensorField(is);
    }
    else
    {
        // No header: put the token back and read raw (backwards compat)
        is.putBack(firstToken);
        data = tensorField(is);
    }

    if (data.size() != this->patch().size())
    {
        initSpatialInterpolation();
        if (spatialInterpPtr_.valid() && spatialInterpPtr_->needsInterpolation())
        {
            return spatialInterpPtr_->interpolate(data)();
        }

        FatalErrorInFunction
            << "Tensor field size " << data.size()
            << " does not match patch size " << this->patch().size() << nl
            << "    File: " << dataPath << nl
            << "    Patch: " << this->patch().name() << nl
            << "    Spatial interpolation not available (missing points file?)"
            << nl << exit(FatalError);
    }

    return data;
}


template<class Type>
Foam::Field<Type>
Foam::resimValueFvPatchField<Type>::readRefGrad
(
    const instant& timeDir
) const
{
    // Tensor path is only meaningful for a vector field (U): the contraction
    // (outward normal) & (gradU tensor) yields the normal-gradient VECTOR that
    // refGrad expects. if constexpr discards this branch for non-vector Type,
    // so the function still compiles for any instantiation.
    if constexpr (std::is_same_v<Type, vector>)
    {
        if (refGradIsTensor_)
        {
            // refGrad = nf() & fullGradU = n_i * d(U_j)/d(x_i) = d(U_j)/dn,
            // the OUTWARD normal derivative (fvc::grad convention
            // grad(U)_ij = dU_j/dx_i). nf() is the outward unit normal, so the
            // sign is handled here at the consumer; the extracted tensor needs
            // no orientation baking.
            //
            // IMPORTANT LIMITATION: this contraction yields EXACTLY the same
            // quantity the gradU VECTOR carries (d U/dn). The mixed-BC refGrad
            // slot is intrinsically a NORMAL-gradient; contracting nf() & T
            // keeps only the 3 normal-derivative components and DISCARDS the 6
            // tangential-derivative components of the tensor. So as a refGrad
            // consumer, fullGradU differs from gradU only by Gauss-vs-FD
            // discretization of d U/dn -- it does NOT deliver the tangential/
            // cross terms and is NOT expected to fix the far-wake u'v' residual.
            // To use those terms, inject the full boundary stress
            // nu_eff (grad U + grad U^T) & n into the momentum predictor (a
            // divDevReff-style face source), NOT this slot. This path is kept
            // mainly as scaffolding / a Gauss-gradient alternative for d U/dn.
            return this->patch().nf() & readTensorFieldNamed(timeDir, refGradFieldName_);
        }
    }

    return readFieldDataNamed(timeDir, refGradFieldName_);
}


template<class Type>
bool Foam::resimValueFvPatchField<Type>::dvztFileIsKeyframe
(
    const fileName& path
) const
{
    // .dvzt header: magic(4)+nFaces(4)+nComp(4)+precision(4)+flags(4).
    // flags is at byte offset 16; bit 0 (0x01) = isKeyframe.
    std::ifstream ifs(path, std::ios::binary);
    if (!ifs.good()) return true;            // missing -> treat as keyframe
    char hdr[20];
    ifs.read(hdr, 20);
    if (ifs.gcount() < 20) return true;
    return (static_cast<unsigned char>(hdr[16]) & 0x01) != 0;
}


template<class Type>
Foam::Field<Type>
Foam::resimValueFvPatchField<Type>::readRefGradTemporalAt
(
    label idx
) const
{
    // gradU is a vector field; the temporal codec path is vector-only.
    // if constexpr discards the body for non-vector instantiations so the
    // template still compiles.
    if constexpr (!std::is_same_v<Type, vector>)
    {
        FatalErrorInFunction
            << "refGradTemporal supports vector gradU only" << nl
            << exit(FatalError);
        return Field<Type>();
    }
    else
    {
        const fileName base
        (
            this->db().time().globalPath()
          / dataDir_
          / this->patch().name()
        );
        const word ext(deltaVarintTemporalCodec::fileExtension());
        auto pathOf = [&](label i) -> fileName
        {
            return base / sampleTimes_[i].name() / (refGradFieldName_ + "." + ext);
        };

        // ---- Reconstruct the GLOBAL decoded gradU frame at idx ----
        // refGradTemporalPrev_ always holds the GLOBAL (un-interpolated) frame,
        // because the encoder's delta prediction is against the global decoded
        // frame; so the cache/walk must run on global fields. The per-patch
        // (parallel / multi-resolution) mapping is applied only on return.
        if (refGradTemporalHavePrev_ && refGradTemporalPrevIdx_ == idx)
        {
            // already current
        }
        else if (refGradTemporalHavePrev_ && refGradTemporalPrevIdx_ == idx - 1)
        {
            // Fast path: immediate successor. readVector auto-detects keyframe
            // vs delta from the header flag and ignores prevField on a keyframe.
            refGradTemporalPrev_ = deltaVarintTemporalCodec::readVector
            (
                pathOf(idx), &refGradTemporalPrev_
            );
            refGradTemporalPrevIdx_ = idx;
        }
        else
        {
            // Cache miss (startup / restart / jump): walk back to the nearest
            // keyframe k <= idx, decode standalone, then decode forward to idx.
            label k = idx;
            while (k > 0 && !dvztFileIsKeyframe(pathOf(k))) --k;
            vectorField prev = deltaVarintTemporalCodec::readVector(pathOf(k));
            for (label j = k + 1; j <= idx; ++j)
            {
                prev = deltaVarintTemporalCodec::readVector(pathOf(j), &prev);
            }
            refGradTemporalPrev_ = prev;
            refGradTemporalPrevIdx_ = idx;
        }
        refGradTemporalHavePrev_ = true;

        // ---- Map the GLOBAL frame to THIS patch ----
        // In parallel each processor's patch holds a SUBSET of the global faces;
        // mirror readFieldDataNamed's size-mismatch -> spatial-interp handling.
        if (refGradTemporalPrev_.size() != this->patch().size())
        {
            initSpatialInterpolation();
            if (spatialInterpPtr_.valid() && spatialInterpPtr_->needsInterpolation())
            {
                return spatialInterpPtr_->interpolate(refGradTemporalPrev_)();
            }
            FatalErrorInFunction
                << "temporal gradU size " << refGradTemporalPrev_.size()
                << " != patch size " << this->patch().size()
                << " and no spatial interpolation available" << nl
                << exit(FatalError);
        }
        return refGradTemporalPrev_;
    }
}


template<class Type>
void Foam::resimValueFvPatchField<Type>::checkTable()
{
    if (sampleTimes_.empty())
    {
        findSampleTimes();
        sampleTimeIndex0_ = -1;
        sampleTimeIndex1_ = -1;
        sampleTimeIndex2_ = -1;
        sampleTimeIndex3_ = -1;
        gradTimeIndex0_ = -1;
        gradTimeIndex1_ = -1;
        gradTimeIndex2_ = -1;
        gradTimeIndex3_ = -1;
        refGradTemporalPrevIdx_ = -1;
        refGradTemporalHavePrev_ = false;
    }

    const scalar currentTime = this->db().time().value();

    // Find bracketing times (i1 <= currentTime <= i2)
    label i1 = -1;
    label i2 = -1;

    for (label i = 0; i < sampleTimes_.size(); ++i)
    {
        if (sampleTimes_[i].value() <= currentTime)
        {
            i1 = i;
        }
        if (sampleTimes_[i].value() >= currentTime && i2 < 0)
        {
            i2 = i;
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

    // Determine indices for interpolation.
    //
    // The GRADIENT (refGrad) always uses the DENSE bracket [gi0..gi3]; when the
    // subset runs at the source deltaT the current step lands exactly on a dense
    // knot (gi1==gi2) so the gradient is an EXACT per-step read with NO time
    // interpolation. The VALUE (U/HbyA) uses a bracket STRIDED by
    // valueSubsampleStride_, so it only "sees" every Nth dumped knot and
    // interpolates between them. With stride==1 the two brackets coincide and
    // behaviour is byte-for-byte the legacy path.
    const label N = sampleTimes_.size();
    const label stride = max(valueSubsampleStride_, label(1));

    // dense gradient bracket
    const label gi1 = i1;
    const label gi2 = i2;
    const label gi0 = max(gi1 - 1, label(0));
    const label gi3 = min(gi2 + 1, N - 1);

    // strided value bracket (floor i1 to a stride multiple)
    label vi1 = (i1 / stride) * stride;
    label vi2;
    if (i1 == i2 && (i1 % stride) == 0)
    {
        // currentTime sits exactly on a strided value knot -> exact value
        vi1 = i1;
        vi2 = i1;
    }
    else
    {
        vi2 = min(vi1 + stride, N - 1);
    }
    const label vi0 = max(vi1 - stride, label(0));
    const label vi3 = min(vi2 + stride, N - 1);

    // -------- VALUE loads (strided indices) --------
    if (vi0 != sampleTimeIndex0_)
    {
        sampleTimeIndex0_ = vi0;
        sampledValues0_ = readFieldData(sampleTimes_[vi0]);
        DebugInfo << "Loaded value[0]: " << sampleTimes_[vi0].name() << endl;
    }
    if (vi1 != sampleTimeIndex1_)
    {
        sampleTimeIndex1_ = vi1;
        sampledValues1_ = readFieldData(sampleTimes_[vi1]);
        DebugInfo << "Loaded value[1]: " << sampleTimes_[vi1].name() << endl;
    }
    if (vi2 != sampleTimeIndex2_)
    {
        sampleTimeIndex2_ = vi2;
        sampledValues2_ = readFieldData(sampleTimes_[vi2]);
        DebugInfo << "Loaded value[2]: " << sampleTimes_[vi2].name() << endl;
    }
    if (vi3 != sampleTimeIndex3_)
    {
        sampleTimeIndex3_ = vi3;
        sampledValues3_ = readFieldData(sampleTimes_[vi3]);
        DebugInfo << "Loaded value[3]: " << sampleTimes_[vi3].name() << endl;
    }

    // -------- GRADIENT loads (dense indices) --------
    if (useRefGrad_ || useEffectiveGrad_)
    {
        if (refGradTemporal_)
        {
            // TEMPORAL-DELTA gradU: sequential decode of the EXACT frame gi1
            // only. At source dt gi1==gi2 (dense exact) so the updateCoeffs
            // gradient blend uses sampledRefGrad1_ directly; the cubic levels
            // 0/2/3 are mirrored to keep the exact-match branch consistent.
            // readRefGradTemporalAt walks from a keyframe on cache miss.
            if (gi1 != gradTimeIndex1_)
            {
                sampledRefGrad1_ = readRefGradTemporalAt(gi1);
                gradTimeIndex1_ = gi1;
                sampledRefGrad0_ = sampledRefGrad1_;
                sampledRefGrad2_ = sampledRefGrad1_;
                sampledRefGrad3_ = sampledRefGrad1_;
                gradTimeIndex0_ = gi1;
                gradTimeIndex2_ = gi1;
                gradTimeIndex3_ = gi1;
            }
        }
        else
        {
            if (gi0 != gradTimeIndex0_)
            {
                gradTimeIndex0_ = gi0;
                sampledRefGrad0_ = readRefGrad(sampleTimes_[gi0]);
            }
            if (gi1 != gradTimeIndex1_)
            {
                gradTimeIndex1_ = gi1;
                sampledRefGrad1_ = readRefGrad(sampleTimes_[gi1]);
            }
            if (gi2 != gradTimeIndex2_)
            {
                gradTimeIndex2_ = gi2;
                sampledRefGrad2_ = readRefGrad(sampleTimes_[gi2]);
            }
            if (gi3 != gradTimeIndex3_)
            {
                gradTimeIndex3_ = gi3;
                sampledRefGrad3_ = readRefGrad(sampleTimes_[gi3]);
            }
        }
    }
}


template<class Type>
void Foam::resimValueFvPatchField<Type>::validateMetadata() const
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
        Info<< "    openfoamVersion = " << metadata.get<word>("openfoamVersion") << nl;
    }
    if (metadata.found("solver"))
    {
        Info<< "    solver = " << metadata.get<word>("solver") << nl;
    }
    Info<< "    deltaT = " << runTime.deltaTValue() << endl;

    metadataValidated_ = true;
}


template<class Type>
void Foam::resimValueFvPatchField<Type>::initSpatialInterpolation() const
{
    if (spatialInterpInitialized_)
    {
        return;
    }

    spatialInterpInitialized_ = true;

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
        new spatialInterpolation2D(srcPoints, tgtPoints, boundingBox_)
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
Type Foam::resimValueFvPatchField<Type>::catmullRomCentripetal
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
Foam::resimValueFvPatchField<Type>::resimValueFvPatchField
(
    const fvPatch& p,
    const DimensionedField<Type, volMesh>& iF
)
:
    mixedFvPatchField<Type>(p, iF),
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
    advLInf_(GREAT),
    advLInflow_(GREAT),
    advUInflow_(1.0),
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
    useRefGrad_(false),
    refGradFieldName_("gradU"),
    refGradIsTensor_(false),
    useEffectiveGrad_(false),
    effectiveBlend_(1.0),
    valueSubsampleStride_(1),
    gradTimeIndex0_(-1),
    gradTimeIndex1_(-1),
    gradTimeIndex2_(-1),
    gradTimeIndex3_(-1),
    refGradTemporal_(false),
    refGradTemporalPrev_(),
    refGradTemporalPrevIdx_(-1),
    refGradTemporalHavePrev_(false),
    sampledRefGrad0_(),
    sampledRefGrad1_(),
    sampledRefGrad2_(),
    sampledRefGrad3_(),
    metadataValidated_(false),
    spatialInterpPtr_(nullptr),
    boundingBox_(),
    spatialInterpInitialized_(false)
{}


template<class Type>
Foam::resimValueFvPatchField<Type>::resimValueFvPatchField
(
    const fvPatch& p,
    const DimensionedField<Type, volMesh>& iF,
    const dictionary& dict
)
:
    mixedFvPatchField<Type>(p, iF),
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
    advLInf_(dict.get<scalar>("lInf")),
    advLInflow_(dict.getOrDefault<scalar>("lInflow", GREAT)),
    advUInflow_(dict.getOrDefault<scalar>("UInflow", 1.0)),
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
    useRefGrad_(dict.getOrDefault("useRefGrad", false)),
    refGradFieldName_(dict.getOrDefault<word>("refGradFieldName", "gradU")),
    refGradIsTensor_
    (
        dict.getOrDefault<word>("refGradType", "vector") == "tensor"
    ),
    useEffectiveGrad_(dict.getOrDefault("useEffectiveGrad", false)),
    effectiveBlend_(dict.getOrDefault<scalar>("effectiveBlend", 1.0)),
    valueSubsampleStride_(dict.getOrDefault<label>("valueSubsampleStride", 1)),
    gradTimeIndex0_(-1),
    gradTimeIndex1_(-1),
    gradTimeIndex2_(-1),
    gradTimeIndex3_(-1),
    refGradTemporal_(dict.getOrDefault("refGradTemporal", false)),
    refGradTemporalPrev_(),
    refGradTemporalPrevIdx_(-1),
    refGradTemporalHavePrev_(false),
    sampledRefGrad0_(),
    sampledRefGrad1_(),
    sampledRefGrad2_(),
    sampledRefGrad3_(),
    metadataValidated_(false),
    spatialInterpPtr_(nullptr),
    boundingBox_(),
    spatialInterpInitialized_(false)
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

    // Mixed-BC initialization
    if (dict.found("value"))
    {
        fvPatchField<Type>::operator=
        (
            Field<Type>("value", dict, p.size())
        );
    }
    else
    {
        fvPatchField<Type>::operator=(this->patchInternalField());
    }
    this->refValue() = *this;
    this->refGrad() = Zero;
    this->valueFraction() = 1.0;
}


template<class Type>
Foam::resimValueFvPatchField<Type>::resimValueFvPatchField
(
    const resimValueFvPatchField<Type>& ptf,
    const fvPatch& p,
    const DimensionedField<Type, volMesh>& iF,
    const fvPatchFieldMapper& mapper
)
:
    mixedFvPatchField<Type>(ptf, p, iF, mapper),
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
    advLInf_(ptf.advLInf_),
    advLInflow_(ptf.advLInflow_),
    advUInflow_(ptf.advUInflow_),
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
    useRefGrad_(ptf.useRefGrad_),
    refGradFieldName_(ptf.refGradFieldName_),
    refGradIsTensor_(ptf.refGradIsTensor_),
    useEffectiveGrad_(ptf.useEffectiveGrad_),
    effectiveBlend_(ptf.effectiveBlend_),
    valueSubsampleStride_(ptf.valueSubsampleStride_),
    gradTimeIndex0_(ptf.gradTimeIndex0_),
    gradTimeIndex1_(ptf.gradTimeIndex1_),
    gradTimeIndex2_(ptf.gradTimeIndex2_),
    gradTimeIndex3_(ptf.gradTimeIndex3_),
    refGradTemporal_(ptf.refGradTemporal_),
    refGradTemporalPrev_(),
    refGradTemporalPrevIdx_(-1),
    refGradTemporalHavePrev_(false),
    sampledRefGrad0_(),
    sampledRefGrad1_(),
    sampledRefGrad2_(),
    sampledRefGrad3_(),
    metadataValidated_(ptf.metadataValidated_),
    spatialInterpPtr_(nullptr),
    boundingBox_(),
    spatialInterpInitialized_(false)
{}


template<class Type>
Foam::resimValueFvPatchField<Type>::resimValueFvPatchField
(
    const resimValueFvPatchField<Type>& ptf
)
:
    mixedFvPatchField<Type>(ptf),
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
    advLInf_(ptf.advLInf_),
    advLInflow_(ptf.advLInflow_),
    advUInflow_(ptf.advUInflow_),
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
    useRefGrad_(ptf.useRefGrad_),
    refGradFieldName_(ptf.refGradFieldName_),
    refGradIsTensor_(ptf.refGradIsTensor_),
    useEffectiveGrad_(ptf.useEffectiveGrad_),
    effectiveBlend_(ptf.effectiveBlend_),
    valueSubsampleStride_(ptf.valueSubsampleStride_),
    gradTimeIndex0_(ptf.gradTimeIndex0_),
    gradTimeIndex1_(ptf.gradTimeIndex1_),
    gradTimeIndex2_(ptf.gradTimeIndex2_),
    gradTimeIndex3_(ptf.gradTimeIndex3_),
    refGradTemporal_(ptf.refGradTemporal_),
    refGradTemporalPrev_(),
    refGradTemporalPrevIdx_(-1),
    refGradTemporalHavePrev_(false),
    sampledRefGrad0_(ptf.sampledRefGrad0_),
    sampledRefGrad1_(ptf.sampledRefGrad1_),
    sampledRefGrad2_(ptf.sampledRefGrad2_),
    sampledRefGrad3_(ptf.sampledRefGrad3_),
    metadataValidated_(ptf.metadataValidated_),
    spatialInterpPtr_(nullptr),
    boundingBox_(ptf.boundingBox_),
    spatialInterpInitialized_(false)
{}


template<class Type>
Foam::resimValueFvPatchField<Type>::resimValueFvPatchField
(
    const resimValueFvPatchField<Type>& ptf,
    const DimensionedField<Type, volMesh>& iF
)
:
    mixedFvPatchField<Type>(ptf, iF),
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
    advLInf_(ptf.advLInf_),
    advLInflow_(ptf.advLInflow_),
    advUInflow_(ptf.advUInflow_),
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
    useRefGrad_(ptf.useRefGrad_),
    refGradFieldName_(ptf.refGradFieldName_),
    refGradIsTensor_(ptf.refGradIsTensor_),
    useEffectiveGrad_(ptf.useEffectiveGrad_),
    effectiveBlend_(ptf.effectiveBlend_),
    valueSubsampleStride_(ptf.valueSubsampleStride_),
    gradTimeIndex0_(ptf.gradTimeIndex0_),
    gradTimeIndex1_(ptf.gradTimeIndex1_),
    gradTimeIndex2_(ptf.gradTimeIndex2_),
    gradTimeIndex3_(ptf.gradTimeIndex3_),
    refGradTemporal_(ptf.refGradTemporal_),
    refGradTemporalPrev_(),
    refGradTemporalPrevIdx_(-1),
    refGradTemporalHavePrev_(false),
    sampledRefGrad0_(ptf.sampledRefGrad0_),
    sampledRefGrad1_(ptf.sampledRefGrad1_),
    sampledRefGrad2_(ptf.sampledRefGrad2_),
    sampledRefGrad3_(ptf.sampledRefGrad3_),
    metadataValidated_(ptf.metadataValidated_),
    spatialInterpPtr_(nullptr),
    boundingBox_(ptf.boundingBox_),
    spatialInterpInitialized_(false)
{}


// * * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * //

template<class Type>
void Foam::resimValueFvPatchField<Type>::autoMap
(
    const fvPatchFieldMapper& m
)
{
    mixedFvPatchField<Type>::autoMap(m);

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
void Foam::resimValueFvPatchField<Type>::rmap
(
    const fvPatchField<Type>& ptf,
    const labelList& addr
)
{
    mixedFvPatchField<Type>::rmap(ptf, addr);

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
void Foam::resimValueFvPatchField<Type>::updateCoeffs()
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
    Field<Type> srcValues(this->patch().size());
    Field<Type>& patchValues = srcValues;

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

    // ===================== ADVECTIVE APPLICATION =====================
    // Inflow faces: impose the source value (full admittance).
    // Outflow faces: advect the field out at the local convection speed,
    // relaxing toward the source value with length scale lInf
    // (discretization mirrors OpenFOAM's advectiveFvPatchField).
    {
        const auto& phip =
            this->patch().template
            lookupPatchField<surfaceScalarField>(phiName_);

        const scalarField wSpd(Foam::max(phip/this->patch().magSf(), scalar(0)));
        const scalar deltaT = this->db().time().deltaTValue();
        const scalarField alpha(wSpd*deltaT*this->patch().deltaCoeffs());
        const scalarField k(wSpd*deltaT/max(advLInf_, SMALL));

        const fvMesh& mesh = this->internalField().mesh();
        const word ddtScheme(mesh.ddtScheme(this->internalField().name()));
        const auto& fld =
            this->db().objectRegistry::template
            lookupObject<GeometricField<Type, fvPatchField, volMesh>>
            (
                this->internalField().name()
            );
        const label patchi = this->patch().index();
        const Field<Type>& fldOld = fld.oldTime().boundaryField()[patchi];

        const bool isBackward =
            (ddtScheme == word("backward"));

        Field<Type>& refV = this->refValue();
        scalarField& vf = this->valueFraction();

        // Option A (mode-3.5): inject source wall-normal velocity gradient
        // as the mixed-BC refGrad. When useRefGrad_ is false (default),
        // legacy zero-gradient behavior is preserved exactly.
        //
        // refGrad acts only on faces where valueFraction < 1 (it is the
        // Neumann-arm of the mixed BC). At pure-Dirichlet inflow faces
        // (vf=1) refGrad is ignored by the formula. To allow source-grad
        // influence at inflow, set spongeInflowWeight < 1 in the case dict.
        if (useRefGrad_ || useEffectiveGrad_)
        {
            Field<Type> srcRefGrad(srcValues.size(), Zero);
            // GRADIENT uses its OWN dense bracket [gradTimeIndex*]. At the
            // source deltaT the current step lands exactly on a dense knot
            // (gradTimeIndex1_==gradTimeIndex2_), so the gradient is read
            // EXACTLY -- NO time interpolation -- even when the value above is
            // strided and interpolated. (With stride==1 this reduces to the
            // legacy dense path: interp between knots, exact on knots.)
            const scalar t1g = sampleTimes_[gradTimeIndex1_].value();
            const scalar t2g = sampleTimes_[gradTimeIndex2_].value();
            if (gradTimeIndex1_ == gradTimeIndex2_)
            {
                // exact per-step gradient (dense dump coincides with currentTime)
                srcRefGrad = sampledRefGrad1_;
            }
            else
            {
                const scalar alphaG =
                    (currentTime - t1g) / (t2g - t1g + SMALL);
                const bool useCubicG =
                    (timeInterpolationScheme_ == timeInterpScheme::CUBIC)
                 && (gradTimeIndex0_ != gradTimeIndex1_)
                 && (gradTimeIndex2_ != gradTimeIndex3_);
                if (useCubicG)
                {
                    const scalar t0g = sampleTimes_[gradTimeIndex0_].value();
                    const scalar t3g = sampleTimes_[gradTimeIndex3_].value();
                    forAll(srcRefGrad, fi)
                    {
                        srcRefGrad[fi] = catmullRomCentripetal
                        (
                            sampledRefGrad0_[fi],
                            sampledRefGrad1_[fi],
                            sampledRefGrad2_[fi],
                            sampledRefGrad3_[fi],
                            t0g, t1g, t2g, t3g,
                            currentTime
                        );
                    }
                }
                else
                {
                    srcRefGrad =
                        (1.0 - alphaG) * sampledRefGrad1_
                      + alphaG * sampledRefGrad2_;
                }
            }

            if (useEffectiveGrad_)
            {
                // DYNAMIC effective gradient (resurrected 2026-06-20):
                //   refGrad = blend*((U_src - U_int)*deltaCoeffs + gradU_src)
                // U_int is the CURRENT interior value, recomputed every
                // updateCoeffs, so the Neumann arm stays consistent as the
                // PIMPLE inner correctors evolve U. Store patchInternalField()
                // in a stable Field (it returns a tmp<> -- the 06-18 dangling
                // -ref bug). srcValues == U_src (imposed source value),
                // srcRefGrad == gradU_src (time-interpolated). When
                // useEffectiveGrad_ is false this branch is skipped and the
                // useRefGrad / legacy behaviour is byte-for-byte unchanged.
                const Field<Type> Uint(this->patchInternalField());
                const scalarField& dc = this->patch().deltaCoeffs();
                Field<Type> effGrad(srcRefGrad.size());
                forAll(effGrad, fi)
                {
                    effGrad[fi] = effectiveBlend_
                        *((srcValues[fi] - Uint[fi])*dc[fi] + srcRefGrad[fi]);
                }
                this->refGrad() = effGrad;
            }
            else
            {
                this->refGrad() = srcRefGrad;   // useRefGrad path, unchanged
            }
        }
        else
        {
            this->refGrad() = Zero;
        }

        // Restart guard: checkpoints store only ONE old level (U_0);
        // right after a restart oldTime().oldTime() degenerates and the
        // backward coefficients would integrate corrupted history.
        // Use the Euler branch for such steps.
        const bool useBackward =
            isBackward
         && (&fld.oldTime().oldTime() != &fld.oldTime());

        const Field<Type>& fldOldOld =
            useBackward
          ? fld.oldTime().oldTime().boundaryField()[patchi]
          : fldOld;

        // Persistent phi-agnostic admit rate (active on every face).
        // r_in = UInflow * dt / lInflow; with default lInflow = GREAT
        // r_in -> 0 and the term contributes nothing (legacy behavior).
        const scalar rInRef =
            advLInflow_ < GREAT/2
          ? advUInflow_*deltaT/max(advLInflow_, SMALL)
          : 0.0;

        forAll(srcValues, facei)
        {
            const scalar rIn = rInRef;
            if (wSpd[facei] <= SMALL)
            {
                // inflow: source Dirichlet (full admittance), persistent
                // term is irrelevant (already full source value)
                refV[facei] = srcValues[facei];
                vf[facei] = 1.0;
            }
            else if (useBackward)
            {
                // backward + advective evacuation + persistent admit
                const scalar denom = 1.5 + k[facei] + rIn;
                refV[facei] =
                    (
                        2.0*fldOld[facei]
                      - 0.5*fldOldOld[facei]
                      + (k[facei] + rIn)*srcValues[facei]
                    )/denom;
                vf[facei] = denom/(denom + alpha[facei]);
            }
            else
            {
                // Euler + advective evacuation + persistent admit
                const scalar denom = 1.0 + k[facei] + rIn;
                refV[facei] =
                    (
                        fldOld[facei]
                      + (k[facei] + rIn)*srcValues[facei]
                    )/denom;
                vf[facei] = denom/(denom + alpha[facei]);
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

    mixedFvPatchField<Type>::updateCoeffs();
}


template<class Type>
void Foam::resimValueFvPatchField<Type>::write(Ostream& os) const
{
    mixedFvPatchField<Type>::write(os);

    os.writeEntry("dataDir", dataDir_);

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

    // Option A (mode-3.5): refGrad injection settings
    if (useRefGrad_)
    {
        os.writeEntry("useRefGrad", useRefGrad_);
        if (refGradFieldName_ != "gradU")
        {
            os.writeEntry("refGradFieldName", refGradFieldName_);
        }
        if (refGradIsTensor_)
        {
            os.writeEntry("refGradType", word("tensor"));
        }
    }

    // Resurrected dynamic effective-gradient knob (separate from useRefGrad)
    if (useEffectiveGrad_)
    {
        os.writeEntry("useEffectiveGrad", useEffectiveGrad_);
        os.writeEntry("effectiveBlend", effectiveBlend_);
        if (refGradFieldName_ != "gradU")
        {
            os.writeEntry("refGradFieldName", refGradFieldName_);
        }
    }
    if (valueSubsampleStride_ != 1)
    {
        os.writeEntry("valueSubsampleStride", valueSubsampleStride_);
    }
    if (refGradTemporal_)
    {
        os.writeEntry("refGradTemporal", refGradTemporal_);
    }

    if (reportFlux_)
    {
        os.writeEntry("reportFlux", reportFlux_);
    }

    os.writeEntry("lInf", advLInf_);
    if (advLInflow_ < GREAT/2)
    {
        os.writeEntry("lInflow", advLInflow_);
        os.writeEntry("UInflow", advUInflow_);
    }
    os.writeEntry("phi", phiName_);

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
