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

Application
    resimInit

Description
    Initialize a reconstruction case from resimExtract output.

    Reads the extraction metadata and source case configuration to create
    a fully configured reconstruction case that can be run directly with
    the solver.

    Creates:
    - system/controlDict with matching time settings and solver
    - system/fvSchemes, fvSolution copied from source
    - constant/ files (turbulenceProperties, transportProperties, etc.)
    - Initial fields with resim BC on oldInternalFaces

Usage
    resimInit [OPTIONS]

    Options:
        -sourceCase <dir>   Source case directory (where extraction ran)
        -extractDir <dir>   Directory containing extracted data (default: current dir)
        -overwrite          Overwrite existing files
        -outletDirection <vector>  Normal direction for outlet patch (e.g., "(1 0 0)")
        -outletFraction <scalar>   Fraction of window face to use as outlet (default: 0.1)
        -preciseBC          Use HbyA-based velocity BC and coupledPressure for p.
                            Requires pimpleFoamPrecise extraction with fields (HbyA p)
                            and extractGradients enabled.
        -mode3BC            Write the mode-3 rim BCs directly on
                            oldInternalFaces.  v1.2 default, VARIANT C: the
                            v1.1 entries -- U resimValue (advective, gradU
                            reference gradient), p resimPressure (Robin,
                            fluxMagnitude blending with gradp), the other
                            fields as v1.1 -- with the velocity's outflow
                            faces WITHOUT memory (outflowMemory false) and the
                            patch values of the store's frame at (or first
                            after) the start time.  Requires -lInf; the store
                            must contain gradU and gradp tables
                            (extractVectorGradients (U) and extractGradients
                            (p) at extraction time).
        -mode3InternalFaceBC  With -mode3BC: the source's INTERNAL face
                            (resimInternalFace for U, p, k, omega; nut
                            calculated for k-omega stores).  Needs the store's
                            neighbour tables (extractNeighbours, the default
                            of the v1.2 extractor); -lInf is not used.
        -mode3AdvectiveBC   With -mode3BC: the advective entries of the
                            development line (the v1.1 outflow rule with
                            memory, k / omega resimValue, nut calculated for
                            k-omega stores, start values from the store).
        -mode3LegacyBC      With -mode3BC: the resimFoam v1.1 entries exactly
                            (placeholder patch values U (0 0 0), p 0, the
                            v1.1 outflow rule).
        -legacy             resimFoam v1.1 exactly: with -mode3BC the same as
                            -mode3LegacyBC; the v1.1 behaviour of resimInit
                            itself (see the option's help); controlDict
                            resimLegacy true in the window case.
        -lInf <scalar>      Relaxation length scale for the mode-3 resimValue
                            U BC. REQUIRED with -mode3BC, no default (the BC
                            class refuses to construct without it). Physics:
                            ~1 body diameter for bluff-body wakes; use a large
                            value (>= 10, effectively pure Sommerfeld) for
                            swirling flows, where a small lInf drains angular
                            momentum.

    The outlet patch provides a pressure relief for incompressible solvers.
    Without an outlet, the all-Dirichlet velocity BC can cause pressure buildup.

\*---------------------------------------------------------------------------*/

#include <map>
#include <cstdlib>
#include "argList.H"
#include "Time.H"
#include "fvMesh.H"
#include "fvMeshSubset.H"
#include "cyclicAMIPolyPatch.H"
#include "IOdictionary.H"
#include "localIOdictionary.H"
#include "IFstream.H"
#include "IStringStream.H"
#include "OFstream.H"
#include "volFields.H"
#include "surfaceFields.H"
#include "zeroGradientFvPatchFields.H"
#include "OSspecific.H"
#include "foamVersion.H"
#include "Tuple2.H"
#include "DynamicList.H"
#include "SortableList.H"
#include "boundBox.H"
#include "extractionRegion.H"
#include "resimPatchGuard.H"
#include "sodiumCrypto.H"
#include "multiDirRefinement.H"
#include "cellShape.H"
#include "cellModel.H"
#include "polyMesh.H"
#include "wallPolyPatch.H"
#include "quaternion.H"
#include "septernion.H"
#include "transformField.H"
#include "Function1.H"
#include "bitSet.H"
#include <fstream>
#include <sstream>
#include <iomanip>
#include <cstring>
#include <cctype>
#include <iterator>
#include <algorithm>
#include <vector>
#include <functional>
#include "solidBodyMotionFunction.H"
#include "resimMetadataString.H"
#include "pointIOField.H"
#include "resimGroupCoarsen.H"   // brief 4: coarsening of a window of any shape

using namespace Foam;

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

void copyFile(const fileName& src, const fileName& dst)
{
    if (isFile(src))
    {
        cp(src, dst);
        Info<< "    Copied: " << src.name() << endl;
    }
    else
    {
        WarningInFunction
            << "Source file not found: " << src << endl;
    }
}

// Mode-3 initial patch values (resimFoam fix, Francis-99 stage 36, 2026-10-20):
// one face table of the store (a Field file as resimExtract writes it, binary
// or ascii); false if absent or not of n entries (spatially interpolated store)
bool readFaceTable(const fileName& f, const label n, const int nc, std::vector<double>& out)
{
    std::ifstream is(f.c_str(), std::ios::binary);
    if (!is.good()) return false;
    const std::string d((std::istreambuf_iterator<char>(is)), std::istreambuf_iterator<char>());
    const std::size_t fo = d.find("FoamFile");
    if (fo == std::string::npos) return false;
    const std::size_t hdr = d.find('}', fo) + 1;
    const bool binary = d.substr(0, hdr).find("binary") != std::string::npos;
    std::size_t i = hdr;
    while (i < d.size() && !std::isdigit(static_cast<unsigned char>(d[i]))) ++i;
    std::size_t j = i;
    while (j < d.size() && std::isdigit(static_cast<unsigned char>(d[j]))) ++j;
    if (j == i) return false;
    const long long cnt = std::stoll(d.substr(i, j - i));
    const std::size_t k = d.find('(', j);
    if (cnt != n || k == std::string::npos) return false;
    out.resize(std::size_t(n)*nc);
    if (binary)
    {
        if (k + 1 + out.size()*sizeof(double) > d.size()) return false;
        std::memcpy(out.data(), d.data() + k + 1, out.size()*sizeof(double));
    }
    else
    {
        std::string body = d.substr(k + 1);
        for (char& c : body) if (c == '(' || c == ')') c = ' ';
        std::istringstream ss(body);
        for (std::size_t a = 0; a < out.size(); ++a) if (!(ss >> out[a])) return false;
    }
    return true;
}

// the "value" entry text of a patch: nonuniform List<scalar|vector> in the
// format of the field file it goes into
std::string nonuniformEntry(const std::vector<double>& v, const int nc, const bool binary)
{
    const std::size_t n = v.size()/nc;
    std::ostringstream os;
    os << "nonuniform List<" << (nc == 3 ? "vector" : "scalar") << "> " << n;
    if (binary && sizeof(scalar) == sizeof(double))
    {
        os << '(';
        os.write(reinterpret_cast<const char*>(v.data()), std::streamsize(v.size()*sizeof(double)));
        os << ')';
    }
    else
    {
        os << "\n(\n" << std::setprecision(17);
        for (std::size_t i = 0; i < n; ++i)
        {
            if (nc == 3) os << '(' << v[3*i] << ' ' << v[3*i + 1] << ' ' << v[3*i + 2] << ")\n";
            else os << v[i] << '\n';
        }
        os << ')';
    }
    return os.str();
}

void copyDirectory(const fileName& src, const fileName& dst)
{
    if (isDir(src))
    {
        cp(src, dst);
        Info<< "    Copied directory: " << src.name() << endl;
    }
}


// Decrypt boundary data files
// Returns the base field name (without .enc extension layer)
// For fieldName.enc -> strips .enc, writes as plain OpenFOAM format
word decryptBoundaryFile
(
    const fileName& encryptedPath,
    const fileName& outputDir,
    const std::vector<uint8_t>& publicKey,
    const std::vector<uint8_t>& privateKey,
    bool verbose = true
)
{
    word fieldName = encryptedPath.name();

    // Determine file type from extension: fieldName.enc
    const word encExt = "." + sodiumCrypto::fileExtension;

    bool isEnc = fieldName.ends_with(encExt);

    if (!isEnc)
    {
        // Not an encrypted file
        return word::null;
    }

    // Determine base field name
    word baseFieldName = fieldName.substr(0, fieldName.size() - encExt.size());

#ifdef FOAM_USE_SODIUM
    // Decrypt the file
    std::vector<uint8_t> decrypted = sodiumCrypto::decryptFromFile
    (
        encryptedPath,
        publicKey,
        privateKey
    );

    if (decrypted.empty())
    {
        FatalErrorInFunction
            << "Failed to decrypt file: " << encryptedPath << nl
            << exit(FatalError);
    }

    fileName outputPath = outputDir / baseFieldName;

    {
        // Decrypted data is raw binary - write as-is
        // Format: label(size) + raw Type data
        // Determine type from size: scalar=8 bytes per value, vector=24 bytes per value
        label fieldSize = 0;
        std::memcpy(&fieldSize, decrypted.data(), sizeof(label));

        size_t dataSize = decrypted.size() - sizeof(label);
        size_t expectedScalarSize = fieldSize * sizeof(scalar);
        size_t expectedVectorSize = fieldSize * sizeof(vector);

        OFstream os(outputPath);
        os  << "FoamFile" << nl
            << "{" << nl
            << "    version     2.0;" << nl
            << "    format      ascii;" << nl;

        if (dataSize == expectedVectorSize)
        {
            // Vector field
            vectorField field(fieldSize);
            std::memcpy(field.data(), decrypted.data() + sizeof(label), dataSize);

            os  << "    class       vectorField;" << nl
                << "    object      " << baseFieldName << ";" << nl
                << "}" << nl << nl;
            os << field;

            if (verbose)
            {
                Info<< "    Decrypted: " << fieldName
                    << " -> " << baseFieldName << " (vector, "
                    << fieldSize << " values)" << endl;
            }
        }
        else if (dataSize == expectedScalarSize)
        {
            // Scalar field
            scalarField field(fieldSize);
            std::memcpy(field.data(), decrypted.data() + sizeof(label), dataSize);

            os  << "    class       scalarField;" << nl
                << "    object      " << baseFieldName << ";" << nl
                << "}" << nl << nl;
            os << field;

            if (verbose)
            {
                Info<< "    Decrypted: " << fieldName
                    << " -> " << baseFieldName << " (scalar, "
                    << fieldSize << " values)" << endl;
            }
        }
        else
        {
            FatalErrorInFunction
                << "Cannot determine field type from decrypted data size" << nl
                << "    File: " << encryptedPath << nl
                << "    Size: " << fieldSize << " values, " << dataSize << " bytes" << nl
                << exit(FatalError);
        }
    }

    // Remove the encrypted file after successful decryption
    rm(encryptedPath);

    return baseFieldName;
#else
    FatalErrorInFunction
        << "Cannot decrypt file - library built without libsodium support" << nl
        << "    File: " << encryptedPath << nl
        << "    Rebuild with FOAM_USE_SODIUM=1 to enable decryption" << nl
        << exit(FatalError);

    return word::null;
#endif
}


void writeControlDict
(
    const fileName& targetDir,
    const dictionary& metadata,
    const dictionary& sourceControlDict,
    const word& startTimeName,
    const word& endTimeName,
    const bool legacy = false,
    const word& resolution = word::null
)
{
    fileName controlDictPath = targetDir / "system" / "controlDict";
    mkDir(targetDir / "system");

    OFstream os(controlDictPath);

    // Write header
    os  << "FoamFile" << nl
        << "{" << nl
        << "    version     2.0;" << nl
        << "    format      ascii;" << nl
        << "    class       dictionary;" << nl
        << "    object      controlDict;" << nl
        << "}" << nl
        << "// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //" << nl
        << "// Generated by resimInit" << nl
        << "// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //" << nl
        << nl;

    // Application - from metadata
    word solver = metadata.getOrDefault<word>("solver", "pimpleFoam");
    os.writeEntry("application", solver);
    os << nl;

    // Time settings from metadata
    scalar deltaT = metadata.get<scalar>("deltaT");
    bool adjustTimeStep = metadata.get<bool>("adjustTimeStep");
    // Use source controlDict timePrecision (matches ghost data directory names)
    // Fall back to metadata, then default
    label timePrecision = sourceControlDict.getOrDefault<label>(
        "timePrecision",
        metadata.getOrDefault<label>("timePrecision", 6)
    );

    // ...and timeFormat, for the same reason.  The source writes time-dir names
    // in "general" format (0.0202, trailing zeros dropped); hardcoding "fixed"
    // here makes runTime.timeName() emit 0.020200, so a -refineLevel field
    // re-write via field.write() lands in a SECOND start dir (0.020200)
    // alongside the direct-written base (0.0202) -- an ambiguous duplicate that
    // blocks the replay.  Match the source so both writes name the same dir.
    word timeFormat = sourceControlDict.getOrDefault<word>(
        "timeFormat",
        metadata.getOrDefault<word>("timeFormat", word("general"))
    );

    // Write time values as strings to match directory names exactly
    os.writeEntry("startFrom", word("startTime"));
    os  << "startTime       " << startTimeName << ";" << nl;
    os << nl;

    // End time from boundaryData time range
    os.writeEntry("stopAt", word("endTime"));
    os  << "endTime         " << endTimeName << ";" << nl;
    os << nl;

    os.writeEntry("deltaT", deltaT);
    os << nl;

    // Write control - mirror source settings for writeInterval.
    // The window always writes by time steps.  The source's writeInterval is a
    // number of steps only with writeControl timeStep; with runTime,
    // adjustable or adjustableRunTime it is a time in seconds (francis99BEP:
    // 0.02) and is converted to steps of the store's deltaT.  Before the repair of
    // 2026-11-27 it was read as an integer whatever the writeControl, and
    // resimInit stopped on such a source (for a source that writes by time
    // steps nothing changes).  Other controls (clockTime, cpuTime, ...): 1.
    os.writeEntry("writeControl", word("timeStep"));
    label writeInterval = 1;
    {
        const word srcWriteControl
        (
            sourceControlDict.getOrDefault<word>("writeControl", "timeStep")
        );
        const scalar srcWriteInterval =
            sourceControlDict.getOrDefault<scalar>("writeInterval", 1);
        if (srcWriteControl == "timeStep")
        {
            writeInterval = label(srcWriteInterval + 0.5);
        }
        else if
        (
            srcWriteControl == "runTime"
         || srcWriteControl == "adjustable"
         || srcWriteControl == "adjustableRunTime"
        )
        {
            writeInterval = label(srcWriteInterval/deltaT + 0.5);
        }
        if (writeInterval < 1)
        {
            writeInterval = 1;
        }
    }
    os.writeEntry("writeInterval", writeInterval);
    os << nl;

    os.writeEntry("purgeWrite", 0);
    os << nl;

    // Mirror source writeFormat and writePrecision for binary fidelity
    word writeFormatWord = sourceControlDict.getOrDefault<word>("writeFormat", "ascii");
    label writePrecision = sourceControlDict.getOrDefault<label>("writePrecision", 8);
    os.writeEntry("writeFormat", writeFormatWord);
    os.writeEntry("writePrecision", writePrecision);
    os.writeEntry("writeCompression", word("off"));
    os << nl;

    os.writeEntry("timeFormat", timeFormat);
    os.writeEntry("timePrecision", timePrecision);
    os << nl;

    os.writeEntry("runTimeModifiable", true);
    os << nl;

    os.writeEntry("adjustTimeStep", adjustTimeStep ? "yes" : "no");
    os << nl;

    // Copy maxCo and related settings if they exist
    if (sourceControlDict.found("maxCo"))
    {
        os.writeEntry("maxCo", sourceControlDict.get<scalar>("maxCo"));
    }
    if (sourceControlDict.found("maxDeltaT"))
    {
        os.writeEntry("maxDeltaT", sourceControlDict.get<scalar>("maxDeltaT"));
    }

    // Add libs entry for resim
    os  << nl
        << "libs" << nl
        << "(" << nl
        << "    resimFoam" << nl
        << ");" << nl;

    // v1.2: a window made finer or coarser than the source says so;
    // the window conditions accept tables of another size than the patch
    // only with this entry (resimFaceRecipe.H)
    if (!resolution.empty())
    {
        os  << nl
            << "// resimInit -refineLevel / -coarsenLevel: the window faces are not the" << nl
            << "// store's faces; the window conditions map the store's tables in space" << nl;
        os.writeEntry("resimWindowResolution", resolution);
    }

    // resimInit -legacy: the window replays as resimFoam v1.1 (resimLegacy.H)
    if (legacy)
    {
        os  << nl
            << "// resimInit -legacy: the resimFoam v1.1 behaviour of the window" << nl
            << "// conditions and of pimpleFoamPrecise (every repair that changes" << nl
            << "// numbers off)" << nl;
        os.writeEntry("resimLegacy", true);
    }

    Info<< "    Created: system/controlDict" << nl
        << "        solver = " << solver << nl
        << "        startTime = " << startTimeName << nl
        << "        endTime = " << endTimeName << nl
        << "        deltaT = " << deltaT << nl
        << "        timePrecision = " << timePrecision << nl
        << "        writeFormat = " << writeFormatWord << nl
        << "        writePrecision = " << writePrecision << nl
        << "        writeInterval = " << writeInterval << nl
        << "        adjustTimeStep = " << (adjustTimeStep ? "yes" : "no") << endl;
}


void writeInitialField
(
    const fileName& targetDir,
    const word& fieldName,
    const word& fieldType,
    const dictionary& fieldDict,
    const word& timeName,
    const polyBoundaryMesh& bMesh
)
{
    fileName fieldPath = targetDir / timeName / fieldName;
    mkDir(targetDir / timeName);

    OFstream os(fieldPath);

    // Determine class name
    word className;
    if (fieldType == "scalar")
    {
        className = "volScalarField";
    }
    else if (fieldType == "vector")
    {
        className = "volVectorField";
    }
    else
    {
        className = "volScalarField";  // Default
    }

    // Write header
    os  << "FoamFile" << nl
        << "{" << nl
        << "    version     2.0;" << nl
        << "    format      ascii;" << nl
        << "    class       " << className << ";" << nl
        << "    object      " << fieldName << ";" << nl
        << "}" << nl
        << "// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //" << nl
        << nl;

    // Get dimensions from source field if available
    if (fieldDict.found("dimensions"))
    {
        os  << "dimensions      " << fieldDict.lookup("dimensions") << ";" << nl << nl;
    }
    else
    {
        // Default dimensions
        if (fieldName == "U")
        {
            os << "dimensions      [0 1 -1 0 0 0 0];" << nl << nl;
        }
        else if (fieldName == "p")
        {
            os << "dimensions      [0 2 -2 0 0 0 0];" << nl << nl;
        }
        else
        {
            os << "dimensions      [0 0 0 0 0 0 0];" << nl << nl;
        }
    }

    // Internal field - use source if available
    if (fieldDict.found("internalField"))
    {
        os  << "internalField   " << fieldDict.lookup("internalField") << ";" << nl << nl;
    }
    else
    {
        if (fieldType == "vector")
        {
            os << "internalField   uniform (0 0 0);" << nl << nl;
        }
        else
        {
            os << "internalField   uniform 0;" << nl << nl;
        }
    }

    // Boundary field
    os << "boundaryField" << nl << "{" << nl;

    // Get source boundary field if available
    const dictionary* bfDictPtr = fieldDict.findDict("boundaryField");

    forAll(bMesh, patchi)
    {
        const word& patchName = bMesh[patchi].name();

        os << "    " << patchName << nl
           << "    {" << nl;

        if (patchName == "oldInternalFaces")
        {
            // Use resim BC
            os  << "        type            resim;" << nl
                << "        dataDir         \"constant/boundaryData\";" << nl
                << "        fixesValue      true;" << nl;

            if (fieldType == "vector")
            {
                os << "        value           uniform (0 0 0);" << nl;
            }
            else
            {
                os << "        value           uniform 0;" << nl;
            }
        }
        else if (bfDictPtr && bfDictPtr->found(patchName))
        {
            // Copy from source
            const dictionary& patchDict = bfDictPtr->subDict(patchName);
            for (const entry& e : patchDict)
            {
                if (e.isStream())
                {
                    os << "        " << e.keyword() << "    " << e.stream() << ";" << nl;
                }
                else if (e.isDict())
                {
                    os << "        " << e.keyword() << nl;
                    e.dict().write(os, false);
                }
            }
        }
        else
        {
            // Default BC based on patch type
            const word& patchType = bMesh[patchi].type();
            if (patchType == "wall")
            {
                if (fieldName == "U")
                {
                    os  << "        type            noSlip;" << nl;
                }
                else if (fieldName == "p")
                {
                    os  << "        type            zeroGradient;" << nl;
                }
                else if (fieldName == "nut" || fieldName == "nuTilda")
                {
                    os  << "        type            zeroGradient;" << nl;
                }
                else if (fieldName == "k")
                {
                    os  << "        type            kqRWallFunction;" << nl
                        << "        value           uniform 0;" << nl;
                }
                else if (fieldName == "epsilon")
                {
                    os  << "        type            epsilonWallFunction;" << nl
                        << "        value           uniform 0;" << nl;
                }
                else if (fieldName == "omega")
                {
                    os  << "        type            omegaWallFunction;" << nl
                        << "        value           uniform 0;" << nl;
                }
                else
                {
                    os  << "        type            zeroGradient;" << nl;
                }
            }
            else if (patchType == "empty")
            {
                os  << "        type            empty;" << nl;
            }
            else if (patchType == "symmetry" || patchType == "symmetryPlane")
            {
                os  << "        type            symmetry;" << nl;
            }
            else
            {
                os  << "        type            zeroGradient;" << nl;
            }
        }

        os << "    }" << nl;
    }

    os << "}" << nl;
    os << nl << "// ************************************************************************* //" << nl;

    Info<< "    Created: " << timeName << "/" << fieldName << endl;
}


// Correct velocity field for exact mass conservation using least-squares approach
// The correction is: U_corrected = U - (imbalance / totalSfMag) * n
// where n is the face normal (Sf / |Sf|)
// This minimizes sum(|U_corrected - U|^2) subject to sum(U_corrected . Sf) = 0
void correctMassFluxInBoundaryData
(
    const fileName& patchBoundaryDir,
    const DynamicList<Tuple2<scalar, word>>& timeList,
    const vectorField& faceSf  // Face area vectors (Sf)
)
{
    Info<< nl << "Applying mass flux correction to boundaryData..." << endl;

    // Compute total face area magnitude for normalization
    scalar totalSfMag = 0;
    forAll(faceSf, facei)
    {
        totalSfMag += mag(faceSf[facei]);
    }

    if (totalSfMag < SMALL)
    {
        WarningInFunction
            << "Total face area is zero, skipping mass flux correction" << endl;
        return;
    }

    // Statistics tracking
    scalar maxImbalanceBefore = 0;
    scalar maxImbalanceAfter = 0;
    scalar sumImbalanceBefore = 0;
    label nTimesteps = 0;

    // Process each time directory
    for (const auto& timePair : timeList)
    {
        const word& timeName = timePair.second();
        fileName timeDir = patchBoundaryDir / timeName;

        // Look for velocity field (U)
        fileName velocityPath;
        word velocityFileName;

        if (isFile(timeDir / "U"))
        {
            velocityPath = timeDir / "U";
            velocityFileName = "U";
        }
        else
        {
            // No velocity field in this timestep (unusual but possible)
            continue;
        }

        // Read the velocity field
        std::ifstream ifs(velocityPath.c_str());
        std::string content((std::istreambuf_iterator<char>(ifs)),
                           std::istreambuf_iterator<char>());
        ifs.close();

        // Find the data section after the FoamFile header
        std::size_t headerEnd = content.find('}');
        if (headerEnd == std::string::npos)
        {
            WarningInFunction
                << "Cannot find FoamFile header end in " << velocityPath << nl
                << "    Skipping..." << endl;
            continue;
        }

        // Parse the velocity field (honour the header's format:
        // binary stores write binary tables)
        const bool isBinary =
            content.substr(0, headerEnd).find("binary") != std::string::npos;

        std::string dataSection = content.substr(headerEnd + 1);
        IStringStream fieldIs(dataSection);
        if (isBinary)
        {
            fieldIs.format(IOstreamOption::BINARY);
        }
        vectorField U(fieldIs);

        if (U.size() != faceSf.size())
        {
            WarningInFunction
                << "Velocity field size " << U.size()
                << " doesn't match face count " << faceSf.size() << nl
                << "    Skipping timestep " << timeName << endl;
            continue;
        }

        // Compute current mass flux imbalance: sum(U . Sf)
        scalar imbalance = 0;
        forAll(U, facei)
        {
            imbalance += (U[facei] & faceSf[facei]);
        }

        // Track statistics
        maxImbalanceBefore = max(maxImbalanceBefore, mag(imbalance));
        sumImbalanceBefore += mag(imbalance);
        nTimesteps++;

        // Apply correction: U_corrected = U - (imbalance / totalSfMag) * n
        // where n = Sf / |Sf| is the unit face normal
        // This distributes the correction uniformly by face area
        vectorField U_corrected(U.size());
        forAll(U, facei)
        {
            scalar sfMag = mag(faceSf[facei]);
            if (sfMag > SMALL)
            {
                vector n = faceSf[facei] / sfMag;
                U_corrected[facei] = U[facei] - (imbalance / totalSfMag) * n;
            }
            else
            {
                U_corrected[facei] = U[facei];
            }
        }

        // Verify correction (should be ~0)
        scalar imbalanceAfter = 0;
        forAll(U_corrected, facei)
        {
            imbalanceAfter += (U_corrected[facei] & faceSf[facei]);
        }
        maxImbalanceAfter = max(maxImbalanceAfter, mag(imbalanceAfter));

        // Write corrected velocity field (same format as read)
        OFstream os
        (
            velocityPath,
            IOstreamOption
            (
                isBinary ? IOstreamOption::BINARY : IOstreamOption::ASCII
            )
        );
        os  << "FoamFile" << nl
            << "{" << nl
            << "    version     2.0;" << nl
            << "    format      "
            << (isBinary ? "binary" : "ascii") << ";" << nl
            << "    class       vectorField;" << nl
            << "    object      U;" << nl
            << "}" << nl << nl;
        os << U_corrected;
    }

    // Report statistics
    if (nTimesteps > 0)
    {
        Info<< "    Processed " << nTimesteps << " timesteps" << nl
            << "    Max imbalance before: " << maxImbalanceBefore << nl
            << "    Max imbalance after:  " << maxImbalanceAfter << nl
            << "    Avg imbalance before: " << sumImbalanceBefore / nTimesteps << nl
            << "    Correction formula: U_corrected = U - (imbalance/totalSfMag) * n" << endl;
    }
    else
    {
        WarningInFunction
            << "No velocity fields found in boundaryData" << endl;
    }
}


int main(int argc, char *argv[])
{
    argList::addNote
    (
        "Initialize a resimFoam reconstruction (window / subset) case from a\n"
        "resimExtract store.  Creates the subset mesh and writes the boundary\n"
        "conditions on the window edge (the oldInternalFaces patch) that replay\n"
        "the stored source fields, so pimpleFoamPrecise can re-solve the window\n"
        "against the full-domain source.  The window region (box, cylinder,\n"
        "planes, cellZone or zoneFile) is read back from the store's metadata.\n"
        "\n"
        "Boundary-condition mode (pick one):\n"
        "  -mode3BC        U -> resimValue (outflow rule: variant C by default,\n"
        "                  the 1.1 rule under -legacy; -mode3InternalFaceBC for\n"
        "                  the internal-face rule), p -> resimPressure (Robin);\n"
        "                  requires -lInf\n"
        "  -inletOutletBC  U -> resimInletOutlet (flux-based), scalars zeroGradient\n"
        "  -preciseBC      HbyA-based U BC + resimPressure for p\n"
        "\n"
        "Replay onto a different-resolution window with -refineLevel/-coarsenLevel;\n"
        "the resim BC interpolates the store onto the new patch at runtime.  See\n"
        "tutorials/squareCylinderFace/testcases (box window) and\n"
        "tutorials/swirlBandAMI/testcases (cylinder window) for worked\n"
        "mode-1/2/3 cases."
    );

    argList::addOption
    (
        "sourceCase",
        "dir",
        "Source case directory (where extraction ran)"
    );

    argList::addOption
    (
        "extractDir",
        "dir",
        "Directory containing extracted data (default: current dir)"
    );

    argList::addBoolOption
    (
        "overwrite",
        "Overwrite existing files"
    );

    argList::addOption
    (
        "outletDirection",
        "vector",
        "Normal direction for outlet patch (e.g., \"(1 0 0)\" for +x)"
    );

    argList::addOption
    (
        "outletFraction",
        "scalar",
        "Fraction of window extent for outlet region (default: 0.1)"
    );

    argList::addBoolOption
    (
        "correctMassFlux",
        "Apply least-squares mass flux correction to boundaryData velocity"
    );

    argList::addBoolOption
    (
        "inletOutletBC",
        "Use resimInletOutlet BC for U (flux-based Dirichlet/zeroGradient) "
        "and zeroGradient for all scalar fields (p, turbulence). Recommended for vortex shedding flows."
    );

    argList::addBoolOption
    (
        "preciseBC",
        "Use HbyA-based velocity BC and resimPressure for p. "
        "Requires pimpleFoamPrecise extraction with fields (HbyA p) and extractGradients."
    );

    argList::addBoolOption
    (
        "startTimePoints",
        "Rebuild the subset on the source's points of the window START TIME "
        "(<start>/polyMesh/points), for a store written on those points "
        "(a moving-mesh source may hold a deformed stator there, e.g. the "
        "Francis-99 guide vanes); by default the subset stands on "
        "constant/polyMesh/points"
    );

    argList::addBoolOption
    (
        "noStartTimePoints",
        "Never apply the source's start-time points (the points0 + theta_sel "
        "path: the zero-time points turned by the angle at the start)"
    );

    argList::addBoolOption
    (
        "mode3BC",
        "Write the mode-3 rim BCs directly on oldInternalFaces. v1.2 default, "
        "VARIANT C: the resimFoam v1.1 entries (U resimValue with the gradU reference "
        "gradient and lInf, p resimPressure with the fluxMagnitude blend and gradp, "
        "the other fields as v1.1) with the velocity's outflow faces WITHOUT memory "
        "(outflowMemory false) and the patch values from the store frame at (or first "
        "after) the start time. Requires -lInf and the gradU / gradp tables. "
        "-mode3InternalFaceBC: the source's internal face (needs the neighbour tables). "
        "-mode3AdvectiveBC: the development line's advective entries. "
        "-mode3LegacyBC / -legacy: the resimFoam v1.1 entries exactly."
    );

    argList::addBoolOption
    (
        "mode3InternalFaceBC",
        "With -mode3BC: the source's INTERNAL face for U (resimInternalFace, second-order "
        "convection), p (resimInternalFace) and k / omega (resimInternalFace), nut "
        "calculated for k-omega stores, the patch values from the store frame at (or first "
        "after) the start time; the neighbour data from the store's nbr tables "
        "(resimExtract extractNeighbours) or the band frames through "
        "oldInternalFaces/upwindCell + bandDistance (maps that no tool of this "
        "repository writes). -lInf is not used."
    );

    argList::addBoolOption
    (
        "mode3AdvectiveBC",
        "With -mode3BC: the advective entries of the development line: "
        "as the default, but the velocity's outflow faces WITH memory (outflowMemory true, "
        "the v1.1 rule), k / omega resimValue (the swirlBandAMI template) and nut "
        "calculated for k-omega stores. Requires -lInf and the gradU / gradp tables."
    );

    argList::addBoolOption
    (
        "mode3LegacyBC",
        "With -mode3BC: the resimFoam v1.1 rim entries exactly (k / omega 'resim' tables "
        "with value uniform 0, nut as v1.1, placeholder patch values U (0 0 0) / p 0, "
        "the v1.1 outflow rule with memory)"
    );

    argList::addBoolOption
    (
        "legacy",
        "Reproduce resimFoam v1.1 exactly: with -mode3BC the same as -mode3LegacyBC; the "
        "source's start directory matched by name only (no defect-11 fix); zeroGradient "
        "on the walls of a mode-2 window (no defect-10 fix); -coarsenLevel with the v1.1 "
        "grouping by cell label and the default write precision; and controlDict "
        "resimLegacy true in the window case (the window conditions and pimpleFoamPrecise "
        "then behave as v1.1). Extraction: controlDict resimLegacy true in the source case."
    );

    argList::addOption
    (
        "lInf",
        "scalar",
        "Relaxation length scale for the mode-3 resimValue U BC "
        "(REQUIRED with -mode3BC, no default). "
        "~1 body diameter for bluff-body wakes; "
        "large (>= 10) for swirling flows."
    );

    argList::addOption
    (
        "initialFields",
        "wordList",
        "Fields to extract for initial conditions (e.g., \"(U p nut)\"). "
        "Default: same as fields in boundaryData"
    );

    argList::addOption
    (
        "refineLevel",
        "N",
        "Refine mesh N times after creating subset mesh. "
        "The resim BC handles spatial interpolation of boundaryData at runtime."
    );

    argList::addOption
    (
        "coarsenLevel",
        "N",
        "Coarsen mesh N times after creating subset mesh. "
        "The resim BC handles spatial interpolation of boundaryData at runtime."
    );

    argList::addBoolOption
    (
        "coarsenGroup",
        "-coarsenLevel by groups of eight cells around interior points (resimGroupCoarsen) also for a box window; "
        "a window that is not a filled box always takes this path"
    );

    argList::addOption
    (
        "coarsenMinCos",
        "scalar",
        "-coarsenLevel by groups: boundary faces of one patch merge when their normals agree to this cosine (0.9999)"
    );

    argList::addBoolOption
    (
        "ghostCells",
        "Include band cells outside extraction boundary. "
        "Band cells are overwritten from extracted data each timestep, "
        "preserving the internal FVM stencil at the original boundary."
    );

    argList::addOption
    (
        "nGhostLayers",
        "N",
        "Number of band cell layers (default: from extraction metadata, or 1). "
        "Use 2 for correct turbulence stress gradients at band cells."
    );

    argList::addOption
    (
        "allowPatchTypes",
        "wordList",
        "v1.2 safeguards of the physical patches kept in the window: boundary-condition types that "
        "resimInit does not know and that the user declares LOCAL (they need only the cell beside "
        "the face), e.g. \"(myInlet)\". Without it an unknown or coded type is refused."
    );

    argList::addOption
    (
        "cutPatches",
        "wordList",
        "v1.2: physical patches of the source treated as a CUT boundary of the window (for conditions "
        "that cannot be kept: mapped, non-local, with memory ...). The source's values on the patch, "
        "stored per frame by resimExtract cutPatches (...), are replayed like the window faces "
        "(U resimValue, p resimPressure, other stored fields as tables). Requires -lInf."
    );

    argList::addOption
    (
        "zoneFile",
        "file",
        "A cellZone window whose zone is not in the source mesh: the list of"
        " cell labels of the undecomposed source mesh, one per line"
        " (resimExtract zoneFile; default: the path written in the store)"
    );
    argList::addBoolOption
    (
        "rebuildMesh",
        "v1.2: build the window mesh from the source also when the store holds one (a serial "
        "extraction): resimInit then has the face map of the kept patches and copies their "
        "non-uniform values face by face"
    );

    argList::addOption
    (
        "rotatingFrameBCs",
        "dictFile",
        "Co-rotating windows: optional dictionary of per-patch U boundary "
        "conditions for the native initial fields, layout "
        "rotatingFrameBCs { <patch> { <entries> } }; overrides the "
        "source-derived defaults. Without this option, "
        "system/rotatingFrameBCs of the store case is used when present."
    );

    argList::noParallel();
    argList::noFunctionObjects();

    #include "setRootCase.H"

    // Get arguments
    fileName sourceCase;
    if (!args.readIfPresent("sourceCase", sourceCase))
    {
        FatalErrorInFunction
            << "Must specify -sourceCase <dir>" << nl
            << exit(FatalError);
    }

    fileName extractDir = args.getOrDefault<fileName>("extractDir", args.path());
    bool overwrite = args.found("overwrite");

    // Outlet configuration
    vector outletDirection = Zero;
    scalar outletFraction = 0.1;
    bool createOutlet = false;

    if (args.found("outletDirection"))
    {
        outletDirection = args.get<vector>("outletDirection");
        outletDirection /= mag(outletDirection) + SMALL;  // Normalize
        createOutlet = true;
        outletFraction = args.getOrDefault<scalar>("outletFraction", 0.1);
    }

    // Mass flux correction option
    bool correctMassFlux = args.found("correctMassFlux");

    // Inlet-outlet BC option: U uses resimInletOutlet, p/nut use zeroGradient
    bool useInletOutletBC = args.found("inletOutletBC");

    // Precise BC option: U reads HbyA data, p uses coupledPressure with gradp
    bool usePreciseBC = args.found("preciseBC");

    // Mode-3 BC option: U uses resimValue (gradU-referenced, advective),
    // p uses resimPressure (Robin, fluxMagnitude blending with gradp)
    bool useMode3BC = args.found("mode3BC");
    // v1.2: -legacy = resimFoam v1.1 exactly (with -mode3BC the same as -mode3LegacyBC)
    const bool legacyMode = args.found("legacy");
    fileName regionZoneFile;   // v1.2: the cell list of a cellZone window (resimExtract zoneFile)
    const bool useMode3LegacyBC =
        args.found("mode3LegacyBC") || (legacyMode && useMode3BC);
    // v1.2 (2026-12-19): on a -mode3BC window every store-reading `resim` entry written below interpolates
    // in time between the store's frames, as the U and p entries of mode 3 already did.  Before, a replay at
    // a smaller deltaT than the extraction's, or on a rarefied store, stopped at its first step on nut (or k,
    // omega): "Time step mismatch ... allowTimeInterpolation=false".  At the store's own deltaT each step
    // still reads its own frame (the half-step search tolerance of resimTable), so those replays do not
    // change.  Modes 1 and 2 keep the exact-frame entries (the guard of a strict-0 replay); -legacy: the
    // v1.1 entries, without the two lines.
    const std::string resimTimeInterpEntry =
        (useMode3BC && !legacyMode)
      ? std::string("        allowTimeInterpolation  true;\n        timeInterpolationScheme cubic;\n")
      : std::string();
    // v1.2, the three rim rules of -mode3BC:
    //   default                   variant C: the v1.1 entries, the velocity's outflow faces without memory,
    //                             the start values of the store's first frame
    //   -mode3InternalFaceBC      the source's internal face (resimInternalFace; the neighbour tables)
    //   -mode3LegacyBC / -legacy  the v1.1 entries exactly (placeholders, the outflow rule with memory)
    // and -mode3AdvectiveBC: the advective entries of the development line (stages 37-50: the v1.1 outflow
    // rule, k / omega resimValue, nut calculated).  useMode3AdvectiveBC keeps its meaning in the code below:
    // the resimValue / resimPressure family (everything but the internal face).
    const bool useMode3InternalBC = useMode3BC && args.found("mode3InternalFaceBC");
    const bool useMode3StageBC = useMode3BC && args.found("mode3AdvectiveBC");
    const bool useMode3AdvectiveBC = !useMode3InternalBC;
    if
    (
        (args.found("mode3LegacyBC") || args.found("mode3AdvectiveBC") || args.found("mode3InternalFaceBC"))
     && !useMode3BC
    )
    {
        FatalErrorInFunction
            << "-mode3LegacyBC / -mode3AdvectiveBC / -mode3InternalFaceBC are only meaningful together with -mode3BC."
            << nl << exit(FatalError);
    }
    if
    (
        (useMode3InternalBC && (useMode3LegacyBC || useMode3StageBC))
     || (useMode3LegacyBC && useMode3StageBC)
    )
    {
        FatalErrorInFunction
            << "-mode3InternalFaceBC, -mode3AdvectiveBC and -mode3LegacyBC (or -legacy) exclude each other."
            << nl << exit(FatalError);
    }
    // the velocity's outflow rule written into the resimValue entry of U
    const bool m3OutflowMemory = useMode3LegacyBC || useMode3StageBC;

    // lInf is emitted verbatim (the string as typed on the command line) so
    // the written BC entry is byte-exact; validated as a scalar below.
    std::string mode3LInfStr;

    if (useMode3BC && !useMode3AdvectiveBC)
    {
        // stage 52: the internal-face rim has no relaxation length; -lInf is accepted and ignored
        mode3LInfStr = args.found("lInf") ? std::string(args["lInf"]) : std::string("10");
    }
    else if (useMode3BC)
    {
        if (!args.found("lInf"))
        {
            FatalErrorInFunction
                << "-mode3BC requires -lInf <scalar> (no default: the"
                << " resimValue BC class refuses to construct without it)." << nl
                << nl
                << "Physics guidance for lInf (advective relaxation length):" << nl
                << "  - bluff-body wakes: ~1 body diameter" << nl
                << "  - swirling flows: use a LARGE value (>= 10, effectively" << nl
                << "    pure Sommerfeld) — a small lInf drains angular momentum." << nl
                << exit(FatalError);
        }

        const scalar lInfValue = args.get<scalar>("lInf");
        if (lInfValue <= 0)
        {
            FatalErrorInFunction
                << "-lInf must be > 0, got " << lInfValue << nl
                << exit(FatalError);
        }

        mode3LInfStr = args["lInf"];
    }
    else if (args.found("lInf"))
    {
        FatalErrorInFunction
            << "-lInf is only meaningful together with -mode3BC." << nl
            << exit(FatalError);
    }

    // Validate incompatible options: -mode3BC is incompatible with -ghostCells
    // (mode 3 drives the window through rim boundary conditions; ghost mode
    // makes the rim BC irrelevant by overwriting a cell band instead)
    if (useMode3BC && args.found("ghostCells"))
    {
        FatalErrorInFunction
            << "Options -mode3BC and -ghostCells are contradictory." << nl
            << nl
            << "  -mode3BC:    drives the window through rim boundary conditions" << nl
            << "               on oldInternalFaces (resimValue for U," << nl
            << "               resimPressure for p)." << nl
            << nl
            << "  -ghostCells: overwrites a ghost cell band from stored data each" << nl
            << "               timestep; the outer rim BC is intentionally" << nl
            << "               zeroGradient and never active." << nl
            << nl
            << "Choose one replay mode." << nl
            << exit(FatalError);
    }

    // Validate incompatible options: -mode3BC conflicts with -preciseBC and
    // -inletOutletBC (all three rewrite the U rim BC on oldInternalFaces)
    if (useMode3BC && usePreciseBC)
    {
        FatalErrorInFunction
            << "Options -mode3BC and -preciseBC are incompatible:" << nl
            << "both rewrite the U and p BCs on oldInternalFaces." << nl
            << "  -mode3BC:   U -> resimValue (U tables + gradU), p -> resimPressure" << nl
            << "  -preciseBC: U -> resim (HbyA tables), p -> resimPressure" << nl
            << "Choose one approach." << nl
            << exit(FatalError);
    }

    if (useMode3BC && useInletOutletBC)
    {
        FatalErrorInFunction
            << "Options -mode3BC and -inletOutletBC are incompatible:" << nl
            << "both rewrite the U rim BC on oldInternalFaces." << nl
            << "Choose one approach." << nl
            << exit(FatalError);
    }

    // Validate incompatible options: -preciseBC is incompatible with -inletOutletBC
    if (usePreciseBC && useInletOutletBC)
    {
        FatalErrorInFunction
            << "Options -preciseBC and -inletOutletBC are incompatible." << nl
            << nl
            << "  -preciseBC: Uses HbyA (intermediate velocity) as U boundary data" << nl
            << "              and resimPressure for p." << nl
            << "              Gives machine-precision pressure recovery." << nl
            << nl
            << "  -inletOutletBC: Uses resimInletOutlet for U with" << nl
            << "                  flux-based Dirichlet/zeroGradient switching." << nl
            << nl
            << "Choose one approach." << nl
            << exit(FatalError);
    }

    // Validate incompatible options: -inletOutletBC is incompatible with -outletDirection/-outletFraction
    // The inlet-outlet BC approach uses flux-based switching on oldInternalFaces
    // (Dirichlet at inflow, zeroGradient at outflow), so a separate outlet patch is unnecessary
    // and would create conflicting boundary conditions
    if (useInletOutletBC && createOutlet)
    {
        FatalErrorInFunction
            << "Options -inletOutletBC and -outletDirection are incompatible." << nl
            << nl
            << "  -inletOutletBC: Uses resimInletOutlet BC which automatically" << nl
            << "                  applies Dirichlet at inflow faces and zeroGradient at" << nl
            << "                  outflow faces based on the flux direction." << nl
            << nl
            << "  -outletDirection: Creates a separate outlet patch for pressure relief" << nl
            << "                    and applies Dirichlet on all remaining faces." << nl
            << nl
            << "Choose one approach:" << nl
            << "  1. For vortex shedding/unsteady flows: use -inletOutletBC (recommended)" << nl
            << "     This allows natural outflow without a fixed outlet region." << nl
            << nl
            << "  2. For flows with known outlet direction: use -outletDirection" << nl
            << "     This creates a fixed outlet patch for pressure relief." << nl
            << exit(FatalError);
    }

    // User-specified initial fields (if not specified, default to fields in boundaryData)
    wordList userInitialFields;
    bool hasUserInitialFields = false;
    if (args.found("initialFields"))
    {
        IStringStream is(args["initialFields"]);
        is >> userInitialFields;
        hasUserInitialFields = true;
    }

    // Ghost cell option
    bool useGhostCells = args.found("ghostCells");

    // --- Co-rotating native ICs (2026-09-27): frame state, set where the
    // store's 'frame' block is parsed (theta0 subset fix) and consumed by
    // the initial-field extraction and the legacy-BC-rewrite skip below.
    // With a rotating 'frame' block, -initialFields delivers ICs already
    // in the co-rotating frame, using the SAME convention as
    // resimRotorFrame's band transform:
    //     u_rel = R(-(theta_s - theta0))*U_src - Omega x r.
    // (Verified against the transformed ghost store of tsg-corot m2: this
    // convention matches the band at 8.2e-12; the R(-theta_s) convention
    // of the historical buildICs.py oracle deviates by 0.072 RMS there --
    // measured 2026-09-27, theta0 = 0.0587674.)
    bool rotFrameIC = false;
    bool rotFrameStoreRigid = false;   // frame block in the store, window prepared as a rigidly moving one
    scalar rotICtheta0 = 0;
    scalar rotICOmega = 0;              // rad/s (constant-rate reference)
    vector rotICOrigin(Zero);
    vector rotICAxis(0, 0, 1);          // normalised
    autoPtr<Function1<scalar>> rotICOmegaFunc;  // dynamicMeshDict path

    // Mesh refinement/coarsening options
    label refineLevel = args.getOrDefault<label>("refineLevel", 0);
    label coarsenLevel = args.getOrDefault<label>("coarsenLevel", 0);

    // brief 4 (2026-11-18): what a rigidly moving window needs besides dynamicMeshDict -- the solid-body motion
    // entries of the source that move the window (the transformation at the window start, the zone, whether the
    // zone holds every window cell), any other moving entry, and whether the window stands on the start-time points
    DynamicList<septernion> rigidT;
    DynamicList<word> rigidZone;
    DynamicList<bool> rigidFull;
    bool rigidOther = false, rigidStartPoints = false, windowMovesFlag = false;
    // v1.2: the window cells (window numbering before any refinement) of each such entry's zone, for a
    // FIXED window that holds a whole moving zone (a slab between planes in the stationary parts, the rotor inside)
    DynamicList<labelList> rigidZoneWinCells;
    label rigidWinNCells = -1;

    // v1.2 (the default on rotating windows, decision of 2026-10-21): on a window that MOVES the
    // inflow / outflow decision of the velocity's resimValue is taken by the flux relative to the moving faces, at
    // both evaluations of a step (relativeFlux + relativeFluxStateAware; pimpleFoamPrecise registers the flux state).
    // Not with -mode3LegacyBC (resimFoam v1.1 had no such rule).  windowMovesFlag is set when the subset is built.
    auto m3RelativeFluxEntry = [&]() -> std::string
    {
        if (!windowMovesFlag || useMode3LegacyBC) return std::string();
        return std::string
        (
            "        relativeFlux    true;\n"
            "        relativeFluxStateAware true;\n"
        );
    };

    // Validate: cannot use both refine and coarsen
    if (refineLevel > 0 && coarsenLevel > 0)
    {
        FatalErrorInFunction
            << "Cannot use both -refineLevel and -coarsenLevel" << nl
            << "Choose one or the other." << nl
            << exit(FatalError);
    }

    // Validate: levels must be positive
    if (refineLevel < 0)
    {
        FatalErrorInFunction
            << "-refineLevel must be >= 0, got " << refineLevel << nl
            << exit(FatalError);
    }
    if (coarsenLevel < 0)
    {
        FatalErrorInFunction
            << "-coarsenLevel must be >= 0, got " << coarsenLevel << nl
            << exit(FatalError);
    }

    Info<< "resimInit" << nl
        << "    Source case:    " << sourceCase << nl
        << "    Extract dir:    " << extractDir << nl;

    if (createOutlet)
    {
        Info<< "    Outlet direction: " << outletDirection << nl
            << "    Outlet fraction:  " << outletFraction << nl;
    }
    if (correctMassFlux)
    {
        Info<< "    Mass flux correction: enabled" << nl;
    }
    if (useInletOutletBC)
    {
        Info<< "    Inlet-outlet BC mode: enabled" << nl
            << "        U: resimInletOutlet (flux-based Dirichlet/zeroGradient)" << nl
            << "        All scalar fields (p, nut, k, epsilon, omega, etc.): zeroGradient" << nl;
    }
    if (useMode3InternalBC)
    {
        Info<< "    Mode-3 BC mode: enabled (the window faces as the source's internal faces)" << nl
            << "        U: resimInternalFace (convectionOrder second)" << nl
            << "        p, k, omega: resimInternalFace; nut calculated (k-omega stores)" << nl
            << "        (the store's neighbour tables nbr<field> / nbrDistance)" << nl;
    }
    else if (useMode3BC)
    {
        Info<< "    Mode-3 BC mode: enabled ("
            << (
                   useMode3LegacyBC ? "the resimFoam v1.1 entries"
                 : useMode3StageBC ? "the advective entries of the development line"
                 : "variant C"
               )
            << ")" << nl
            << "        U: resimValue (fieldTableName U, useRefGrad gradU, lInf "
            << mode3LInfStr.c_str() << ", outflowMemory " << (m3OutflowMemory ? "true" : "false") << ")" << nl
            << "        p: resimPressure (pressureField p, gradientField gradp,"
            << " fluxMagnitude blending)" << nl
            << "        All other fields: "
            << (useMode3StageBC ? "k / omega resimValue, nut calculated (k-omega stores)" : "as resimFoam v1.1") << nl
            << "        Start values on the faces: "
            << (useMode3LegacyBC ? "the v1.1 placeholders" : "the store's first frame") << nl;
    }
    if (legacyMode)
    {
        Info<< "    -legacy: resimFoam v1.1 behaviour (resimLegacy true in the window's controlDict)" << nl;
    }
    if (useGhostCells)
    {
        Info<< "    Ghost cells: enabled (one extra layer outside extraction boundary)" << nl;
    }
    if (hasUserInitialFields)
    {
        Info<< "    Initial fields: " << userInitialFields << nl;
    }
    if (refineLevel > 0)
    {
        Info<< "    Mesh refinement: " << refineLevel << " level(s)" << nl
            << "        Boundary data interpolation: barycentric (handled by BC at runtime)" << nl;
    }
    if (coarsenLevel > 0)
    {
        Info<< "    Mesh coarsening: " << coarsenLevel << " level(s)" << nl
            << "        Boundary data interpolation: area-weighted (handled by BC at runtime)" << nl;
    }
    Info<< endl;

    // Verify source case exists
    if (!isDir(sourceCase))
    {
        FatalErrorInFunction
            << "Source case directory not found: " << sourceCase << nl
            << exit(FatalError);
    }

    // Copy oldInternalFaces extraction metadata from the source's extraction
    // output directory if not already present in extractDir.
    // The source controlDict has a resimExtract function object
    // whose outputDir tells us where the extraction data was written.
    //
    // In -ghostCells mode only extractionMetadata is needed (the solver uses
    // ghost cell data, not face-interpolated boundaryData).  Empty timestep
    // directories are created so that the time-range scan still works.
    // In non-ghost mode the full directory tree (points + field files) is
    // copied so the resim BC can read face data at runtime.
    {
        fileName oifDir =
            extractDir / "constant" / "boundaryData" / "oldInternalFaces";

        if (!isDir(oifDir) || !isFile(oifDir / "extractionMetadata"))
        {
            // Try to find the extraction output from source controlDict
            fileName srcControlDict =
                sourceCase / "system" / "controlDict";

            if (isFile(srcControlDict))
            {
                IFstream cdIs(srcControlDict);
                dictionary cdDict(cdIs);

                if (cdDict.found("functions"))
                {
                    const dictionary& funcs = cdDict.subDict("functions");

                    // Find the resimExtract function object
                    for (const entry& e : funcs)
                    {
                        if (!e.isDict()) continue;
                        const dictionary& foDict = e.dict();

                        if
                        (
                            foDict.getOrDefault<word>("type", "")
                         == "resimExtract"
                        )
                        {
                            fileName outputDir =
                                foDict.getOrDefault<fileName>(
                                    "outputDir", ""
                                );

                            if (outputDir.size())
                            {
                                // Resolve relative to source case
                                if (!outputDir.isAbsolute())
                                {
                                    outputDir = sourceCase / outputDir;
                                }

                                fileName srcOifDir =
                                    outputDir / "constant"
                                  / "boundaryData" / "oldInternalFaces";

                                if (isDir(srcOifDir))
                                {
                                    mkDir(oifDir);

                                    // Always copy extractionMetadata
                                    cp(
                                        srcOifDir / "extractionMetadata",
                                        oifDir / "extractionMetadata"
                                    );

                                    if (useGhostCells)
                                    {
                                        // Ghost mode: only need
                                        // extractionMetadata + empty
                                        // timestep dirs for time range
                                        Info<< "Copying extraction"
                                            << " metadata from "
                                            << srcOifDir << endl;

                                        label nDirs = 0;
                                        fileNameList dirs = readDir(
                                            srcOifDir,
                                            fileName::DIRECTORY
                                        );
                                        for (const fileName& d : dirs)
                                        {
                                            scalar tVal;
                                            if (readScalar(d, tVal))
                                            {
                                                mkDir(oifDir / d);
                                                ++nDirs;
                                            }
                                        }

                                        Info<< "    Copied extraction"
                                            << "Metadata + created "
                                            << nDirs
                                            << " empty timestep"
                                            << " directories"
                                            << nl << endl;
                                    }
                                    else
                                    {
                                        // Non-ghost mode: copy everything
                                        // (points + field files) for the
                                        // resim BC
                                        Info<< "Copying oldInternalFaces"
                                            << " boundary data from "
                                            << srcOifDir << endl;

                                        // Copy top-level files
                                        // (points, etc.)
                                        fileNameList files = readDir(
                                            srcOifDir, fileName::FILE
                                        );
                                        for (const fileName& f : files)
                                        {
                                            if (f != "extractionMetadata")
                                            {
                                                cp(
                                                    srcOifDir / f,
                                                    oifDir / f
                                                );
                                            }
                                        }

                                        // Copy timestep directories
                                        // with field files
                                        label nCopied = 0;
                                        fileNameList dirs = readDir(
                                            srcOifDir,
                                            fileName::DIRECTORY
                                        );
                                        for (const fileName& d : dirs)
                                        {
                                            fileName srcTDir =
                                                srcOifDir / d;
                                            fileName dstTDir =
                                                oifDir / d;
                                            mkDir(dstTDir);

                                            fileNameList tFiles = readDir(
                                                srcTDir, fileName::FILE
                                            );
                                            for (const fileName& f
                                                 : tFiles)
                                            {
                                                cp(
                                                    srcTDir / f,
                                                    dstTDir / f
                                                );
                                            }
                                            ++nCopied;
                                        }

                                        Info<< "    Copied extraction"
                                            << "Metadata + " << nCopied
                                            << " timestep directories"
                                            << nl << endl;
                                    }
                                }
                                else
                                {
                                    WarningInFunction
                                        << "Extraction output not found"
                                        << " at " << srcOifDir << nl
                                        << "    Run resimExtract"
                                        << " first." << endl;
                                }
                            }
                            break;
                        }
                    }
                }
            }
        }
    }

    // Find and read extraction metadata
    // Look for oldInternalFaces in boundaryData
    fileName boundaryDataDir = extractDir / "constant" / "boundaryData";
    fileNameList patches = readDir(boundaryDataDir, fileName::DIRECTORY);

    fileName metadataPath;
    word oldInternalPatchName;

    // v1.2: the cut surface first -- the groups stored as a cut
    // boundary (cutCoupledFaces, the cut patches) carry a short metadata
    // file of their own, which is not the store's
    if (isFile(boundaryDataDir/"oldInternalFaces"/"extractionMetadata"))
    {
        metadataPath = boundaryDataDir/"oldInternalFaces"/"extractionMetadata";
        oldInternalPatchName = "oldInternalFaces";
    }
    else
    for (const fileName& patchDir : patches)
    {
        fileName testPath = boundaryDataDir / patchDir / "extractionMetadata";
        if (isFile(testPath))
        {
            metadataPath = testPath;
            oldInternalPatchName = patchDir;
            break;
        }
    }

    if (metadataPath.empty())
    {
        FatalErrorInFunction
            << "No extractionMetadata found in " << boundaryDataDir << nl
            << "    Run resimExtract first to create extraction data" << nl
            << exit(FatalError);
    }

    Info<< "Found extraction metadata: " << metadataPath << nl << endl;

    // Read metadata
    IFstream metaIs(metadataPath);
    dictionary metadata(metaIs);

    Info<< "Extraction metadata:" << nl
        << "    openfoamVersion = " << resimMetadataString(metadata, "openfoamVersion") << nl
        << "    solver = " << resimMetadataString(metadata, "solver") << nl
        << "    deltaT = " << metadata.get<scalar>("deltaT") << nl
        << "    adjustTimeStep = " << metadata.get<bool>("adjustTimeStep") << nl
        << "    extractionStartTime = " << metadata.get<scalar>("extractionStartTime") << nl
        << endl;

    // Co-rotating store? Parse the frame header HERE (common to the
    // serial path, where the subset polyMesh comes ready-made from the
    // extractor, and the parallel path, where the subset is rebuilt and
    // the theta0 block below also reads it).  Native co-rotating ICs are
    // gated on this header (single source of truth).
    if (const dictionary* fp = metadata.findDict("frame"))
    {
        // v1.2: with the face rules of mode 3 (-mode3BC, also
        // -legacy -mode3BC and -mode3InternalFaceBC) the window of a
        // rotating store is prepared as a RIGIDLY MOVING window in the
        // absolute frame (dynamicMeshDict of the source, start-time
        // points); the native co-rotating initial fields of the plain
        // resim / ghost paths are not used then.  (Before: the frame block
        // that resimExtract writes for a window inside a single-solver
        // rotor made resimInit -mode3BC stop.)
        rotFrameIC = !useMode3BC;
        rotFrameStoreRigid = useMode3BC;
        rotICtheta0 = fp->get<scalar>("theta0");
        rotICOmega = fp->get<scalar>("omega");
        rotICOrigin = fp->get<vector>("origin");
        rotICAxis = normalised(fp->get<vector>("axis"));
        Info<< "    frame: rotating store (theta0 = " << rotICtheta0
            << ", omega = " << rotICOmega << ")"
            << (rotFrameIC ? " -- native co-rotating ICs" : " -- mode-3 face rules: a rigidly moving window in the absolute frame")
            << endl;
    }

    // Check if boundary data is encrypted
    bool isEncrypted = metadata.getOrDefault<bool>("encrypted", false);
    std::vector<uint8_t> publicKey;
    std::vector<uint8_t> privateKey;

    if (isEncrypted)
    {
#ifdef FOAM_USE_SODIUM
        Info<< nl << "*** Boundary data is ENCRYPTED ***" << nl << endl;

        if (!sodiumCrypto::available())
        {
            FatalErrorInFunction
                << "Encrypted boundary data detected but libsodium failed to initialize" << nl
                << exit(FatalError);
        }

        // Prompt user for private key (no echo)
        std::string privateKeyB64 = sodiumCrypto::readPrivateKeyFromStdin
        (
            "Enter private key (base64): "
        );

        if (privateKeyB64.empty())
        {
            FatalErrorInFunction
                << "No private key provided" << nl
                << exit(FatalError);
        }

        privateKey = sodiumCrypto::fromBase64(privateKeyB64);
        if (privateKey.size() != sodiumCrypto::PRIVATE_KEY_SIZE)
        {
            FatalErrorInFunction
                << "Invalid private key size. Expected "
                << sodiumCrypto::PRIVATE_KEY_SIZE << " bytes, got "
                << privateKey.size() << " bytes" << nl
                << exit(FatalError);
        }

        // Derive public key from private key
        // For X25519 (used by sealed boxes), public = scalarmult_base(private)
        publicKey = sodiumCrypto::derivePublicKey(privateKey);

        Info<< "Public key derived. Decrypting boundary data..." << nl << endl;
#else
        FatalErrorInFunction
            << "Boundary data is encrypted but library was built without libsodium" << nl
            << "Rebuild with FOAM_USE_SODIUM=1 to enable decryption" << nl
            << exit(FatalError);
#endif
    }

    // Read source controlDict
    fileName sourceControlDictPath = sourceCase / "system" / "controlDict";
    IFstream sourceControlDictIs(sourceControlDictPath);
    dictionary sourceControlDict(sourceControlDictIs);

    // Determine source write format (binary or ASCII) for mesh and field output
    const word srcWriteFormatStr =
        sourceControlDict.getOrDefault<word>("writeFormat", "ascii");
    IOstreamOption::streamFormat srcWriteFormat =
        (srcWriteFormatStr == "binary")
        ? IOstreamOption::BINARY
        : IOstreamOption::ASCII;

    Info<< "Source writeFormat: " << srcWriteFormatStr << endl;

    // Find available time directories in boundaryData (for endTime)
    fileName patchBoundaryDir = boundaryDataDir / oldInternalPatchName;
    fileNameList timeDirs = readDir(patchBoundaryDir, fileName::DIRECTORY);

    // Collect all valid time directories with their scalar values
    DynamicList<Tuple2<scalar, word>> timeList;

    for (const fileName& dir : timeDirs)
    {
        scalar t;
        if (readScalar(dir, t))
        {
            timeList.append(Tuple2<scalar, word>(t, dir));
        }
    }

    // Sort by time value
    Foam::sort(timeList, [](const Tuple2<scalar, word>& a, const Tuple2<scalar, word>& b)
    {
        return a.first() < b.first();
    });

    word minTimeName, maxTimeName, startTimeName, endTimeName;
    scalar minTime, startTime;

    if (useGhostCells)
    {
        // Ghost cell mode: no cubic interpolation BC needed.
        // Start one deltaT before first ghost data, end at last ghost data.
        if (timeList.size() < 1)
        {
            FatalErrorInFunction
                << "No time directories found in boundaryData" << nl
                << exit(FatalError);
        }

        scalar deltaT = metadata.get<scalar>("deltaT");
        // Use source controlDict timePrecision (matches ghost data dir names)
        label timePrecision = sourceControlDict.getOrDefault<label>(
            "timePrecision",
            metadata.getOrDefault<label>("timePrecision", 6)
        );

        minTimeName = timeList.first().second();
        minTime = timeList.first().first();
        maxTimeName = timeList.last().second();
        endTimeName = maxTimeName;

        // Start time: one deltaT before first ghost data
        startTime = timeList.first().first() - deltaT;
        std::ostringstream oss;
        oss << std::fixed << std::setprecision(timePrecision) << startTime;
        startTimeName = word(oss.str());

        Info<< "Ghost cell mode: boundary data at "
            << minTimeName << " to " << maxTimeName << nl
            << "    startTime: " << startTimeName
            << " (one deltaT before first ghost data)" << nl
            << "    endTime: " << endTimeName << nl << endl;
    }
    else
    {
        if (timeList.size() < 5)
        {
            FatalErrorInFunction
                << "Need at least 5 time directories in boundaryData, found "
                << timeList.size() << nl
                << "    The resim BC with cubic interpolation requires" << nl
                << "    4 timesteps for interpolation: t_{i-1}, t_i, t_{i+1}, t_{i+2}" << nl
                << "    Plus buffer at start (t_0, t_1) and end (t_{n-1}, t_n)" << nl
                << exit(FatalError);
        }

        // First timestep (minimum) - t_0, used only for cubic interpolation lookback
        minTimeName = timeList.first().second();
        minTime = timeList.first().first();

        // Last timestep (maximum) - for information only
        maxTimeName = timeList.last().second();

        // Third timestep (t_2) - this is the usable startTime
        // Cubic interpolation in interval [t_2, t_3] needs t_1, t_2, t_3, t_4
        // so t_0 and t_1 are buffer for lookback
        startTimeName = timeList[2].second();
        startTime = timeList[2].first();

        // Third-to-last timestep (t_{n-2}) - this is the usable endTime
        // Cubic interpolation in interval [t_{n-3}, t_{n-2}] needs t_{n-4}, t_{n-3}, t_{n-2}, t_{n-1}
        // so t_{n-1} and t_n are buffer for lookahead
        endTimeName = timeList[timeList.size() - 3].second();

        Info<< "Boundary data time range: " << minTimeName << " to " << maxTimeName << nl
            << "    Usable startTime: " << startTimeName << " (cubic needs t_0, t_1 for lookback)" << nl
            << "    Usable endTime: " << endTimeName << " (cubic needs t_{n-1}, t_n for lookahead)" << nl
            << endl;
    }

    // Cold-start guard (2026-09-26): the source rarely has a snapshot at the
    // exact usable start (its writeInterval is much coarser than the store's
    // frame spacing). Formerly the IC extraction below warned
    // "Cannot find field ... Skipping" for EVERY field and the replay
    // started from empty fields. If no source snapshot exists at startTime,
    // advance startTime to the FIRST store frame at which the source case
    // has one ("first snapshot >= usable") so ICs and boundary data stay
    // phase-consistent. Numeric matching, tolerance deltaT/4.
    {
        const scalar frameDt = metadata.get<scalar>("deltaT");

        DynamicList<scalar> srcSnapTimes;
        for (const fileName& dir : readDir(sourceCase, fileName::DIRECTORY))
        {
            scalar t;
            if
            (
                readScalar(dir, t)
             && (
                    isFile(sourceCase/dir/"U")
                 || isFile(sourceCase/dir/"U.gz")
                )
            )
            {
                srcSnapTimes.append(t);
            }
        }

        auto hasSnap = [&](const scalar t) -> bool
        {
            for (const scalar ts : srcSnapTimes)
            {
                if (mag(ts - t) < 0.25*frameDt)
                {
                    return true;
                }
            }
            return false;
        };

        if (useGhostCells && metadata.findDict("frame"))
        {
            // GHOST + rotating frame (2026-09-27): the native co-rotating
            // ICs (built below) are frame-correct, so starting ON a store
            // frame that has a source snapshot is valid: ghost data exists
            // at every frame, and the structural pre-step was only needed
            // while ICs were absent/raw (the reason the plain ghost
            // advance was withdrawn).  Deterministically start on the
            // FIRST frame with a source snapshot -- the validated
            // tsg-corot m2 flow (IC frame 0.0008).
            bool advanced = false;
            if (isDir(extractDir/startTimeName))
            {
                // user-provided fields already sit at the structural
                // pre-step (e.g. analytic null ICs of the rotatingFrameNull
                // tutorial): honour them, do not advance
                Info<< "Ghost + rotating frame: fields present at the"
                    << " pre-step " << startTimeName
                    << " -- keeping them (no advance)." << nl << endl;
                advanced = true;
            }
            else
            forAll(timeList, ti)
            {
                if (hasSnap(timeList[ti].first()))
                {
                    if (mag(timeList[ti].first() - startTime) > 0.25*frameDt)
                    {
                        Info<< "Ghost + rotating frame: starting on the"
                            << " first store frame with a source snapshot: "
                            << timeList[ti].second() << nl << endl;
                    }
                    startTime = timeList[ti].first();
                    startTimeName = timeList[ti].second();
                    advanced = true;
                    break;
                }
            }
            if (!advanced)
            {
                Info<< "Ghost + rotating frame: the source has no snapshot"
                    << " at any store frame; keeping the structural"
                    << " pre-step startTime " << startTimeName
                    << " (initial fields will be EMPTY -- write source"
                    << " checkpoints at frame times to enable native"
                    << " co-rotating ICs)." << nl << endl;
            }
        }
        else if (!hasSnap(startTime) && useGhostCells)
        {
            // GHOST mode, no rotating frame: startTime = minTime - deltaT
            // is STRUCTURAL (the pre-step before the first ghost frame);
            // advancing it would make the replay start from resimInit's
            // raw ICs (caught by the rotatingFrameNull L3 regression
            // before the frame machinery existed).  Behaviour unchanged
            // for non-frame stores (bit-compatibility guarantee).
            Info<< "Ghost mode: no source snapshot at pre-step startTime "
                << startTimeName
                << " (expected); build ICs at the first ghost frame"
                << " externally if needed." << nl << endl;
        }
        else if (!hasSnap(startTime) && isFile(extractDir/startTimeName/"U"))
        {
            // v1.2: the store itself holds the initial fields at the
            // usable start (a serial extraction with initialFields writes
            // them there).  Keep that start: advancing it made the
            // controlDict start at a later frame while the initial fields
            // stayed at this one (the window started without fields; the
            // TSG mode-3 testcase).  Same rule as the rotating-frame branch
            // above.
            Info<< "No source snapshot at usable startTime " << startTimeName
                << ", but the store holds the initial fields there:"
                << " keeping it." << nl << endl;
        }
        else if (!hasSnap(startTime))
        {
            // Non-ghost: keep the cubic lookahead buffer (last 2 frames).
            const label lastUsable = timeList.size()-3;

            bool advanced = false;
            for (label ti = 0; ti <= lastUsable; ++ti)
            {
                if (timeList[ti].first() < startTime - 0.25*frameDt)
                {
                    continue;
                }
                if (hasSnap(timeList[ti].first()) && legacyMode)
                {
                    // -legacy: v1.1 had no advance (the start stayed at the
                    // usable start and the initial fields were not found)
                    WarningInFunction
                        << "-legacy: no source snapshot at usable startTime "
                        << startTimeName << "; the start stays there, as in"
                        << " v1.1, and the initial fields will be missing."
                        << nl << "    Without -legacy the start moves to the"
                        << " first store frame with a source snapshot: "
                        << timeList[ti].second() << nl << endl;
                    advanced = true;
                    break;
                }
                if (hasSnap(timeList[ti].first()))
                {
                    Info<< "No source snapshot at usable startTime "
                        << startTimeName
                        << "; advancing to first frame with a snapshot: "
                        << timeList[ti].second() << nl << endl;
                    startTime = timeList[ti].first();
                    startTimeName = timeList[ti].second();
                    advanced = true;
                    break;
                }
            }

            if (!advanced)
            {
                WarningInFunction
                    << "Source case has NO snapshot inside the usable window ["
                    << startTimeName << ", "
                    << timeList[lastUsable].second() << "]." << nl
                    << "    Initial fields will be EMPTY (cold start)." << nl
                    << "    Either write source checkpoints inside the window"
                    << " or write the initial fields of the window yourself."
                    << endl;
            }
        }
    }

    // If encrypted, decrypt all boundary data files now
    if (isEncrypted)
    {
#ifdef FOAM_USE_SODIUM
        Info<< nl << "Decrypting boundary data files..." << endl;

        label totalDecrypted = 0;

        // Process each time directory
        for (const auto& timePair : timeList)
        {
            const word& timeName = timePair.second();
            fileName timeDir = patchBoundaryDir / timeName;

            // Get all files in this time directory
            fileNameList files = readDir(timeDir, fileName::FILE);

            for (const fileName& f : files)
            {
                // Check if it's an encrypted file
                if (f.ends_with("." + sodiumCrypto::fileExtension))
                {
                    decryptBoundaryFile
                    (
                        timeDir / f,
                        timeDir,
                        publicKey,
                        privateKey,
                        false  // Not verbose for each file
                    );
                    totalDecrypted++;
                }
            }
        }

        Info<< "    Decrypted " << totalDecrypted << " files across "
            << timeList.size() << " timesteps" << nl << endl;
#endif
    }


    // Create target directories
    mkDir(extractDir / "system");
    mkDir(extractDir / "constant");

    // 1. Create controlDict
    Info<< "Creating system files..." << endl;
    writeControlDict
    (
        extractDir, metadata, sourceControlDict, startTimeName, endTimeName, legacyMode,
        refineLevel > 0 ? word("refined") : (coarsenLevel > 0 ? word("coarsened") : word::null)
    );

    // 2. Copy system files
    copyFile(sourceCase / "system" / "fvSchemes", extractDir / "system" / "fvSchemes");
    copyFile(sourceCase / "system" / "decomposeParDict", extractDir / "system" / "decomposeParDict");

    // Copy and modify fvSolution to add pRefPoint at center of extraction box
    {
        fileName srcFvSolution = sourceCase / "system" / "fvSolution";
        fileName dstFvSolution = extractDir / "system" / "fvSolution";

        if (isFile(srcFvSolution))
        {
            // Read source fvSolution
            IFstream srcIs(srcFvSolution);
            dictionary fvSolutionDict(srcIs);

            // Get pRefPoint from metadata (center of extraction region)
            vector pRefPoint(Zero);
            if (metadata.found("pRefPoint"))
            {
                pRefPoint = metadata.get<vector>("pRefPoint");
            }
            else if (metadata.found("boxMin"))
            {
                pRefPoint = 0.5 * (metadata.get<vector>("boxMin")
                    + metadata.get<vector>("boxMax"));
            }
            else if (metadata.found("cylinderPoint1"))
            {
                pRefPoint = 0.5 * (metadata.get<vector>("cylinderPoint1")
                    + metadata.get<vector>("cylinderPoint2"));
            }

            // Add pRefPoint to PIMPLE subdictionary (most common for incompressible)
            if (fvSolutionDict.found("PIMPLE"))
            {
                dictionary& pimpleDict = fvSolutionDict.subDict("PIMPLE");
                pimpleDict.set("pRefPoint", pRefPoint);
                pimpleDict.set("pRefValue", 0);
            }
            // Also check for SIMPLE
            if (fvSolutionDict.found("SIMPLE"))
            {
                dictionary& simpleDict = fvSolutionDict.subDict("SIMPLE");
                simpleDict.set("pRefPoint", pRefPoint);
                simpleDict.set("pRefValue", 0);
            }

            // Auto-configure subset flags when source uses directSolver
            if (fvSolutionDict.found("PIMPLE"))
            {
                dictionary& pimpleDict = fvSolutionDict.subDict("PIMPLE");

                if (pimpleDict.getOrDefault<bool>("directSolver", false))
                {
                    pimpleDict.set("sourceGhostDirichlet", true);
                    pimpleDict.set("perIterationGhost", true);

                    // MUMPS solves exactly — force nOuterCorrectors to 1
                    label nOuter = pimpleDict.getOrDefault<label>(
                        "nOuterCorrectors", 1
                    );
                    if (nOuter > 1)
                    {
                        WarningInFunction
                            << "directSolver is enabled but source has"
                            << " nOuterCorrectors = " << nOuter << "."
                            << nl
                            << "    MUMPS solves exactly in one pass —"
                            << " additional PIMPLE outer iterations are"
                            << " redundant" << nl
                            << "    and multiply ghost data volume by "
                            << nOuter << "x." << nl
                            << "    Setting nOuterCorrectors = 1 in"
                            << " subset fvSolution." << endl;
                        pimpleDict.set("nOuterCorrectors", 1);
                    }

                    Info<< "    Auto-configured subset PIMPLE flags:" << nl
                        << "        sourceGhostDirichlet = true" << nl
                        << "        perIterationGhost = true" << nl
                        << "        nOuterCorrectors = 1" << endl;
                }

                // Remove source-only flags that don't apply to subset
                pimpleDict.remove("ghostPerIterationDir");
                pimpleDict.remove("krylovGhostExtract");
            }

            // Write modified fvSolution
            OFstream dstOs(dstFvSolution);
            dstOs << "FoamFile" << nl
                  << "{" << nl
                  << "    version     2.0;" << nl
                  << "    format      ascii;" << nl
                  << "    class       dictionary;" << nl
                  << "    object      fvSolution;" << nl
                  << "}" << nl
                  << "// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //" << nl
                  << "// Modified by resimInit - added pRefPoint" << nl
                  << "// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //" << nl
                  << nl;
            fvSolutionDict.write(dstOs, false);

            Info<< "    Copied and modified: fvSolution" << nl
                << "        pRefPoint = " << pRefPoint << endl;
        }
        else
        {
            WarningInFunction
                << "Source file not found: " << srcFvSolution << endl;
        }
    }

    // 3. Copy constant files (mandatory for physical fidelity)
    Info<< nl << "Copying constant files (mandatory for fidelity)..." << endl;
    copyFile(sourceCase / "constant" / "turbulenceProperties", extractDir / "constant" / "turbulenceProperties");
    copyFile(sourceCase / "constant" / "transportProperties", extractDir / "constant" / "transportProperties");
    copyFile(sourceCase / "constant" / "momentumTransport", extractDir / "constant" / "momentumTransport");
    copyFile(sourceCase / "constant" / "thermophysicalProperties", extractDir / "constant" / "thermophysicalProperties");
    copyFile(sourceCase / "constant" / "g", extractDir / "constant" / "g");
    copyFile(sourceCase / "constant" / "RASProperties", extractDir / "constant" / "RASProperties");
    copyFile(sourceCase / "constant" / "LESProperties", extractDir / "constant" / "LESProperties");

    // v1.2: the safeguards of the physical boundary patches the
    // window keeps (resimPatchGuard.H)
    resimPatchGuard::guard patchGuard;
    patchGuard.setLegacy(legacyMode);
    if (args.found("allowPatchTypes"))
    {
        patchGuard.setUserLocal(args.getList<word>("allowPatchTypes"));
    }
    if (args.found("cutPatches"))
    {
        if (!args.found("lInf"))
        {
            FatalErrorInFunction
                << "-cutPatches needs -lInf (the relaxation length of the velocity condition on the cut patches)"
                << exit(FatalError);
        }
        patchGuard.setCutPatches(args.getList<word>("cutPatches"));
    }
    patchGuard.readSource(sourceCase);

    // 4. Read or create subset mesh
    // Check if mesh already exists (serial extraction) or needs to be created (parallel extraction)
    fileName meshDir = extractDir / "constant" / "polyMesh";
    fileName extractionBoxPath = meshDir / "extractionBox";

    bool needToCreateMesh = false;

    if (isFile(extractionBoxPath))
    {
        // Parallel extraction: mesh needs to be created from source case
        Info<< nl << "Found extractionBox - creating subset mesh from source case..." << endl;
        needToCreateMesh = true;
    }
    else if (useGhostCells)
    {
        // Serial extraction with ghost cells: recreate mesh from source
        // to include one extra layer of cells outside extraction boundary
        Info<< nl << "Ghost cells requested - recreating subset mesh from source case..." << endl;
        needToCreateMesh = true;
    }
    else if (rotFrameIC || rotFrameStoreRigid)
    {
        // Co-rotating store, serial, no ghost: rebuild the subset from the
        // source anyway.  The native frame-correct ICs need the source
        // cellMap, and any extractor-written root-time fields are
        // ABSOLUTE-frame (written before the transform), i.e. unusable as
        // co-rotating ICs.  The rebuild is bit-identical to the
        // extractor's subset (theta_sel fix; measured max|dC| = 0 on
        // tsg-corot).
        Info<< nl << "Rotating store - recreating subset mesh from source"
            << " case (native co-rotating ICs need the source cellMap)..."
            << endl;
        needToCreateMesh = true;
    }
    else if (args.found("rebuildMesh"))
    {
        Info<< nl << "-rebuildMesh - recreating subset mesh from source case"
            << " (the face map of the kept patches)..." << endl;
        needToCreateMesh = true;
    }
    else if (!isFile(meshDir / "points") || !isFile(meshDir / "faces"))
    {
        FatalErrorInFunction
            << "No mesh found in " << meshDir << nl
            << "    Expected either a complete mesh (serial extraction) or" << nl
            << "    extractionBox file (parallel extraction)" << nl
            << exit(FatalError);
    }

    if (needToCreateMesh)
    {
        // Read extraction region parameters (box or cylinder)
        extractionRegion region;

        // Determine which dictionary has the region definition
        dictionary extractionBoxDict;
        if (isFile(extractionBoxPath))
        {
            IFstream boxIs(extractionBoxPath);
            extractionBoxDict = dictionary(boxIs);
        }
        const dictionary& regionDict = isFile(extractionBoxPath)
            ? extractionBoxDict : metadata;

        word regionType = regionDict.getOrDefault<word>("regionType", "box");

        if (regionType == "box")
        {
            region.type = extractionRegion::BOX;
            region.p1 = regionDict.get<vector>("boxMin");
            region.p2 = regionDict.get<vector>("boxMax");
        }
        else if (regionType == "cylinder")
        {
            region.type = extractionRegion::CYLINDER;
            region.p1 = regionDict.get<vector>("cylinderPoint1");
            region.p2 = regionDict.get<vector>("cylinderPoint2");
            region.radius = regionDict.get<scalar>("cylinderRadius");
        }
        else if (regionType == "planes")
        {
            // v1.2: the intersection of half-spaces (resimExtract planes)
            region.type = extractionRegion::PLANES;
            region.planePoints = regionDict.get<List<point>>("planePoints");
            region.planeNormals = regionDict.get<List<vector>>("planeNormals");
        }
        else if (regionType == "cellZone")
        {
            // a MATERIAL selection by the zone (ported together with the
            // cellZone grammar of resimExtract): independent of the
            // orientation, so the rotation theta0 matters only for the
            // written coordinates
            region.type = extractionRegion::CELLZONE;
            region.zoneName = regionDict.get<word>("cellZoneName");
            // v1.2: the zone given to the extractor as a list of
            // cells (zoneFile); -zoneFile overrides the path of the store
            regionZoneFile = regionDict.getOrDefault<fileName>("zoneFile", fileName());
            if (args.found("zoneFile"))
            {
                regionZoneFile = args.get<fileName>("zoneFile");
            }
        }
        else
        {
            FatalErrorInFunction
                << "Unknown regionType '" << regionType << "'" << nl
                << "Valid types: box, cylinder, cellZone, planes"
                << exit(FatalError);
        }
        region.init();

        Info<< "    Extraction region: " << region.typeName();
        if (region.type == extractionRegion::BOX)
        {
            Info<< " " << region.p1 << " to " << region.p2;
        }
        else if (region.type == extractionRegion::CYLINDER)
        {
            Info<< " axis " << region.p1 << " to " << region.p2
                << " R=" << region.radius;
        }
        else if (region.type == extractionRegion::CELLZONE)
        {
            Info<< " '" << region.zoneName << "'";
        }
        Info<< endl;

        // Create Time object for source case
        Time sourceTime
        (
            Time::controlDictName,
            sourceCase,
            ".",
            false,  // enableFunctionObjects
            false   // enableLibs
        );

        // --- Fix (tsg-corot trap 7): pin the mesh read to the reference
        // orientation, independent of the source controlDict.
        //
        // Time applies the source's own 'startFrom'.  With
        // 'startFrom latestTime' and moved-mesh checkpoints (rotating
        // sources write points/ at time levels), fvMesh's findInstance
        // searches backwards from the CURRENT time and silently loads the
        // ROTATED points: the rebuilt subset then disagrees with the
        // extractor's rim (measured on TSG: max misalignment 1.15e-2 m).
        //
        // The theta_sel rotation below assumes the theta = 0 reference
        // (unmoved constant/polyMesh), so force the read there.  Sources
        // with the mesh only at constant/ are unaffected (identical to the
        // previously validated 'startTime 0' behaviour); the later
        // sourceTime.setTime(startTime, ...) for initial-FIELD extraction
        // is untouched (fields live at time dirs, the mesh geometry is
        // loaded once, here).
        sourceTime.setTime(scalar(0), 0);

        // Read source mesh
        fvMesh sourceMesh
        (
            IOobject
            (
                fvMesh::defaultRegion,
                sourceTime.constant(),
                sourceTime,
                IOobject::MUST_READ
            )
        );

        Info<< "    Source mesh has " << sourceMesh.nCells() << " cells" << endl;

        // --- stage 55 (Francis-99 GV_VANELESS): the source points of the
        // WINDOW START TIME.  A source that writes its mesh at the time levels
        // may hold, at the start time, more than the rigid rotation of the
        // runner zone: the Francis-99 PL source keeps its guide-vane region
        // at a geometry 2-5 mm away from constant/polyMesh/points (the mode-2
        // vaneless window stood on the base points while the store's data
        // belong to the moved ones -- the stage 52-54 "vaneless mode-2
        // failure").  A store whose extractor selected the window and wrote
        // the subset mesh and cell centres from the mesh AT THE START TIME
        // needs the rebuilt subset on the same points -- the source's
        // start-time points -- and then no theta_sel rotation (the runner's
        // position at the start is in them): -startTimePoints.  Stores of
        // resimExtract (selection at the first frame) keep the points0 +
        // theta_sel path, the default; -noStartTimePoints keeps it always.
        bool startPointsApplied = false;
        if (!args.found("noStartTimePoints"))
        {
            const string extractorSolver =
                metadata.getOrDefault<string>("solver", string());
            sourceTime.setTime(startTime, 0);
            const word ptsInstance = sourceTime.findInstance
            (
                polyMesh::meshSubDir, "points", IOobject::READ_IF_PRESENT
            );
            sourceTime.setTime(scalar(0), 0);
            if (ptsInstance != sourceTime.constant())
            {
                if (args.found("startTimePoints"))
                {
                    pointIOField pts
                    (
                        IOobject
                        (
                            "points", ptsInstance, polyMesh::meshSubDir,
                            sourceMesh, IOobject::MUST_READ,
                            IOobject::NO_WRITE, IOobject::NO_REGISTER
                        )
                    );
                    if (pts.size() != sourceMesh.nPoints())
                    {
                        FatalErrorInFunction
                            << "source points at " << ptsInstance << ": "
                            << pts.size() << " points, the mesh has "
                            << sourceMesh.nPoints() << exit(FatalError);
                    }
                    scalar dmax = 0; label nMoved = 0;
                    const pointField& p0 = sourceMesh.points();
                    forAll(pts, i)
                    {
                        const scalar d = mag(pts[i] - p0[i]);
                        if (d > 1e-12) ++nMoved;
                        dmax = max(dmax, d);
                    }
                    sourceMesh.movePoints(pts);
                    startPointsApplied = true;
                    Info<< "    Source points of the start time ("
                        << ptsInstance << "/polyMesh/points) applied: "
                        << nMoved << " of " << pts.size()
                        << " points differ from constant/polyMesh/points"
                        << " (max " << dmax << " m); the store of '"
                        << extractorSolver << "' was written on them:"
                        << " no theta_sel rotation" << endl;
                }
                else
                {
                    Info<< "    NOTE: the source has points at "
                        << ptsInstance << " (a moving mesh) but the store"
                        << " was written by '" << extractorSolver
                        << "' (selection at the first frame): the points0"
                        << " + theta_sel path is kept (-startTimePoints"
                        << " forces the start-time points)" << endl;
                }
            }
        }

        // --- theta0 fix for co-rotating windows (spec: Francis-99/TODO.md,
        // "Specificatia dictionarelor", point 6) ---------------------------
        //
        // constant/polyMesh of a ROTATING source holds the unmoved points
        // (theta = 0), but the extractor selected its cells and wrote the
        // subset mesh with the mesh already rotated to theta_sel =
        // theta(first stored frame).  Rebuilding the subset here from the
        // unmoved mesh silently produces a band that differs from the
        // extractor's (measured in tutorials/rotatingFrameNull: 800 vs 662
        // ghost cells; dataless band rows gave p ~ 1e246).  So: rotate the
        // source points to theta_sel BEFORE cell selection, reproducing
        // solidBodyMotionSolver's semantics exactly (zoneMotion point
        // selection; rotatingMotion transform; quaternion normalises the
        // axis internally, as in the solver).
        //
        // Sources of truth, in order:
        //   (a) 'frame' block in extractionMetadata (stores written by the
        //       frame-aware resimExtract): theta0 recorded at selection;
        //   (b) source constant/dynamicMeshDict (solidBody rotatingMotion):
        //       theta_sel = integral of omega over [0, t_firstFrame],
        //       evaluated through the SAME Function1 the source solver used.
        // Non-rotating sources (no dynamicMeshDict, different motion
        // function): behaviour unchanged.

        {
            bool rotDetected = false;
            scalar thetaSel = 0;
            vector rotOrigin(Zero);
            vector rotAxis(0, 0, 1);
            word motionZoneName;
            word motionSetName;

            const dictionary* framePtr = metadata.findDict("frame");

            fileName dmdPath = sourceCase / "constant" / "dynamicMeshDict";
            autoPtr<dictionary> dmdPtr;
            if (isFile(dmdPath))
            {
                IFstream dmdIs(dmdPath);
                dmdPtr.reset(new dictionary(dmdIs));
            }

            if (framePtr)
            {
                rotDetected = true;
                rotOrigin = framePtr->get<vector>("origin");
                rotAxis = framePtr->get<vector>("axis");
                thetaSel = framePtr->get<scalar>("theta0");
                framePtr->readIfPresent("cellZone", motionZoneName);
                // (rotIC* state was already set at metadata load: native
                // co-rotating ICs are gated on the frame HEADER only --
                // headerless legacy stores behave bit-identically)

                Info<< "    Rotating source (frame block in metadata): "
                    << "theta0 = " << thetaSel << " rad" << endl;
            }
            else if (dmdPtr)
            {
                // optionalSubDict: returns the dict itself when the sub-dict
                // is absent -> handles both the flat layout
                // (motionSolver solidBody; solidBodyMotionFunction ...) and
                // the solidBodyCoeffs { ... } layout.
                const dictionary& sb =
                    dmdPtr->optionalSubDict("solidBodyCoeffs");

                word sbmf;
                if
                (
                    sb.readIfPresent("solidBodyMotionFunction", sbmf)
                 && sbmf == "rotatingMotion"
                )
                {
                    const dictionary& rmc =
                        sb.optionalSubDict("rotatingMotionCoeffs");

                    rotOrigin = rmc.get<vector>("origin");
                    rotAxis = rmc.get<vector>("axis");

                    // Same integral as solidBodyMotionFunctions::
                    // rotatingMotion: angle = omega->integrate(0, t).
                    autoPtr<Function1<scalar>> omegaFunc
                    (
                        Function1<scalar>::New("omega", rmc, &sourceTime)
                    );

                    if (timeList.empty())
                    {
                        FatalErrorInFunction
                            << "Rotating source detected but no stored"
                            << " boundaryData frames found to define"
                            << " theta_sel" << nl
                            << exit(FatalError);
                    }
                    const scalar tFirstFrame = timeList.first().first();
                    thetaSel = omegaFunc->integrate(0, tFirstFrame);
                    rotICOmega = omegaFunc->value(tFirstFrame);
                    rotICOmegaFunc.reset(omegaFunc.release());

                    // zoneMotion-style restriction (cellZone/cellSet),
                    // either flat or inside solidBodyCoeffs
                    sb.readIfPresent("cellZone", motionZoneName);
                    sb.readIfPresent("cellSet", motionSetName);
                    if (motionZoneName == "none") motionZoneName.clear();
                    if (motionSetName == "none") motionSetName.clear();

                    rotDetected = true;

                    Info<< "    Rotating source (dynamicMeshDict): "
                        << "theta_sel = omega.integrate(0, "
                        << tFirstFrame << ") = " << thetaSel
                        << " rad" << endl;
                }
            }

            if (rotDetected && startPointsApplied)
            {
                Info<< "    theta_sel rotation skipped: the start-time"
                    << " points already hold the runner position of the"
                    << " store's subset mesh" << endl;
            }
            else if (rotDetected)
            {
                const quaternion Rq(rotAxis, thetaSel);
                const septernion TR
                (
                    septernion(-rotOrigin)*Rq*septernion(rotOrigin)
                );

                pointField newPoints(sourceMesh.points());

                if (!motionZoneName.empty() || !motionSetName.empty())
                {
                    // zoneMotion semantics: points of all faces of all
                    // cells in the zone/set
                    bitSet movePts(sourceMesh.nPoints());

                    if (!motionZoneName.empty())
                    {
                        const labelList zoneIDs =
                            sourceMesh.cellZones().indices(motionZoneName);
                        if (zoneIDs.empty())
                        {
                            FatalErrorInFunction
                                << "Motion cellZone '" << motionZoneName
                                << "' not found in source mesh" << nl
                                << exit(FatalError);
                        }
                        for (const label zoneID : zoneIDs)
                        {
                            for
                            (
                                const label celli
                              : sourceMesh.cellZones()[zoneID]
                            )
                            {
                                for
                                (
                                    const label facei
                                  : sourceMesh.cells()[celli]
                                )
                                {
                                    movePts.set(sourceMesh.faces()[facei]);
                                }
                            }
                        }
                    }

                    const labelList movePointIDs(movePts.sortedToc());

                    UIndirectList<point>(newPoints, movePointIDs) =
                        transformPoints
                        (
                            TR,
                            pointField(newPoints, movePointIDs)
                        );

                    Info<< "    Rotated " << movePointIDs.size()
                        << " points (motion zone '" << motionZoneName
                        << "') to theta_sel" << endl;
                }
                else
                {
                    newPoints = transformPoints(TR, newPoints);
                    Info<< "    Rotated all " << newPoints.size()
                        << " source points to theta_sel" << endl;
                }

                sourceMesh.movePoints(newPoints);
            }
        }

        // Find cells where ALL vertices are inside the region
        // This ensures fvMeshSubset produces topologically valid cells
        // (no partial cells at boundaries that cause checkMesh failures)
        const pointField& points = sourceMesh.points();
        const cellList& cells = sourceMesh.cells();
        const faceList& faces = sourceMesh.faces();
        labelList cellsInBox;

        if (region.type == extractionRegion::CELLZONE)
        {
            const label zoneId =
                sourceMesh.cellZones().findZoneID(region.zoneName);
            if (zoneId < 0 && !regionZoneFile.empty())
            {
                // v1.2 (found by the first run of zoneFile): the
                // extractor took the window from a list of cell labels of
                // the undecomposed mesh; the same list here, same order
                fileName zf(regionZoneFile);
                zf.expand();
                if (!zf.isAbsolute())
                {
                    zf = sourceCase/zf;
                }
                std::ifstream zis(zf.c_str());
                if (!zis.good())
                {
                    FatalErrorInFunction
                        << "cellZone '" << region.zoneName << "' is not in"
                        << " the source mesh and the zone file " << zf
                        << " cannot be read (resimInit -zoneFile <file>)"
                        << exit(FatalError);
                }
                DynamicList<label> dl;
                std::string zline;
                while (std::getline(zis, zline))
                {
                    const auto q = zline.find_first_not_of(" \t\r");
                    if (q == std::string::npos || zline[q] == '#') continue;
                    const label celli = label(std::stol(zline.substr(q)));
                    if (celli < 0 || celli >= sourceMesh.nCells())
                    {
                        FatalErrorInFunction
                            << "zone file " << zf << ": cell label " << celli
                            << " outside the source mesh ("
                            << sourceMesh.nCells() << " cells)"
                            << exit(FatalError);
                    }
                    dl.append(celli);
                }
                cellsInBox.transfer(dl);
                Info<< "    cellZone " << region.zoneName << " from the zone file "
                    << zf << " (" << cellsInBox.size() << " cells)" << endl;
            }
            else if (zoneId < 0)
            {
                FatalErrorInFunction
                    << "cellZone '" << region.zoneName
                    << "' not found in source mesh. Available: "
                    << sourceMesh.cellZones().names() << nl
                    << "    (a window extracted with zoneFile: resimInit"
                    << " -zoneFile <file>)"
                    << exit(FatalError);
            }
            else
            {
                cellsInBox = sourceMesh.cellZones()[zoneId];
            }
        }
        else
        {
            forAll(cells, celli)
            {
                const cell& c = cells[celli];
                bool allVerticesInside = true;

                // Check all vertices of all faces of this cell
                for (const label facei : c)
                {
                    const face& f = faces[facei];
                    for (const label pointi : f)
                    {
                        if (!region.contains(points[pointi]))
                        {
                            allVerticesInside = false;
                            break;
                        }
                    }
                    if (!allVerticesInside) break;
                }

                if (allVerticesInside)
                {
                    cellsInBox.append(celli);
                }
            }
        }

        Info<< "    Found " << cellsInBox.size() << " cells inside region" << endl;

        if (cellsInBox.empty())
        {
            FatalErrorInFunction
                << "No cells found inside extraction region" << nl
                << exit(FatalError);
        }

        // Ghost cell identification: add nGhostLayers layers outside box
        labelHashSet cellsInBoxSet(cellsInBox);
        labelHashSet ghostCellSet;

        if (useGhostCells)
        {
            // Determine number of ghost layers
            label nGhostLayers = args.getOrDefault<label>("nGhostLayers", 0);
            if (nGhostLayers == 0)
            {
                // Try to read from extraction metadata
                nGhostLayers = metadata.getOrDefault<label>("nGhostLayers", 1);
            }

            Info<< "    Ghost layers: " << nGhostLayers << endl;

            labelHashSet allCells(cellsInBoxSet);

            for (label layer = 0; layer < nGhostLayers; ++layer)
            {
                labelHashSet layerCells;

                for (label facei = 0; facei < sourceMesh.nInternalFaces(); ++facei)
                {
                    label owner = sourceMesh.faceOwner()[facei];
                    label neighbour = sourceMesh.faceNeighbour()[facei];
                    bool ownerIn = allCells.found(owner);
                    bool neighbourIn = allCells.found(neighbour);

                    if (ownerIn && !neighbourIn)
                    {
                        layerCells.insert(neighbour);
                    }
                    else if (neighbourIn && !ownerIn)
                    {
                        layerCells.insert(owner);
                    }
                }

                Info<< "    Ghost layer " << layer + 1 << ": "
                    << layerCells.size() << " cells" << endl;

                ghostCellSet += layerCells;
                allCells += layerCells;
            }

            Info<< "    Ghost cells total: " << ghostCellSet.size()
                << " cells outside extraction boundary" << endl;

            // Add ghost cells to cellsInBox for subset creation
            for (label celli : ghostCellSet.sortedToc())
            {
                cellsInBox.append(celli);
            }
        }

        // Check if extraction region touches wall patches (informational).
        // Walls inside the extraction box (e.g. obstacles) are valid — they
        // are preserved as wall patches in the subset with proper BCs.
        {
            labelHashSet allExtractionCells(cellsInBox);
            const polyBoundaryMesh& srcBm = sourceMesh.boundaryMesh();
            label wallFaceCount = 0;
            wordList wallPatchNames;

            forAll(srcBm, patchi)
            {
                const polyPatch& pp = srcBm[patchi];
                if (pp.type() == "wall" || isA<wallPolyPatch>(pp))
                {
                    bool patchTouched = false;
                    forAll(pp, i)
                    {
                        if (allExtractionCells.found(pp.faceCells()[i]))
                        {
                            ++wallFaceCount;
                            patchTouched = true;
                        }
                    }
                    if (patchTouched)
                    {
                        wallPatchNames.append(pp.name());
                    }
                }
            }

            if (wallFaceCount > 0)
            {
                Info<< "    Extraction region includes "
                    << wallFaceCount << " wall boundary faces" << nl
                    << "    Wall patches: " << wallPatchNames << nl
                    << "    These will be preserved in the subset mesh."
                    << endl;
            }
        }

        // Create mesh subset (inside cells + ghost cells)
        fvMeshSubset meshSubset(sourceMesh);
        meshSubset.setCellSubset(cellsInBox);

        const fvMesh& subMesh = meshSubset.subMesh();
        const polyMesh& pm = subMesh;

        // v1.2: the kept patches' faces in the source (window patch
        // face -> face of the source patch of the same name), for the
        // non-uniform values of their conditions
        {
            const labelList& subFaceMap = meshSubset.faceMap();
            const polyBoundaryMesh& srcBm = sourceMesh.boundaryMesh();
            forAll(pm.boundaryMesh(), wpi)
            {
                const polyPatch& wp = pm.boundaryMesh()[wpi];
                if (wp.name() == "oldInternalFaces" || wp.empty()) continue;
                const label spi = srcBm.findPatchID(wp.name());
                if (spi < 0) continue;
                labelList m(wp.size());
                bool inPatch = true;
                forAll(wp, i)
                {
                    m[i] = subFaceMap[wp.start() + i] - srcBm[spi].start();
                    if (m[i] < 0 || m[i] >= srcBm[spi].size()) inPatch = false;
                }
                if (inPatch) patchGuard.setFaceMap(wp.name(), m);
            }
        }

        // --- constant/dynamicMeshDict of the window (2026-11-18).  A window MOVES when at least one of its cells
        // (the ghost band included) lies in a cellZone that a motion entry of the source's dynamicMeshDict moves
        // (an entry without cellZone moves the whole mesh).  Only then is the source's dynamicMeshDict copied;
        // a FIXED window gets none, so that it is a static mesh for the replay solvers (a static mesh needs no
        // mesh motion).  A solid-body entry whose transformation does not change over
        // the times probed from the window start (start + 0, 1, 10, ... 1e4 time steps, + 1 s, + 10 s) is a null
        // motion (e.g. linearMotion with zero velocity) and does not move the window.
        // A motion entry is a dictionary with solidBodyMotionFunction,
        // or with a (motion)solver other than solidBody; its zone is its own cellZone, else the nearest enclosing
        // one; under multiSolidBody*Coeffs the zone is the name of the entry.  cellSet entries count as moving.
        {
            const fileName srcDmd = sourceCase/"constant"/"dynamicMeshDict";
            const fileName dstDmd = extractDir/"constant"/"dynamicMeshDict";
            if (isFile(srcDmd))
            {
                IFstream dis(srcDmd);
                const dictionary dmd(dis);
                bitSet inWin(sourceMesh.nCells());
                inWin.set(cellsInBox);
                label nEntries = 0, nMoving = 0;
                // v1.2: the motion entries that act on a cellZone with no cell in the window (their
                // keyword path in the dictionary); they are left out of the window's dynamicMeshDict
                DynamicList<wordList> deadEntries;
                std::function<void(const dictionary&, const wordRe&, const bool, const bool, const wordList&)> scan =
                [&](const dictionary& d, const wordRe& zoneIn, const bool setIn, const bool multiSB, const wordList& path)
                {
                    wordRe zone(zoneIn);
                    bool hasSet = setIn || d.found("cellSet");
                    if (d.found("cellZone")) zone = d.get<wordRe>("cellZone");
                    word sv;
                    if (!d.readIfPresent("motionSolver", sv)) d.readIfPresent("solver", sv);
                    const bool leaf =
                        d.found("solidBodyMotionFunction")
                     || (!sv.empty() && sv != "solidBody" && sv != "multiSolidBodyMotionSolver" && sv != "multiSolidBody");
                    if (leaf)
                    {
                        ++nEntries;
                        label nHit = 0;
                        const bool whole = zone.empty() || zone == "none";
                        if (!whole)
                        {
                            for (const label zi : sourceMesh.cellZones().indices(zone))
                            {
                                for (const label c : sourceMesh.cellZones()[zi]) if (inWin.test(c)) ++nHit;
                            }
                        }
                        bool moving = whole || hasSet || nHit > 0;
                        bool nullMotion = false;
                        if (moving && d.found("solidBodyMotionFunction"))
                        {
                            autoPtr<solidBodyMotionFunction> sbf(solidBodyMotionFunction::New(d, sourceTime));
                            const scalar tKeep = sourceTime.value();
                            const scalar dts = sourceTime.deltaTValue();
                            const scalar probes[8] = {0, dts, 10*dts, 100*dts, 1000*dts, 1e4*dts, 1, 10};
                            septernion ref;
                            nullMotion = true;
                            for (int k = 0; k < 8; ++k)
                            {
                                sourceTime.setTime(startTime + probes[k], 0);
                                const septernion Tk(sbf->transformation());
                                if (k == 0) { ref = Tk; continue; }
                                if
                                (
                                    mag(Tk.t() - ref.t()) > 1e-12 || mag(Tk.r().w() - ref.r().w()) > 1e-13
                                 || mag(Tk.r().v() - ref.r().v()) > 1e-13
                                )
                                {
                                    nullMotion = false;
                                }
                            }
                            if (!nullMotion)
                            {
                                sourceTime.setTime(startTime, 0);
                                rigidT.push_back(sbf->transformation());
                                rigidZone.push_back(whole ? word::null : word(zone));
                                rigidFull.push_back(whole || nHit == cellsInBox.size());
                                {
                                    // the window numbering: fvMeshSubset keeps the cells in ascending source order
                                    labelList sorted(cellsInBox);
                                    Foam::sort(sorted);
                                    Map<label> rank(2*sorted.size());
                                    forAll(sorted, i) rank.insert(sorted[i], i);
                                    DynamicList<label> zc;
                                    if (!whole)
                                    {
                                        for (const label zi : sourceMesh.cellZones().indices(zone))
                                        {
                                            for (const label c : sourceMesh.cellZones()[zi])
                                            {
                                                const auto it = rank.cfind(c);
                                                if (it.good()) zc.append(it.val());
                                            }
                                        }
                                    }
                                    Foam::sort(zc);
                                    rigidZoneWinCells.push_back(labelList(zc));
                                    rigidWinNCells = sorted.size();
                                }
                            }
                            sourceTime.setTime(tKeep, 0);
                            if (nullMotion) moving = false;
                        }
                        if (moving) ++nMoving;
                        if (!whole && !hasSet && nHit == 0 && path.size()) deadEntries.append(path);
                        if (moving && !d.found("solidBodyMotionFunction")) rigidOther = true;
                        Info<< "    dynamicMeshDict motion entry "
                            << (d.found("solidBodyMotionFunction") ? d.get<word>("solidBodyMotionFunction") : sv)
                            << ", cellZone " << (whole ? wordRe("(whole mesh)") : zone) << ": " << nHit << " of the "
                            << cellsInBox.size() << " window cells" << (hasSet ? " (cellSet entry: taken as moving)" : "")
                            << (nullMotion ? " -- a null motion (the transformation does not change in time)" : "")
                            << (moving ? " -> the window moves" : "") << endl;
                        return;
                    }
                    for (const entry& e : d)
                    {
                        if (!e.isDict()) continue;
                        const bool multi = e.keyword().starts_with("multiSolidBody");
                        wordList sub(path);
                        sub.append(word(e.keyword()));
                        scan(e.dict(), multiSB ? wordRe(e.keyword()) : zone, hasSet, multi, sub);
                    }
                };
                const word dynType(dmd.getOrDefault<word>("dynamicFvMesh", "staticFvMesh"));
                if (dynType != "staticFvMesh") scan(dmd, wordRe(), false, false, wordList());
                if (nMoving > 0)
                {
                    // v1.2 (found by the first rotor-channel window of a source with two motion entries,
                    // dynamicMultiMotionSolverFvMesh: guide vanes + runner): an entry whose cellZone has no cell
                    // in the window cannot be kept -- the window mesh does not have that zone and the replay
                    // stopped with "No matching cellZones".  Such entries are left out of the window's
                    // dictionary; without any, and with -legacy, the source's file is copied as before.
                    if (deadEntries.size() && !legacyMode)
                    {
                        dictionary out(dmd);
                        for (const wordList& path : deadEntries)
                        {
                            dictionary* dp = &out;
                            for (label i = 0; dp && i < path.size() - 1; ++i) dp = dp->findDict(path[i]);
                            if (dp && dp->remove(path.last()))
                            {
                                Info<< "    dynamicMeshDict of the window: the motion entry " << path.last()
                                    << " is left out (its cellZone has no cell in the window)" << endl;
                            }
                        }
                        OFstream dos(dstDmd);
                        dos.precision(17);   // the angular velocity must not lose digits
                        dos << "FoamFile" << nl << "{" << nl
                            << "    version     2.0;" << nl << "    format      ascii;" << nl
                            << "    class       dictionary;" << nl << "    object      dynamicMeshDict;" << nl
                            << "}" << nl
                            << "// the source's dynamicMeshDict without the motion entries that do not act on the window"
                            << nl << nl;
                        out.write(dos, false);
                    }
                    else
                    {
                        cp(srcDmd, dstDmd);
                    }
                    windowMovesFlag = true;
                    rigidStartPoints = startPointsApplied;
                    Info<< "    The window moves (" << nMoving << " of " << nEntries << " motion entries of the source's"
                        << " dynamicMeshDict act on its cells): dynamicMeshDict copied to the window case" << endl;
                }
                else
                {
                    Info<< "    The window is fixed (none of the " << nEntries << " motion entries of the source's"
                        << " dynamicMeshDict acts on its cells): no dynamicMeshDict in the window case (a static mesh)"
                        << (isFile(dstDmd) ? "; NOTE: a dynamicMeshDict already in the window case is left as it is" : "")
                        << endl;
                }
            }
        }

        // --- Fix (tsg-corot trap 9): AMI-aware ghost subsetting.
        //
        // fvMeshSubset clones the source's boundary patch TYPES.  A
        // cyclicAMI(/ACMI) patch whose pair does not survive the subset
        // (window interior to one zone: the coupled side stays outside)
        // is an orphan — the first geometry/interpolation access tries to
        // build AMI weights against a missing/empty neighbour and dies.
        // Convert such orphans to plain 'patch' entries BEFORE any
        // geometry access or write, with an Info line per conversion
        // (this reproduces, in memory, the manual cyclicAMI->patch
        // boundary edit that validated the TSG sector).  AMI pairs whose
        // BOTH sides survive with faces are left untouched.  Sources
        // without AMI: no-op.
        {
            polyBoundaryMesh& subBm =
                const_cast<polyBoundaryMesh&>(pm.boundaryMesh());

            // decide first, then replace (neighbour lookups must see the
            // original types/names consistently)
            boolList convertPatch(subBm.size(), false);
            forAll(subBm, patchi)
            {
                const polyPatch& pp = subBm[patchi];
                if (!isA<cyclicAMIPolyPatch>(pp)) continue;

                const auto& cami = refCast<const cyclicAMIPolyPatch>(pp);
                const label nbrId = subBm.findPatchID(cami.neighbPatchName());

                const bool pairAlive =
                    pp.size() > 0
                 && nbrId >= 0
                 && subBm[nbrId].size() > 0
                 && isA<cyclicAMIPolyPatch>(subBm[nbrId]);

                if (!pairAlive)
                {
                    convertPatch[patchi] = true;
                }
            }

            forAll(subBm, patchi)
            {
                if (!convertPatch[patchi]) continue;

                const polyPatch& pp = subBm[patchi];
                Info<< "    AMI-aware subsetting: converting orphaned "
                    << pp.type() << " patch '" << pp.name() << "' ("
                    << pp.size() << " faces) to plain patch" << endl;

                subBm.set
                (
                    patchi,
                    new polyPatch
                    (
                        pp.name(),
                        pp.size(),
                        pp.start(),
                        patchi,
                        subBm,
                        polyPatch::typeName
                    )
                );
            }
        }

        Info<< "    Created subset mesh with " << subMesh.nCells() << " cells" << endl;

        // Create ghostCells cellZone in subset mesh
        if (useGhostCells && ghostCellSet.size() > 0)
        {
            const labelList& cellMap = meshSubset.cellMap();

            // Build reverse map: original cell -> subset cell
            Map<label> origToSubset;
            forAll(cellMap, subI)
            {
                origToSubset.insert(cellMap[subI], subI);
            }

            // Ghost cells in subset numbering
            DynamicList<label> ghostCellsSubset;
            for (label origI : ghostCellSet.sortedToc())
            {
                auto iter = origToSubset.find(origI);
                if (iter.good())
                {
                    ghostCellsSubset.append(iter.val());
                }
            }

            // Add cellZone to subset mesh
            cellZoneMesh& czm =
                const_cast<cellZoneMesh&>(subMesh.cellZones());
            czm.clearAddressing();
            czm.append
            (
                new cellZone
                (
                    "ghostCells",
                    ghostCellsSubset,
                    czm.size(),
                    czm
                )
            );

            Info<< "    Created ghostCells cellZone with "
                << ghostCellsSubset.size() << " cells" << endl;
        }

        // Reorder internal faces to match source mesh face ordering.
        // This ensures FP accumulation order in fvMatrix assembly is
        // identical between source and subset, critical for bitwise
        // identity with MUMPS direct solver.
        faceList convergentFaces(pm.faces());
        labelList convergentOwner(pm.faceOwner());
        labelList convergentNeighbour(pm.faceNeighbour());

        if (useGhostCells)
        {
            Info<< nl
                << "    Reordering internal faces to match source mesh..."
                << endl;

            const labelList& cellMap = meshSubset.cellMap();
            const label nIntFaces = pm.nInternalFaces();

            // Build source cell-pair -> face-index map
            HashTable<label, edge, Hash<edge>> srcPairToFace
            (
                2 * sourceMesh.nInternalFaces()
            );

            for (label facei = 0; facei < sourceMesh.nInternalFaces(); ++facei)
            {
                srcPairToFace.insert
                (
                    edge
                    (
                        sourceMesh.faceOwner()[facei],
                        sourceMesh.faceNeighbour()[facei]
                    ),
                    facei
                );
            }

            // For each subset internal face, find source face index
            labelList subToSrcFace(nIntFaces);

            for (label facei = 0; facei < nIntFaces; ++facei)
            {
                edge srcEdge
                (
                    cellMap[pm.faceOwner()[facei]],
                    cellMap[pm.faceNeighbour()[facei]]
                );

                const auto iter = srcPairToFace.cfind(srcEdge);

                if (!iter.good())
                {
                    FatalErrorInFunction
                        << "Subset face " << facei
                        << " (source cells " << srcEdge[0]
                        << ", " << srcEdge[1]
                        << ") not found in source mesh"
                        << exit(FatalError);
                }

                subToSrcFace[facei] = iter.val();
            }

            // Sort by source face index
            SortableList<label> sorted(subToSrcFace);
            const labelList& faceOrder = sorted.indices();

            // Apply permutation to internal faces only
            for (label i = 0; i < nIntFaces; ++i)
            {
                label oldFacei = faceOrder[i];
                convergentFaces[i] = pm.faces()[oldFacei];
                convergentOwner[i] = pm.faceOwner()[oldFacei];
                convergentNeighbour[i] = pm.faceNeighbour()[oldFacei];
            }

            // Count faces that moved
            label nMoved = 0;
            for (label i = 0; i < nIntFaces; ++i)
            {
                if (faceOrder[i] != i) ++nMoved;
            }

            Info<< "    Reordered " << nIntFaces << " internal faces"
                << " (" << nMoved << " moved)" << endl;
        }

        // Write the subset mesh to extractDir
        mkDir(meshDir);

        // Helper lambda to write FoamFile header with format
        auto writeHeader = []
        (
            Ostream& os,
            const word& className,
            const word& objectName,
            IOstreamOption::streamFormat fmt = IOstreamOption::ASCII
        )
        {
            const word fmtStr =
                (fmt == IOstreamOption::BINARY) ? "binary" : "ascii";
            os  << "FoamFile" << nl
                << "{" << nl
                << "    version     2.0;" << nl
                << "    format      " << fmtStr << ";" << nl
                << "    class       " << className << ";" << nl
                << "    object      " << objectName << ";" << nl
                << "}" << nl << nl;
        };

        // Points
        {
            OFstream os(meshDir / "points", IOstreamOption(srcWriteFormat));
            writeHeader(os, "vectorField", "points", srcWriteFormat);
            os << pm.points();
        }

        // Faces (reordered to match source face ordering)
        {
            OFstream os(meshDir / "faces", IOstreamOption(srcWriteFormat));
            writeHeader(os, "faceList", "faces", srcWriteFormat);
            os << convergentFaces;
        }

        // Owner (reordered)
        {
            OFstream os(meshDir / "owner", IOstreamOption(srcWriteFormat));
            writeHeader(os, "labelList", "owner", srcWriteFormat);
            os << convergentOwner;
        }

        // Neighbour (reordered)
        {
            OFstream os(meshDir / "neighbour", IOstreamOption(srcWriteFormat));
            writeHeader(os, "labelList", "neighbour", srcWriteFormat);
            os << convergentNeighbour;
        }

        // Boundary - write oldInternalFaces and optionally outlet patch
        // If createOutlet is true, identify outlet faces and split the patch
        // Declare face lists outside the block so they can be used for field extraction
        labelList outletFaceIndices;
        labelList inletFaceIndices;
        {
            const polyBoundaryMesh& bm = pm.boundaryMesh();
            label oldInternalPatchI = -1;

            forAll(bm, patchi)
            {
                if (bm[patchi].name() == "oldInternalFaces")
                {
                    oldInternalPatchI = patchi;
                    break;
                }
            }

            if (oldInternalPatchI < 0)
            {
                FatalErrorInFunction
                    << "oldInternalFaces patch not found in subset mesh" << nl
                    << exit(FatalError);
            }

            const polyPatch& oifPatch = bm[oldInternalPatchI];
            label nTotalBndFaces = oifPatch.size();
            label oifStartFace = oifPatch.start();

            if (createOutlet)
            {
                // Calculate threshold position for outlet
                // Outlet faces are those with face centre in the direction of outletDirection
                // within outletFraction of the box extent

                const vectorField& faceCentres = pm.faceCentres();

                // Find extent of patch faces in outlet direction
                scalar minProj = GREAT;
                scalar maxProj = -GREAT;

                for (label i = 0; i < nTotalBndFaces; ++i)
                {
                    label facei = oifStartFace + i;
                    scalar proj = faceCentres[facei] & outletDirection;
                    minProj = min(minProj, proj);
                    maxProj = max(maxProj, proj);
                }

                // Outlet threshold: faces in top outletFraction of extent
                scalar extent = maxProj - minProj;
                scalar outletThreshold = maxProj - outletFraction * extent;

                Info<< "    Outlet identification:" << nl
                    << "        Direction: " << outletDirection << nl
                    << "        Extent range: " << minProj << " to " << maxProj << nl
                    << "        Outlet threshold: > " << outletThreshold << endl;

                // Classify faces
                for (label i = 0; i < nTotalBndFaces; ++i)
                {
                    label facei = oifStartFace + i;
                    scalar proj = faceCentres[facei] & outletDirection;

                    if (proj >= outletThreshold)
                    {
                        outletFaceIndices.append(i);
                    }
                    else
                    {
                        inletFaceIndices.append(i);
                    }
                }

                Info<< "        oldInternalFaces: " << inletFaceIndices.size() << " faces" << nl
                    << "        outlet: " << outletFaceIndices.size() << " faces" << endl;
            }
            else
            {
                // No outlet - all faces are oldInternalFaces
                for (label i = 0; i < nTotalBndFaces; ++i)
                {
                    inletFaceIndices.append(i);
                }
            }

            // If we have outlet faces, we need to reorder the mesh faces
            // so that oldInternalFaces come first, then outlet faces
            if (outletFaceIndices.size() > 0)
            {
                // Build reordering map: new face index -> old face index
                labelList faceOrder(nTotalBndFaces);
                label newIdx = 0;

                // First: oldInternalFaces (inlet)
                for (label oldIdx : inletFaceIndices)
                {
                    faceOrder[newIdx++] = oldIdx;
                }

                // Then: outlet faces
                for (label oldIdx : outletFaceIndices)
                {
                    faceOrder[newIdx++] = oldIdx;
                }

                // Build inverse map for field reordering
                labelList invFaceOrder(nTotalBndFaces);
                forAll(faceOrder, newi)
                {
                    invFaceOrder[faceOrder[newi]] = newi;
                }

                // Reorder faces - need to rewrite the faces file with reordered OIF faces
                // Start from convergentFaces/Owner (already has internal face reordering)
                faceList allFaces = convergentFaces;
                labelList allOwner = convergentOwner;

                faceList reorderedFaces(allFaces.size());
                labelList reorderedOwner(allOwner.size());

                // Copy internal faces + source boundary patches unchanged
                for (label i = 0; i < oifStartFace; ++i)
                {
                    reorderedFaces[i] = allFaces[i];
                    reorderedOwner[i] = allOwner[i];
                }

                // Copy OIF boundary faces in new order
                for (label newi = 0; newi < nTotalBndFaces; ++newi)
                {
                    label oldi = faceOrder[newi];
                    reorderedFaces[oifStartFace + newi] = allFaces[oifStartFace + oldi];
                    reorderedOwner[oifStartFace + newi] = allOwner[oifStartFace + oldi];
                }

                // Write reordered faces
                {
                    OFstream os(meshDir / "faces", IOstreamOption(srcWriteFormat));
                    writeHeader(os, "faceList", "faces", srcWriteFormat);
                    os << reorderedFaces;
                }

                // Write reordered owner
                {
                    OFstream os(meshDir / "owner", IOstreamOption(srcWriteFormat));
                    writeHeader(os, "labelList", "owner", srcWriteFormat);
                    os << reorderedOwner;
                }

                // Write boundary with source patches + oldInternalFaces + outlet
                {
                    OFstream os(meshDir / "boundary");
                    writeHeader(os, "polyBoundaryMesh", "boundary");

                    // Count non-empty source patches (excluding oldInternalFaces)
                    label nSourcePatches = 0;
                    forAll(bm, patchi)
                    {
                        if (bm[patchi].size() > 0
                            && bm[patchi].name() != "oldInternalFaces")
                        {
                            ++nSourcePatches;
                        }
                    }

                    // Total: source patches + oldInternalFaces + outlet
                    os << nSourcePatches + 2 << nl << "(" << nl;

                    // Write source patches first (unchanged).
                    // Use polymorphic dispatch so cyclic patches emit
                    // neighbourPatch, transform, etc. (same fix as extractor).
                    forAll(bm, patchi)
                    {
                        const polyPatch& subPp = bm[patchi];
                        if (subPp.size() > 0
                            && subPp.name() != "oldInternalFaces")
                        {
                            os << "    " << subPp.name() << nl
                               << "    {" << nl;
                            subPp.write(os);
                            os << "    }" << nl;
                        }
                    }

                    // oldInternalFaces patch (split: inlet portion)
                    os << "    oldInternalFaces" << nl
                       << "    {" << nl
                       << "        type            patch;" << nl
                       << "        nFaces          " << inletFaceIndices.size() << ";" << nl
                       << "        startFace       " << oifStartFace << ";" << nl
                       << "    }" << nl;

                    // outlet patch
                    os << "    outlet" << nl
                       << "    {" << nl
                       << "        type            patch;" << nl
                       << "        nFaces          " << outletFaceIndices.size() << ";" << nl
                       << "        startFace       " << oifStartFace + inletFaceIndices.size() << ";" << nl
                       << "    }" << nl;

                    os << ")" << nl;
                }

                // Store reordering info for field update
                // Write to a file so we can use it later when updating fields
                {
                    OFstream os(meshDir / "outletFaceReorder");
                    writeHeader(os, "labelList", "outletFaceReorder");
                    os << "// Maps new boundary face index to old boundary face index" << nl;
                    os << "// Use this to reorder boundary field values" << nl;
                    os << faceOrder;
                }

                // Update boundaryData to match new patch size (remove outlet faces)
                // The original boundaryData has data for all faces, but now
                // oldInternalFaces only has inletFaceIndices.size() faces
                Info<< nl << "    Updating boundaryData to match split patch..." << endl;

                // Process each time directory in boundaryData
                for (const auto& timePair : timeList)
                {
                    const word& timeName = timePair.second();
                    fileName timeDir = patchBoundaryDir / timeName;

                    // Get all field files in this time directory
                    fileNameList fieldFiles = readDir(timeDir, fileName::FILE);

                    for (const fileName& fieldFile : fieldFiles)
                    {
                        // Skip metadata
                        if (fieldFile == "extractionMetadata")
                        {
                            continue;
                        }

                        fileName fieldPath = timeDir / fieldFile;

                        // Handle raw OpenFOAM format file
                        // Read the file content to determine field type and read data
                        std::ifstream ifs(fieldPath.c_str());
                        std::string content((std::istreambuf_iterator<char>(ifs)),
                                           std::istreambuf_iterator<char>());
                        ifs.close();

                        // Find the data section after the FoamFile header
                        // Look for the closing brace of FoamFile, then find the size
                        std::size_t headerEnd = content.find('}');
                        if (headerEnd == std::string::npos)
                        {
                            WarningInFunction
                                << "Cannot find FoamFile header end in " << fieldFile << nl
                                << "    Skipping..." << endl;
                            continue;
                        }

                        // Honour the header's format: binary stores write
                        // binary tables (headers themselves are always ASCII)
                        const bool isBinary =
                            content.substr(0, headerEnd).find("binary")
                         != std::string::npos;

                        // Element kind: 0=scalar, 1=vector, 2=tensor
                        // (gradU tables are tensors; gradp tables are vectors)
                        int elemKind = -1;
                        if (content.find("tensorField") != std::string::npos
                         || content.find("Field<tensor>") != std::string::npos)
                        {
                            elemKind = 2;
                        }
                        else if (content.find("vectorField") != std::string::npos
                              || content.find("Field<vector>") != std::string::npos)
                        {
                            elemKind = 1;
                        }
                        else if (content.find("scalarField") != std::string::npos
                              || content.find("Field<scalar>") != std::string::npos)
                        {
                            elemKind = 0;
                        }

                        // Create a string stream from the data portion
                        std::string dataSection = content.substr(headerEnd + 1);

                        if (isBinary && elemKind < 0)
                        {
                            // Generic 'class Field;' binary table: the element
                            // type follows from payloadBytes / count
                            std::size_t p0 =
                                dataSection.find_first_of("0123456789");
                            std::size_t p1 =
                                (p0 == std::string::npos)
                              ? std::string::npos
                              : dataSection.find_first_not_of("0123456789", p0);
                            std::size_t op =
                                (p1 == std::string::npos)
                              ? std::string::npos
                              : dataSection.find('(', p1);
                            std::size_t cp = dataSection.rfind(')');

                            if
                            (
                                p0 != std::string::npos
                             && op != std::string::npos
                             && cp != std::string::npos
                             && cp > op
                            )
                            {
                                long long n = 0;
                                try
                                {
                                    n = std::stoll(
                                        dataSection.substr(p0, p1 - p0)
                                    );
                                }
                                catch (...) { n = 0; }

                                if (n > 0)
                                {
                                    const long long payload =
                                        (long long)(cp - op) - 1;
                                    const long long bpe = payload / n;
                                    elemKind =
                                        (bpe >= 72 ? 2 : (bpe >= 24 ? 1 : 0));
                                }
                            }
                        }
                        else if (!isBinary && elemKind < 0)
                        {
                            // ASCII 'class Field;': "((" after the size
                            // indicates vector (or tensor) data
                            elemKind = 0;
                            std::size_t dataStart = content.find('(', headerEnd);
                            if (dataStart != std::string::npos)
                            {
                                std::size_t pos = dataStart + 1;
                                while (pos < content.size() && std::isspace(content[pos]))
                                {
                                    ++pos;
                                }
                                if (pos < content.size() && content[pos] == '(')
                                {
                                    elemKind = 1;
                                }
                            }
                        }

                        IStringStream fieldIs(dataSection);
                        if (isBinary)
                        {
                            fieldIs.format(IOstreamOption::BINARY);
                        }

                        // Preserve the original class token on write-back
                        word classToken("Field");
                        {
                            const std::string hdr = content.substr(0, headerEnd);
                            std::size_t cpos = hdr.find("class");
                            if (cpos != std::string::npos)
                            {
                                std::size_t vs = hdr.find_first_not_of(
                                    " \t", cpos + 5
                                );
                                std::size_t ve = hdr.find_first_of(
                                    "; \t\n", vs
                                );
                                if (vs != std::string::npos && ve > vs)
                                {
                                    classToken = word(
                                        hdr.substr(vs, ve - vs), false
                                    );
                                }
                            }
                        }

                        auto writeReducedHeader = [&](Ostream& os)
                        {
                            os  << "FoamFile" << nl
                                << "{" << nl
                                << "    version     2.0;" << nl
                                << "    format      "
                                << (isBinary ? "binary" : "ascii") << ";" << nl
                                << "    class       " << classToken << ";" << nl
                                << "    object      " << fieldFile << ";" << nl
                                << "}" << nl << nl;
                        };

                        const IOstreamOption redOpt
                        (
                            isBinary
                          ? IOstreamOption::BINARY
                          : IOstreamOption::ASCII
                        );

                        // Read, reduce and rewrite the field data
                        if (elemKind == 2)
                        {
                            tensorField fullField(fieldIs);

                            if (fullField.size() != nTotalBndFaces)
                            {
                                WarningInFunction
                                    << "Field " << fieldFile << " has " << fullField.size()
                                    << " values but expected " << nTotalBndFaces << nl
                                    << "    Skipping..." << endl;
                                continue;
                            }

                            tensorField reducedField(inletFaceIndices.size());
                            forAll(inletFaceIndices, i)
                            {
                                reducedField[i] = fullField[inletFaceIndices[i]];
                            }

                            OFstream os(fieldPath, redOpt);
                            writeReducedHeader(os);
                            os << reducedField;
                        }
                        else if (elemKind == 1)
                        {
                            vectorField fullField(fieldIs);

                            if (fullField.size() != nTotalBndFaces)
                            {
                                WarningInFunction
                                    << "Field " << fieldFile << " has " << fullField.size()
                                    << " values but expected " << nTotalBndFaces << nl
                                    << "    Skipping..." << endl;
                                continue;
                            }

                            vectorField reducedField(inletFaceIndices.size());

                            // Extract only the faces that remain in oldInternalFaces
                            forAll(inletFaceIndices, i)
                            {
                                reducedField[i] = fullField[inletFaceIndices[i]];
                            }

                            OFstream os(fieldPath, redOpt);
                            writeReducedHeader(os);
                            os << reducedField;
                        }
                        else
                        {
                            scalarField fullField(fieldIs);

                            if (fullField.size() != nTotalBndFaces)
                            {
                                WarningInFunction
                                    << "Field " << fieldFile << " has " << fullField.size()
                                    << " values but expected " << nTotalBndFaces << nl
                                    << "    Skipping..." << endl;
                                continue;
                            }

                            scalarField reducedField(inletFaceIndices.size());

                            // Extract only the faces that remain in oldInternalFaces
                            forAll(inletFaceIndices, i)
                            {
                                reducedField[i] = fullField[inletFaceIndices[i]];
                            }

                            OFstream os(fieldPath, redOpt);
                            writeReducedHeader(os);
                            os << reducedField;
                        }
                    }
                }

                // Update the extractionMetadata to reflect new face count
                {
                    fileName metaPath = patchBoundaryDir / "extractionMetadata";
                    IFstream metaIs(metaPath);
                    dictionary metaDict(metaIs);
                    metaDict.set("nGlobalFaces", inletFaceIndices.size());
                    metaDict.set("originalNGlobalFaces", nTotalBndFaces);
                    metaDict.set("outletFacesRemoved", outletFaceIndices.size());

                    OFstream os(metaPath);
                    os  << "FoamFile" << nl
                        << "{" << nl
                        << "    version     2.0;" << nl
                        << "    format      ascii;" << nl
                        << "    class       dictionary;" << nl
                        << "    object      extractionMetadata;" << nl
                        << "}" << nl << nl;
                    metaDict.write(os, false);
                }

                Info<< "        Updated " << timeList.size() << " timesteps" << nl
                    << "        New oldInternalFaces size: " << inletFaceIndices.size() << endl;
            }
            else
            {
                // No outlet reordering - write all non-empty patches
                OFstream os(meshDir / "boundary");
                writeHeader(os, "polyBoundaryMesh", "boundary");

                label nPatches = 0;
                forAll(bm, patchi)
                {
                    if (bm[patchi].size() > 0) ++nPatches;
                }

                os << nPatches << nl << "(" << nl;
                forAll(bm, patchi)
                {
                    const polyPatch& subPp = bm[patchi];
                    if (subPp.size() == 0) continue;

                    os << "    " << subPp.name() << nl
                       << "    {" << nl;

                    if (subPp.name() == "oldInternalFaces")
                    {
                        // oldInternalFaces is always written as plain patch
                        // regardless of what fvMeshSubset assigned.
                        os.writeEntry("type", word("patch"));
                        os.writeEntry("nFaces", subPp.size());
                        os.writeEntry("startFace", subPp.start());
                    }
                    else
                    {
                        // Polymorphic dispatch: cyclicPolyPatch::write
                        // emits neighbourPatch, transform, etc.
                        subPp.write(os);
                    }

                    os << "    }" << nl;
                }
                os << ")" << nl;
            }
        }

        Info<< "    Written subset mesh to " << meshDir << endl;

        // Write cellZones if ghost cells are used
        if (useGhostCells && ghostCellSet.size() > 0)
        {
            const cellZoneMesh& czm = subMesh.cellZones();

            // Write cellZones file (always ASCII - manual dict format)
            OFstream czOs(meshDir / "cellZones");
            writeHeader(czOs, "regIOobject", "cellZones");

            czOs << czm.size() << nl << "(" << nl;
            forAll(czm, zonei)
            {
                czOs << czm[zonei].name() << nl
                     << "{" << nl
                     << "    type cellZone;" << nl
                     << "    cellLabels List<label>" << nl
                     << "    " << czm[zonei].size() << nl
                     << "    (" << nl;
                for (label celli : czm[zonei])
                {
                    czOs << "        " << celli << nl;
                }
                czOs << "    );" << nl
                     << "}" << nl;
            }
            czOs << ")" << nl;

            Info<< "    Written cellZones to " << meshDir << endl;

            // Write ghostCellMap: maps ghost data index -> subset mesh cell index
            // Ghost data is ordered by sorted original cell index (matches extraction output)
            const labelList& cellMap = meshSubset.cellMap();
            Map<label> origToSubset;
            forAll(cellMap, subI)
            {
                origToSubset.insert(cellMap[subI], subI);
            }

            fileName ghostMapDir =
                extractDir / "constant" / "boundaryData" / "ghostCells";
            mkDir(ghostMapDir);

            OFstream mapOs(ghostMapDir / "ghostCellMap");
            writeHeader(mapOs, "labelList", "ghostCellMap");
            mapOs << "// Maps ghost data index -> subset mesh cell index" << nl;
            mapOs << "// Ghost data is ordered by sorted original cell index" << nl;

            labelList sortedGhostOrig = ghostCellSet.sortedToc();
            labelList mapData(sortedGhostOrig.size());
            forAll(sortedGhostOrig, i)
            {
                auto iter = origToSubset.find(sortedGhostOrig[i]);
                if (iter.good())
                {
                    mapData[i] = iter.val();
                }
                else
                {
                    FatalErrorInFunction
                        << "Ghost cell " << sortedGhostOrig[i]
                        << " not found in subset mesh" << nl
                        << exit(FatalError);
                }
            }
            mapOs << mapData;

            Info<< "    Written ghostCellMap ("
                << mapData.size() << " entries) to "
                << ghostMapDir << endl;

            // Write full sourceCellMap: maps ALL subset cells -> source cells
            {
                OFstream srcMapOs
                (
                    ghostMapDir / "sourceCellMap",
                    IOstreamOption(IOstreamOption::BINARY)
                );
                writeHeader
                (
                    srcMapOs,
                    "labelList",
                    "sourceCellMap",
                    IOstreamOption::BINARY
                );
                srcMapOs << cellMap;

                Info<< "    Written sourceCellMap ("
                    << cellMap.size() << " entries) to "
                    << ghostMapDir << endl;
            }

            // Write source cell centres and volumes at ghost cells (binary)
            // Needed to fix FP rounding in cell centre computation
            // (face accumulation order differs between source and subset meshes)
            {
                const vectorField& srcC = sourceMesh.cellCentres();
                const scalarField& srcV = sourceMesh.cellVolumes();

                vectorField ghostCentres(sortedGhostOrig.size());
                scalarField ghostVolumes(sortedGhostOrig.size());
                forAll(sortedGhostOrig, i)
                {
                    ghostCentres[i] = srcC[sortedGhostOrig[i]];
                    ghostVolumes[i] = srcV[sortedGhostOrig[i]];
                }

                // Write as raw binary (no header, matching ghostCellMap order)
                {
                    std::ofstream ofs
                    (
                        (ghostMapDir / "sourceCellCentres.bin").c_str(),
                        std::ios::binary
                    );
                    ofs.write
                    (
                        reinterpret_cast<const char*>(ghostCentres.cdata()),
                        ghostCentres.size() * sizeof(vector)
                    );
                }
                {
                    std::ofstream ofs
                    (
                        (ghostMapDir / "sourceCellVolumes.bin").c_str(),
                        std::ios::binary
                    );
                    ofs.write
                    (
                        reinterpret_cast<const char*>(ghostVolumes.cdata()),
                        ghostVolumes.size() * sizeof(scalar)
                    );
                }

                Info<< "    Written source cell centres and volumes at "
                    << ghostCentres.size() << " ghost cells" << endl;
            }

        }

        // Copy per-iteration ghost data (pimple_N/ subdirectories) from the
        // source's ghostPerIterationDir.  This is the data the subset solver
        // needs at runtime: 7 fields per PIMPLE iteration per timestep
        // (nut_preUEqn, U_predicted, U, p, HbyA, rAU, nut).
        {
            fileName srcFvSolution = sourceCase / "system" / "fvSolution";
            if (isFile(srcFvSolution))
            {
                IFstream srcIs(srcFvSolution);
                dictionary fvSolDict(srcIs);
                if (fvSolDict.found("PIMPLE"))
                {
                    const dictionary& pDict =
                        fvSolDict.subDict("PIMPLE");
                    fileName ghostPerIterDir =
                        pDict.getOrDefault<fileName>(
                            "ghostPerIterationDir", ""
                        );
                    if (ghostPerIterDir.size() > 0)
                    {
                        // Resolve relative to source case
                        fileName srcGhostDir =
                            sourceCase / ghostPerIterDir;

                        fileName dstGhostDir =
                            extractDir / "constant"
                          / "boundaryData" / "ghostCells";

                        // Skip copy when source already writes
                        // directly into the subset directory
                        // (src == dst would corrupt files)
                        fileName srcReal, dstReal;
                        {
                            char* s = realpath(
                                srcGhostDir.c_str(), nullptr
                            );
                            if (s) { srcReal = s; free(s); }
                            char* d = realpath(
                                dstGhostDir.c_str(), nullptr
                            );
                            if (d) { dstReal = d; free(d); }
                        }

                        if (
                            srcReal.size() > 0
                         && dstReal.size() > 0
                         && srcReal == dstReal
                        )
                        {
                            Info<< nl
                                << "Per-iteration ghost data already"
                                << " in place (source wrote directly"
                                << " to subset dir)" << endl;
                        }
                        else if (isDir(srcGhostDir))
                        {
                            Info<< nl
                                << "Copying per-iteration ghost data"
                                << " from " << srcGhostDir << endl;

                            label nCopied = 0;
                            fileNameList entries =
                                readDir(srcGhostDir, fileName::DIRECTORY);

                            for (const fileName& entry : entries)
                            {
                                // Skip non-timestep directories
                                scalar tVal;
                                if (!readScalar(entry, tVal))
                                    continue;

                                fileName srcTimeDir =
                                    srcGhostDir / entry;
                                fileName dstTimeDir =
                                    dstGhostDir / entry;
                                mkDir(dstTimeDir);

                                // Copy pimple_N/ subdirectories
                                fileNameList subDirs = readDir(
                                    srcTimeDir, fileName::DIRECTORY
                                );
                                for (const fileName& sub : subDirs)
                                {
                                    if (sub.starts_with("pimple_"))
                                    {
                                        fileName srcPDir =
                                            srcTimeDir / sub;
                                        fileName dstPDir =
                                            dstTimeDir / sub;
                                        mkDir(dstPDir);

                                        fileNameList files = readDir(
                                            srcPDir, fileName::FILE
                                        );
                                        for (const fileName& f : files)
                                        {
                                            cp(srcPDir / f,
                                               dstPDir / f);
                                        }
                                    }
                                }
                                ++nCopied;
                            }
                            Info<< "    Copied pimple_N/ ghost data"
                                << " for " << nCopied
                                << " timesteps" << endl;
                        }
                        else
                        {
                            WarningInFunction
                                << "ghostPerIterationDir not found: "
                                << srcGhostDir << nl
                                << "    Per-iteration ghost data will"
                                << " not be available." << nl
                                << "    Run source with directSolver"
                                << " first to generate it." << endl;
                        }
                    }
                }
            }
        }

        // Also extract initial fields from source case at the reconstruction start time (t_1)
        // This is needed because parallel extraction doesn't write initial fields
        // (cell ordering would not match the mesh created here)
        // Note: We use startTime (t_1), not minTime (t_0), because reconstruction
        // starts at t_1 to ensure cubic interpolation has lookback data at t_0

        Info<< nl << "Extracting initial fields from source case at t=" << startTimeName << "..." << endl;

        // Set source time to reconstruction start time (t_1)
        sourceTime.setTime(startTime, 0);

        // --- Co-rotating native ICs: frame transform for this IC time ----
        // (replaces the earlier buildICs.py / transformICs.py scripts;
        // their KDTree material mapping is superseded by cellMap, exact by
        // construction -- the sanity check below keeps the oracle's noisy
        // failure mode.)
        tensor rotICR(tensor::I);
        vectorField rotICEntrain;
        dictionary rotFrameBCs;
        if (rotFrameIC)
        {
            if (createOutlet || useMode3BC || usePreciseBC || useInletOutletBC)
            {
                FatalErrorInFunction
                    << "Native co-rotating ICs support the plain resim and"
                    << " ghost paths only; -createOutlet, -mode3BC,"
                    << " -preciseBC and -inletOutletBC are untested with a"
                    << " rotating frame." << nl
                    << exit(FatalError);
            }

            // theta_s at the IC time, same time origin as resimRotorFrame
            // (theta(t) = integral_0^t omega)
            scalar rotICthetaS = 0;
            vector OmegaVec(Zero);
            if (rotICOmegaFunc)
            {
                rotICthetaS = rotICOmegaFunc->integrate(0, startTime);
                OmegaVec = rotICOmegaFunc->value(startTime)*rotICAxis;
            }
            else
            {
                rotICthetaS = rotICOmega*startTime;
                OmegaVec = rotICOmega*rotICAxis;
            }

            // Rodrigues R(-(theta_s - theta0)) element by element, in the
            // exact operation order of resimRotorFrame::Rback (arithmetic
            // parity with the validated band transform)
            {
                const scalar dth = rotICthetaS - rotICtheta0;
                const scalar c = std::cos(dth);
                const scalar sn = std::sin(dth);
                const scalar K[3][3] =
                {
                    {0.0, -rotICAxis.z(), rotICAxis.y()},
                    {rotICAxis.z(), 0.0, -rotICAxis.x()},
                    {-rotICAxis.y(), rotICAxis.x(), 0.0}
                };
                const scalar axc[3] =
                    {rotICAxis.x(), rotICAxis.y(), rotICAxis.z()};
                for (int i = 0; i < 3; ++i)
                {
                    for (int j = 0; j < 3; ++j)
                    {
                        const scalar eye = (i == j) ? 1.0 : 0.0;
                        rotICR[i*3 + j] =
                            (c*eye - sn*K[i][j])
                          + (1.0 - c)*(axc[i]*axc[j]);
                    }
                }
            }

            // entrainment Omega x (x0 - origin) at subset cell centres,
            // naive componentwise cross (resimRotorFrame::crossF parity)
            const vectorField& subC = pm.cellCentres();
            rotICEntrain.setSize(subC.size());
            forAll(rotICEntrain, i)
            {
                const vector r = subC[i] - rotICOrigin;
                rotICEntrain[i] = vector
                (
                    OmegaVec.y()*r.z() - OmegaVec.z()*r.y(),
                    OmegaVec.z()*r.x() - OmegaVec.x()*r.z(),
                    OmegaVec.x()*r.y() - OmegaVec.y()*r.x()
                );
            }

            // material-mapping sanity (noisy failure, as in the oracle):
            // both meshes sit at theta_sel, mapped centres must coincide
            {
                const labelList& cm = meshSubset.cellMap();
                const vectorField& srcC = sourceMesh.cellCentres();
                scalar maxD = 0;
                forAll(cm, i)
                {
                    maxD = max(maxD, mag(subC[i] - srcC[cm[i]]));
                }
                Info<< "    Co-rotating ICs: material mapping via cellMap ("
                    << cm.size() << " cells), max |dC| = " << maxD << endl;
                if (maxD > 1e-6)
                {
                    FatalErrorInFunction
                        << "Subset/source cell-centre mismatch " << maxD
                        << " exceeds 1e-6: the subset is not at the"
                        << " source's theta_sel orientation." << nl
                        << exit(FatalError);
                }
            }

            // optional per-patch U BC overrides
            fileName bcsFile;
            args.readIfPresent("rotatingFrameBCs", bcsFile);
            if (bcsFile.empty() && isFile(cwd()/"system"/"rotatingFrameBCs"))
            {
                bcsFile = cwd()/"system"/"rotatingFrameBCs";
            }
            if (bcsFile.size())
            {
                IFstream bcIs(bcsFile);
                dictionary d(bcIs);
                rotFrameBCs = d.optionalSubDict("rotatingFrameBCs");
                Info<< "    Co-rotating ICs: U BC overrides from "
                    << bcsFile << " for patches " << rotFrameBCs.toc()
                    << endl;
            }

            Info<< "    Co-rotating ICs: theta_s = " << rotICthetaS
                << ", theta0 = " << rotICtheta0
                << "; velocities get R(-(theta_s-theta0)) - Omega x r"
                << endl;
        }

        // Create initial field time directory
        fileName initFieldDir = extractDir / startTimeName;
        mkDir(initFieldDir);

        // Helper to write FoamFile header for fields
        auto writeFieldHeader = []
        (
            Ostream& os,
            const word& className,
            const word& objectName,
            IOstreamOption::streamFormat fmt = IOstreamOption::ASCII
        )
        {
            const word fmtStr =
                (fmt == IOstreamOption::BINARY) ? "binary" : "ascii";
            os  << "FoamFile" << nl
                << "{" << nl
                << "    version     2.0;" << nl
                << "    format      " << fmtStr << ";" << nl
                << "    class       " << className << ";" << nl
                << "    object      " << objectName << ";" << nl
                << "}" << nl << nl;
        };

        // Get field names for initial condition extraction
        // Use user-specified fields if provided, otherwise fall back to boundaryData fields
        wordList fieldsToExtract;
        wordList boundaryDataFields;

        // First, get the fields that are actually in boundaryData
        fileNameList firstTimeFiles;
        for (const fileName& dir : timeDirs)
        {
            scalar t;
            if (readScalar(dir, t) && mag(t - minTime) < SMALL)
            {
                firstTimeFiles = readDir(patchBoundaryDir / dir, fileName::FILE);
                break;
            }
        }

        for (const fileName& f : firstTimeFiles)
        {
            // v1.2: "phi" is the rim flux table of resimExtract
            // extractRimFlux (the source's face flux, for resimPressure
            // fluxTarget source), not a field of the window: resimInit read
            // the source's phi as a cell field and stopped (not with -legacy:
            // resimFoam v1.1 had no such table)
            if (f == "phi" && !useMode3LegacyBC)
            {
                continue;
            }
            if (f != "points" && f != "extractionMetadata")
            {
                boundaryDataFields.append(word(f));
            }
        }

        // Validate -preciseBC: boundaryData must contain HbyA and gradp
        if (usePreciseBC)
        {
            if (!boundaryDataFields.found("HbyA"))
            {
                FatalErrorInFunction
                    << "-preciseBC requires 'HbyA' in boundaryData, but it was not found." << nl
                    << "    Available boundaryData fields: " << boundaryDataFields << nl
                    << "    Ensure pimpleFoamPrecise was used with fields (HbyA p)." << nl
                    << exit(FatalError);
            }
            if (!boundaryDataFields.found("gradp"))
            {
                FatalErrorInFunction
                    << "-preciseBC requires 'gradp' in boundaryData, but it was not found." << nl
                    << "    Available boundaryData fields: " << boundaryDataFields << nl
                    << "    Ensure extractGradients is enabled with gradientFields (p)." << nl
                    << exit(FatalError);
            }
        }

        // Decide which fields to extract for initial conditions
        if (hasUserInitialFields)
        {
            fieldsToExtract = userInitialFields;
            Info<< "    Using user-specified initial fields: "
                << fieldsToExtract << nl
                << "    BoundaryData fields (for BC): "
                << boundaryDataFields << endl;
        }
        else if (useGhostCells && boundaryDataFields.empty())
        {
            // Ghost mode with no face field files — read initialFields
            // from the source controlDict's function object
            fileName srcCD = sourceCase / "system" / "controlDict";
            if (isFile(srcCD))
            {
                IFstream cdIs(srcCD);
                dictionary cdDict(cdIs);
                if (cdDict.found("functions"))
                {
                    const dictionary& funcs =
                        cdDict.subDict("functions");
                    for (const entry& e : funcs)
                    {
                        if (!e.isDict()) continue;
                        const dictionary& fo = e.dict();
                        if
                        (
                            fo.getOrDefault<word>("type", "")
                         == "resimExtract"
                        )
                        {
                            fieldsToExtract =
                                fo.getOrDefault<wordList>(
                                    "initialFields", wordList()
                                );
                            if (fieldsToExtract.empty())
                            {
                                // Fall back to fields list
                                fieldsToExtract =
                                    fo.getOrDefault<wordList>(
                                        "fields", wordList()
                                    );
                            }
                            break;
                        }
                    }
                }
            }

            if (fieldsToExtract.empty())
            {
                // Last resort: minimal fields for incompressible flow
                fieldsToExtract = wordList({"U", "p", "nut"});
            }

            Info<< "    Using source initialFields: "
                << fieldsToExtract << endl;
        }
        else
        {
            fieldsToExtract = boundaryDataFields;
            Info<< "    Using boundaryData fields for initial conditions: "
                << fieldsToExtract << endl;
        }

        // Read face reordering info if it exists (created when outlet patch is made)
        // Use the face order list we already have (still in scope)
        labelList faceReorder;
        label nOldInternalFaces = 0;
        label nOutletFaces = 0;
        bool hasOutlet = createOutlet && (outletFaceIndices.size() > 0);

        if (hasOutlet)
        {
            // Build faceReorder from inletFaceIndices and outletFaceIndices
            // (still in scope from boundary creation above)
            faceReorder.setSize(inletFaceIndices.size() + outletFaceIndices.size());
            label idx = 0;
            for (label oldIdx : inletFaceIndices)
            {
                faceReorder[idx++] = oldIdx;
            }
            for (label oldIdx : outletFaceIndices)
            {
                faceReorder[idx++] = oldIdx;
            }

            nOldInternalFaces = inletFaceIndices.size();
            nOutletFaces = outletFaceIndices.size();

            Info<< "    Using face reordering for outlet patch" << nl
                << "        oldInternalFaces: " << nOldInternalFaces << nl
                << "        outlet: " << nOutletFaces << endl;
        }

        Info<< "    Fields to extract: " << fieldsToExtract << endl;

        // v1.2: the source state at the window's start time must be
        // there.  resimFoam v1.1 skipped every field it did not find with a
        // warning and left the start directory of the window empty or
        // partial (seen on 2026-11-23: a parallel source whose start time was
        // not reconstructed); the replay then failed later, far from the
        // cause.  Refused now when U or p, a field asked for with
        // -initialFields, or every field is missing; the tables of the
        // store that are not volume fields of the source (gradients,
        // neighbour tables) are skipped in silence as before.
        // -legacy: resimFoam v1.1 (warnings only).
        {
            wordList missingFields;
            label nFound = 0;
            for (const word& fieldName : fieldsToExtract)
            {
                IOobject fIO
                (
                    fieldName,
                    sourceTime.timeName(),
                    sourceMesh,
                    IOobject::MUST_READ,
                    IOobject::NO_WRITE
                );
                if
                (
                    fIO.typeHeaderOk<volScalarField>(false)
                    // (a serial extraction wrote the start fields itself)
                 || isFile(initFieldDir/fieldName)
                )
                {
                    ++nFound;
                }
                else if
                (
                    hasUserInitialFields || fieldName == "U" || fieldName == "p"
                )
                {
                    missingFields.append(fieldName);
                }
            }
            if (missingFields.size() || (!nFound && fieldsToExtract.size()))
            {
                const fileName srcStart(sourceCase/sourceTime.timeName());
                if (legacyMode)
                {
                    WarningInFunction
                        << "The source state at the window's start time is"
                        << " missing or incomplete: " << srcStart << nl
                        << "    missing fields: " << missingFields
                        << " (-legacy: resimFoam v1.1 goes on; the start"
                        << " directory of the window will lack them)" << endl;
                }
                else
                {
                    FatalErrorInFunction
                        << "The source state at the window's start time is"
                        << " missing or incomplete." << nl
                        << "    looked in: " << srcStart
                        << (isDir(srcStart) ? "" : "  (no such directory)") << nl
                        << "    missing fields: " << missingFields << nl
                        << "    fields asked for: " << fieldsToExtract << nl
                        << "The window starts at t = " << startTimeName
                        << " (the first usable frame of the store) and takes"
                        << " its initial fields from the source case at that"
                        << " time." << nl
                        << "Ways out:" << nl
                        << "  - a parallel source: reconstructPar -time "
                        << sourceTime.timeName() << " in the source case;" << nl
                        << "  - a source that did not write that time: write"
                        << " it (a write time of the source at the start of"
                        << " the extraction), then run resimInit again;" << nl
                        << "  - -legacy: the resimFoam v1.1 behaviour"
                        << " (warnings, an incomplete start directory)." << nl
                        << exit(FatalError);
                }
            }
        }

        if (hasOutlet)
        {
            // With outlet patch, use cellMap() to extract real cell values
            // This avoids any interpolation while still providing accurate initial values
            Info<< "    Extracting fields with cellMap (outlet patch mode)..." << endl;

            const labelList& cellMap = meshSubset.cellMap();

            for (const word& fieldName : fieldsToExtract)
            {
                Info<< "    Processing field: " << fieldName << endl;

                bool isVector = (fieldName == "U" || fieldName == "U_0");

                if (isVector)
                {
                    IOobject vfIO
                    (
                        fieldName,
                        sourceTime.timeName(),
                        sourceMesh,
                        IOobject::MUST_READ,
                        IOobject::NO_WRITE
                    );

                    if (!vfIO.typeHeaderOk<volVectorField>(false))
                    {
                        WarningInFunction
                            << "Cannot find vector field: " << fieldName << nl
                            << "    Skipping..." << endl;
                        continue;
                    }

                    volVectorField vf(vfIO, sourceMesh);

                    // Extract internal field using cellMap (direct mapping, no interpolation)
                    vectorField subInternal(cellMap.size());
                    forAll(cellMap, subCelli)
                    {
                        subInternal[subCelli] = vf[cellMap[subCelli]];
                    }

                    const bool rotICisVel =
                        rotFrameIC && (vf.dimensions() == dimVelocity);
                    if (rotFrameIC)
                    {
                        // co-rotating frame: band-convention rotation;
                        // entrainment only for velocity-dimensioned fields
                        // (left-to-right summation, arithmetic parity with
                        // resimRotorFrame::rotL2R)
                        forAll(subInternal, i)
                        {
                            const vector u = subInternal[i];
                            vector ur
                            (
                                (rotICR.xx()*u.x() + rotICR.xy()*u.y())
                              + rotICR.xz()*u.z(),
                                (rotICR.yx()*u.x() + rotICR.yy()*u.y())
                              + rotICR.yz()*u.z(),
                                (rotICR.zx()*u.x() + rotICR.zy()*u.y())
                              + rotICR.zz()*u.z()
                            );
                            if (rotICisVel)
                            {
                                ur -= rotICEntrain[i];
                            }
                            subInternal[i] = ur;
                        }
                        Info<< "        co-rotating transform applied ("
                            << (rotICisVel ? "R + entrainment" : "R only")
                            << ")" << endl;
                    }

                    OFstream os(initFieldDir / fieldName, IOstreamOption(srcWriteFormat));
                    writeFieldHeader(os, "volVectorField", fieldName, srcWriteFormat);

                    os << "dimensions      " << vf.dimensions() << ";" << nl << nl;
                    subInternal.writeEntry("internalField", os);
                    os << nl;

                    // Check if field is in boundaryData (has time-varying BC data)
                    bool fieldInBoundaryData = boundaryDataFields.found(fieldName);

                    os << "boundaryField" << nl << '{' << nl;

                    // Write source boundary patches — copy BC type from source field
                    {
                        const polyBoundaryMesh& subBm = pm.boundaryMesh();
                        const polyBoundaryMesh& srcBm = sourceMesh.boundaryMesh();
                        forAll(subBm, patchi)
                        {
                            const word& pName = subBm[patchi].name();
                            if (pName == "oldInternalFaces"
                                || pName == "outlet"
                                || subBm[patchi].size() == 0)
                            {
                                continue;
                            }
                            os << "    " << pName << nl
                               << "    {" << nl;
                            label srcPatchi = srcBm.findPatchID(pName);
                            Info<< "    BC lookup: patch=" << pName
                                << " srcPatchi=" << srcPatchi;
                            if (srcPatchi >= 0)
                            {
                                // Copy BC from source field
                                const word& srcType =
                                    vf.boundaryField()[srcPatchi].type();
                                Info<< " srcType=" << srcType << endl;
                                os << "        type            "
                                   << srcType << ";" << nl;
                            }
                            else if (subBm[patchi].type() == "wall")
                            {
                                if (fieldName == "U")
                                {
                                    os << "        type            noSlip;" << nl;
                                }
                                else
                                {
                                    os << "        type            zeroGradient;" << nl;
                                }
                            }
                            else
                            {
                                os << "        type            zeroGradient;" << nl;
                            }
                            os << "    }" << nl;
                        }
                    }

                    os << "    oldInternalFaces" << nl
                       << "    {" << nl;

                    if (useMode3BC && fieldName == "U")
                    {
                        // With -mode3BC: U uses resimValue with gradU reference gradient
                        os << "        type            resimValue;" << nl
                           << "        dataDir         \"constant/boundaryData\";" << nl
                           << "        fieldTableName  U;" << nl
                           << "        fixesValue      true;" << nl
                           << "        allowTimeInterpolation  true;" << nl
                           << "        timeInterpolationScheme cubic;" << nl
                           << "        useRefGrad      true;" << nl
                           << "        refGradFieldName gradU;" << nl
                           << "        lInf            " << mode3LInfStr.c_str() << ";" << nl
                           << "        outflowMemory   " << (m3OutflowMemory ? "true" : "false") << ";" << nl
                           << m3RelativeFluxEntry().c_str()
                           << "        value           uniform (0 0 0);" << nl;
                    }
                    else if (usePreciseBC && fieldName == "U")
                    {
                        // With -preciseBC: U reads HbyA data via fieldTableName
                        os << "        type            resim;" << nl
                           << "        dataDir         \"constant/boundaryData\";" << nl
                           << "        fieldTableName  HbyA;" << nl
                           << "        fixesValue      true;" << nl
                           << "        allowTimeInterpolation  true;" << nl
                           << "        timeInterpolationScheme cubic;" << nl
                           << "        value           uniform (0 0 0);" << nl;
                    }
                    else if (fieldInBoundaryData)
                    {
                        // Field is in boundaryData - use resim BC
                        if (useInletOutletBC)
                        {
                            os << "        type            resimInletOutlet;" << nl
                               << "        dataDir         \"constant/boundaryData\";" << nl
                               << "        phi             phi;" << nl
                               << "        allowTimeInterpolation  true;" << nl
                               << "        timeInterpolationScheme cubic;" << nl
                               << "        value           uniform (0 0 0);" << nl;
                        }
                        else
                        {
                            os << "        type            resim;" << nl
                               << "        dataDir         \"constant/boundaryData\";" << nl
                               << "        fixesValue      true;" << nl
                               << resimTimeInterpEntry.c_str()
                               << "        value           uniform (0 0 0);" << nl;
                        }
                    }
                    else
                    {
                        // Field NOT in boundaryData - use zeroGradient (no time-varying data)
                        os << "        type            zeroGradient;" << nl;
                        Info<< "        Note: " << fieldName << " not in boundaryData, using zeroGradient BC" << endl;
                    }

                    os << "    }" << nl;
                    os << "    outlet" << nl
                       << "    {" << nl
                       << "        type            inletOutlet;" << nl
                       << "        inletValue      uniform (0 0 0);" << nl
                       << "        value           uniform (0 0 0);" << nl
                       << "    }" << nl;
                    os << '}' << nl;

                    Info<< "    Extracted: " << fieldName << " (vector, "
                        << subInternal.size() << " cells)" << endl;
                }
                else
                {
                    IOobject sfIO
                    (
                        fieldName,
                        sourceTime.timeName(),
                        sourceMesh,
                        IOobject::MUST_READ,
                        IOobject::NO_WRITE
                    );

                    if (!sfIO.typeHeaderOk<volScalarField>(false))
                    {
                        WarningInFunction
                            << "Cannot find scalar field: " << fieldName << nl
                            << "    Skipping..." << endl;
                        continue;
                    }

                    volScalarField sf(sfIO, sourceMesh);

                    // Extract internal field using cellMap (direct mapping, no interpolation)
                    scalarField subInternal(cellMap.size());
                    forAll(cellMap, subCelli)
                    {
                        subInternal[subCelli] = sf[cellMap[subCelli]];
                    }

                    OFstream os(initFieldDir / fieldName, IOstreamOption(srcWriteFormat));
                    writeFieldHeader(os, "volScalarField", fieldName, srcWriteFormat);

                    os << "dimensions      " << sf.dimensions() << ";" << nl << nl;
                    subInternal.writeEntry("internalField", os);
                    os << nl;

                    // Check if field is in boundaryData (has time-varying BC data)
                    bool fieldInBoundaryData = boundaryDataFields.found(fieldName);

                    os << "boundaryField" << nl << '{' << nl;

                    // Write source boundary patches (wall, inlet, etc.)
                    {
                        const polyBoundaryMesh& subBm = pm.boundaryMesh();
                        forAll(subBm, patchi)
                        {
                            const word& pName = subBm[patchi].name();
                            if (pName == "oldInternalFaces"
                                || pName == "outlet"
                                || subBm[patchi].size() == 0)
                            {
                                continue;
                            }
                            os << "    " << pName << nl
                               << "    {" << nl;
                            if (subBm[patchi].type() == "wall")
                            {
                                // Use zeroGradient for nut at walls (matches LES source).
                                // nutUSpaldingWallFunction gives different face nut
                                // than the source's zeroGradient, breaking MUMPS bitwise identity.
                                {
                                    os << "        type            zeroGradient;" << nl;
                                }
                            }
                            else
                            {
                                os << "        type            zeroGradient;" << nl;
                            }
                            os << "    }" << nl;
                        }
                    }

                    os << "    oldInternalFaces" << nl
                       << "    {" << nl;

                    if (useMode3BC && fieldName == "p")
                    {
                        // With -mode3BC: p uses resimPressure (Robin) with gradp
                        os << "        type            resimPressure;" << nl
                           << "        dataDir         \"constant/boundaryData\";" << nl
                           << "        pressureField   p;" << nl
                           << "        gradientField   gradp;" << nl
                           << "        blendingMode    fluxMagnitude;" << nl
                           << "        dirichletWeight 0.8;" << nl
                           << "        neumannWeight   0.8;" << nl
                           << "        transitionWidth 0.1;" << nl
                           << "        allowTimeInterpolation  true;" << nl
                           << "        timeInterpolationScheme cubic;" << nl
                           << "        value           uniform 0;" << nl;
                    }
                    else if (usePreciseBC && fieldName == "p")
                    {
                        // With -preciseBC: p uses coupledPressure with gradp
                        os << "        type            resimPressure;" << nl
                           << "        dataDir         \"constant/boundaryData\";" << nl
                           << "        blendingMode    fluxMagnitude;" << nl
                           << "        dirichletWeight 0.8;" << nl
                           << "        neumannWeight   0.8;" << nl
                           << "        transitionWidth 0.1;" << nl
                           << "        allowTimeInterpolation  true;" << nl
                           << "        timeInterpolationScheme cubic;" << nl
                           << "        value           uniform 0;" << nl;
                    }
                    else if (fieldInBoundaryData && !useInletOutletBC && !usePreciseBC)
                    {
                        // Field is in boundaryData and not using inletOutletBC - use resim
                        os << "        type            resim;" << nl
                           << "        dataDir         \"constant/boundaryData\";" << nl
                           << "        fixesValue      true;" << nl
                           << resimTimeInterpEntry.c_str()
                           << "        value           uniform 0;" << nl;
                    }
                    else
                    {
                        // Field NOT in boundaryData, or using inletOutletBC/preciseBC - use zeroGradient
                        os << "        type            zeroGradient;" << nl;
                        if (!fieldInBoundaryData)
                        {
                            Info<< "        Note: " << fieldName << " not in boundaryData, using zeroGradient BC" << endl;
                        }
                    }

                    os << "    }" << nl;
                    os << "    outlet" << nl
                       << "    {" << nl
                       << "        type            zeroGradient;" << nl
                       << "    }" << nl;
                    os << '}' << nl;

                    Info<< "    Extracted: " << fieldName << " (scalar, "
                        << subInternal.size() << " cells)" << endl;
                }
            }
        }
        else
        {
            // No outlet - use cellMap() for direct cell value extraction (no interpolation)
            // The subset mesh has only oldInternalFaces patch
            Info<< "    Extracting fields with cellMap (no outlet)..." << endl;

            const labelList& cellMap = meshSubset.cellMap();

            // Defect 10 (the development line e9d28d2, ea53486): the
            // window's walls keep the source's wall treatment (wall functions
            // etc.).  resimFoam v1.1 wrote zeroGradient there for every scalar
            // field (the LES-source heritage): on a k-omega source with thin
            // first cells omega decays and nut explodes at the wall (the
            // vaneless window of a turbine: 43 % -> 8.3 % of U).  -legacy: v1.1.
            // decision of 2026-11-22 (v1.2): every known defect of
            // v1.1 is repaired by default on every window, so the repair is
            // no longer limited to sources with k / omega / epsilon / nuTilda
            // (as the development line): a source without transported
            // turbulence fields (LES) gets its own wall conditions too.
            const bool copySourceWallBCs = !legacyMode;
            if (copySourceWallBCs)
            {
                Info<< "    The window's walls keep the source's boundary condition types"
                    << " (defect-10 fix; -legacy: zeroGradient)" << endl;
            }

            for (const word& fieldName : fieldsToExtract)
            {
                Info<< "    Processing field: " << fieldName << endl;

                bool isVector = (fieldName == "U" || fieldName == "U_0");

                // Check if field is in boundaryData (has time-varying BC data)
                bool fieldInBoundaryData = boundaryDataFields.found(fieldName);

                if (!isVector)
                {
                    IOobject sfIO
                    (
                        fieldName,
                        sourceTime.timeName(),
                        sourceMesh,
                        IOobject::MUST_READ,
                        IOobject::NO_WRITE
                    );

                    if (!sfIO.typeHeaderOk<volScalarField>(false))
                    {
                        WarningInFunction
                            << "Cannot find scalar field: " << fieldName << nl
                            << "    Skipping..." << endl;
                        continue;
                    }

                    volScalarField sf(sfIO, sourceMesh);

                    // Extract internal field using cellMap (direct mapping, no interpolation)
                    scalarField subInternal(cellMap.size());
                    forAll(cellMap, subCelli)
                    {
                        subInternal[subCelli] = sf[cellMap[subCelli]];
                    }

                    OFstream os(initFieldDir / fieldName, IOstreamOption(srcWriteFormat));
                    writeFieldHeader(os, "volScalarField", fieldName, srcWriteFormat);

                    os << "dimensions      " << sf.dimensions() << ";" << nl << nl;
                    subInternal.writeEntry("internalField", os);
                    os << nl;

                    // Write boundary field
                    os << "boundaryField" << nl << '{' << nl;

                    // Write source boundary patches (wall, inlet, etc.)
                    {
                        const polyBoundaryMesh& subBm = pm.boundaryMesh();
                        forAll(subBm, patchi)
                        {
                            const word& pName = subBm[patchi].name();
                            if (pName == "oldInternalFaces"
                                || subBm[patchi].size() == 0)
                            {
                                continue;
                            }
                            os << "    " << pName << nl
                               << "    {" << nl;
                            if
                            (
                                (copySourceWallBCs || rotFrameIC)
                             && subBm[patchi].type() == "wall"
                            )
                            {
                                // Keep the source's wall treatment (wall
                                // functions etc.) for EVERY wall of the
                                // ghost-cell (mode-2) window -- stage 56
                                // (Francis-99 GV_VANELESS): the former
                                // zeroGradient k / omega / nut on the hub and
                                // shroud walls (40-micron first cells, no
                                // omega or nut wall function) let omega decay
                                // and nut explode at the wall, the near-wall
                                // velocity collapsed within 60 steps and the
                                // whole window went wrong by 40 % of U; the
                                // rotating windows were spared only because
                                // mkwinrot-r1.sh restores the source's wall
                                // fields with resimWindowPhi -wallBCs.  (Was:
                                // the co-rotating ICs only, as the buildICs
                                // oracle did.)
                                const label srcPatchi =
                                    sourceMesh.boundaryMesh()
                                   .findPatchID(pName);
                                word srcBCType = "zeroGradient";
                                if (srcPatchi >= 0)
                                {
                                    srcBCType =
                                        sf.boundaryField()[srcPatchi].type();
                                }
                                os  << "        type            "
                                    << srcBCType << ";" << nl;
                                if
                                (
                                    srcBCType != "zeroGradient"
                                 && srcBCType != "empty"
                                 && srcBCType != "symmetry"
                                 && srcBCType != "slip"
                                )
                                {
                                    os  << "        value           "
                                        << "uniform 0;" << nl;
                                }
                            }
                            else if (subBm[patchi].type() == "wall")
                            {
                                // resimFoam v1.1 (-legacy, or a source
                                // without transported turbulence fields)
                                os << "        type            zeroGradient;" << nl;
                            }
                            else
                            {
                                os << "        type            zeroGradient;" << nl;
                            }
                            os << "    }" << nl;
                        }
                    }

                    os << "    oldInternalFaces" << nl
                       << "    {" << nl;

                    if (useGhostCells && rotFrameIC)
                    {
                        // co-rotating ghost window: mirror the validated
                        // oracle ICs (resim, fixesValue) -- the outer edge
                        // of the ghost band reads the transformed store
                        os << "        type            resim;" << nl
                           << "        dataDir         \"constant/boundaryData\";" << nl
                           << "        fixesValue      true;" << nl
                           << resimTimeInterpEntry.c_str()
                           << "        value           uniform 0;" << nl;
                    }
                    else if (useGhostCells)
                    {
                        // Ghost mode: oldInternalFaces is at the outer ghost boundary
                        // Ghost cells are overwritten, so outer BC doesn't matter
                        os << "        type            zeroGradient;" << nl;
                    }
                    else if (useMode3BC && fieldName == "p")
                    {
                        // With -mode3BC: p uses resimPressure (Robin) with gradp
                        os << "        type            resimPressure;" << nl
                           << "        dataDir         \"constant/boundaryData\";" << nl
                           << "        pressureField   p;" << nl
                           << "        gradientField   gradp;" << nl
                           << "        blendingMode    fluxMagnitude;" << nl
                           << "        dirichletWeight 0.8;" << nl
                           << "        neumannWeight   0.8;" << nl
                           << "        transitionWidth 0.1;" << nl
                           << "        allowTimeInterpolation  true;" << nl
                           << "        timeInterpolationScheme cubic;" << nl
                           << "        value           uniform 0;" << nl;
                    }
                    else if (usePreciseBC && fieldName == "p")
                    {
                        // With -preciseBC: p uses coupledPressure with gradp
                        os << "        type            resimPressure;" << nl
                           << "        dataDir         \"constant/boundaryData\";" << nl
                           << "        blendingMode    fluxMagnitude;" << nl
                           << "        dirichletWeight 0.8;" << nl
                           << "        neumannWeight   0.8;" << nl
                           << "        transitionWidth 0.1;" << nl
                           << "        allowTimeInterpolation  true;" << nl
                           << "        timeInterpolationScheme cubic;" << nl
                           << "        value           uniform 0;" << nl;
                    }
                    else if (fieldInBoundaryData && !useInletOutletBC && !usePreciseBC)
                    {
                        // Field is in boundaryData and not using inletOutletBC - use resim
                        os << "        type            resim;" << nl
                           << "        dataDir         \"constant/boundaryData\";" << nl
                           << "        fixesValue      true;" << nl
                           << resimTimeInterpEntry.c_str()
                           << "        value           uniform 0;" << nl;
                    }
                    else
                    {
                        // Field NOT in boundaryData, or using inletOutletBC/preciseBC - use zeroGradient
                        os << "        type            zeroGradient;" << nl;
                    }
                    os << "    }" << nl;
                    os << '}' << nl;

                    if (!fieldInBoundaryData && !useGhostCells)
                    {
                        Info<< "        Note: " << fieldName << " not in boundaryData, using zeroGradient BC" << endl;
                    }

                    Info<< "    Extracted: " << fieldName << " (scalar, "
                        << subInternal.size() << " cells)" << endl;
                }
                else
                {
                    IOobject vfIO
                    (
                        fieldName,
                        sourceTime.timeName(),
                        sourceMesh,
                        IOobject::MUST_READ,
                        IOobject::NO_WRITE
                    );

                    if (!vfIO.typeHeaderOk<volVectorField>(false))
                    {
                        WarningInFunction
                            << "Cannot find vector field: " << fieldName << nl
                            << "    Skipping..." << endl;
                        continue;
                    }

                    volVectorField vf(vfIO, sourceMesh);

                    // Extract internal field using cellMap (direct mapping, no interpolation)
                    vectorField subInternal(cellMap.size());
                    forAll(cellMap, subCelli)
                    {
                        subInternal[subCelli] = vf[cellMap[subCelli]];
                    }

                    const bool rotICisVel =
                        rotFrameIC && (vf.dimensions() == dimVelocity);
                    if (rotFrameIC)
                    {
                        // co-rotating frame: band-convention rotation;
                        // entrainment only for velocity-dimensioned fields
                        // (left-to-right summation, arithmetic parity with
                        // resimRotorFrame::rotL2R)
                        forAll(subInternal, i)
                        {
                            const vector u = subInternal[i];
                            vector ur
                            (
                                (rotICR.xx()*u.x() + rotICR.xy()*u.y())
                              + rotICR.xz()*u.z(),
                                (rotICR.yx()*u.x() + rotICR.yy()*u.y())
                              + rotICR.yz()*u.z(),
                                (rotICR.zx()*u.x() + rotICR.zy()*u.y())
                              + rotICR.zz()*u.z()
                            );
                            if (rotICisVel)
                            {
                                ur -= rotICEntrain[i];
                            }
                            subInternal[i] = ur;
                        }
                        Info<< "        co-rotating transform applied ("
                            << (rotICisVel ? "R + entrainment" : "R only")
                            << ")" << endl;
                    }

                    OFstream os(initFieldDir / fieldName, IOstreamOption(srcWriteFormat));
                    writeFieldHeader(os, "volVectorField", fieldName, srcWriteFormat);

                    os << "dimensions      " << vf.dimensions() << ";" << nl << nl;
                    subInternal.writeEntry("internalField", os);
                    os << nl;

                    // Write boundary field
                    os << "boundaryField" << nl << '{' << nl;

                    // Write source boundary patches (wall, inlet, etc.)
                    {
                        const polyBoundaryMesh& subBm = pm.boundaryMesh();
                        forAll(subBm, patchi)
                        {
                            const word& pName = subBm[patchi].name();
                            if (pName == "oldInternalFaces"
                                || subBm[patchi].size() == 0)
                            {
                                continue;
                            }
                            os << "    " << pName << nl
                               << "    {" << nl;
                            if (rotFrameIC && rotFrameBCs.found(pName))
                            {
                                // user override from rotatingFrameBCs
                                for
                                (
                                    const entry& e
                                  : rotFrameBCs.subDict(pName)
                                )
                                {
                                    if (e.isStream())
                                    {
                                        os  << "        " << e.keyword()
                                            << "    " << e.stream() << ";"
                                            << nl;
                                    }
                                }
                            }
                            else if
                            (
                                rotFrameIC
                             && subBm[patchi].type() == "wall"
                            )
                            {
                                // co-rotating defaults, derived from the
                                // SOURCE BC (as validated by the buildICs
                                // oracle on tsg-corot):
                                //   wall moving with the mesh  -> u_rel = 0
                                //   stationary wall            -> counter-
                                //                                 rotates
                                const label srcPatchi =
                                    sourceMesh.boundaryMesh()
                                   .findPatchID(pName);
                                word srcBCType = "noSlip";
                                if (srcPatchi >= 0)
                                {
                                    srcBCType =
                                        vf.boundaryField()[srcPatchi].type();
                                }
                                if
                                (
                                    srcBCType == "movingWallVelocity"
                                 || srcBCType == "rotatingWallVelocity"
                                )
                                {
                                    os  << "        type            "
                                        << "fixedValue;" << nl
                                        << "        value           "
                                        << "uniform (0 0 0);" << nl;
                                }
                                else if
                                (
                                    srcBCType == "noSlip"
                                 || srcBCType == "fixedValue"
                                )
                                {
                                    const unsigned oldPrec =
                                        os.precision(17);
                                    os  << "        type            "
                                        << "rotatingWallVelocity;" << nl
                                        << "        origin          "
                                        << rotICOrigin << ";" << nl
                                        << "        axis            "
                                        << rotICAxis << ";" << nl
                                        << "        omega           "
                                        << -rotICOmega << ";" << nl;
                                    os.precision(oldPrec);
                                }
                                else if (srcBCType == "slip")
                                {
                                    os  << "        type            slip;"
                                        << nl;
                                }
                                else
                                {
                                    os  << "        type            "
                                        << srcBCType << ";" << nl;
                                }
                            }
                            else if (subBm[patchi].type() == "wall")
                            {
                                // Look up actual source BC type for this patch
                                const label srcPatchi =
                                    sourceMesh.boundaryMesh().findPatchID(pName);
                                word srcBCType = "noSlip"; // default for wall
                                if (srcPatchi >= 0)
                                {
                                    srcBCType =
                                        vf.boundaryField()[srcPatchi].type();
                                }
                                if (srcBCType == "slip")
                                {
                                    os << "        type            slip;" << nl;
                                }
                                else if (srcBCType == "noSlip"
                                      || srcBCType == "fixedValue")
                                {
                                    os << "        type            noSlip;" << nl;
                                }
                                else
                                {
                                    // Fallback: use source BC type directly
                                    os << "        type            "
                                       << srcBCType << ";" << nl;
                                }
                            }
                            else
                            {
                                os << "        type            zeroGradient;" << nl;
                            }
                            os << "    }" << nl;
                        }
                    }

                    os << "    oldInternalFaces" << nl
                       << "    {" << nl;

                    if (useGhostCells && rotFrameIC)
                    {
                        // co-rotating ghost window: mirror the validated
                        // oracle ICs (resim, fixesValue)
                        os << "        type            resim;" << nl
                           << "        dataDir         \"constant/boundaryData\";" << nl
                           << "        fixesValue      true;" << nl
                           << resimTimeInterpEntry.c_str()
                           << "        value           uniform (0 0 0);" << nl;
                    }
                    else if (useGhostCells)
                    {
                        // Ghost mode: oldInternalFaces is at the outer ghost boundary
                        os << "        type            zeroGradient;" << nl;
                    }
                    else if (useMode3BC && fieldName == "U")
                    {
                        // With -mode3BC: U uses resimValue with gradU reference gradient
                        os << "        type            resimValue;" << nl
                           << "        dataDir         \"constant/boundaryData\";" << nl
                           << "        fieldTableName  U;" << nl
                           << "        fixesValue      true;" << nl
                           << "        allowTimeInterpolation  true;" << nl
                           << "        timeInterpolationScheme cubic;" << nl
                           << "        useRefGrad      true;" << nl
                           << "        refGradFieldName gradU;" << nl
                           << "        lInf            " << mode3LInfStr.c_str() << ";" << nl
                           << "        outflowMemory   " << (m3OutflowMemory ? "true" : "false") << ";" << nl
                           << m3RelativeFluxEntry().c_str()
                           << "        value           uniform (0 0 0);" << nl;
                    }
                    else if (usePreciseBC && fieldName == "U")
                    {
                        // With -preciseBC: U reads HbyA data via fieldTableName
                        os << "        type            resim;" << nl
                           << "        dataDir         \"constant/boundaryData\";" << nl
                           << "        fieldTableName  HbyA;" << nl
                           << "        fixesValue      true;" << nl
                           << "        allowTimeInterpolation  true;" << nl
                           << "        timeInterpolationScheme cubic;" << nl
                           << "        value           uniform (0 0 0);" << nl;
                    }
                    else if (fieldInBoundaryData)
                    {
                        // Field is in boundaryData - use resim BC
                        if (useInletOutletBC)
                        {
                            // With -inletOutletBC: U uses resimInletOutlet
                            os << "        type            resimInletOutlet;" << nl
                               << "        dataDir         \"constant/boundaryData\";" << nl
                               << "        phi             phi;" << nl
                               << "        allowTimeInterpolation  true;" << nl
                               << "        timeInterpolationScheme cubic;" << nl
                               << "        value           uniform (0 0 0);" << nl;
                        }
                        else
                        {
                            // Default: all fields use resim
                            os << "        type            resim;" << nl
                               << "        dataDir         \"constant/boundaryData\";" << nl
                               << "        fixesValue      true;" << nl
                               << resimTimeInterpEntry.c_str()
                               << "        value           uniform (0 0 0);" << nl;
                        }
                    }
                    else
                    {
                        // Field NOT in boundaryData - use zeroGradient (no time-varying data)
                        os << "        type            zeroGradient;" << nl;
                        if (!useGhostCells)
                        {
                            Info<< "        Note: " << fieldName << " not in boundaryData, using zeroGradient BC" << endl;
                        }
                    }
                    os << "    }" << nl;
                    os << '}' << nl;

                    Info<< "    Extracted: " << fieldName << " (vector, "
                        << subInternal.size() << " cells)" << endl;
                }
            }
        }

        // Keep extractionBox file for reference (documents extraction parameters)
    }

    // v1.2: the faces of a coupled patch (cyclic) that the window
    // cuts on one side.  fvMeshSubset moved them, without their pair, to the
    // END of the window's cut surface (the patch oldInternalFaces); the store
    // holds their data as the group cutCoupledFaces (resimExtract).  They
    // become a patch of their own, cutCoupledFaces -- consecutive faces, so
    // only the boundary file changes -- and get the conditions of a cut
    // boundary from their own tables (below).  The positions are checked
    // against the store after the mesh is read.
    bool cutCoupledMade = false;
    if (!legacyMode)
    {
        const fileName cdir
        (
            useGhostCells
          ? extractDir/"constant"/"boundaryData"/"cutBand"/"cutCoupledFaces"
          : extractDir/"constant"/"boundaryData"/"cutCoupledFaces"
        );
        const fileName bfile(meshDir/"boundary");
        if (isFile(cdir/"points") && isFile(bfile))
        {
            label nCut = 0;
            {
                IFstream pis(cdir/"points");
                token pt(pis);
                if (pt.isWord() && pt.wordToken() == "FoamFile")
                {
                    const dictionary hdr(pis);
                    if (hdr.getOrDefault<word>("format", "ascii") == "binary")
                    {
                        pis.format(IOstreamOption::BINARY);
                    }
                }
                else
                {
                    pis.putBack(pt);
                }
                const vectorField cp(pis);
                nCut = cp.size();
            }
            IFstream bis(bfile);
            token bt(bis);
            if (bt.isWord() && bt.wordToken() == "FoamFile")
            {
                const dictionary hdr(bis);
            }
            else
            {
                bis.putBack(bt);
            }
            const PtrList<entry> pe(bis);
            label oi = -1;
            bool has = false;
            forAll(pe, k)
            {
                if (pe[k].keyword() == "oldInternalFaces") oi = k;
                if (pe[k].keyword() == "cutCoupledFaces") has = true;
            }
            if (has)
            {
                cutCoupledMade = true;
            }
            else if (nCut > 0 && oi >= 0)
            {
                const label nF = pe[oi].dict().get<label>("nFaces");
                const label sF = pe[oi].dict().get<label>("startFace");
                if (nCut > nF)
                {
                    FatalErrorInFunction
                        << "the store has " << nCut << " faces of coupled patches cut on one side, the window's cut"
                        << " surface only " << nF << " faces: the window mesh is not the store's" << exit(FatalError);
                }
                OFstream os(bfile);
                os  << "FoamFile" << nl << "{" << nl
                    << "    version     2.0;" << nl
                    << "    format      ascii;" << nl
                    << "    class       polyBoundaryMesh;" << nl
                    << "    location    \"constant/polyMesh\";" << nl
                    << "    object      boundary;" << nl
                    << "}" << nl << nl;
                os  << pe.size() + 1 << nl << "(" << nl;
                forAll(pe, k)
                {
                    if (k != oi)
                    {
                        pe[k].write(os);
                        continue;
                    }
                    dictionary d(pe[k].dict());
                    d.set("nFaces", nF - nCut);
                    os  << "oldInternalFaces" << nl;
                    d.write(os);
                    os  << "cutCoupledFaces" << nl << "{" << nl
                        << "    type            patch;" << nl
                        << "    nFaces          " << nCut << ";" << nl
                        << "    startFace       " << sF + nF - nCut << ";" << nl
                        << "}" << nl;
                }
                os  << ")" << nl;
                cutCoupledMade = true;
                Info<< nl << "Coupled patches cut on one side: the last " << nCut << " faces of the window's cut surface"
                    << " are the faces without their pair; they are now the patch cutCoupledFaces (stored data in "
                    << cdir << ")" << endl;
            }
        }
    }
    if (cutCoupledMade)
    {
        if (!args.found("lInf"))
        {
            FatalErrorInFunction
                << "the window cuts a coupled patch on one side: its faces without a pair are replayed from stored"
                << " tables and need -lInf (the relaxation length of the velocity condition)" << exit(FatalError);
        }
        patchGuard.addCut("cutCoupledFaces");
    }

    Info<< nl << "Reading subset mesh..." << endl;

    // Create a minimal Time object for the extract case
    Time runTime
    (
        Time::controlDictName,
        extractDir,
        ".",
        false,  // enableFunctionObjects
        false   // enableLibs
    );

    // Read the mesh
    fvMesh mesh
    (
        IOobject
        (
            fvMesh::defaultRegion,
            runTime.constant(),
            runTime,
            IOobject::MUST_READ
        )
    );

    const polyBoundaryMesh& bMesh = mesh.boundaryMesh();

    // v1.2: the window's patches for the safeguards; a cut surface
    // with more faces than the store has data for (faces of a coupled patch
    // that lost their pair were moved there by the subset)
    patchGuard.setWindow(bMesh);

    // the patches replayed from their own tables (cutCoupledFaces, -cutPatches):
    // the same faces, in the same order, as the store's (a window that does
    // not move: the store's points are where the window is)
    if (!legacyMode && !isFile(extractDir/"constant"/"dynamicMeshDict"))
    {
        forAll(bMesh, cpi)
        {
            const polyPatch& cpp = bMesh[cpi];
            if (!patchGuard.cut(cpp.name()) || cpp.empty()) continue;
            const fileName cpf
            (
                (useGhostCells ? extractDir/"constant"/"boundaryData"/"cutBand" : extractDir/"constant"/"boundaryData")
               /cpp.name()/"points"
            );
            if (!isFile(cpf)) continue;     // (reported where the entries are written)
            IFstream pis(cpf);
            token pt(pis);
            if (pt.isWord() && pt.wordToken() == "FoamFile")
            {
                const dictionary hdr(pis);
                if (hdr.getOrDefault<word>("format", "ascii") == "binary")
                {
                    pis.format(IOstreamOption::BINARY);
                }
            }
            else
            {
                pis.putBack(pt);
            }
            const vectorField sp(pis);
            const vectorField wc(cpp.faceCentres());   // (a copy: the sub-field is returned by value)
            std::ostringstream om;
            if (sp.size() != wc.size())
            {
                om  << "patch " << cpp.name() << " (replayed from stored tables): " << wc.size()
                    << " faces in the window, " << sp.size() << " in the store";
                patchGuard.general(om.str());
                continue;
            }
            scalar dmax = 0, size = 0;
            forAll(wc, i)
            {
                dmax = max(dmax, mag(wc[i] - sp[i]));
                size = max(size, Foam::sqrt(mag(cpp.faceAreas()[i])));
            }
            if (dmax > 1e-6*max(size, SMALL))
            {
                om  << "patch " << cpp.name() << " (replayed from stored tables): the window's faces are not the"
                       " store's faces in the same order (largest distance of the face centres " << dmax << " m)";
                patchGuard.general(om.str());
            }
            else
            {
                Info<< "    " << cpp.name() << ": " << wc.size() << " faces replayed from stored tables; positions"
                    << " equal to the store's (max " << dmax << " m)" << endl;
            }
        }
    }
    if (!useGhostCells && !legacyMode)
    {
        const label oi = bMesh.findPatchID("oldInternalFaces");
        const fileName pf(extractDir/"constant"/"boundaryData"/"oldInternalFaces"/"points");
        if (oi >= 0 && isFile(pf))
        {
            IFstream pis(pf);
            token pt(pis);
            if (pt.isWord() && pt.wordToken() == "FoamFile")
            {
                const dictionary hdr(pis);
                if (hdr.getOrDefault<word>("format", "ascii") == "binary")
                {
                    pis.format(IOstreamOption::BINARY);
                }
            }
            else
            {
                pis.putBack(pt);
            }
            const vectorField storePoints(pis);
            if (storePoints.size() != bMesh[oi].size())
            {
                patchGuard.setOrphanFaces(true);
                std::ostringstream om;
                om  << "the window's cut surface (patch oldInternalFaces) has " << bMesh[oi].size()
                    << " faces, the store has data for " << storePoints.size()
                    << ": some faces of the window's boundary have no rule (a coupled patch cut on one side, or a"
                       " window mesh that is not the store's)";
                patchGuard.general(om.str());
            }
        }
    }

    Info<< "Subset mesh patches:" << endl;
    forAll(bMesh, patchi)
    {
        Info<< "    " << bMesh[patchi].name()
            << " (" << bMesh[patchi].type() << "): "
            << bMesh[patchi].size() << " faces" << endl;
    }

    // Apply mass flux correction if requested
    // Must be done BEFORE outlet faces are removed from boundaryData
    // so that the correction is computed over all original boundary faces
    if (correctMassFlux)
    {
        // Find the oldInternalFaces patch to get face area vectors
        label oifPatchI = bMesh.findPatchID("oldInternalFaces");
        if (oifPatchI >= 0)
        {
            // Get face area vectors for oldInternalFaces patch
            const polyPatch& oifPatch = bMesh[oifPatchI];
            vectorField faceSf(oifPatch.size());

            // Compute Sf from face areas and normals
            const vectorField& faceAreas = mesh.faceAreas();
            label startFace = oifPatch.start();

            forAll(oifPatch, i)
            {
                faceSf[i] = faceAreas[startFace + i];
            }

            // Apply mass flux correction to all timesteps in boundaryData
            correctMassFluxInBoundaryData(patchBoundaryDir, timeList, faceSf);
        }
        else
        {
            WarningInFunction
                << "oldInternalFaces patch not found, skipping mass flux correction" << endl;
        }
    }

    // 5. Find fields in boundaryData (for BC assignment)
    fileNameList firstTimeFiles;
    for (const fileName& dir : timeDirs)
    {
        scalar t;
        if (readScalar(dir, t) && mag(t - minTime) < SMALL)
        {
            firstTimeFiles = readDir(patchBoundaryDir / dir, fileName::FILE);
            break;
        }
    }

    wordList boundaryDataFields;
    for (const fileName& f : firstTimeFiles)
    {
        // v1.2: the rim flux table of extractRimFlux is not a field
        if (f == "phi" && !useMode3LegacyBC)
        {
            continue;
        }
        if (f != "points" && f != "extractionMetadata")
        {
            boundaryDataFields.append(word(f));
        }
    }

    Info<< nl << "BoundaryData fields (for BC): " << boundaryDataFields << endl;

    // Validate -mode3BC at write time: the store must contain gradU and gradp
    // tables or the resimValue/resimPressure rim BCs will fail at runtime.
    // Warn loudly (the case is still written, so the user can regenerate the
    // store with gradients afterwards without re-running resimInit).
    // stage 52: only the advective rim needs the gradient tables
    if (useMode3BC && useMode3AdvectiveBC)
    {
        if (!boundaryDataFields.found("gradU"))
        {
            WarningInFunction
                << nl
                << "*** -mode3BC: 'gradU' table NOT FOUND in boundaryData ***" << nl
                << "    Available boundaryData fields: " << boundaryDataFields << nl
                << "    The resimValue U BC (useRefGrad, refGradFieldName gradU)" << nl
                << "    WILL FAIL AT RUNTIME without it." << nl
                << "    Re-extract with:  extractVectorGradients true;" << nl
                << "                      vectorGradientFields   (U);" << nl << endl;
        }
        if (!boundaryDataFields.found("gradp"))
        {
            WarningInFunction
                << nl
                << "*** -mode3BC: 'gradp' table NOT FOUND in boundaryData ***" << nl
                << "    Available boundaryData fields: " << boundaryDataFields << nl
                << "    The resimPressure p BC (gradientField gradp)" << nl
                << "    WILL FAIL AT RUNTIME without it." << nl
                << "    Re-extract with:  extractGradients true;" << nl
                << "                      gradientFields   (p);" << nl << endl;
        }
    }

    // Validate -preciseBC: boundaryData must contain HbyA and gradp
    if (usePreciseBC)
    {
        if (!boundaryDataFields.found("HbyA"))
        {
            FatalErrorInFunction
                << "-preciseBC requires 'HbyA' in boundaryData, but it was not found." << nl
                << "    Available boundaryData fields: " << boundaryDataFields << nl
                << "    Ensure pimpleFoamPrecise was used with fields (HbyA p)." << nl
                << exit(FatalError);
        }
        if (!boundaryDataFields.found("gradp"))
        {
            FatalErrorInFunction
                << "-preciseBC requires 'gradp' in boundaryData, but it was not found." << nl
                << "    Available boundaryData fields: " << boundaryDataFields << nl
                << "    Ensure extractGradients is enabled with gradientFields (p)." << nl
                << exit(FatalError);
        }
    }

    // 6. Update initial fields with resim BC
    // The resimExtract already wrote subset fields to extractDir
    // We just need to update the boundary conditions on oldInternalFaces
    Info<< nl << "Updating initial fields with resim BC..." << endl;

    // Find the initial time directory in extract case (written by resimExtract)
    fileNameList extractTimeDirs = readDir(extractDir, fileName::DIRECTORY);
    word initialTimeDir;

    // Find the EARLIEST time directory (the IC).  Filesystem ordering of
    // readDir() is not guaranteed numeric — picking the first one found
    // can return a post-step result instead of the IC.
    scalar earliestT = GREAT;
    for (const fileName& dir : extractTimeDirs)
    {
        scalar t;
        if (readScalar(dir, t) && t < earliestT)
        {
            earliestT = t;
            initialTimeDir = dir;
        }
    }

    if (initialTimeDir.empty())
    {
        FatalErrorInFunction
            << "No time directory found in extract directory: " << extractDir << nl
            << "    resimExtract should have created initial fields" << nl
            << exit(FatalError);
    }

    Info<< "    Using initial time: " << initialTimeDir << endl;

    // defect-11 fix: the source's directory of the window start time,
    // matched NUMERICALLY (tolerance a quarter of the store's deltaT), not by
    // name.  resimFoam v1.1 looked for sourceCase/<initialTimeDir> by string,
    // so a source writing "0.02" against a window start "0.02000000"
    // (another timeFormat / timePrecision) missed it and fell back to the
    // source's 0.orig / 0 files, whose raw entries (e.g. a `value
    // $internalField;` macro on a wall) were then copied into the window.
    // -legacy: resimFoam v1.1 (the name match only).
    fileName sourceStartDir(initialTimeDir);
    if (!legacyMode)
    {
        scalar t0 = 0;
        if (readScalar(initialTimeDir, t0))
        {
            const scalar tol =
                0.25*metadata.getOrDefault<scalar>("deltaT", SMALL);
            scalar best = GREAT;
            bool renamed = false;
            for (const fileName& dir : readDir(sourceCase, fileName::DIRECTORY))
            {
                scalar t;
                if (readScalar(dir, t) && mag(t - t0) <= tol && mag(t - t0) < best)
                {
                    best = mag(t - t0);
                    sourceStartDir = dir;
                    renamed = (std::string(dir) != std::string(initialTimeDir));
                }
            }
            if (renamed)
            {
                Info<< "    Source directory of the start time: " << sourceStartDir
                    << " (window " << initialTimeDir << ", matched numerically)" << endl;
            }
        }
    }

    // 6a. Mirror the source's restart time state (uniform/time) into the
    // window's start-time directory.
    //
    // OpenFOAM's backward ddt scheme selects its first-step behaviour on
    // the ABSOLUTE time index (backwardDdtScheme::deltaT0_():
    // "timeIndex() < 2 -> GREAT", i.e. an Euler-degenerate first step).
    // Time::setTime() reads ONLY deltaT, deltaT0 and index from
    // <start>/uniform/time.  A window case written without uniform/time
    // begins at timeIndex 0 and takes the Euler-degenerate first step,
    // while a congruent source re-run restarted from the source's own
    // written state inherits the source's timeIndex (>= 2) and takes a
    // full backward first step: the pair integrates DIFFERENT step-1
    // systems and strict-0 fails with a macroscopic decaying pressure
    // impulse (measured on the squareCylinderFace tutorial pair:
    // max|dp| = 8.1e-3 at step 1, interior-only).
    //
    // Fix: copy the source's uniform/time verbatim so the window replay
    // is a restart twin of the source (index/deltaT/deltaT0 continuity).
    // No-op when the source has no uniform/time at the window start
    // (cold-start pair: both members then begin at timeIndex 0 and stay
    // symmetric).  Euler-scheme chains are unaffected (Euler consults
    // neither deltaT0 nor the time index), so e.g. the EVRIKA G3 chain
    // is bit-identical with or without this mirror.
    {
        scalar initialT = 0;
        readScalar(initialTimeDir, initialT);

        fileName srcTimeState;
        fileNameList srcDirs = readDir(sourceCase, fileName::DIRECTORY);
        for (const fileName& dir : srcDirs)
        {
            scalar t;
            if
            (
                readScalar(dir, t)
             && mag(t - initialT) < SMALL
             && isFile(sourceCase / dir / "uniform" / "time")
            )
            {
                srcTimeState = sourceCase / dir / "uniform" / "time";
                break;
            }
        }

        if (srcTimeState.size())
        {
            const fileName destUniform =
                extractDir / initialTimeDir / "uniform";
            mkDir(destUniform);
            Foam::cp(srcTimeState, destUniform / "time");
            Info<< "    Mirrored source restart time state (uniform/time):"
                << nl
                << "        " << srcTimeState << nl
                << "        -> " << destUniform / "time" << nl
                << "        (timeIndex/deltaT0 continuity for backward ddt)"
                << endl;
        }
        else
        {
            Info<< "    No source uniform/time at t=" << initialTimeDir
                << " - window starts with a fresh time index"
                << " (cold-start pair)" << endl;
        }
    }

    // Discover initial fields from the time directory
    // (these may differ from boundaryDataFields if initialFields was configured separately)
    wordList initialFields;
    fileNameList initFieldFiles = readDir(extractDir / initialTimeDir, fileName::FILE);
    for (const fileName& f : initFieldFiles)
    {
        // Only include files that look like OpenFOAM field files
        // Skip compressed files, backup files, etc.
        if (!f.ends_with("~") && !f.ends_with(".gz") && f != "uniform")
        {
            initialFields.append(f);
        }
    }

    Info<< "    Initial fields in " << initialTimeDir << "/: " << initialFields << endl;

    // Update each extracted field - rewrite with only oldInternalFaces in boundaryField
    // Serial extraction writes fields with all source mesh patches, but the subset mesh
    // only has oldInternalFaces. We need to rewrite the entire boundaryField section.
    // - Fields in boundaryDataFields: use resim or resimInletOutlet BC
    // - Fields NOT in boundaryDataFields: use zeroGradient BC
    if (rotFrameIC)
    {
        // Co-rotating native ICs: the fields written at startTime by the
        // extraction above are already COMPLETE (frame-transformed
        // internals + frame-aware boundary conditions).  The legacy
        // rewrite below would clobber them with the absolute-frame BC
        // table (observed: rotatingWallVelocity -> noSlip), so it is
        // skipped for frame stores.
        Info<< "    Co-rotating ICs: fields at " << initialTimeDir
            << " are native and complete -- skipping the legacy BC rewrite"
            << endl;
        initialFields.clear();
    }

    // Mode-3 initial patch values (default; -mode3LegacyBC: the v1.1 placeholders).
    // The advective resimValue relaxes an OUTFLOW face toward its table only on the
    // time scale lInf/|U| (k = U dt/lInf per step), so a placeholder initial patch
    // value persists on the outflow faces far beyond a replay window: measured on
    // the Francis-99 draft-tube window (stage 36): U (0 0 0) / p 0 / k omega 0 ->
    // p RMS 3.2 x the window's p scale, probes 17-183 % of p-p; the template's
    // k 1e-4 / omega 10 placeholders -> divergence; the store's first-frame values
    // -> 0.27 x, probes 0.7-2.4 % (one probe 9.4 %, a start transient).
    fileName m3Frame;
    label m3NFaces = -1;
    if (useMode3BC && !useGhostCells && !useMode3LegacyBC)
    {
        const fileName fd = extractDir/"constant"/"boundaryData"/"oldInternalFaces";
        scalar t0 = 0;
        readScalar(initialTimeDir, t0);
        scalar best = GREAT;
        for (const fileName& dir : readDir(fd, fileName::DIRECTORY))
        {
            scalar t;
            if (readScalar(dir, t) && t >= t0 - SMALL && t - t0 < best)
            {
                best = t - t0;
                m3Frame = fd/dir;
            }
        }
        const label oi = mesh.boundaryMesh().findPatchID("oldInternalFaces");
        if (oi >= 0) m3NFaces = mesh.boundaryMesh()[oi].size();
        if (m3Frame.size())
        {
            Info<< "    Mode-3 initial patch values from the store frame " << m3Frame.name()
                << " (start " << initialTimeDir << ")" << endl;
        }
        else
        {
            WarningInFunction << "-mode3BC: no store frame at or after " << initialTimeDir
                << " in " << fd << ": placeholder patch values" << endl;
        }
    }
    // the value entry of <table> for a field file of format binary/ascii
    auto m3Value = [&](const word& table, const int nc, const bool binary, std::string& entry) -> bool
    {
        if (m3Frame.empty() || m3NFaces < 0) return false;
        std::vector<double> v;
        if (!readFaceTable(m3Frame/table, m3NFaces, nc, v)) return false;
        entry = nonuniformEntry(v, nc, binary);
        return true;
    };

    // v1.2 (-cutPatches): the entry of a physical patch of the source
    // treated as a cut boundary.  The source's values on the patch are in the
    // store (resimExtract cutPatches): constant/boundaryData/<patch>/<time>/
    // for a window without band, constant/boundaryData/cutBand/<patch>/<time>/
    // for the window with its ghost band (more patch faces).  The conditions
    // are those of the cut surface: U resimValue with the stored normal
    // gradient (variant C), p resimPressure, another stored field as a table;
    // a field without a table keeps zeroGradient.
    auto cutPatchEntry = [&]
    (
        const word& fieldName, const word& fieldType, const word& pName
    ) -> std::string
    {
        const std::string dataDir
        (
            useGhostCells ? "constant/boundaryData/cutBand" : "constant/boundaryData"
        );
        const fileName pd(extractDir/fileName(dataDir)/pName);
        if (!isDir(pd))
        {
            FatalErrorInFunction
                << "-cutPatches: the store has no tables for the patch " << pName << " (" << pd << ")." << nl
                << "    Extract with  cutPatches (" << pName << ");  in the resimExtract dictionary"
                << (useGhostCells ? " (and extractGhostCells true for the window with its band)" : "")
                << exit(FatalError);
        }
        fileName frame;
        for (const fileName& dir : readDir(pd, fileName::DIRECTORY))
        {
            scalar t;
            if (readScalar(dir, t)) { frame = pd/dir; break; }
        }
        const bool haveTable = frame.size() && isFile(frame/fieldName);
        std::string e;
        if (fieldName == "U" && haveTable)
        {
            e += "        type            resimValue;\n";
            e += "        dataDir         \"" + dataDir + "\";\n";
            e += "        fieldTableName  U;\n";
            e += "        fixesValue      true;\n";
            e += "        allowTimeInterpolation  true;\n";
            e += "        timeInterpolationScheme cubic;\n";
            if (isFile(frame/"gradU"))
            {
                e += "        useRefGrad      true;\n";
                e += "        refGradFieldName gradU;\n";
            }
            e += "        lInf            " + std::string(args["lInf"]) + ";\n";
            e += "        outflowMemory   false;\n";
            e += m3RelativeFluxEntry();
            e += "        value           uniform (0 0 0);\n";
        }
        else if (fieldName == "p" && haveTable && isFile(frame/"gradp"))
        {
            e += "        type            resimPressure;\n";
            e += "        dataDir         \"" + dataDir + "\";\n";
            e += "        pressureField   p;\n";
            e += "        gradientField   gradp;\n";
            e += "        blendingMode    fluxMagnitude;\n";
            e += "        dirichletWeight 0.8;\n";
            e += "        neumannWeight   0.8;\n";
            e += "        transitionWidth 0.1;\n";
            e += "        allowTimeInterpolation  true;\n";
            e += "        timeInterpolationScheme cubic;\n";
            e += "        value           uniform 0;\n";
        }
        else if (haveTable)
        {
            e += "        type            resim;\n";
            e += "        dataDir         \"" + dataDir + "\";\n";
            e += "        fixesValue      true;\n";
            e += resimTimeInterpEntry;
            e += std::string("        value           ") + (fieldType == "vector" ? "uniform (0 0 0)" : "uniform 0") + ";\n";
        }
        else
        {
            e += "        type            zeroGradient;\n";
            patchGuard.note
            (
                "cut patch " + std::string(pName) + ", field " + std::string(fieldName)
              + ": no table in the store, zeroGradient"
            );
        }
        return e;
    };

    for (const word& fieldName : initialFields)
    {
        fileName fieldPath = extractDir / initialTimeDir / fieldName;

        if (!isFile(fieldPath))
        {
            WarningInFunction
                << "Field not found in extract directory: " << fieldPath << nl
                << "    Skipping..." << endl;
            continue;
        }

        // Read the entire file
        std::ifstream ifs(fieldPath.c_str());
        std::ostringstream buffer;
        buffer << ifs.rdbuf();
        std::string content = buffer.str();
        ifs.close();

        // Determine field type from class in header
        word fieldType = "scalar";
        if (content.find("volVectorField") != std::string::npos)
        {
            fieldType = "vector";
        }

        // Check if field has time-varying BC data in boundaryData
        bool fieldInBoundaryData = boundaryDataFields.found(fieldName);

        // the file's format (the nonuniform patch values are written in it)
        const bool fileBinary =
            content.substr(0, content.find('}')).find("binary") != std::string::npos;

        // Find boundaryField section and replace the entire section
        // to only include oldInternalFaces (remove walls, inlet, outlet, etc.)
        std::string searchBoundary = "boundaryField";
        std::size_t boundaryPos = content.find(searchBoundary);

        if (boundaryPos != std::string::npos)
        {
            // Find the opening brace of boundaryField
            std::size_t bfBraceStart = content.find('{', boundaryPos);
            if (bfBraceStart != std::string::npos)
            {
                // Find the closing brace of boundaryField. NEVER walk the
                // brace count through the section: binary `value nonuniform`
                // blobs inside patch entries (FO-written subset ICs) contain
                // arbitrary 0x7B/0x7D bytes that unbalance the walk and make
                // the surgery corrupt the file. The boundaryField section is
                // the last dictionary in a field file, so its closing brace
                // is the LAST '}' byte in the file (any trailing footer
                // comment contains no braces) - locate it from the end.
                std::size_t bfLastBrace = content.rfind('}');
                std::size_t bfBraceEnd =
                    (bfLastBrace == std::string::npos || bfLastBrace < bfBraceStart)
                  ? content.size()
                  : bfLastBrace + 1;

                // Read source field BCs.  Try sources in order:
                //   1. source's actual IC time dir (matches subset's IC)
                //   2. 0.orig / 0 fallback (legacy: cases starting at t=0)
                // boundaryField section is ASCII even in binary field files,
                // but a `value nonuniform List<...>` binary blob inside one
                // patch's BC entry breaks brace counting for SUBSEQUENT
                // patches — so patches BEFORE such a blob parse correctly,
                // patches AFTER may not. For our typical source ordering
                // (walls, inlet, outlet [binary], sides, lowerUpper), walls
                // and inlet are reliable; sides/lowerUpper are recovered
                // because the parser tends to skip past random binary bytes
                // and find the next ASCII patch eventually. For preserved
                // patches that don't parse, the fallback assigns sensible
                // defaults (noSlip for wall/U, zeroGradient otherwise).
                std::map<std::string, std::string> origPatchBCs;
                label nValueStubs = 0;
                std::vector<resimPatchGuard::nuList> nuLists;
                bool srcFromStart = false;
                {
                    fileName srcFieldPath =
                        sourceCase / sourceStartDir / fieldName;
                    if (!isFile(srcFieldPath))
                        srcFieldPath = sourceCase / "0.orig" / fieldName;
                    if (!isFile(srcFieldPath))
                        srcFieldPath = sourceCase / "0" / fieldName;
                    if (isFile(srcFieldPath))
                    {
                        std::ifstream sifs(srcFieldPath.c_str());
                        std::ostringstream sbuf;
                        sbuf << sifs.rdbuf();
                        std::string srcContent = sbuf.str();
                        sifs.close();

                        // v1.2: the non-uniform value lists are taken
                        // out with their values (resimPatchGuard) and copied
                        // face by face further down; -legacy keeps the v1.1
                        // replacement by zeros below
                        srcFromStart =
                            (srcFieldPath == fileName(sourceCase/sourceStartDir/fieldName));
                        if (!legacyMode)
                        {
                            const bool srcBinary =
                                srcContent.substr(0, srcContent.find('}')).find("binary")
                             != std::string::npos;
                            resimPatchGuard::extractNonuniform(srcContent, srcBinary, nuLists);
                        }

                        // Pre-process: strip 'nonuniform List<TYPE> N (BLOB);'
                        // segments so the brace-counting parser doesn't trip
                        // over binary `{`/`}` bytes inside the BLOB.
                        // Replace the entire entry with a placeholder.
                        {
                            std::size_t sp = 0;
                            while (true)
                            {
                                std::size_t nu =
                                    srcContent.find("nonuniform", sp);
                                if (nu == std::string::npos) break;
                                std::size_t lt =
                                    srcContent.find('<', nu);
                                if (lt == std::string::npos) break;
                                std::size_t gt =
                                    srcContent.find('>', lt);
                                if (gt == std::string::npos) break;
                                std::string tname = srcContent.substr(
                                    lt + 1, gt - lt - 1
                                );
                                int es = 8;
                                if (tname == "vector") es = 24;
                                else if (tname == "tensor") es = 72;
                                else if (tname == "symmTensor") es = 48;
                                else if (tname == "sphericalTensor") es = 8;
                                // Read count after '>'
                                std::size_t ns = gt + 1;
                                while (ns < srcContent.size()
                                       && std::isspace
                                          (
                                              static_cast<unsigned char>
                                              (srcContent[ns])
                                          ))
                                    ns++;
                                std::size_t nend = ns;
                                while (nend < srcContent.size()
                                       && std::isdigit
                                          (
                                              static_cast<unsigned char>
                                              (srcContent[nend])
                                          ))
                                    nend++;
                                if (nend == ns) { sp = nu + 10; continue; }
                                long long nn = 0;
                                try
                                {
                                    nn = std::stoll(
                                        srcContent.substr(ns, nend - ns)
                                    );
                                }
                                catch (...)
                                {
                                    sp = nu + 10; continue;
                                }
                                std::size_t op =
                                    srcContent.find('(', nend);
                                if (op == std::string::npos) break;
                                // Skip past binary blob: op+1 + nn*es
                                std::size_t closeP =
                                    op + 1 + std::size_t(nn) * std::size_t(es);
                                if (closeP >= srcContent.size())
                                {
                                    sp = nu + 10; continue;
                                }
                                std::size_t semi =
                                    srcContent.find(';', closeP);
                                if (semi == std::string::npos)
                                {
                                    sp = nu + 10; continue;
                                }
                                // Replace nu..semi with a stub of the entry's
                                // own type.  Stage 38: the stub IS used -- the
                                // patch entries are copied verbatim into the
                                // window's fields (origPatchBCs below), so a
                                // "uniform 0" for a vector / tensor value
                                // (movingWallVelocity walls of the runner
                                // window) was an unreadable field file; the
                                // real wall values follow with resimWindowPhi
                                // -wallBCs
                                std::string stub = "uniform 0;";
                                if (tname == "vector") stub = "uniform (0 0 0);";
                                else if (tname == "symmTensor") stub = "uniform (0 0 0 0 0 0);";
                                else if (tname == "tensor") stub = "uniform (0 0 0 0 0 0 0 0 0);";
                                srcContent.replace(nu, semi - nu + 1, stub);
                                ++nValueStubs;
                                sp = nu + 10;
                            }
                        }

                        // Find boundaryField in source
                        std::size_t bfPos =
                            srcContent.find("boundaryField");
                        if (bfPos != std::string::npos)
                        {
                            std::size_t srcBraceStart =
                                srcContent.find('{', bfPos);
                            if (srcBraceStart != std::string::npos)
                            {
                                // Find matching close brace
                                int bCount = 1;
                                std::size_t srcBraceEnd =
                                    srcBraceStart + 1;
                                while (srcBraceEnd < srcContent.size()
                                       && bCount > 0)
                                {
                                    if (srcContent[srcBraceEnd] == '{')
                                        bCount++;
                                    else if (srcContent[srcBraceEnd] == '}')
                                        bCount--;
                                    srcBraceEnd++;
                                }
                                std::string origBf = srcContent.substr(
                                    srcBraceStart + 1,
                                    srcBraceEnd - srcBraceStart - 2
                                );

                                // Parse patch entries
                                std::size_t oPos = 0;
                                while (oPos < origBf.size())
                                {
                                    while (oPos < origBf.size()
                                           && std::isspace(origBf[oPos]))
                                        oPos++;
                                    if (oPos >= origBf.size()) break;
                                    std::size_t nameStart = oPos;
                                    while (oPos < origBf.size()
                                           && !std::isspace(origBf[oPos])
                                           && origBf[oPos] != '{')
                                        oPos++;
                                    std::string opName = origBf.substr(
                                        nameStart, oPos - nameStart
                                    );
                                    if (opName.empty()) break;
                                    std::size_t ob =
                                        origBf.find('{', oPos);
                                    if (ob == std::string::npos) break;
                                    ob++;
                                    int bc2 = 1;
                                    std::size_t cs = ob;
                                    while (ob < origBf.size() && bc2 > 0)
                                    {
                                        if (origBf[ob] == '{') bc2++;
                                        else if (origBf[ob] == '}')
                                            bc2--;
                                        ob++;
                                    }
                                    origPatchBCs[opName] =
                                        origBf.substr(cs, ob - cs - 1);
                                    oPos = ob;
                                }
                            }
                        }
                    }
                }

                // v1.2 (review analysis, point 5): say it, do not
                // do it in silence.  The conditions of the patches kept from
                // the source are copied as TEXT; a value list that is not
                // uniform cannot be copied (the window patch has other faces)
                // and is replaced by zeros of its type.
                if (nValueStubs > 0)
                {
                    WarningInFunction
                        << "Field " << fieldName << ": " << nValueStubs
                        << " non-uniform value list(s) of the source's boundary"
                        << " conditions were replaced by uniform zeros on the"
                        << " patches kept in the window (the conditions are"
                        << " copied as text)." << nl
                        << "    Right for conditions that compute their value"
                        << " (walls, zeroGradient, inletOutlet ...); WRONG for"
                        << " prescribed non-uniform values and for the memory"
                        << " of advective / wave conditions." << nl
                        << "    resimWindowPhi -sourceCase <src> -wallBCs"
                        << " \"(fields)\" writes the source's values on the"
                        << " window's wall patches." << endl;
                }

                // Build the new boundaryField section with source patches + oldInternalFaces
                std::string newBoundaryField = "boundaryField\n{\n";

                // Write source boundary patches (wall, inlet, etc.)
                // v1.2: no patch name is special any more ("outlet"
                // is skipped only when it is the patch resimInit made itself
                // with -outletDirection, i.e. the source has none of that
                // name; -legacy: always, as v1.1); every kept patch goes
                // through the safeguards (resimPatchGuard.H); a patch listed
                // in -cutPatches gets the table conditions
                {
                    const polyBoundaryMesh& subBm = mesh.boundaryMesh();
                    // (the lists are copied also when the window is refined or
                    //  coarsened afterwards: they are carried to the new faces there)
                    const bool mapLists = true;
                    forAll(subBm, patchi)
                    {
                        const word& pName = subBm[patchi].name();
                        if (pName == "oldInternalFaces"
                            || (pName == "outlet" && (legacyMode || !patchGuard.sourceHas("outlet")))
                            || subBm[patchi].size() == 0)
                        {
                            continue;
                        }
                        newBoundaryField += "    " + pName + "\n    {\n";
                        if (patchGuard.cut(pName))
                        {
                            newBoundaryField += cutPatchEntry(fieldName, fieldType, pName);
                        }
                        else if (origPatchBCs.count(pName) > 0)
                        {
                            // Copy BC from extracted field (source BCs)
                            std::string keptEntry(origPatchBCs[pName]);
                            patchGuard.keep
                            (
                                keptEntry, pName, fieldName, nuLists, fileBinary,
                                srcFromStart, mapLists, true
                            );
                            newBoundaryField += keptEntry;
                            newBoundaryField += "\n";
                        }
                        else if (subBm[patchi].type() == "wall")
                        {
                            patchGuard.missing(pName, fieldName);
                            if (fieldType == "vector" && fieldName == "U")
                            {
                                newBoundaryField += "        type            noSlip;\n";
                            }
                            else
                            {
                                newBoundaryField += "        type            zeroGradient;\n";
                            }
                        }
                        else
                        {
                            patchGuard.missing(pName, fieldName);
                            newBoundaryField += "        type            zeroGradient;\n";
                        }
                        newBoundaryField += "    }\n";
                    }
                }

                newBoundaryField += "    oldInternalFaces\n    {\n";
                word bcType;

                if (useGhostCells)
                {
                    // Ghost mode: oldInternalFaces is at the outer ghost boundary
                    // Ghost cells are overwritten from data, so outer BC is irrelevant
                    newBoundaryField += "        type            zeroGradient;\n";
                    bcType = "zeroGradient (ghost outer boundary)";
                }
                else if (useMode3BC && !useMode3AdvectiveBC && fieldName == "U")
                {
                    // stage 52 default: the source's INTERNAL face for U (second-order rim convection)
                    newBoundaryField += "        type            resimInternalFace;\n";
                    newBoundaryField += "        dataDir         \"constant/boundaryData\";\n";
                    newBoundaryField += "        fieldTableName  U;\n";
                    newBoundaryField += "        mapFile         upwindCell;\n";
                    newBoundaryField += "        distanceFile    bandDistance;\n";
                    newBoundaryField += "        convectionOrder second;\n";
                    newBoundaryField += "        allowTimeInterpolation  true;\n";
                    newBoundaryField += "        timeInterpolationScheme cubic;\n";
                    newBoundaryField += "        phi             phi;\n";
                    std::string ve;
                    if (m3Value("U", 3, fileBinary, ve))
                    {
                        newBoundaryField += "        value           " + ve + ";\n";
                        bcType = "resimInternalFace (mode-3 internal face, initial patch values from the store)";
                    }
                    else
                    {
                        newBoundaryField += "        value           uniform (0 0 0);\n";
                        bcType = "resimInternalFace (mode-3 internal face)";
                    }
                    {
                        // the neighbour data of the internal face: the extractor's tables, or the band map
                        const fileName od(extractDir/"constant"/"boundaryData"/"oldInternalFaces");
                        if (!isFile(od/"nbrDistance") && !(isFile(od/"upwindCell") && isFile(od/"bandDistance")))
                        {
                            WarningInFunction
                                << "-mode3BC -mode3InternalFaceBC: the store has no neighbour tables (nbrDistance,"
                                << " nbrU, nbrp ...; resimExtract extractNeighbours, the default of the v1.2"
                                << " extractor) and no band map (upwindCell, bandDistance): resimInternalFace"
                                << " will refuse to start -- re-extract, or use the default -mode3BC (variant C),"
                                << " which needs neither" << endl;
                        }
                    }
                }
                else if (useMode3BC && !useMode3AdvectiveBC && fieldName == "p")
                {
                    // stage 52 default: the source's INTERNAL face for p (stage 49)
                    newBoundaryField += "        type            resimInternalFace;\n";
                    newBoundaryField += "        dataDir         \"constant/boundaryData\";\n";
                    newBoundaryField += "        fieldTableName  p;\n";
                    newBoundaryField += "        mapFile         upwindCell;\n";
                    newBoundaryField += "        distanceFile    bandDistance;\n";
                    newBoundaryField += "        allowTimeInterpolation  true;\n";
                    newBoundaryField += "        timeInterpolationScheme cubic;\n";
                    newBoundaryField += "        phi             phi;\n";
                    std::string ve;
                    if (m3Value("p", 1, fileBinary, ve))
                    {
                        newBoundaryField += "        value           " + ve + ";\n";
                        bcType = "resimInternalFace (mode-3 internal face, initial patch values from the store)";
                    }
                    else
                    {
                        newBoundaryField += "        value           uniform 0;\n";
                        bcType = "resimInternalFace (mode-3 internal face)";
                    }
                }
                else if (useMode3BC && fieldName == "U")
                {
                    // With -mode3BC -mode3AdvectiveBC: U uses resimValue with gradU reference gradient
                    newBoundaryField += "        type            resimValue;\n";
                    newBoundaryField += "        dataDir         \"constant/boundaryData\";\n";
                    newBoundaryField += "        fieldTableName  U;\n";
                    newBoundaryField += "        fixesValue      true;\n";
                    newBoundaryField += "        allowTimeInterpolation  true;\n";
                    newBoundaryField += "        timeInterpolationScheme cubic;\n";
                    newBoundaryField += "        useRefGrad      true;\n";
                    newBoundaryField += "        refGradFieldName gradU;\n";
                    newBoundaryField += "        lInf            " + mode3LInfStr + ";\n";
                    // v1.2: the outflow rule of the velocity, explicit (false: variant C; true: the v1.1 rule)
                    newBoundaryField += std::string("        outflowMemory   ") + (m3OutflowMemory ? "true" : "false") + ";\n";
                    newBoundaryField += m3RelativeFluxEntry();
                    std::string ve;
                    if (m3Value("U", 3, fileBinary, ve))
                    {
                        newBoundaryField += "        value           " + ve + ";\n";
                        bcType = "resimValue (mode-3, initial patch values from the store)";
                    }
                    else
                    {
                        newBoundaryField += "        value           uniform (0 0 0);\n";
                        bcType = "resimValue (mode-3)";
                    }
                    {
                        const std::string rule
                        (
                            m3OutflowMemory ? " [outflow rule with memory, v1.1]" : " [variant C]"
                        );
                        bcType = (std::string(bcType) + rule).c_str();
                    }
                }
                else if (useMode3BC && fieldName == "p")
                {
                    // With -mode3BC (the resimValue family): p uses resimPressure (Robin) with gradp
                    newBoundaryField += "        type            resimPressure;\n";
                    newBoundaryField += "        dataDir         \"constant/boundaryData\";\n";
                    newBoundaryField += "        pressureField   p;\n";
                    newBoundaryField += "        gradientField   gradp;\n";
                    newBoundaryField += "        blendingMode    fluxMagnitude;\n";
                    newBoundaryField += "        dirichletWeight 0.8;\n";
                    newBoundaryField += "        neumannWeight   0.8;\n";
                    newBoundaryField += "        transitionWidth 0.1;\n";
                    newBoundaryField += "        allowTimeInterpolation  true;\n";
                    newBoundaryField += "        timeInterpolationScheme cubic;\n";
                    std::string ve;
                    if (m3Value("p", 1, fileBinary, ve))
                    {
                        newBoundaryField += "        value           " + ve + ";\n";
                        bcType = "resimPressure (mode-3, initial patch values from the store)";
                    }
                    else
                    {
                        newBoundaryField += "        value           uniform 0;\n";
                        bcType = "resimPressure (mode-3)";
                    }
                }
                else if
                (
                    // v1.2: the internal face (-mode3InternalFaceBC) or the development line's advective entries
                    // (-mode3AdvectiveBC); variant C (the default) and -mode3LegacyBC keep the v1.1 entry below
                    // (the 'resim' table; variant C with the store's first frame as the start value)
                    (useMode3InternalBC || useMode3StageBC) && fieldInBoundaryData
                 && (fieldName == "k" || fieldName == "omega" || fieldName == "epsilon" || fieldName == "nuTilda")
                )
                {
                    if (!useMode3AdvectiveBC)
                    {
                        // stage 52 default: the source's internal face (stage 39)
                        newBoundaryField += "        type                    resimInternalFace;\n";
                        newBoundaryField += "        dataDir                 \"constant/boundaryData\";\n";
                        newBoundaryField += "        fieldTableName          " + fieldName + ";\n";
                        newBoundaryField += "        mapFile                 upwindCell;\n";
                        newBoundaryField += "        distanceFile            bandDistance;\n";
                        newBoundaryField += "        allowTimeInterpolation  true;\n";
                        newBoundaryField += "        timeInterpolationScheme cubic;\n";
                        newBoundaryField += "        phi                     phi;\n";
                    }
                    else
                    {
                    // the swirlBandAMI v1.1 template for the transported
                    // turbulence fields: the advective value table (variant A,
                    // no gradient arm: measured equal to variant B)
                    newBoundaryField += "        type                    resimValue;\n";
                    newBoundaryField += "        dataDir                 \"constant/boundaryData\";\n";
                    newBoundaryField += "        fieldTableName          " + fieldName + ";\n";
                    newBoundaryField += "        fixesValue              true;\n";
                    newBoundaryField += "        allowTimeInterpolation  true;\n";
                    newBoundaryField += "        timeInterpolationScheme cubic;\n";
                    newBoundaryField += "        lInf                    " + mode3LInfStr + ";\n";
                    }
                    std::string ve;
                    if (m3Value(fieldName, 1, fileBinary, ve))
                    {
                        newBoundaryField += "        value                   " + ve + ";\n";
                        bcType = "resimValue (mode-3, initial patch values from the store)";
                    }
                    else
                    {
                        WarningInFunction << "-mode3BC: no first-frame table of " << fieldName
                            << ": non-zero placeholder" << endl;
                        newBoundaryField += std::string("        value                   uniform ")
                            + (fieldName == "omega" ? "10" : "1e-4") + ";\n";
                        bcType = "resimValue (mode-3, placeholder value)";
                    }
                }
                else if
                (
                    (useMode3InternalBC || useMode3StageBC) && fieldName == "nut"
                 && m3Frame.size() && m3NFaces >= 0
                 && isFile(m3Frame/"k") && isFile(m3Frame/"omega")
                )
                {
                    // k-omega stores only (the development line): nut from the face k / omega (kOmegaSST correctNut),
                    // not the zero-gradient copy of the window cells.  Without k / omega tables (e.g. an LES
                    // store) nut keeps the v1.1 entry below.
                    std::vector<double> kk, ww;
                    if
                    (
                        readFaceTable(m3Frame/"k", m3NFaces, 1, kk)
                     && readFaceTable(m3Frame/"omega", m3NFaces, 1, ww)
                    )
                    {
                        newBoundaryField += "        type            calculated;\n";
                        for (std::size_t i = 0; i < kk.size(); ++i) kk[i] /= std::max(ww[i], 1e-30);
                        newBoundaryField += "        value           " + nonuniformEntry(kk, 1, fileBinary) + ";\n";
                        bcType = "calculated (mode-3, k / omega of the store)";
                    }
                    else
                    {
                        newBoundaryField += "        type            zeroGradient;\n";
                        bcType = "zeroGradient (mode-3, k / omega tables unreadable)";
                    }
                }
                else if (usePreciseBC && fieldName == "U")
                {
                    // With -preciseBC: U reads HbyA data via fieldTableName
                    newBoundaryField += "        type            resim;\n";
                    newBoundaryField += "        dataDir         \"constant/boundaryData\";\n";
                    newBoundaryField += "        fieldTableName  HbyA;\n";
                    newBoundaryField += "        fixesValue      true;\n";
                    newBoundaryField += "        allowTimeInterpolation  true;\n";
                    newBoundaryField += "        timeInterpolationScheme cubic;\n";
                    newBoundaryField += "        value           uniform (0 0 0);\n";
                    bcType = "resim (HbyA)";
                }
                else if (usePreciseBC && fieldName == "p")
                {
                    // With -preciseBC: p uses coupledPressure with gradp
                    newBoundaryField += "        type            resimPressure;\n";
                    newBoundaryField += "        dataDir         \"constant/boundaryData\";\n";
                    newBoundaryField += "        blendingMode    fluxMagnitude;\n";
                    newBoundaryField += "        dirichletWeight 0.8;\n";
                    newBoundaryField += "        neumannWeight   0.8;\n";
                    newBoundaryField += "        transitionWidth 0.1;\n";
                    newBoundaryField += "        allowTimeInterpolation  true;\n";
                    newBoundaryField += "        timeInterpolationScheme cubic;\n";
                    newBoundaryField += "        value           uniform 0;\n";
                    bcType = "resimPressure";
                }
                else if (fieldInBoundaryData)
                {
                    // Field is in boundaryData - use resim BC
                    if (fieldType == "vector")
                    {
                        if (useInletOutletBC)
                        {
                            newBoundaryField += "        type            resimInletOutlet;\n";
                            newBoundaryField += "        dataDir         \"constant/boundaryData\";\n";
                            newBoundaryField += "        phi             phi;\n";
                            newBoundaryField += "        allowTimeInterpolation  true;\n";
                            newBoundaryField += "        timeInterpolationScheme cubic;\n";
                            newBoundaryField += "        value           uniform (0 0 0);\n";
                            bcType = "resimInletOutlet";
                        }
                        else
                        {
                            newBoundaryField += "        type            resim;\n";
                            newBoundaryField += "        dataDir         \"constant/boundaryData\";\n";
                            newBoundaryField += "        fixesValue      true;\n";
                            newBoundaryField += resimTimeInterpEntry;
                            newBoundaryField += "        value           uniform (0 0 0);\n";
                            bcType = "resim";
                        }
                    }
                    else
                    {
                        // Scalar field
                        if (useInletOutletBC)
                        {
                            newBoundaryField += "        type            zeroGradient;\n";
                            bcType = "zeroGradient";
                        }
                        else
                        {
                            newBoundaryField += "        type            resim;\n";
                            newBoundaryField += "        dataDir         \"constant/boundaryData\";\n";
                            newBoundaryField += "        fixesValue      true;\n";
                            newBoundaryField += resimTimeInterpEntry;
                            // v1.2 (variant C and the other non-legacy mode-3 entries): the start value of the
                            // table is the store's first frame, as for U and p (resimFoam v1.1 and
                            // -mode3LegacyBC: the placeholder uniform 0)
                            std::string ve;
                            if (useMode3BC && !useMode3LegacyBC && m3Value(fieldName, 1, fileBinary, ve))
                            {
                                newBoundaryField += "        value           " + ve + ";\n";
                                bcType = "resim (initial patch values from the store)";
                            }
                            else
                            {
                                newBoundaryField += "        value           uniform 0;\n";
                                bcType = "resim";
                            }
                        }
                    }
                }
                else
                {
                    // Field NOT in boundaryData - use zeroGradient (no time-varying data available)
                    newBoundaryField += "        type            zeroGradient;\n";
                    bcType = "zeroGradient (not in boundaryData)";
                }

                newBoundaryField += "    }\n}";

                // Replace the entire boundaryField section
                content = content.substr(0, boundaryPos) + newBoundaryField + content.substr(bfBraceEnd);

                // Write back
                std::ofstream ofs(fieldPath.c_str());
                ofs << content;
                ofs.close();

                Info<< "    Updated: " << fieldName << " (oldInternalFaces -> " << bcType << ")" << endl;
            }
        }
    }

    // Note: All fields in the initial time directory are now handled by the loop above.
    // Fields with boundaryData get resim BC; fields without get zeroGradient.

    // The mode-3 internal-face rim entry of a REFINED or COARSENED window (the
    // default -mode3BC entries of the same-mesh window above, i.e. the source's
    // internal face: resimInternalFace for U, p and the transported turbulence
    // fields, calculated nut).  No stored patch value: the store's first-frame
    // lists have the SOURCE's face count, not the window's; the condition then
    // starts from the cells beside the faces and takes the store's tables
    // through the spatial recipe (resimWindowRecipe) from the first step on.
    // Returns false when the field keeps the entries written below
    // (-mode3AdvectiveBC / -mode3LegacyBC, fields without tables).
    auto m3WindowRimEntry = [&]
    (
        const word& fieldName, const bool inBoundaryData, std::string& out, word& bcType
    ) -> bool
    {
        if (!useMode3InternalBC) return false;
        const bool turb =
            (fieldName == "k" || fieldName == "omega" || fieldName == "epsilon" || fieldName == "nuTilda");
        if (fieldName == "nut")
        {
            // k-omega stores only (as on the same-mesh window); else nut keeps its entry (zeroGradient)
            if (!(boundaryDataFields.found("k") && boundaryDataFields.found("omega"))) return false;
            out += "        type            calculated;\n";
            out += "        value           uniform 0;\n";
            bcType = "calculated (mode-3)";
            return true;
        }
        if (!(fieldName == "U" || fieldName == "p" || (turb && inBoundaryData))) return false;
        out += "        type                    resimInternalFace;\n";
        out += "        dataDir                 \"constant/boundaryData\";\n";
        out += "        fieldTableName          " + std::string(fieldName) + ";\n";
        out += "        mapFile                 upwindCell;\n";
        out += "        distanceFile            bandDistance;\n";
        if (fieldName == "U") out += "        convectionOrder         second;\n";
        out += "        allowTimeInterpolation  true;\n";
        out += "        timeInterpolationScheme cubic;\n";
        out += "        phi                     phi;\n";
        bcType = "resimInternalFace (mode-3 internal face, refined / coarsened window: the store's tables through the spatial recipe)";
        return true;
    };

    // Mesh refinement (optional)
    // The resim BC handles spatial interpolation automatically at runtime
    // when boundaryData resolution differs from mesh resolution
    if (refineLevel > 0)
    {
        Info<< nl << "========================================" << nl
            << "Applying mesh refinement (" << refineLevel << " levels)..." << nl
            << "========================================" << nl << endl;

        // Create a Time object for the extract case to properly manage the mesh
        // Split extractDir into rootPath and caseName for Time constructor
        fileName extractRootPath = extractDir.path();
        fileName extractCaseName = extractDir.name();

        Time extractTime
        (
            Time::controlDictName,
            extractRootPath,
            extractCaseName,
            false,  // enableFunctionObjects
            false   // enableLibs
        );

        // Set time to the initial field directory
        extractTime.setTime(readScalar(initialTimeDir), 0);

        // Load the mesh as fvMesh for field operations
        fvMesh refineMesh
        (
            IOobject
            (
                fvMesh::defaultRegion,
                extractTime.constant(),
                extractTime,
                IOobject::MUST_READ
            )
        );

        label originalNCells = refineMesh.nCells();
        Info<< "  Original mesh: " << originalNCells << " cells, "
            << refineMesh.nFaces() << " faces" << endl;

        // Read original field values before refinement
        // We'll map these to the refined mesh using addedCells()
        Info<< "  Reading original field values..." << endl;

        // Discover fields in initial time directory
        fileNameList fieldFiles = readDir(extractDir / initialTimeDir, fileName::FILE);

        // Store original internal field values and dimensions
        HashTable<scalarField> origScalarFields;
        HashTable<vectorField> origVectorFields;
        HashTable<dimensionSet> scalarDimensions;
        HashTable<dimensionSet> vectorDimensions;

        for (const fileName& fieldFile : fieldFiles)
        {
            if (fieldFile.ends_with("~") || fieldFile == "uniform")
            {
                continue;
            }

            fileName fieldPath = extractDir / initialTimeDir / fieldFile;

            // Read file header to determine type
            // Use IOobject to properly read just the header
            IOobject fieldIO
            (
                fieldFile,
                extractTime.timeName(),
                refineMesh,
                IOobject::MUST_READ,
                IOobject::NO_WRITE
            );

            if (!fieldIO.typeHeaderOk<IOobject>(false))
            {
                continue;
            }

            word fieldClass = fieldIO.headerClassName();

            if (fieldClass == "volScalarField")
            {
                IOobject sfIO
                (
                    fieldFile,
                    extractTime.timeName(),
                    refineMesh,
                    IOobject::MUST_READ,
                    IOobject::NO_WRITE
                );

                if (sfIO.typeHeaderOk<volScalarField>(false))
                {
                    volScalarField sf(sfIO, refineMesh);
                    origScalarFields.insert(fieldFile, sf.primitiveField());
                    scalarDimensions.insert(fieldFile, sf.dimensions());
                    Info<< "    Read scalar field: " << fieldFile
                        << " (" << sf.size() << " values)" << endl;
                }
            }
            else if (fieldClass == "volVectorField")
            {
                IOobject vfIO
                (
                    fieldFile,
                    extractTime.timeName(),
                    refineMesh,
                    IOobject::MUST_READ,
                    IOobject::NO_WRITE
                );

                if (vfIO.typeHeaderOk<volVectorField>(false))
                {
                    volVectorField vf(vfIO, refineMesh);
                    origVectorFields.insert(fieldFile, vf.primitiveField());
                    vectorDimensions.insert(fieldFile, vf.dimensions());
                    Info<< "    Read vector field: " << fieldFile
                        << " (" << vf.size() << " values)" << endl;
                }
            }
        }

        // Build cumulative cell mapping: newCell -> originalCell
        // Start with identity mapping
        labelList newToOrig = identity(originalNCells);

        // Apply refinement N times, updating the mapping each time
        for (label level = 1; level <= refineLevel; ++level)
        {
            Info<< "  Refinement level " << level << "/" << refineLevel << "..." << endl;

            label nCellsBefore = refineMesh.nCells();

            // Select all cells for refinement
            labelList refCells = identity(nCellsBefore);

            // Build refinement dictionary for 3D uniform refinement
            dictionary refineDict;

            if (refineMesh.nGeometricD() == 3)
            {
                // 3D case - refine all directions
                wordList directions(3);
                directions[0] = "tan1";
                directions[1] = "tan2";
                directions[2] = "normal";
                refineDict.add("directions", directions);
                refineDict.add("useHexTopology", "true");
            }
            else
            {
                // 2D case - determine which directions to refine
                const Vector<label> dirs(refineMesh.geometricD());
                wordList directions(2);

                if (dirs.x() == -1)
                {
                    directions[0] = "tan2";
                    directions[1] = "normal";
                }
                else if (dirs.y() == -1)
                {
                    directions[0] = "tan1";
                    directions[1] = "normal";
                }
                else
                {
                    directions[0] = "tan1";
                    directions[1] = "tan2";
                }

                refineDict.add("directions", directions);
                refineDict.add("useHexTopology", "false");
            }

            refineDict.add("coordinateSystem", "global");

            dictionary coeffsDict;
            coeffsDict.add("tan1", vector(1, 0, 0));
            coeffsDict.add("tan2", vector(0, 1, 0));
            refineDict.add("globalCoeffs", coeffsDict);

            refineDict.add("geometricCut", "false");
            refineDict.add("writeMesh", "false");

            // Apply refinement
            multiDirRefinement multiRef(refineMesh, refCells, refineDict);

            // Get the cell mapping: oldCell -> list of new cells (children)
            const labelListList& addedCells = multiRef.addedCells();

            // Update newToOrig mapping for the new cells
            // addedCells[oldCelli] contains the children of oldCelli
            // Each child should map to the same original cell as oldCelli
            label nCellsAfter = refineMesh.nCells();
            labelList updatedNewToOrig(nCellsAfter);

            forAll(addedCells, oldCelli)
            {
                const labelList& children = addedCells[oldCelli];
                label origCelli = newToOrig[oldCelli];

                if (children.size() > 0)
                {
                    // Cell was refined - all children map to the same original
                    for (label childCelli : children)
                    {
                        updatedNewToOrig[childCelli] = origCelli;
                    }
                }
                else
                {
                    // Cell was not refined - keep same mapping
                    updatedNewToOrig[oldCelli] = origCelli;
                }
            }

            newToOrig = updatedNewToOrig;

            Info<< "    Mesh now has " << nCellsAfter << " cells" << endl;
        }

        // Write the refined mesh (overwrite)
        refineMesh.setInstance(extractTime.constant());
        refineMesh.write();

        Info<< nl << "  Mapping fields to refined mesh (piecewise constant)..." << endl;

        // Map fields using newToOrig mapping (conservative piecewise constant)
        label finalNCells = refineMesh.nCells();

        // Map and write scalar fields
        forAllConstIters(origScalarFields, iter)
        {
            const word& fieldName = iter.key();
            const scalarField& origField = iter.val();

            // Create mapped field
            scalarField mappedField(finalNCells);
            forAll(mappedField, celli)
            {
                mappedField[celli] = origField[newToOrig[celli]];
            }

            // Create new field with zeroGradient BC (same as was written initially)
            volScalarField sf
            (
                IOobject
                (
                    fieldName,
                    extractTime.timeName(),
                    refineMesh,
                    IOobject::NO_READ,
                    IOobject::AUTO_WRITE
                ),
                refineMesh,
                dimensionedScalar(fieldName, scalarDimensions[fieldName], 0),
                zeroGradientFvPatchScalarField::typeName
            );

            // Set internal field
            sf.primitiveFieldRef() = mappedField;
            sf.correctBoundaryConditions();
            sf.write();

            Info<< "    Mapped: " << fieldName << " (scalar, "
                << origField.size() << " -> " << mappedField.size() << " cells)" << endl;
        }

        // Map and write vector fields
        forAllConstIters(origVectorFields, iter)
        {
            const word& fieldName = iter.key();
            const vectorField& origField = iter.val();

            // Create mapped field
            vectorField mappedField(finalNCells);
            forAll(mappedField, celli)
            {
                mappedField[celli] = origField[newToOrig[celli]];
            }

            // Create new field with zeroGradient BC (same as was written initially)
            volVectorField vf
            (
                IOobject
                (
                    fieldName,
                    extractTime.timeName(),
                    refineMesh,
                    IOobject::NO_READ,
                    IOobject::AUTO_WRITE
                ),
                refineMesh,
                dimensionedVector(fieldName, vectorDimensions[fieldName], Zero),
                zeroGradientFvPatchVectorField::typeName
            );

            // Set internal field
            vf.primitiveFieldRef() = mappedField;
            vf.correctBoundaryConditions();
            vf.write();

            Info<< "    Mapped: " << fieldName << " (vector, "
                << origField.size() << " -> " << mappedField.size() << " cells)" << endl;
        }

        Info<< nl << "  Mesh refinement complete." << nl
            << "  Final mesh: " << refineMesh.nCells() << " cells, "
            << refineMesh.nFaces() << " faces" << nl
            << "  Fields mapped using piecewise constant interpolation (conservative)." << nl
            << "  The resim BC will interpolate boundaryData" << nl
            << "  to the finer mesh faces using barycentric interpolation." << nl << endl;

        // Re-apply boundary conditions after refinement
        // The mapped fields were written with zeroGradient, now apply proper BCs
        Info<< "  Re-applying boundary conditions after refinement..." << endl;

        for (const word& fieldName : initialFields)
        {
            fileName fieldPath = extractDir / initialTimeDir / fieldName;
            if (!isFile(fieldPath)) continue;

            // Read the entire file
            std::ifstream ifs(fieldPath.c_str());
            std::ostringstream buffer;
            buffer << ifs.rdbuf();
            std::string content = buffer.str();
            ifs.close();

            // Determine field type from class in header
            word fieldType = "scalar";
            if (content.find("volVectorField") != std::string::npos)
            {
                fieldType = "vector";
            }

            // Check if field has time-varying BC data in boundaryData
            bool fieldInBoundaryData = boundaryDataFields.found(fieldName);

            // Find boundaryField section and replace
            std::string searchBoundary = "boundaryField";
            std::size_t boundaryPos = content.find(searchBoundary);

            if (boundaryPos != std::string::npos)
            {
                std::size_t bfBraceStart = content.find('{', boundaryPos);
                if (bfBraceStart != std::string::npos)
                {
                    // Binary-safe close-brace location (see the field-update
                    // step above): the last '}' in the file closes
                    // boundaryField; never brace-walk across binary blobs.
                    std::size_t bfLastBrace = content.rfind('}');
                    std::size_t bfBraceEnd =
                        (bfLastBrace == std::string::npos || bfLastBrace < bfBraceStart)
                      ? content.size()
                      : bfLastBrace + 1;

                    // Read source field BCs from the ASCII 0.orig file
                    std::map<std::string, std::string> origPatchBCs2;
                    {
                        fileName srcFieldPath =
                            sourceCase / "0.orig" / fieldName;
                        if (!isFile(srcFieldPath))
                            srcFieldPath = sourceCase / "0" / fieldName;
                        if (isFile(srcFieldPath))
                        {
                            std::ifstream sifs(srcFieldPath.c_str());
                            std::ostringstream sbuf;
                            sbuf << sifs.rdbuf();
                            std::string srcContent = sbuf.str();
                            sifs.close();

                            std::size_t bfPos =
                                srcContent.find("boundaryField");
                            if (bfPos != std::string::npos)
                            {
                                std::size_t srcBraceStart =
                                    srcContent.find('{', bfPos);
                                if (srcBraceStart != std::string::npos)
                                {
                                    int bCount = 1;
                                    std::size_t srcBraceEnd =
                                        srcBraceStart + 1;
                                    while (srcBraceEnd < srcContent.size()
                                           && bCount > 0)
                                    {
                                        if (srcContent[srcBraceEnd] == '{')
                                            bCount++;
                                        else if (srcContent[srcBraceEnd] == '}')
                                            bCount--;
                                        srcBraceEnd++;
                                    }
                                    std::string origBf = srcContent.substr(
                                        srcBraceStart + 1,
                                        srcBraceEnd - srcBraceStart - 2
                                    );

                                    std::size_t oPos = 0;
                                    while (oPos < origBf.size())
                                    {
                                        while (oPos < origBf.size()
                                               && std::isspace(origBf[oPos]))
                                            oPos++;
                                        if (oPos >= origBf.size()) break;
                                        std::size_t nameStart = oPos;
                                        while (oPos < origBf.size()
                                               && !std::isspace(origBf[oPos])
                                               && origBf[oPos] != '{')
                                            oPos++;
                                        std::string opName = origBf.substr(
                                            nameStart, oPos - nameStart
                                        );
                                        if (opName.empty()) break;
                                        std::size_t ob =
                                            origBf.find('{', oPos);
                                        if (ob == std::string::npos) break;
                                        ob++;
                                        int bc2 = 1;
                                        std::size_t cs = ob;
                                        while (ob < origBf.size()
                                               && bc2 > 0)
                                        {
                                            if (origBf[ob] == '{') bc2++;
                                            else if (origBf[ob] == '}')
                                                bc2--;
                                            ob++;
                                        }
                                        origPatchBCs2[opName] =
                                            origBf.substr(cs, ob - cs - 1);
                                        oPos = ob;
                                    }
                                }
                            }
                        }
                    }

                    std::string newBoundaryField = "boundaryField\n{\n";

                    // Write source boundary patches (wall, inlet, etc.)
                    // (v1.2: as on the unrefined window; the value
                    //  lists of the source cannot be carried to the refined
                    //  faces: start values are zeroed, others were refused)
                    {
                        const polyBoundaryMesh& subBm = refineMesh.boundaryMesh();
                        forAll(subBm, patchi)
                        {
                            const word& pName = subBm[patchi].name();
                            if (pName == "oldInternalFaces"
                                || (pName == "outlet" && (legacyMode || !patchGuard.sourceHas("outlet")))
                                || subBm[patchi].size() == 0)
                            {
                                continue;
                            }
                            newBoundaryField += "    " + pName + "\n    {\n";
                            std::string refinedKept;
                            if (patchGuard.cut(pName))
                            {
                                newBoundaryField += cutPatchEntry(fieldName, fieldType, pName);
                            }
                            else if
                            (
                                !legacyMode
                             && patchGuard.resampleEntry
                                (
                                    fieldName, pName, subBm[patchi].faceCentres(), subBm[patchi].faceAreas(),
                                    content.substr(0, content.find('}')).find("binary") != std::string::npos,
                                    refinedKept
                                )
                            )
                            {
                                // the entry written on the unrefined window, its value
                                // lists carried to the refined faces by the surface recipe
                                newBoundaryField += refinedKept;
                                newBoundaryField += "\n";
                            }
                            else if (origPatchBCs2.count(pName) > 0)
                            {
                                std::string keptEntry(origPatchBCs2[pName]);
                                if (!legacyMode)
                                {
                                    std::vector<resimPatchGuard::nuList> nuLists2;
                                    resimPatchGuard::extractNonuniform(keptEntry, false, nuLists2);
                                    patchGuard.keep
                                    (
                                        keptEntry, pName, fieldName, nuLists2, false,
                                        false, false, false
                                    );
                                }
                                newBoundaryField += keptEntry;
                                newBoundaryField += "\n";
                            }
                            else if (subBm[patchi].type() == "wall")
                            {
                                if (fieldType == "vector" && fieldName == "U")
                                {
                                    newBoundaryField += "        type            noSlip;\n";
                                }
                                else
                                {
                                    newBoundaryField += "        type            zeroGradient;\n";
                                }
                            }
                            else
                            {
                                newBoundaryField += "        type            zeroGradient;\n";
                            }
                            newBoundaryField += "    }\n";
                        }
                    }

                    newBoundaryField += "    oldInternalFaces\n    {\n";
                    word bcType;

                    if (m3WindowRimEntry(fieldName, fieldInBoundaryData, newBoundaryField, bcType))
                    {
                        // the internal-face rim, as on the same-mesh window
                    }
                    else if (useMode3BC && fieldName == "U")
                    {
                        // With -mode3BC: U uses resimValue with gradU reference gradient
                        newBoundaryField += "        type            resimValue;\n";
                        newBoundaryField += "        dataDir         \"constant/boundaryData\";\n";
                        newBoundaryField += "        fieldTableName  U;\n";
                        newBoundaryField += "        fixesValue      true;\n";
                        newBoundaryField += "        allowTimeInterpolation  true;\n";
                        newBoundaryField += "        timeInterpolationScheme cubic;\n";
                        newBoundaryField += "        useRefGrad      true;\n";
                        newBoundaryField += "        refGradFieldName gradU;\n";
                        newBoundaryField += "        lInf            " + mode3LInfStr + ";\n";
                        newBoundaryField += std::string("        outflowMemory   ") + (m3OutflowMemory ? "true" : "false") + ";\n";
                        newBoundaryField += m3RelativeFluxEntry();
                        newBoundaryField += "        value           uniform (0 0 0);\n";
                        bcType = "resimValue (mode-3)";
                    }
                    else if (useMode3BC && fieldName == "p")
                    {
                        // With -mode3BC: p uses resimPressure (Robin) with gradp
                        newBoundaryField += "        type            resimPressure;\n";
                        newBoundaryField += "        dataDir         \"constant/boundaryData\";\n";
                        newBoundaryField += "        pressureField   p;\n";
                        newBoundaryField += "        gradientField   gradp;\n";
                        newBoundaryField += "        blendingMode    fluxMagnitude;\n";
                        newBoundaryField += "        dirichletWeight 0.8;\n";
                        newBoundaryField += "        neumannWeight   0.8;\n";
                        newBoundaryField += "        transitionWidth 0.1;\n";
                        newBoundaryField += "        allowTimeInterpolation  true;\n";
                        newBoundaryField += "        timeInterpolationScheme cubic;\n";
                        newBoundaryField += "        value           uniform 0;\n";
                        bcType = "resimPressure (mode-3)";
                    }
                    else if (usePreciseBC && fieldName == "U")
                    {
                        newBoundaryField += "        type            resim;\n";
                        newBoundaryField += "        dataDir         \"constant/boundaryData\";\n";
                        newBoundaryField += "        fieldTableName  HbyA;\n";
                        newBoundaryField += "        fixesValue      true;\n";
                        newBoundaryField += "        allowTimeInterpolation  true;\n";
                        newBoundaryField += "        timeInterpolationScheme cubic;\n";
                        newBoundaryField += "        value           uniform (0 0 0);\n";
                        bcType = "resim (HbyA)";
                    }
                    else if (usePreciseBC && fieldName == "p")
                    {
                        newBoundaryField += "        type            resimPressure;\n";
                        newBoundaryField += "        dataDir         \"constant/boundaryData\";\n";
                        newBoundaryField += "        blendingMode    fluxMagnitude;\n";
                        newBoundaryField += "        dirichletWeight 0.8;\n";
                        newBoundaryField += "        neumannWeight   0.8;\n";
                        newBoundaryField += "        transitionWidth 0.1;\n";
                        newBoundaryField += "        allowTimeInterpolation  true;\n";
                        newBoundaryField += "        timeInterpolationScheme cubic;\n";
                        newBoundaryField += "        value           uniform 0;\n";
                        bcType = "resimPressure";
                    }
                    else if (fieldInBoundaryData)
                    {
                        if (fieldType == "vector")
                        {
                            if (useInletOutletBC)
                            {
                                newBoundaryField += "        type            resimInletOutlet;\n";
                                newBoundaryField += "        dataDir         \"constant/boundaryData\";\n";
                                newBoundaryField += "        phi             phi;\n";
                                newBoundaryField += "        allowTimeInterpolation  true;\n";
                                newBoundaryField += "        timeInterpolationScheme cubic;\n";
                                newBoundaryField += "        value           uniform (0 0 0);\n";
                                bcType = "resimInletOutlet";
                            }
                            else
                            {
                                newBoundaryField += "        type            resim;\n";
                                newBoundaryField += "        dataDir         \"constant/boundaryData\";\n";
                                newBoundaryField += "        fixesValue      true;\n";
                                newBoundaryField += resimTimeInterpEntry;
                                newBoundaryField += "        value           uniform (0 0 0);\n";
                                bcType = "resim";
                            }
                        }
                        else
                        {
                            if (useInletOutletBC)
                            {
                                newBoundaryField += "        type            zeroGradient;\n";
                                bcType = "zeroGradient";
                            }
                            else
                            {
                                newBoundaryField += "        type            resim;\n";
                                newBoundaryField += "        dataDir         \"constant/boundaryData\";\n";
                                newBoundaryField += "        fixesValue      true;\n";
                                newBoundaryField += resimTimeInterpEntry;
                                newBoundaryField += "        value           uniform 0;\n";
                                bcType = "resim";
                            }
                        }
                    }
                    else
                    {
                        newBoundaryField += "        type            zeroGradient;\n";
                        bcType = "zeroGradient";
                    }

                    newBoundaryField += "    }\n}";

                    content = content.substr(0, boundaryPos) + newBoundaryField + content.substr(bfBraceEnd);

                    std::ofstream ofs(fieldPath.c_str());
                    ofs << content;
                    ofs.close();

                    Info<< "    " << fieldName << " -> " << bcType << endl;
                }
            }
        }
    }

    if (coarsenLevel > 0)
    {
        Info<< nl << "========================================" << nl
            << "Applying mesh coarsening (" << coarsenLevel << " levels)..." << nl
            << "========================================" << nl << endl;

        // Create a Time object for the extract case to properly manage the mesh
        // Split extractDir into rootPath and caseName for Time constructor
        fileName extractRootPath = extractDir.path();
        fileName extractCaseName = extractDir.name();

        Time extractTime
        (
            Time::controlDictName,
            extractRootPath,
            extractCaseName,
            false,  // enableFunctionObjects
            false   // enableLibs
        );

        // Set time to the initial field directory
        extractTime.setTime(readScalar(initialTimeDir), 0);

        // Load the mesh
        fvMesh fineMesh
        (
            IOobject
            (
                fvMesh::defaultRegion,
                extractTime.constant(),
                extractTime,
                IOobject::MUST_READ
            )
        );

        label originalNCells = fineMesh.nCells();
        Info<< "  Original mesh: " << originalNCells << " cells, "
            << fineMesh.nFaces() << " faces" << endl;

        // Get bounding box
        const boundBox& bb = fineMesh.bounds();
        const vector span = bb.span();

        // Detect structured mesh dimensions by finding nx, ny, nz that:
        // 1. nx * ny * nz = nCells (exact)
        // 2. Cell aspect ratio (dx:dy:dz) matches bounding box ratio (span.x:span.y:span.z)
        //
        // For uniform cells: dx = span.x/nx, dy = span.y/ny, dz = span.z/nz
        // If cells are cubical: dx = dy = dz, so nx/span.x = ny/span.y = nz/span.z

        label nx = 0, ny = 0, nz = 0;
        bool foundDims = false;

        // Find all divisors of nCells and check which combination gives correct aspect ratios
        scalar bestError = GREAT;

        // Calculate expected ratios for uniform cells
        // If cell size is d: nx = span.x/d, ny = span.y/d, nz = span.z/d
        // So: nx/ny = span.x/span.y, nx/nz = span.x/span.z
        scalar ratioXY = span.x() / span.y();
        scalar ratioXZ = span.x() / span.z();

        Info<< "  Detecting structured mesh dimensions..." << nl
            << "    Cell count: " << originalNCells << nl
            << "    Box span: (" << span.x() << " " << span.y() << " " << span.z() << ")" << nl
            << "    Expected ratios nx/ny=" << ratioXY << " nx/nz=" << ratioXZ << endl;

        // Try all possible nx values (factors of nCells or divisors of ny*nz)
        for (label tryNx = 1; tryNx <= originalNCells && tryNx*tryNx*tryNx <= originalNCells*10; ++tryNx)
        {
            if (originalNCells % tryNx != 0) continue;

            label nyzProduct = originalNCells / tryNx;

            // For each nx, try ny values
            for (label tryNy = 1; tryNy <= nyzProduct && tryNy*tryNy <= nyzProduct*10; ++tryNy)
            {
                if (nyzProduct % tryNy != 0) continue;

                label tryNz = nyzProduct / tryNy;

                // Check aspect ratio error
                scalar actualRatioXY = scalar(tryNx) / scalar(tryNy);
                scalar actualRatioXZ = scalar(tryNx) / scalar(tryNz);

                scalar errorXY = mag(actualRatioXY - ratioXY) / ratioXY;
                scalar errorXZ = mag(actualRatioXZ - ratioXZ) / ratioXZ;
                scalar totalError = errorXY + errorXZ;

                if (totalError < bestError)
                {
                    bestError = totalError;
                    nx = tryNx;
                    ny = tryNy;
                    nz = tryNz;
                    foundDims = true;
                }

                // Perfect match (within tolerance)
                if (totalError < 0.01)
                {
                    break;
                }
            }

            if (bestError < 0.01) break;
        }

        if (false && (!foundDims || nx * ny * nz != originalNCells))   // brief 4: such a window is coarsened by groups (below)
        {
            FatalErrorInFunction
                << "Could not determine structured mesh dimensions." << nl
                << "Expected nx*ny*nz = " << originalNCells << nl
                << "Best found: nx=" << nx << " ny=" << ny << " nz=" << nz
                << " = " << nx*ny*nz << nl
                << "Mesh coarsening requires a structured hexahedral mesh." << nl
                << exit(FatalError);
        }

        if (bestError > 0.1)
        {
            WarningInFunction
                << "Structured mesh dimensions found but aspect ratio error is high: "
                << bestError*100 << "%" << nl
                << "This may indicate a non-uniform mesh." << endl;
        }

        Info<< "  Detected structured mesh: " << nx << " x " << ny << " x " << nz
            << " cells" << endl;

        // Read original field values before coarsening
        Info<< "  Reading original field values..." << endl;

        fileNameList fieldFiles = readDir(extractDir / initialTimeDir, fileName::FILE);

        HashTable<scalarField> origScalarFields;
        HashTable<vectorField> origVectorFields;

        for (const fileName& fieldFile : fieldFiles)
        {
            if (fieldFile.ends_with("~") || fieldFile == "uniform")
            {
                continue;
            }

            // Read header to determine field type
            IOobject fieldIO
            (
                fieldFile,
                extractTime.timeName(),
                fineMesh,
                IOobject::MUST_READ,
                IOobject::NO_WRITE
            );

            if (!fieldIO.typeHeaderOk<IOobject>(false))
            {
                continue;
            }

            word headerClassName = fieldIO.headerClassName();

            if (headerClassName == volScalarField::typeName)
            {
                volScalarField sf(fieldIO, fineMesh);
                origScalarFields.insert(fieldFile, sf.primitiveField());
                Info<< "    Read scalar field: " << fieldFile
                    << " (" << sf.size() << " values)" << endl;
            }
            else if (headerClassName == volVectorField::typeName)
            {
                volVectorField vf(fieldIO, fineMesh);
                origVectorFields.insert(fieldFile, vf.primitiveField());
                Info<< "    Read vector field: " << fieldFile
                    << " (" << vf.size() << " values)" << endl;
            }
        }

        // ---- brief 4 (2026-11-18): a window that is not a filled box (a cellZone of any shape, a box that turned with
        // a rotating mesh) cannot be rebuilt as a block of bricks: it is coarsened by groups of eight cells around
        // interior points (resimGroupCoarsen.H).  -coarsenGroup forces this path for a box window too.
        const scalar bbVolume = span.x()*span.y()*span.z();
        const scalar meshVolume = gSum(fineMesh.V().field());
        // v1.2: a box window whose cells are not of one size (the square cylinder's window, graded) gives no
        // nx x ny x nz from the ratios of its sides (34 x 20 x 34 there, 72 % off): the lattice below then left coarse
        // cells without a fine cell and divided 0 by 0 (SIGFPE).  Such a window is coarsened by groups as well.
        // -legacy keeps the 1.1 path.
        const bool groupMethod =
            args.found("coarsenGroup") || !foundDims || nx*ny*nz != originalNCells
         || mag(meshVolume - bbVolume) > 1e-6*bbVolume
         || (!legacyMode && bestError > 0.1);
        if (groupMethod)
        {
            const scalar minCos = args.getOrDefault<scalar>("coarsenMinCos", 0.9999);
            Info<< "  Coarsening by groups of eight cells (the window "
                << (mag(meshVolume - bbVolume) > 1e-6*bbVolume ? "does not fill its bounding box"
                  : (!foundDims || nx*ny*nz != originalNCells || (!legacyMode && bestError > 0.1))
                  ? "is a box whose cells are not of one size" : "is a box; -coarsenGroup")
                << ": volume " << meshVolume << ", bounding box " << bbVolume << "); boundary faces merge at cosine "
                << minCos << endl;
            for (label level = 1; level <= coarsenLevel; ++level)
            {
                Info<< "  Coarsening level " << level << "/" << coarsenLevel << "..." << endl;
                if (resimGroupCoarsen(fineMesh, origScalarFields, origVectorFields, minCos, Info) == 0)
                {
                    if (level == 1)
                    {
                        FatalErrorInFunction
                            << "-coarsenLevel: no group of eight hexahedra around an interior point in the window mesh"
                            << " (" << originalNCells << " cells): nothing to coarsen" << exit(FatalError);
                    }
                    break;
                }
            }
            Info<< "  Writing coarse mesh..." << endl;
            fineMesh.setInstance(extractTime.constant());
            fineMesh.write();
        }
        else
        {
        // Store original cell volumes for volume-weighted averaging
        const scalarField& cellVolumes = fineMesh.V();

        // Apply coarsening N times
        label currNx = nx;
        label currNy = ny;
        label currNz = nz;

        for (label level = 1; level <= coarsenLevel; ++level)
        {
            Info<< "  Coarsening level " << level << "/" << coarsenLevel << "..." << endl;

            // Calculate new dimensions (halved, ceiling for odd counts)
            // This gives asymmetric grouping at boundaries
            label newNx = (currNx + 1) / 2;  // ceil(currNx/2)
            label newNy = (currNy + 1) / 2;
            label newNz = (currNz + 1) / 2;

            if (newNx < 1) newNx = 1;
            if (newNy < 1) newNy = 1;
            if (newNz < 1) newNz = 1;

            Info<< "    " << currNx << "x" << currNy << "x" << currNz
                << " -> " << newNx << "x" << newNy << "x" << newNz << endl;

            // Build coarse-to-fine cell mapping with volume weights
            // coarseCelli -> list of (fineCelli, volume)
            label newNCells = newNx * newNy * newNz;
            labelListList coarseToFine(newNCells);
            List<scalarList> coarseToFineVols(newNCells);

            // Fine cell index: fi + currNx*(fj + currNy*fk)
            // Coarse cell index: ci + newNx*(cj + newNy*ck)
            // Fine cell (fi,fj,fk) maps to coarse cell (fi/2, fj/2, fk/2)

            // First level: the cells of the window mesh are NOT numbered i + nx*(j + ny*k) (a subset mesh keeps the
            // source's order), so every fine cell goes to the coarse cell that contains its centre.  Later levels
            // coarsen the structured numbering built here.  -legacy: the resimFoam v1.1 grouping by cell label at
            // the first level too (every coarse cell then averaged unrelated cells: 61 % deviation of the coarsened
            // replay against 15.8 % with the grouping by position; kept only so that v1.1 can be reproduced).
            if (level == 1 && !legacyMode)
            {
                const vectorField& fineCc = fineMesh.C().primitiveField();
                forAll(fineCc, fineCelli)
                {
                    const vector r(fineCc[fineCelli] - bb.min());
                    const label fi = min(max(label(r.x()/(span.x()/currNx)), label(0)), currNx - 1);
                    const label fj = min(max(label(r.y()/(span.y()/currNy)), label(0)), currNy - 1);
                    const label fk = min(max(label(r.z()/(span.z()/currNz)), label(0)), currNz - 1);
                    const label coarseCelli = fi/2 + newNx*(fj/2 + newNy*(fk/2));
                    coarseToFine[coarseCelli].append(fineCelli);
                    coarseToFineVols[coarseCelli].append(cellVolumes[fineCelli]);
                }
                // v1.2: a coarse cell without a fine cell means the window is not a uniform block of cells
                forAll(coarseToFine, coarseCelli)
                {
                    if (coarseToFine[coarseCelli].empty())
                    {
                        FatalErrorInFunction
                            << "-coarsenLevel: coarse cell " << coarseCelli << " of the " << currNx << " x " << currNy
                            << " x " << currNz << " lattice holds no cell of the window: the window is not a uniform"
                            << " block of cells; run with -coarsenGroup" << exit(FatalError);
                    }
                }
            }
            else
            for (label fk = 0; fk < currNz; ++fk)
            {
                label ck = fk / 2;
                for (label fj = 0; fj < currNy; ++fj)
                {
                    label cj = fj / 2;
                    for (label fi = 0; fi < currNx; ++fi)
                    {
                        label ci = fi / 2;

                        label fineCelli = fi + currNx*(fj + currNy*fk);
                        label coarseCelli = ci + newNx*(cj + newNy*ck);

                        coarseToFine[coarseCelli].append(fineCelli);
                        coarseToFineVols[coarseCelli].append(cellVolumes[fineCelli]);
                    }
                }
            }

            // Compute volume-weighted averaged fields
            // For equal-sized cells, this is just arithmetic mean
            forAllIters(origScalarFields, iter)
            {
                scalarField& field = iter.val();

                scalarField newField(newNCells, Zero);

                forAll(coarseToFine, coarseCelli)
                {
                    const labelList& fineCells = coarseToFine[coarseCelli];
                    const scalarList& vols = coarseToFineVols[coarseCelli];

                    scalar sumVol = 0;
                    scalar sumVal = 0;

                    forAll(fineCells, i)
                    {
                        sumVol += vols[i];
                        sumVal += vols[i] * field[fineCells[i]];
                    }

                    newField[coarseCelli] = sumVal / sumVol;
                }

                field = newField;
            }

            forAllIters(origVectorFields, iter)
            {
                vectorField& field = iter.val();

                vectorField newField(newNCells, Zero);

                forAll(coarseToFine, coarseCelli)
                {
                    const labelList& fineCells = coarseToFine[coarseCelli];
                    const scalarList& vols = coarseToFineVols[coarseCelli];

                    scalar sumVol = 0;
                    vector sumVal = Zero;

                    forAll(fineCells, i)
                    {
                        sumVol += vols[i];
                        sumVal += vols[i] * field[fineCells[i]];
                    }

                    newField[coarseCelli] = sumVal / sumVol;
                }

                field = newField;
            }

            currNx = newNx;
            currNy = newNy;
            currNz = newNz;
        }

        Info<< nl << "  Creating coarse mesh (" << currNx << "x" << currNy
            << "x" << currNz << " = " << currNx*currNy*currNz << " cells)..." << endl;

        // Create the coarse mesh directly using polyMesh
        // Points: (currNx+1) * (currNy+1) * (currNz+1) vertices
        label nPoints = (currNx+1) * (currNy+1) * (currNz+1);
        pointField coarsePoints(nPoints);

        scalar dx = span.x() / currNx;
        scalar dy = span.y() / currNy;
        scalar dz = span.z() / currNz;

        // Generate points
        label ptI = 0;
        for (label k = 0; k <= currNz; ++k)
        {
            for (label j = 0; j <= currNy; ++j)
            {
                for (label i = 0; i <= currNx; ++i)
                {
                    coarsePoints[ptI++] = point
                    (
                        bb.min().x() + i*dx,
                        bb.min().y() + j*dy,
                        bb.min().z() + k*dz
                    );
                }
            }
        }

        // Helper lambda to get point index
        auto ptIndex = [&](label i, label j, label k) -> label
        {
            return i + (currNx+1)*(j + (currNy+1)*k);
        };

        // Create cells (hexahedra)
        label nCells = currNx * currNy * currNz;
        cellShapeList cellShapes(nCells);

        const cellModel& hex = cellModel::ref(cellModel::HEX);

        label cellI = 0;
        for (label k = 0; k < currNz; ++k)
        {
            for (label j = 0; j < currNy; ++j)
            {
                for (label i = 0; i < currNx; ++i)
                {
                    // Hex vertices in OpenFOAM order
                    labelList hexVerts(8);
                    hexVerts[0] = ptIndex(i, j, k);
                    hexVerts[1] = ptIndex(i+1, j, k);
                    hexVerts[2] = ptIndex(i+1, j+1, k);
                    hexVerts[3] = ptIndex(i, j+1, k);
                    hexVerts[4] = ptIndex(i, j, k+1);
                    hexVerts[5] = ptIndex(i+1, j, k+1);
                    hexVerts[6] = ptIndex(i+1, j+1, k+1);
                    hexVerts[7] = ptIndex(i, j+1, k+1);

                    cellShapes[cellI++] = cellShape(hex, hexVerts);
                }
            }
        }

        // Create boundary patches - for resim subset mesh, there's
        // typically a single "oldInternalFaces" patch that contains ALL boundary
        // faces (all 6 sides of the box). Generate all boundary faces for this patch.
        const polyBoundaryMesh& oldBoundary = fineMesh.boundaryMesh();

        faceListList boundaryFaces(oldBoundary.size());
        wordList patchNames(oldBoundary.size());
        wordList patchTypes(oldBoundary.size());

        forAll(oldBoundary, patchI)
        {
            patchNames[patchI] = oldBoundary[patchI].name();
            patchTypes[patchI] = oldBoundary[patchI].type();

            if (oldBoundary[patchI].size() > 0)
            {
                DynamicList<face> patchFaces;

                // For "oldInternalFaces" patch (or any patch that wraps the whole
                // extraction box), generate ALL 6 boundary faces
                // This is needed because the averaging of face normals would cancel
                // when opposite faces are included in the same patch

                // xMin faces
                for (label k = 0; k < currNz; ++k)
                {
                    for (label j = 0; j < currNy; ++j)
                    {
                        face f(4);
                        f[0] = ptIndex(0, j, k);
                        f[1] = ptIndex(0, j, k+1);
                        f[2] = ptIndex(0, j+1, k+1);
                        f[3] = ptIndex(0, j+1, k);
                        patchFaces.append(f);
                    }
                }

                // xMax faces
                for (label k = 0; k < currNz; ++k)
                {
                    for (label j = 0; j < currNy; ++j)
                    {
                        face f(4);
                        f[0] = ptIndex(currNx, j, k);
                        f[1] = ptIndex(currNx, j+1, k);
                        f[2] = ptIndex(currNx, j+1, k+1);
                        f[3] = ptIndex(currNx, j, k+1);
                        patchFaces.append(f);
                    }
                }

                // yMin faces
                for (label k = 0; k < currNz; ++k)
                {
                    for (label i = 0; i < currNx; ++i)
                    {
                        face f(4);
                        f[0] = ptIndex(i, 0, k);
                        f[1] = ptIndex(i+1, 0, k);
                        f[2] = ptIndex(i+1, 0, k+1);
                        f[3] = ptIndex(i, 0, k+1);
                        patchFaces.append(f);
                    }
                }

                // yMax faces
                for (label k = 0; k < currNz; ++k)
                {
                    for (label i = 0; i < currNx; ++i)
                    {
                        face f(4);
                        f[0] = ptIndex(i, currNy, k);
                        f[1] = ptIndex(i, currNy, k+1);
                        f[2] = ptIndex(i+1, currNy, k+1);
                        f[3] = ptIndex(i+1, currNy, k);
                        patchFaces.append(f);
                    }
                }

                // zMin faces
                for (label j = 0; j < currNy; ++j)
                {
                    for (label i = 0; i < currNx; ++i)
                    {
                        face f(4);
                        f[0] = ptIndex(i, j, 0);
                        f[1] = ptIndex(i, j+1, 0);
                        f[2] = ptIndex(i+1, j+1, 0);
                        f[3] = ptIndex(i+1, j, 0);
                        patchFaces.append(f);
                    }
                }

                // zMax faces
                for (label j = 0; j < currNy; ++j)
                {
                    for (label i = 0; i < currNx; ++i)
                    {
                        face f(4);
                        f[0] = ptIndex(i, j, currNz);
                        f[1] = ptIndex(i+1, j, currNz);
                        f[2] = ptIndex(i+1, j+1, currNz);
                        f[3] = ptIndex(i, j+1, currNz);
                        patchFaces.append(f);
                    }
                }

                boundaryFaces[patchI] = patchFaces;
            }
        }

        // Create empty physical types list (same size as patches)
        wordList boundaryPatchPhysicalTypes(oldBoundary.size(), word::null);

        // Create the polyMesh
        polyMesh coarseMesh
        (
            IOobject
            (
                polyMesh::defaultRegion,
                extractTime.constant(),
                extractTime,
                IOobject::NO_READ,
                IOobject::AUTO_WRITE
            ),
            std::move(coarsePoints),
            cellShapes,
            boundaryFaces,
            patchNames,
            patchTypes,
            "defaultFaces",
            polyPatch::typeName,
            boundaryPatchPhysicalTypes,
            false  // syncPar
        );

        // Write the coarse mesh
        Info<< "  Writing coarse mesh..." << endl;
        coarseMesh.write();
        }   // box path

        // Now create fvMesh from the written polyMesh to write fields
        fvMesh coarseFvMesh
        (
            IOobject
            (
                fvMesh::defaultRegion,
                extractTime.constant(),
                extractTime,
                IOobject::MUST_READ
            )
        );

        Info<< nl << "  Writing mapped fields..." << endl;

        // Write scalar fields
        forAllConstIters(origScalarFields, iter)
        {
            const word& fieldName = iter.key();
            const scalarField& mappedField = iter.val();

            // Read original field to get BC structure and dimensions
            fileName origFieldPath = extractDir / initialTimeDir / fieldName;
            // (the field file may be binary: read it as the field reader does, not as an ASCII dictionary)
            const dictionary origFieldDict
            (
                localIOdictionary::readContents
                (
                    IOobject
                    (
                        fieldName,
                        extractTime.timeName(),
                        fineMesh,
                        IOobject::MUST_READ,
                        IOobject::NO_WRITE,
                        IOobject::NO_REGISTER
                    ),
                    volScalarField::typeName
                )
            );

            // Determine dimensions based on field name (common CFD fields)
            // Use helper lambda to create properly dimensioned field
            auto createScalarField = [&](const dimensionSet& dims) -> volScalarField
            {
                return volScalarField
                (
                    IOobject
                    (
                        fieldName,
                        extractTime.timeName(),
                        coarseFvMesh,
                        IOobject::NO_READ,
                        IOobject::AUTO_WRITE
                    ),
                    coarseFvMesh,
                    dimensionedScalar(fieldName, dims, Zero)
                );
            };

            // Create field with appropriate dimensions
            autoPtr<volScalarField> sfPtr;
            if (fieldName == "nut" || fieldName == "nuTilda" || fieldName == "nuEff")
            {
                sfPtr.reset(new volScalarField(createScalarField(dimensionSet(0, 2, -1, 0, 0, 0, 0))));
            }
            else if (fieldName == "p" || fieldName == "p_rgh")
            {
                sfPtr.reset(new volScalarField(createScalarField(dimensionSet(0, 2, -2, 0, 0, 0, 0))));
            }
            else if (fieldName == "k")
            {
                sfPtr.reset(new volScalarField(createScalarField(dimensionSet(0, 2, -2, 0, 0, 0, 0))));
            }
            else if (fieldName == "epsilon")
            {
                sfPtr.reset(new volScalarField(createScalarField(dimensionSet(0, 2, -3, 0, 0, 0, 0))));
            }
            else if (fieldName == "omega")
            {
                sfPtr.reset(new volScalarField(createScalarField(dimensionSet(0, 0, -1, 0, 0, 0, 0))));
            }
            else
            {
                sfPtr.reset(new volScalarField(createScalarField(dimless)));
            }

            volScalarField& sf = sfPtr();

            // Set internal field
            sf.primitiveFieldRef() = mappedField;

            // Write field manually to preserve original BC structure
            fileName fieldPath = extractDir / initialTimeDir / fieldName;
            OFstream os(fieldPath);
            if (!legacyMode) os.precision(17);   // -legacy: the default precision, as resimFoam v1.1

            os  << "/*--------------------------------*- C++ -*----------------------------------*\\" << nl
                << "| =========                 |                                                 |" << nl
                << "| \\\\      /  F ield         | OpenFOAM: The Open Source CFD Toolbox           |" << nl
                << "|  \\\\    /   O peration     | Version:  " << word(Foam::foamVersion::version) << "                                  |" << nl
                << "|   \\\\  /    A nd           | Website:  www.openfoam.com                      |" << nl
                << "|    \\\\/     M anipulation  |                                                 |" << nl
                << "\\*---------------------------------------------------------------------------*/" << nl
                << "FoamFile" << nl
                << "{" << nl
                << "    version     2.0;" << nl
                << "    format      ascii;" << nl
                << "    arch        \"LSB;label=32;scalar=64\";" << nl
                << "    class       volScalarField;" << nl
                << "    location    \"" << initialTimeDir << "\";" << nl
                << "    object      " << fieldName << ";" << nl
                << "}" << nl
                << "// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //" << nl
                << nl
                << "dimensions      " << sf.dimensions() << ";" << nl
                << nl
                << "internalField   nonuniform List<scalar>" << nl
                << mappedField.size() << nl
                << "(" << nl;

            forAll(mappedField, i)
            {
                os << mappedField[i] << nl;
            }
            os  << ")" << nl
                << ";" << nl
                << nl
                << "boundaryField" << nl
                << "{" << nl;

            // Copy BC from original field
            const dictionary& bfDict = origFieldDict.subDict("boundaryField");
            forAll(sf.boundaryField(), patchI)
            {
                const word& patchName = coarseFvMesh.boundary()[patchI].name();
                os << "    " << patchName << nl << "    {" << nl;
                std::string rimEntry;
                word rimType;
                if
                (
                    patchName == "oldInternalFaces"
                 && m3WindowRimEntry(fieldName, boundaryDataFields.found(fieldName), rimEntry, rimType)
                )
                {
                    // the internal-face rim, as on the same-mesh window
                    os << rimEntry.c_str();
                }
                else if (bfDict.found(patchName))
                {
                    const dictionary& patchDict = bfDict.subDict(patchName);
                    const labelUList& pfc = coarseFvMesh.boundary()[patchI].faceCells();
                    for (const entry& e : patchDict)
                    {
                        // a list of the fine patch does not fit the coarse patch: the patch value is rebuilt from
                        // the coarsened cells beside the faces, any other per-face list is dropped (the condition
                        // recomputes it at the first step)
                        bool isList = false;
                        if (e.isStream())
                        {
                            const ITstream& es = e.stream();
                            isList = (es.size() >= 1 && es[0].isWord() && es[0].wordToken() == "nonuniform");
                        }
                        if (isList)
                        {
                            // v1.2: a list of a patch kept from the source is carried to the coarse faces
                            // (the mean of the fine faces of each coarse face, the window's surface recipe)
                            bool carried = false;
                            if (!legacyMode && patchName != "oldInternalFaces")
                            {
                                const scalarField fine(e.keyword(), patchDict, mesh.boundaryMesh()[patchName].size());
                                const std::vector<double> src(fine.cdata(), fine.cdata() + fine.size());
                                std::vector<double> dst;
                                const polyPatch& cpp = coarseFvMesh.boundaryMesh()[patchI];
                                if (patchGuard.resample(patchName, src, 1, cpp.faceCentres(), cpp.faceAreas(), dst))
                                {
                                    os  << "        " << e.keyword() << "           "
                                        << resimPatchGuard::listText("scalar", 1, dst, false).c_str() << nl;
                                    carried = true;
                                }
                            }
                            if (!carried && e.keyword() == "value")
                            {
                                os << "        value           nonuniform List<scalar> " << pfc.size() << "(";
                                forAll(pfc, fi) os << mappedField[pfc[fi]] << " ";
                                os << ");" << nl;
                            }
                            continue;
                        }
                        os << "        " << e << nl;
                    }
                }
                else
                {
                    os << "        type            zeroGradient;" << nl;
                }
                os << "    }" << nl;
            }
            os << "}" << nl << nl
               << "// ************************************************************************* //" << nl;

            Info<< "    Mapped: " << fieldName << " (scalar, "
                << originalNCells << " -> " << mappedField.size() << " cells)" << endl;
        }

        // Write vector fields
        forAllConstIters(origVectorFields, iter)
        {
            const word& fieldName = iter.key();
            const vectorField& mappedField = iter.val();

            // Read original field to get dimensions
            fileName origFieldPath = extractDir / initialTimeDir / fieldName;
            // (the field file may be binary: read it as the field reader does, not as an ASCII dictionary)
            const dictionary origFieldDict
            (
                localIOdictionary::readContents
                (
                    IOobject
                    (
                        fieldName,
                        extractTime.timeName(),
                        fineMesh,
                        IOobject::MUST_READ,
                        IOobject::NO_WRITE,
                        IOobject::NO_REGISTER
                    ),
                    volVectorField::typeName
                )
            );

            // Use helper lambda to create properly dimensioned vector field
            auto createVectorField = [&](const dimensionSet& dims) -> volVectorField
            {
                return volVectorField
                (
                    IOobject
                    (
                        fieldName,
                        extractTime.timeName(),
                        coarseFvMesh,
                        IOobject::NO_READ,
                        IOobject::AUTO_WRITE
                    ),
                    coarseFvMesh,
                    dimensionedVector(fieldName, dims, Zero)
                );
            };

            // Create field with appropriate dimensions (velocity m/s for U)
            autoPtr<volVectorField> vfPtr;
            if (fieldName == "U" || fieldName == "U_0")
            {
                vfPtr.reset(new volVectorField(createVectorField(dimensionSet(0, 1, -1, 0, 0, 0, 0))));
            }
            else
            {
                vfPtr.reset(new volVectorField(createVectorField(dimless)));
            }

            volVectorField& vf = vfPtr();
            vf.primitiveFieldRef() = mappedField;

            // Write field manually to preserve original BC structure
            fileName fieldPath = extractDir / initialTimeDir / fieldName;
            OFstream os(fieldPath);
            if (!legacyMode) os.precision(17);   // -legacy: the default precision, as resimFoam v1.1

            os  << "/*--------------------------------*- C++ -*----------------------------------*\\" << nl
                << "| =========                 |                                                 |" << nl
                << "| \\\\      /  F ield         | OpenFOAM: The Open Source CFD Toolbox           |" << nl
                << "|  \\\\    /   O peration     | Version:  " << word(Foam::foamVersion::version) << "                                  |" << nl
                << "|   \\\\  /    A nd           | Website:  www.openfoam.com                      |" << nl
                << "|    \\\\/     M anipulation  |                                                 |" << nl
                << "\\*---------------------------------------------------------------------------*/" << nl
                << "FoamFile" << nl
                << "{" << nl
                << "    version     2.0;" << nl
                << "    format      ascii;" << nl
                << "    arch        \"LSB;label=32;scalar=64\";" << nl
                << "    class       volVectorField;" << nl
                << "    location    \"" << initialTimeDir << "\";" << nl
                << "    object      " << fieldName << ";" << nl
                << "}" << nl
                << "// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //" << nl
                << nl
                << "dimensions      " << vf.dimensions() << ";" << nl
                << nl
                << "internalField   nonuniform List<vector>" << nl
                << mappedField.size() << nl
                << "(" << nl;

            forAll(mappedField, i)
            {
                os << mappedField[i] << nl;
            }
            os  << ")" << nl
                << ";" << nl
                << nl
                << "boundaryField" << nl
                << "{" << nl;

            // Copy BC from original field
            const dictionary& bfDict = origFieldDict.subDict("boundaryField");
            forAll(vf.boundaryField(), patchI)
            {
                const word& patchName = coarseFvMesh.boundary()[patchI].name();
                os << "    " << patchName << nl << "    {" << nl;
                std::string rimEntry;
                word rimType;
                if
                (
                    patchName == "oldInternalFaces"
                 && m3WindowRimEntry(fieldName, boundaryDataFields.found(fieldName), rimEntry, rimType)
                )
                {
                    // the internal-face rim, as on the same-mesh window
                    os << rimEntry.c_str();
                }
                else if (bfDict.found(patchName))
                {
                    const dictionary& patchDict = bfDict.subDict(patchName);
                    const labelUList& pfc = coarseFvMesh.boundary()[patchI].faceCells();
                    for (const entry& e : patchDict)
                    {
                        // a list of the fine patch does not fit the coarse patch: the patch value is rebuilt from
                        // the coarsened cells beside the faces, any other per-face list is dropped (the condition
                        // recomputes it at the first step)
                        bool isList = false;
                        if (e.isStream())
                        {
                            const ITstream& es = e.stream();
                            isList = (es.size() >= 1 && es[0].isWord() && es[0].wordToken() == "nonuniform");
                        }
                        if (isList)
                        {
                            // v1.2: as for the scalar fields
                            bool carried = false;
                            if (!legacyMode && patchName != "oldInternalFaces")
                            {
                                const vectorField fine(e.keyword(), patchDict, mesh.boundaryMesh()[patchName].size());
                                std::vector<double> src(size_t(3)*size_t(fine.size()));
                                forAll(fine, fi)
                                {
                                    src[3*size_t(fi)] = fine[fi].x();
                                    src[3*size_t(fi) + 1] = fine[fi].y();
                                    src[3*size_t(fi) + 2] = fine[fi].z();
                                }
                                std::vector<double> dst;
                                const polyPatch& cpp = coarseFvMesh.boundaryMesh()[patchI];
                                if (patchGuard.resample(patchName, src, 3, cpp.faceCentres(), cpp.faceAreas(), dst))
                                {
                                    os  << "        " << e.keyword() << "           "
                                        << resimPatchGuard::listText("vector", 3, dst, false).c_str() << nl;
                                    carried = true;
                                }
                            }
                            if (!carried && e.keyword() == "value")
                            {
                                os << "        value           nonuniform List<vector> " << pfc.size() << "(";
                                forAll(pfc, fi) os << mappedField[pfc[fi]] << " ";
                                os << ");" << nl;
                            }
                            continue;
                        }
                        os << "        " << e << nl;
                    }
                }
                else
                {
                    os << "        type            zeroGradient;" << nl;
                }
                os << "    }" << nl;
            }
            os << "}" << nl << nl
               << "// ************************************************************************* //" << nl;

            Info<< "    Mapped: " << fieldName << " (vector, "
                << originalNCells << " -> " << mappedField.size() << " cells)" << endl;
        }

        Info<< nl << "  Mesh coarsening complete." << nl
            << "  Final mesh: " << coarseFvMesh.nCells() << " cells, "
            << coarseFvMesh.nFaces() << " faces" << nl
            << "  Fields mapped using volume-weighted averaging (conservative)." << nl
            << "  The rim condition takes the store's tables through the spatial recipe" << nl
            << "  (averaging over the source faces of each coarse face)." << nl << endl;
    }

    // ---- brief 4 (2026-11-18): a window that moves as ONE rigid body (a single solid-body motion entry of the source
    // holds every window cell) and was built on the source's start-time points.  The replay solvers need, as the
    // source has: constant/polyMesh/points = the points at time zero (the reference of the solid-body motion),
    // <start>/polyMesh/points = the points at the window start, and the motion's cellZone.  Done here, after any
    // refinement or coarsening, on the final mesh:
    //   <start>/polyMesh/points  <- the window points as built (start position);
    //   constant/polyMesh/points <- the same points taken back with the inverse of the motion's transformation at
    //                               the window start (solidBodyMotionSolver: points(t) = T(t) points(0));
    //   constant/polyMesh/cellZones: the motion's zone = every cell of the window (other zones kept).
    if (windowMovesFlag)
    {
        if (rigidT.size() == 1 && rigidFull[0] && !rigidOther && rigidStartPoints)
        {
            Time wTime(Time::controlDictName, extractDir.path(), extractDir.name(), false, false);
            polyMesh wMesh(IOobject(polyMesh::defaultRegion, wTime.constant(), wTime, IOobject::MUST_READ));
            const fileName cDir(extractDir/"constant"/polyMesh::meshSubDir);
            const fileName sDir(extractDir/initialTimeDir/polyMesh::meshSubDir);
            mkDir(sDir);
            const word ptsName(isFile(cDir/"points") ? "points" : "points.gz");
            cp(cDir/ptsName, sDir/ptsName);
            pointIOField pts
            (
                IOobject
                (
                    "points", wTime.constant(), polyMesh::meshSubDir, wTime,
                    IOobject::MUST_READ, IOobject::NO_WRITE, IOobject::NO_REGISTER
                )
            );
            const septernion& T = rigidT[0];
            scalar dmax = 0;
            forAll(pts, i)
            {
                const point q(T.invTransformPoint(pts[i]));
                dmax = max(dmax, mag(q - pts[i]));
                pts[i] = q;
            }
            pts.write();
            Info<< nl << "Rigidly moving window: " << pts.size() << " points -- the start position written to "
                << initialTimeDir << "/polyMesh/points, constant/polyMesh/points taken back to time zero"
                << " (largest displacement " << dmax << " m)" << endl;
            if (!rigidZone[0].empty())
            {
                const cellZoneMesh& czm = wMesh.cellZones();
                label nz = 1;
                forAll(czm, zi) if (czm[zi].name() != rigidZone[0]) ++nz;
                OFstream czOs(cDir/"cellZones");
                czOs << "FoamFile\n{\n    version     2.0;\n    format      ascii;\n    class       regIOobject;\n"
                     << "    location    \"constant/polyMesh\";\n    object      cellZones;\n}\n\n";
                czOs << nz << nl << "(" << nl;
                forAll(czm, zi)
                {
                    if (czm[zi].name() == rigidZone[0]) continue;
                    czOs << czm[zi].name() << nl << "{" << nl << "    type cellZone;" << nl
                         << "    cellLabels List<label>" << nl << "    " << czm[zi].size() << nl << "    (" << nl;
                    for (const label celli : czm[zi]) czOs << "        " << celli << nl;
                    czOs << "    );" << nl << "}" << nl;
                }
                czOs << rigidZone[0] << nl << "{" << nl << "    type cellZone;" << nl
                     << "    cellLabels List<label>" << nl << "    " << wMesh.nCells() << nl << "    (" << nl;
                for (label celli = 0; celli < wMesh.nCells(); ++celli) czOs << "        " << celli << nl;
                czOs << "    );" << nl << "}" << nl << ")" << nl;
                Info<< "    cellZone " << rigidZone[0] << " of the motion: all " << wMesh.nCells()
                    << " window cells (constant/polyMesh/cellZones, " << nz << " zone(s))" << endl;
            }
        }
        else if
        (
            rigidT.size() == 1 && !rigidFull[0] && !rigidOther && !rigidZone[0].empty()
         && rigidZoneWinCells.size() == 1 && rigidZoneWinCells[0].size() > 0
        )
        {
            // v1.2: a FIXED window that holds a whole moving zone (resimExtract accepts it only when its cut
            // faces lie on stationary cells).  As above, for the cells of the zone alone: the window stands on the
            // source's points of the window start; constant/polyMesh/points gets the zone's points taken back to
            // time zero, <start>/polyMesh/points the points as built, constant/polyMesh/cellZones the zone.
            Time wTime(Time::controlDictName, extractDir.path(), extractDir.name(), false, false);
            polyMesh wMesh(IOobject(polyMesh::defaultRegion, wTime.constant(), wTime, IOobject::MUST_READ));
            if (wMesh.nCells() != rigidWinNCells)
            {
                FatalErrorInFunction
                    << "A window that holds a whole moving zone (" << rigidZone[0] << ") cannot be refined or coarsened"
                    << " by resimInit yet (" << rigidWinNCells << " cells extracted, " << wMesh.nCells()
                    << " in the window mesh): the zone of the motion would be lost." << exit(FatalError);
            }
            const labelList& zc = rigidZoneWinCells[0];
            bitSet zonePoint(wMesh.nPoints()), otherPoint(wMesh.nPoints());
            {
                bitSet inZ(wMesh.nCells());
                inZ.set(zc);
                forAll(wMesh.cellPoints(), celli)
                {
                    for (const label pi : wMesh.cellPoints()[celli]) (inZ.test(celli) ? zonePoint : otherPoint).set(pi);
                }
            }
            label nShared = 0;
            forAll(zonePoint, pi) if (zonePoint.test(pi) && otherPoint.test(pi)) ++nShared;
            if (nShared > 0)
            {
                FatalErrorInFunction
                    << "The moving zone " << rigidZone[0] << " shares " << nShared << " points with the stationary"
                    << " cells of the window: no sliding interface separates them." << exit(FatalError);
            }
            const fileName cDir(extractDir/"constant"/polyMesh::meshSubDir);
            scalar dmax = 0;
            if (rigidStartPoints)
            {
                const fileName sDir(extractDir/initialTimeDir/polyMesh::meshSubDir);
                mkDir(sDir);
                const word ptsName(isFile(cDir/"points") ? "points" : "points.gz");
                cp(cDir/ptsName, sDir/ptsName);
                pointIOField pts
                (
                    IOobject
                    (
                        "points", wTime.constant(), polyMesh::meshSubDir, wTime,
                        IOobject::MUST_READ, IOobject::NO_WRITE, IOobject::NO_REGISTER
                    )
                );
                const septernion& T = rigidT[0];
                forAll(pts, i)
                {
                    if (!zonePoint.test(i)) continue;
                    const point q(T.invTransformPoint(pts[i]));
                    dmax = max(dmax, mag(q - pts[i]));
                    pts[i] = q;
                }
                pts.write();
            }
            {
                const cellZoneMesh& czm = wMesh.cellZones();
                label nz = 1;
                forAll(czm, zi) if (czm[zi].name() != rigidZone[0]) ++nz;
                OFstream czOs(cDir/"cellZones");
                czOs << "FoamFile\n{\n    version     2.0;\n    format      ascii;\n    class       regIOobject;\n"
                     << "    location    \"constant/polyMesh\";\n    object      cellZones;\n}\n\n";
                czOs << nz << nl << "(" << nl;
                forAll(czm, zi)
                {
                    if (czm[zi].name() == rigidZone[0]) continue;
                    czOs << czm[zi].name() << nl << "{" << nl << "    type cellZone;" << nl
                         << "    cellLabels List<label>" << nl << "    " << czm[zi].size() << nl << "    (" << nl;
                    for (const label celli : czm[zi]) czOs << "        " << celli << nl;
                    czOs << "    );" << nl << "}" << nl;
                }
                czOs << rigidZone[0] << nl << "{" << nl << "    type cellZone;" << nl
                     << "    cellLabels List<label>" << nl << "    " << zc.size() << nl << "    (" << nl;
                for (const label celli : zc) czOs << "        " << celli << nl;
                czOs << "    );" << nl << "}" << nl << ")" << nl;
            }
            Info<< nl << "Fixed window with a moving zone inside: cellZone " << rigidZone[0] << " = " << zc.size()
                << " of the " << wMesh.nCells() << " window cells (constant/polyMesh/cellZones)";
            if (rigidStartPoints)
            {
                Info<< "; the start position written to " << initialTimeDir << "/polyMesh/points, the zone's points in"
                    << " constant/polyMesh/points taken back to time zero (largest displacement " << dmax << " m)";
            }
            else
            {
                Info<< "; the window was NOT built on the source's start-time points (-startTimePoints): its points"
                    << " are the source's constant points, right only for a window that starts at time zero";
            }
            Info<< endl;
        }
        else
        {
            Info<< nl << "NOTE: the window moves, but not as one rigid body on the start-time points ("
                << rigidT.size() << " solid-body motion entr" << (rigidT.size() == 1 ? "y" : "ies")
                << (rigidT.size() == 1 && !rigidFull[0] ? " that does not hold every window cell" : "")
                << (rigidOther ? ", another kind of mesh motion" : "")
                << (rigidStartPoints ? "" : ", the window was not built on the source's start-time points")
                << "): the zero-time points, the start-time points and the motion cellZone are left to the"
                << " case preparation" << endl;
        }
    }

    // v1.2: what the window keeps of the source's own boundary; stops
    // when a condition cannot be taken over (resimPatchGuard.H)
    patchGuard.finish();

    Info<< nl
        << "========================================" << nl
        << "Case initialization complete!" << nl
        << "========================================" << nl
        << nl
        << "Next steps:" << nl
        << "  1. (Optional) Adjust writeInterval in system/controlDict" << nl
        << "  2. Review boundary conditions in " << initialTimeDir << "/" << nl
        << "  3. Run the solver:" << nl
        << "     " << metadata.getOrDefault<word>("solver", "pimpleFoam") << nl;

    if (useGhostCells)
    {
        Info<< nl
            << "Ghost cell mode:" << nl
            << "  - Ghost cells will be overwritten from constant/boundaryData/ghostCells/" << nl
            << "  - oldInternalFaces patch is at the outer ghost boundary (zeroGradient)" << nl
            << "  - Original extraction boundary faces are internal (stencil preserved)" << nl
            << "  - Mode 2 as validated needs system/fvOptions with one" << nl
            << "    ResimBandConstraint per band field: U, p and every transported" << nl
            << "    turbulence field of the source (k, omega, nuTilda); see" << nl
            << "    tutorials/squareCylinderFace/resim/mode2-band/fvOptions-snippet.txt." << nl
            << "    resimInit does not write that file.  Without it pimpleFoamPrecise" << nl
            << "    overwrites only U and p of the band cells after each pressure" << nl
            << "    correction; k and omega of the band then run free." << nl;
    }

    Info<< nl;

    Info<< "End" << nl << endl;

    return 0;
}


// ************************************************************************* //
