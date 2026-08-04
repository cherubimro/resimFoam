/*---------------------------------------------------------------------------*\
  =========                 |
  \\      /  F ield         | resimFoam: 4D simulation-window reconstruction
   \\    /   O peration     | built on OpenFOAM
    \\  /    A nd           | https://dev.cs.upt.ro/alin.anton/resimFoam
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
        -mode3BC            Write the production mode-3 rim BCs directly on
                            oldInternalFaces: U gets resimValue (advective,
                            non-reflecting, gradU reference gradient), p gets
                            resimPressure (Robin, fluxMagnitude blending with
                            gradp). All other fields keep default behaviour.
                            Requires -lInf; the store must contain gradU and
                            gradp tables (extractVectorGradients (U) and
                            extractGradients (p) at extraction time).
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
#include "IOdictionary.H"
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
#include "sodiumCrypto.H"
#include "multiDirRefinement.H"
#include "cellShape.H"
#include "cellModel.H"
#include "polyMesh.H"
#include "wallPolyPatch.H"
#include <fstream>
#include <sstream>
#include <iomanip>
#include "resimMetadataString.H"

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
    const word& endTimeName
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

    // Write control - mirror source settings for writeInterval
    os.writeEntry("writeControl", word("timeStep"));
    label writeInterval = sourceControlDict.getOrDefault<label>("writeInterval", 1);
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
        "against the full-domain source.  The window region (box or cylinder)\n"
        "is read back from the store's extraction metadata.\n"
        "\n"
        "Boundary-condition mode (pick one):\n"
        "  -mode3BC        U -> resimValue (advective non-reflecting, gradU\n"
        "                  reference gradient), p -> resimPressure (Robin);\n"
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
        "mode3BC",
        "Write the production mode-3 rim BCs directly on oldInternalFaces: "
        "U -> resimValue (advective non-reflecting, gradU reference gradient), "
        "p -> resimPressure (Robin, fluxMagnitude blending with gradp). "
        "Requires -lInf. The store must contain gradU and gradp tables."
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
        "ghostCells",
        "Include ghost cells outside extraction boundary. "
        "Ghost cells are overwritten from extracted data each timestep, "
        "preserving the internal FVM stencil at the original boundary."
    );

    argList::addOption
    (
        "nGhostLayers",
        "N",
        "Number of ghost cell layers (default: from extraction metadata, or 1). "
        "Use 2 for correct turbulence stress gradients at ghost cells."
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

    // lInf is emitted verbatim (the string as typed on the command line) so
    // the written BC entry is byte-exact; validated as a scalar below.
    std::string mode3LInfStr;

    if (useMode3BC)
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

    // Mesh refinement/coarsening options
    label refineLevel = args.getOrDefault<label>("refineLevel", 0);
    label coarsenLevel = args.getOrDefault<label>("coarsenLevel", 0);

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
    if (useMode3BC)
    {
        Info<< "    Mode-3 BC mode: enabled" << nl
            << "        U: resimValue (fieldTableName U, useRefGrad gradU, lInf "
            << mode3LInfStr.c_str() << ")" << nl
            << "        p: resimPressure (pressureField p, gradientField gradp,"
            << " fluxMagnitude blending)" << nl
            << "        All other fields: default behaviour" << nl;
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
    writeControlDict(extractDir, metadata, sourceControlDict, startTimeName, endTimeName);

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
        else
        {
            FatalErrorInFunction
                << "Unknown regionType '" << regionType << "'" << nl
                << "Valid types: box, cylinder"
                << exit(FatalError);
        }
        region.init();

        Info<< "    Extraction region: " << region.typeName();
        if (region.type == extractionRegion::BOX)
        {
            Info<< " " << region.p1 << " to " << region.p2;
        }
        else
        {
            Info<< " axis " << region.p1 << " to " << region.p2
                << " R=" << region.radius;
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

        // Find cells where ALL vertices are inside the region
        // This ensures fvMeshSubset produces topologically valid cells
        // (no partial cells at boundaries that cause checkMesh failures)
        const pointField& points = sourceMesh.points();
        const cellList& cells = sourceMesh.cells();
        const faceList& faces = sourceMesh.faces();
        labelList cellsInBox;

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
                            if (subBm[patchi].type() == "wall")
                            {
                                if (fieldName == "p")
                                {
                                    os << "        type            zeroGradient;" << nl;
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

                    if (useGhostCells)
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
                            if (subBm[patchi].type() == "wall")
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

                    if (useGhostCells)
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
    if (useMode3BC)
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
                {
                    fileName srcFieldPath =
                        sourceCase / initialTimeDir / fieldName;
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
                                // Replace nu..semi with a stub
                                srcContent.replace(
                                    nu, semi - nu + 1,
                                    "uniform 0;"  // placeholder; consumed only
                                                  // by parser, not used
                                );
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

                // Build the new boundaryField section with source patches + oldInternalFaces
                std::string newBoundaryField = "boundaryField\n{\n";

                // Write source boundary patches (wall, inlet, etc.)
                {
                    const polyBoundaryMesh& subBm = mesh.boundaryMesh();
                    forAll(subBm, patchi)
                    {
                        const word& pName = subBm[patchi].name();
                        if (pName == "oldInternalFaces"
                            || pName == "outlet"
                            || subBm[patchi].size() == 0)
                        {
                            continue;
                        }
                        newBoundaryField += "    " + pName + "\n    {\n";
                        if (origPatchBCs.count(pName) > 0)
                        {
                            // Copy BC from extracted field (source BCs)
                            newBoundaryField += origPatchBCs[pName];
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

                if (useGhostCells)
                {
                    // Ghost mode: oldInternalFaces is at the outer ghost boundary
                    // Ghost cells are overwritten from data, so outer BC is irrelevant
                    newBoundaryField += "        type            zeroGradient;\n";
                    bcType = "zeroGradient (ghost outer boundary)";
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
                            newBoundaryField += "        value           uniform 0;\n";
                            bcType = "resim";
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
                    {
                        const polyBoundaryMesh& subBm = refineMesh.boundaryMesh();
                        forAll(subBm, patchi)
                        {
                            const word& pName = subBm[patchi].name();
                            if (pName == "oldInternalFaces"
                                || pName == "outlet"
                                || subBm[patchi].size() == 0)
                            {
                                continue;
                            }
                            newBoundaryField += "    " + pName + "\n    {\n";
                            if (origPatchBCs2.count(pName) > 0)
                            {
                                newBoundaryField += origPatchBCs2[pName];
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

                    if (useMode3BC && fieldName == "U")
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

        if (!foundDims || nx * ny * nz != originalNCells)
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
            IFstream ifs(origFieldPath);
            dictionary origFieldDict(ifs);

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
                if (bfDict.found(patchName))
                {
                    const dictionary& patchDict = bfDict.subDict(patchName);
                    for (const entry& e : patchDict)
                    {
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
            IFstream ifs(origFieldPath);
            dictionary origFieldDict(ifs);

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
                if (bfDict.found(patchName))
                {
                    const dictionary& patchDict = bfDict.subDict(patchName);
                    for (const entry& e : patchDict)
                    {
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
            << "  The resim BC will interpolate boundaryData" << nl
            << "  to the coarser mesh faces using area-weighted averaging." << nl << endl;
    }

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
            << "  - Use fvOptions (resimBandConstraint) or solver-level overwrite" << nl;
    }

    Info<< nl;

    Info<< "End" << nl << endl;

    return 0;
}


// ************************************************************************* //
