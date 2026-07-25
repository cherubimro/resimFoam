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

Class
    Foam::functionObjects::resimExtract

Group
    grpFieldFunctionObjects

Description
    Function object to extract space-time window data during simulation.

    Outputs:
    - Subset mesh (once, at first write)
    - Face-interpolated boundary values at each timestep

    The face values are computed using linear interpolation between
    adjacent cell centers, which is exact for OpenFOAM's cell-centered FVM.

    Output structure:
    \verbatim
    outputDir/
        constant/
            polyMesh/           # Subset mesh files
            boundaryData/
                oldInternalFaces/
                    points      # Face centres (for reference only)
                    <time>/
                        U       # Face-interpolated values
                        p
        <startTime>/            # Initial subset fields
            U
            p
    \endverbatim

Usage
    \verbatim
    resimExtract1
    {
        type            resimExtract;
        libs            (resimFoam);

        // Define extraction region (box or cylinder, fully internal to domain)
        box             ((0.05 -0.25 0.01) (0.90 0.25 0.38));
        // OR: cylinder  ((0.1 0.0 0.0) (0.65 0.0 0.0) 0.10);

        outputDir       "../ufr2-02-subset"; // Output case directory
        fields          (U);                // Fields for boundaryData (time-varying BC)
        initialFields   (U p nut);          // Fields for initial conditions (optional)

        // Optional: write format for boundary data
        // Options: ascii, binary
        // Default: binary
        writeFormat     binary;

        // Optional: compression (gzip)
        writeCompression on;

        // Optional: encryption with libsodium (requires FOAM_USE_SODIUM=1 build)
        // encrypt         true;
        // publicKey       "base64-encoded-32-byte-public-key";

        writeControl    timeStep;
        writeInterval   1;
    }
    \endverbatim

SourceFiles
    resimExtract.C

\*---------------------------------------------------------------------------*/

#ifndef functionObjects_resimExtract_H
#define functionObjects_resimExtract_H

#include "fvMeshFunctionObject.H"
#include "fvMeshSubset.H"
#include "volFields.H"
#include "globalIndex.H"
#include "mapDistribute.H"
#include "IOstreamOption.H"
#include "extractionRegion.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{
namespace functionObjects
{

/*---------------------------------------------------------------------------*\
                   Class resimExtract Declaration
\*---------------------------------------------------------------------------*/

class resimExtract
:
    public fvMeshFunctionObject
{
protected:

    // Protected data

        //- Extraction region (box or cylinder)
        extractionRegion region_;

        //- Output directory
        fileName outputDir_;

        //- Fields to extract for boundaryData (time-varying BC)
        wordList fieldNames_;

        //- Fields to extract for initial conditions (subset volume fields)
        //  Defaults to fieldNames_ if not specified
        wordList initialFieldNames_;

        //- Extract gradients for specified fields (for pressure coupling)
        bool extractGradients_;

        //- List of fields for which to extract normal gradients
        wordList gradientFieldNames_;

        //- Option A (mode-3.5): extract per-component normal gradients of
        //  named vector fields (e.g., U). Writes a vectorField at each face
        //  whose i-th component is (grad(U_i) . n). Default false.
        bool extractVectorGradients_;

        //- List of vector fields for which to extract per-component normal
        //  gradients. File written per timestep is "grad<fieldName>" (vector)
        wordList vectorGradientFieldNames_;

        //- Option A (mode-3.5, far-wake): extract the FULL velocity-gradient
        //  tensor grad(U) (9 components) at oldInternalFaces, written per
        //  timestep as "fullGrad<fieldName>" (tensor). This is a SUPERSET of
        //  the normal-gradient vector: the BC recovers the directional
        //  derivative d/dn = (fullGradU & n_outward) using its own outward
        //  normal, so no sign baking is needed (the tensor is orientation-
        //  independent). Heavier storage (tensor 72 B vs vector 24 B/face);
        //  gate on whether far-wake u'v' fidelity actually needs the
        //  tangential/cross terms. Independent of extractVectorGradients_ —
        //  both may be on to compare. Default false.
        bool extractFullGradientTensor_;

        //- List of vector fields for which to extract the full gradient tensor
        wordList fullGradientTensorFieldNames_;

        //- Write format for boundary data (ascii or binary)
        IOstreamOption::streamFormat writeFormat_;

        //- Write compression for boundary data (compressed or uncompressed)
        IOstreamOption::compressionType writeCompression_;

        //- Enable encryption of boundary data
        bool useEncryption_;

        //- Public key for encryption (base64 encoded)
        string publicKeyBase64_;

        //- Mesh subset helper
        autoPtr<fvMeshSubset> meshSubsetPtr_;

        //- Whether subset has been initialized
        bool subsetInitialized_;

        //- Whether mesh has been written
        bool meshWritten_;

        //- Face indices of oldInternalFaces (in original mesh)
        labelList oldInternalFaceIndices_;

        //- Cell indices inside subset for each oldInternalFace
        labelList faceCellsInside_;

        //- Cell indices outside subset for each oldInternalFace
        labelList faceCellsOutside_;

        //- Interpolation weights for each face
        scalarList faceWeights_;

        //- Face centres for oldInternalFaces
        vectorField faceCentres_;

        //- List of extracted timestep names (precise strings)
        wordList extractedTimesteps_;

        // Parallel support data

        //- Global index for combining face data across processors
        autoPtr<globalIndex> globalFaceIndexPtr_;

        //- Total number of boundary faces across all processors
        label nGlobalFaces_;

        //- Map for distributing "outside" cell data in parallel
        //  For processor boundary faces where the outside cell is remote
        autoPtr<mapDistribute> outsideCellMapPtr_;

        //- Local indices of faces that need remote outside cell data
        labelList remoteFaceIndices_;

        //- Remote cell indices (in source processor numbering) needed for interpolation
        labelList remoteCellIndices_;

        //- Processor IDs for remote cells
        labelList remoteCellProcs_;

        //- Whether we have processor boundary faces crossing the extraction region
        bool hasProcessorBoundaryFaces_;

        //- Counter for timesteps since extraction started
        label timestepCount_;

        // Ghost cell support

        //- Enable ghost cell data extraction
        bool extractGhostCells_;

        //- Number of ghost cell layers outside the extraction box
        label nGhostLayers_;

        //- FROZEN WALL-DISTANCE remedy (strict-0, transported-turbulence
        //  sources): dump the SOURCE mesh wall-distance y at every window
        //  cell (ROI + ghost band) ONCE per store, as
        //      constant/boundaryData/ghostCells/yWallCells  (source cell
        //          labels, sorted ascending, decomposition-invariant)
        //      constant/boundaryData/ghostCells/yWall       (y values in
        //          the same order)
        //  A window replay cannot see walls OUTSIDE the window: its own
        //  meshWave assigns band cells near such walls a different y, and
        //  SST-family blending functions F1/F2(y) leak the difference into
        //  the shared interior-band face diffusivities (measured ~1e-11
        //  relative on the TSG cylinder window).  The replay member loads
        //  this store via the PIMPLE flag sourceWallDist
        //  (pimpleFoamPrecise) and overwrites wallDist y before the
        //  turbulence model's first use.  y is the START-of-extraction
        //  wall distance: exact for static-mesh (e.g. frozen-rotor)
        //  sources; on a moving mesh it is a snapshot only.
        //  Default: follows extractGhostCells.
        bool extractWallDist_;

        //- Sorted unique ghost cell indices (original mesh, local processor)
        labelList uniqueGhostCells_;

        //- Ghost-interior face indices (faces between ghost and interior cells)
        labelList ghostInteriorFaceIndices_;

        //- Whether ghost cell centres have been written
        bool ghostCellsWritten_;

        //- Whether the frozen wall-distance store has been written
        //  (once-only; see extractWallDist_)
        bool wallDistWritten_;

        //- Sort permutation: reorders gathered ghost data from per-processor
        //  concatenation order to globally-sorted cell index order (parallel)
        labelList ghostSortPermutation_;

        //- Source-mesh (undecomposed) cell indices of the ghost cells in
        //  canonical ghost data order (parallel, master only): the gathered
        //  per-processor cellProcAddressing translations reordered by
        //  ghostSortPermutation_.  Entry i is the source cell whose values
        //  land at position i of every gathered ghost frame, so writing
        //  this list as sourceGhostCells matches the frames by construction
        labelList sortedSourceGhostCells_;

        //- Sort permutation for gathered ghost-interior FACE data: reorders
        //  the per-processor concatenation order to globally-sorted
        //  source-mesh (undecomposed) face index order (parallel, master
        //  only).  The SAME permutation is applied to the once-only
        //  ghostInteriorFaceCentres/ghostInteriorFaceSf writes and to every
        //  per-frame phi write, so their mutual pairing is preserved by
        //  construction and the file order is decomposition-invariant
        labelList ghostFaceSortPermutation_;

        //- Sort permutation for gathered oldInternalFaces data: reorders
        //  the per-processor concatenation order to globally-sorted
        //  source-mesh face index order (parallel, master only).  The SAME
        //  permutation is applied to the points file and to every
        //  per-frame field write (U/p/nut/grad*/fullGrad*), so the
        //  points<->values pairing the resim BCs rely on is preserved by
        //  construction and the store is decomposition-invariant
        labelList oldFaceSortPermutation_;


    // Protected Member Functions

        //- Write FoamFile header (format defaults to ASCII for metadata/mesh)
        void writeFoamFileHeader
        (
            Ostream& os,
            const word& className,
            const word& objectName,
            IOstreamOption::streamFormat fmt = IOstreamOption::ASCII
        ) const;

        //- Initialize the mesh subset
        void initializeSubset();

        //- Initialize parallel communication structures
        void initializeParallelComm();

        //- Identify faces on processor boundaries that cross extraction region
        void identifyProcessorBoundaryFaces
        (
            const labelList& cellsInBox
        );

        //- Gather face data to master processor
        void gatherFaceDataToMaster
        (
            vectorField& allFaceCentres,
            scalarField& allFaceWeights,
            labelList& allFaceCellsInside,
            labelList& allFaceCellsOutside
        ) const;

        //- Gather subset mesh to master and write combined mesh
        void gatherAndWriteSubsetMesh();

        //- Gather initial fields to master and write combined fields
        void gatherAndWriteInitialFields();

        //- Write subset mesh
        void writeSubsetMesh();

        //- Write initial fields (subset)
        void writeInitialFields();

        //- Write boundary data for current time
        void writeBoundaryData();

        //- Write ghost cell data for current time
        void writeGhostCellData();

        //- Write the frozen wall-distance store (once per store):
        //  yWallCells (sorted source cell labels of ROI + ghost band) and
        //  yWall (wallDist y values in the same order).  See
        //  extractWallDist_.
        void writeWallDistData();

        //- Update metadata with timestep list (called at end)
        void updateMetadataTimesteps();

        //- Interpolate field to face values (handles parallel)
        template<class Type>
        tmp<Field<Type>> interpolateToFaces
        (
            const GeometricField<Type, fvPatchField, volMesh>& vf
        ) const;

        //- Gather interpolated field values to master
        template<class Type>
        tmp<Field<Type>> gatherFieldToMaster
        (
            const Field<Type>& localField
        ) const;

        //- Write field to file in OpenFOAM format
        template<class Type>
        void writeField
        (
            const fileName& dir,
            const word& fieldName,
            const Field<Type>& field
        ) const;

        //- Compute normal gradient at extraction boundary faces
        //  Returns field of (grad(phi) dot n) for each face
        tmp<scalarField> computeNormalGradient
        (
            const volScalarField& field
        ) const;

        //- Compute per-component normal gradient of a vector field at
        //  extraction boundary faces. Returns a vectorField where component
        //  i at face f is (grad(U_i) . n_f). Option A (mode-3.5).
        tmp<vectorField> computeNormalGradientVector
        (
            const volVectorField& field
        ) const;

        //- Compute the FULL velocity-gradient tensor grad(U) at the
        //  extraction boundary faces: fvc::grad(field) interpolated to the
        //  oldInternalFaces using the same inside/outside face weights as the
        //  field extraction. Returns a tensorField (9 comp) per face. Option A
        //  (mode-3.5, far-wake). Orientation-independent — sign handled by the
        //  BC's own outward normal when it forms (fullGradU & n).
        tmp<tensorField> computeFullGradientTensor
        (
            const volVectorField& field
        ) const;


private:

        //- No copy construct
        resimExtract(const resimExtract&) = delete;

        //- No copy assignment
        void operator=(const resimExtract&) = delete;


public:

    //- Runtime type information
    TypeName("resimExtract");


    // Constructors

        //- Construct from Time and dictionary
        resimExtract
        (
            const word& name,
            const Time& runTime,
            const dictionary& dict
        );


    //- Destructor - writes final metadata
    virtual ~resimExtract();


    // Member Functions

        //- Read the dictionary
        virtual bool read(const dictionary& dict);

        //- Execute (called at each time step)
        virtual bool execute();

        //- Write (called at write intervals)
        virtual bool write();
};


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace functionObjects
} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //
