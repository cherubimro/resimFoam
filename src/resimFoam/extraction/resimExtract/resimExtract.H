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

Class
    Foam::functionObjects::resimExtract

Group
    grpFieldFunctionObjects

Description
    Function object to extract space-time window data during simulation.

    Outputs:
    - Subset mesh (once, at first write)
    - Face-interpolated boundary values at each timestep

    The face values are computed using linear interpolation between the
    two cell centres beside the face (weights from the distances).  This is
    the face value of a source that convects with a centred (linear) scheme;
    a source with a limited or upwind-biased scheme used another value on
    those faces, which the face tables do not hold (the neighbour tables
    nbr<field>, written by default, let the internal-face rule rebuild it).
    The stored normal gradient of a vector is the two-point difference of the
    two cells; of a scalar, the cell gradients interpolated to the face and
    projected on the window's outward normal (it depends on the source's
    gradient scheme).

    Every time step is written, from execute(): the function object's
    writeInterval does not thin the store.  A sparser cadence is made
    afterwards (delete frames, or the codecs).

    A window may touch walls and other boundary patches (they stay patches of
    the window; resimInit keeps a condition only if it is local to the
    window and refuses the others, see resimPatchGuard.H; a refused patch
    can be stored as a cut boundary: cutPatches below).
    A CYCLIC patch cut on one side only: the faces left without their pair
    become faces of the window's cut surface.  resimFoam v1.1 had no data for
    them; v1.2 stores them (cutCoupledFaces: the source's face values, formed
    with the transformed pair cell) and resimInit gives them the conditions
    of the cut surface.  storeCutCoupledFaces false: the extraction stops
    instead.  controlDict resimLegacy: no check and no data, as v1.1.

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

        // Define extraction region (box, cylinder, planes or cellZone; it may
        // touch walls; a cyclic patch cut on one side only: see above)
        box             ((0.05 -0.25 0.01) (0.90 0.25 0.38));
        // OR: cylinder  ((0.1 0.0 0.0) (0.65 0.0 0.0) 0.10);
        // OR: cellZone  RU_CHANNEL4;   // material window (topoSet zone):
        //                              // the only correct choice inside a
        //                              // moving zone (follows the mesh)
        //     zoneFile  "window.txt";  // v1.2: with cellZone, when the mesh
        //                              // has no such zone: the window as a
        //                              // list of cell labels of the
        //                              // undecomposed mesh, one per line
        //                              // ('#' starts a comment); the zone is
        //                              // added to the mesh in memory

        // v1.2, optional tables (from the development line; all off
        // by default):
        //   extractRimFlux   true;  // oldInternalFaces/<time>/phi: the
        //                           // source's face flux on the window faces
        //                           // (relative to the mesh, window-outward)
        //                           // for resimPressure fluxTarget source
        //   extractOuterFlux true;  // with extractGhostCells:
        //                           // ghostCells/<time>/outerPhi, the flux on
        //                           // the band's OUTER faces (outward), and
        //                           // once outerFaces / outerOwner / outerSf
        //                           // / outerCentres (resimOuterMap, then
        //                           // pimpleFoamPrecise imposes it)
        //   cutPatches (inlet ...); // physical patches of the source whose
        //                           // condition a window cannot keep (mapped,
        //                           // non-local, with memory): their values
        //                           // are stored per frame, like a cut
        //                           // surface (resimInit -cutPatches)
        //   frameAngles      true;  // a rotating window: frameRotating (the
        //                           // motion verbatim) and frameAngles (per
        //                           // frame: t, theta, theta, omega), also
        //                           // for an omega given as a table
        // Written by default (not with controlDict resimLegacy):
        //   extractGradSign  true;  // oldInternalFaces/gradpSign, once: +1
        //                           // where the window cell is the source
        //                           // owner of the face, -1 otherwise

        // Rotating-frame metadata (auto-detected, nothing to type):
        // the source case's constant/dynamicMeshDict is read and, when the
        // window lies inside a solidBody rotatingMotion zone with constant
        // omega, a 'frame' block (origin/axis/omega/theta0/selectionTime/
        // cellZone, max_digits10) is written into extractionMetadata.
        // Supported layouts:
        //   - single solver (dynamicMotionSolverFvMesh, solidBody at the
        //     top level, TSG style): decided at read();
        //   - dynamicMultiMotionSolverFvMesh (Francis-99 / Salehi &
        //     Nilsson: one sub-dict per moving zone, 'cellZone' at the
        //     entry level) and multiSolidBody: decided from the window
        //     cells at the first write — the governing entry is the ONE
        //     whose zone(s) contain ALL window cells (and all ghost-band
        //     cells); a window straddling a moving-zone boundary or
        //     spanning two entries is a FatalError; a window outside
        //     every moving zone is static (no frame).
        // An optional explicit 'frame' sub-dict is only VALIDATED
        // (bit-exact) against the detection, never trusted:
        // frame { type rotating; origin (0 0 0); axis (0 0 1);
        //         omega -34.8287433552476; }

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
#include "Function1.H"
#include "dictionary.H"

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

        //- Extraction region (box, cylinder, planes or cellZone)
        extractionRegion region_;

        //- Reference point for the region (geometric centre for box/
        //  cylinder; volume-weighted zone centroid for cellZone) — set in read()
        point regionCentre_;

        //- Output directory
        fileName outputDir_;

        //- Fields to extract for boundaryData (time-varying BC)
        wordList fieldNames_;

        //- Fields to extract for initial conditions (subset volume fields)
        //  Defaults to fieldNames_ if not specified
        wordList initialFieldNames_;

        //- Extract gradients for specified fields (for pressure coupling)
        bool extractGradients_;

        //- Scalar normal gradients along the subset's outward normal
        //  (default); false: the resimFoam v1.1 source-face orientation
        //  (normalGradientOrientation source, or controlDict resimLegacy)
        bool orientNormalGradients_ = true;

        //- The neighbour tables for the internal-face mode 3: per window face
        //  the outside source cell's value of every boundary field
        //  (oldInternalFaces/<time>/nbr<field>) and once the outside cell's
        //  normal distance nbrDistance (default on; extractNeighbours false
        //  or controlDict resimLegacy: off)
        bool extractNeighbours_ = true;
        bool nbrStaticWritten_ = false;

        //- Beside nbr<field>, the outside cell's gradient when the scheme of
        //  div(phi,<field>) takes the gradients of both cells of a face
        //  (filteredLinear2, limitedCubic, cubic ...; resimRimScheme.H):
        //  nbrGradMagSqr<field>, nbrGrad<field> or nbrGaussGrad<field> per
        //  frame.  Nothing is written for the other schemes (default on with
        //  extractNeighbours; extractNeighbourGradients false: off)
        bool extractNeighbourGradients_ = true;

        //- The centres of the outside cells, once (nbrPoints; default on with
        //  extractNeighbours; extractNeighbourPoints false: off)
        bool extractNeighbourPoints_ = true;

        //- v1.2: the window given as a list of cell labels of the
        //  undecomposed mesh (cellZone <name> + zoneFile <file>): the zone is
        //  added to the mesh in memory when the mesh does not have it
        void addZoneFromFile(const word& zoneName, const fileName& zoneFile);

        //- The zone file in use (absolute; empty: none), written to the store's
        //  metadata so that resimInit can rebuild the window from the source
        fileName zoneFilePath_;

        //- v1.2: boundary faces of the SOURCE stored as a cut boundary
        //  of the window.  Two kinds of groups:
        //    cutPatches (names)   physical (uncoupled) patches whose condition
        //                         a window cannot keep (mapped, non-local,
        //                         with memory): one group per patch, the
        //                         directory is the patch name;
        //    cutCoupledFaces      the faces of conforming coupled patches
        //                         (cyclic, also split over processes) whose
        //                         cell is in the window and whose PAIR is
        //                         not: fvMeshSubset moves them to the end of
        //                         the window's cut surface, resimInit makes
        //                         them the patch cutCoupledFaces.  Stored
        //                         automatically (storeCutCoupledFaces false:
        //                         the extraction stops instead).
        //  Per frame the source's boundary values of the stored fields and
        //  their normal gradients (on a coupled patch: the interpolant with
        //  the transformed pair cell, as the source used it) go to
        //  constant/boundaryData/<group>/<time>/ for the faces beside window
        //  cells and, with a ghost band, to
        //  constant/boundaryData/cutBand/<group>/<time>/ for the faces beside
        //  window and band cells; points, pointsTime and a short
        //  extractionMetadata once.
        wordList cutPatchNames_;
        bool storeCutCoupledFaces_ = true;
        struct cutGroup
        {
            word name;
            // set 0: window cells, set 1: window + band cells
            labelList patch[2];     // boundary patch of every face
            labelList local[2];     // its index in that patch
            labelList sort[2];      // master: the store order of the gathered data
        };
        List<cutGroup> cutGroups_;
        bool cutStaticWritten_ = false;
        void initCutPatches(const labelList& windowCells);
        void writeCutPatchData();

        //- v1.2: the source's face flux on the window faces per
        //  frame (oldInternalFaces/<time>/phi; relative, window-outward);
        //  extractRimFlux, default false
        bool extractRimFlux_ = false;

        //- v1.2: oldInternalFaces/gradpSign once (default on; off
        //  with controlDict resimLegacy)
        bool extractGradSign_ = true;
        bool gradSignWritten_ = false;

        //- v1.2: the flux on the OUTER faces of the ghost band
        //  (ghostCells/<time>/outerPhi, outward from the band) and once the
        //  list of those faces; extractOuterFlux, default false
        bool extractOuterFlux_ = false;
        bool outerStaticWritten_ = false;
        //- local: the faces (mesh face labels), the band-outward sign
        labelList outerFaceIndices_;
        scalarField outerSign_;
        //- master: the store order (ascending source face label) of the
        //  gathered outer-face data, the source face labels and the index of
        //  the owner band cell in the store's band order
        labelList outerSortPermutation_;
        labelList outerStoreFaces_;
        labelList outerStoreOwner_;

        //- v1.2: frameAngles true -- the rotating motion of the
        //  window in the store (frameRotating: the rotatingMotion
        //  coefficients verbatim; frameAngles: one line per frame), for any
        //  omega Function1.  0: not looked for yet, 1: writing, 2: none
        bool frameAnglesWanted_ = false;
        int frameAnglesState_ = 0;
        dictionary frameMotion_;
        autoPtr<Function1<scalar>> frameOmegaFn_;
        void writeFrameAngles();

        //- A scalar table of the window faces (local order) gathered and
        //  written in the store's order
        void writeRimScalars
        (
            const fileName& dir,
            const word& name,
            const scalarField& local
        ) const;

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

        //- Rotating-frame metadata (ADDITIVE; spec: Francis-99 TODO,
        //  "Specificatia dictionarelor" points 2/5b).  Auto-detected from
        //  the case's constant/dynamicMeshDict (solidBody rotatingMotion,
        //  constant omega); an explicit optional 'frame' sub-dictionary in
        //  the FO dict is VALIDATED against it (mismatch = FatalIOError)
        //  so nobody ever retypes omega with decimals.  Written into
        //  extractionMetadata as a 'frame' block (with theta0 evaluated at
        //  the subset-selection time) for makeRotorFrameStore.py and the
        //  co-rotating replay's hard check.  Non-rotating cases: inactive,
        //  nothing written, behaviour identical.
        bool frameRotating_;
        vector frameOrigin_;
        vector frameAxis_;
        scalar frameOmega_;
        word frameCellZone_;

        //- One motion entry of a dynamicMultiMotionSolverFvMesh source
        //  (or one zone of a multiSolidBody motion solver): the zone
        //  selector as written in dynamicMeshDict, the matched zone ids
        //  and, for solidBody rotatingMotion with a constant omega, the
        //  rigid-rotation parameters.
        struct motionZoneEntry
        {
            word name;          // entry keyword (e.g. runnerRotation)
            word solver;        // motion solver type (solidBody, ...)
            word function;      // solidBodyMotionFunction (if solidBody)
            wordRe cellZone;    // zone selector (name, regex or group)
            labelList zoneIDs;  // matched cellZone indices (global ids)
            bool rotating;      // solidBody rotatingMotion, constant omega
            vector origin;
            vector axis;
            scalar omega;

            motionZoneEntry()
            :
                rotating(false), origin(Zero), axis(0, 0, 1), omega(0)
            {}
        };

        //- Multi-zone motion layout detected in dynamicMeshDict
        //  (dynamicMultiMotionSolverFvMesh, or a top-level multiSolidBody
        //  motion solver).  The governing entry — the ONE whose zone(s)
        //  contain every window cell — is only known once the window
        //  cells are selected, so the frame decision is deferred to
        //  initializeSubset() (resolveMotionFrame()).  The classic
        //  single-solver layout keeps its read()-time detection and its
        //  byte-identical header.
        bool multiMotionLayout_;

        //- Motion entries collected from dynamicMeshDict (multi layout)
        List<motionZoneEntry> motionEntries_;

        //- Explicit optional 'frame' sub-dict of the FO dict (copy), kept
        //  for the deferred bit-exact validation in the multi layout
        dictionary userFrameDict_;

        //- Whether resolveMotionFrame() has run (multi layout only)
        bool motionFrameResolved_;

        //- v1.2, the classic single-solver layout with a cellZone (a
        //  top-level solidBody rotatingMotion: the TSG source): the frame
        //  decision from the window cells has run / found a STATIC window
        //  (a window outside the moving zone gets no frame block)
        bool singleFrameResolved_ = false;
        bool singleFrameStatic_ = false;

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

        //- Parse a rotatingMotion 'omega' entry that is a plain scalar
        //  (optionally written as 'constant <val>').  Returns false for
        //  any other Function1 form (no single omega to record).  The
        //  value is the double produced by OpenFOAM's own token reader,
        //  i.e. exactly what rotatingMotion itself uses.
        static bool readConstantOmega
        (
            const dictionary& rotatingMotionCoeffs,
            scalar& omega
        );

        //- Read solidBodyMotionFunction / rotatingMotionCoeffs from the
        //  dictionary solidBodyMotionFunction::New reads (solidBodyCoeffs
        //  of a solidBody solver, or a multiSolidBody zone sub-dict);
        //  sets e.rotating/origin/axis/omega for a constant-omega
        //  rotatingMotion, leaves e.rotating false otherwise
        static void readRotatingMotion
        (
            const dictionary& sb,
            motionZoneEntry& e
        );

        //- Fill one motionZoneEntry from a motion-solver dictionary
        //  (solver keyword 'solver'/'motionSolver', optional
        //  <solver>Coeffs, solidBodyMotionFunction, rotatingMotionCoeffs)
        void readMotionEntry
        (
            const word& name,
            const dictionary& solverDict,
            const wordRe& cellZone,
            motionZoneEntry& e
        ) const;

        //- Collect the motion entries of a multi-zone layout from
        //  dynamicMeshDict.  Returns false (and leaves motionEntries_
        //  empty) when the dictionary is not in a multi-zone layout.
        bool collectMotionEntries(const dictionary& dmd);

        //- Multi layout: decide the frame from the window cells.  The
        //  governing entry is the one whose zone(s) contain ALL window
        //  cells (and all ghost-band cells, when a band is extracted);
        //  a window touching several entries, or lying only partly inside
        //  one, is a FatalError.  A window outside every moving zone is
        //  static (no frame).  Collective (reduce) in parallel.
        void resolveMotionFrame
        (
            const labelList& windowCells,
            const labelList& bandCells
        );

        //- Validate the explicit user 'frame' sub-dict (if any) against
        //  the detected frame, bit-exact; FatalIOError on mismatch
        void validateUserFrame() const;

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

        //- Interpolate field to face values (handles parallel);
        //  outsideOnly: the outside cell's value (the neighbour tables)
        template<class Type>
        tmp<Field<Type>> interpolateToFaces
        (
            const GeometricField<Type, fvPatchField, volMesh>& vf,
            const bool outsideOnly = false
        ) const;

        //- The neighbour table nbr<field> of a frame (the outside cell values)
        template<class Type>
        void writeNeighbourTable
        (
            const fileName& dir,
            const word& fieldName,
            const GeometricField<Type, fvPatchField, volMesh>& vf
        ) const;

        //- A table of outside-cell values of a frame under a given name
        template<class Type>
        void writeOutsideTable
        (
            const fileName& dir,
            const word& tableName,
            const GeometricField<Type, fvPatchField, volMesh>& vf
        ) const;

        //- The neighbour-gradient table of a frame, when div(phi,<field>)
        //  needs it (see extractNeighbourGradients_)
        void writeNeighbourGradient
        (
            const fileName& dir,
            const word& fieldName,
            const volScalarField& sf
        ) const;
        void writeNeighbourGradient
        (
            const fileName& dir,
            const word& fieldName,
            const volVectorField& vf
        ) const;

        //- nbrDistance (the outside cell's normal distance) and nbrPoints
        //  (its centre), once
        void writeNeighbourStatics() const;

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
