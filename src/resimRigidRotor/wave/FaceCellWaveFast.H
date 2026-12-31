/*---------------------------------------------------------------------------*\
  =========                 |
  \\      /  F ield         | resimFoam: 4D simulation-window reconstruction
   \\    /   O peration     | built on OpenFOAM
    \\  /    A nd           | https://dev.cs.upt.ro/alin.anton/resimFoam
     \\/     M anipulation  |
-------------------------------------------------------------------------------
    Copyright (C) 2026 Alin-Adrian Anton <alin.anton@upt.ro>
    Derived from OpenFOAM FaceCellWave,
    Copyright (C) 2011-2017 OpenFOAM Foundation, (C) 2018-2025 OpenCFD Ltd.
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
    along with this program.  If not, see <http://www.gnu.org/licenses/>.

Class
    Foam::FaceCellWaveFast

Description
    FaceCellWave with the same propagation schedule (hence bit-identical
    results) but a leaner per-iteration communication pattern:

    - the cyclicAMI exchange is performed only when the data on the
      sending (neighbour) half can have changed since the last exchange.
      The stock FaceCellWave re-sends and re-interpolates the whole patch
      (an all-to-all mapDistribute) on every iteration, for every AMI half.
      An unchanged send buffer merged a second time is a no-op (the update
      rule only accepts strict improvements and a face's own info only
      improves), so skipping it preserves the result exactly.
      A "may have changed" neighbour half is one whose faces were marked
      changed by cellToFace on any rank, or whose faces were changed by an
      AMI exchange into it that the receiving half has not yet seen
      (previous pass), or that itself received an AMI exchange earlier in
      the same pass (conservative).

    - one allreduce per iteration instead of two plus the AMI collectives:
      the AMI flags and the global "any changed face" flag travel in a
      single bit mask.

    - the single reduction is placed between cellToFace and the AMI
      exchange; the processor exchange follows the AMI exchange exactly
      as in the stock wave (the order of the two is observable through the
      changed-face list, see FaceCellWaveFastControl::amiFirst).

    Termination: the stock wave stops when, globally, no cell changed in
    faceToCell (then nothing else is done in that pass) or no face changed
    after cellToFace and the boundary exchanges.  This wave reproduces
    both: the reduced mask carries "any changed cell" and, when it is
    clear, the pass ends without the boundary exchanges; otherwise the
    pass continues while some face changed after cellToFace (then the
    processor exchange has something to send) or an AMI exchange was
    performed (an exchange that accepted nothing is followed by one empty
    pass).  The final face/cell data are identical (verified: 0 differing
    cells on the Francis-99 source, see meshWaveFast 'verify').

    Additionally each phase is profiled (OpenFOAM profiling triggers) so
    that the cost structure of the wave is visible in the profiling output.

SourceFiles
    FaceCellWaveFast.C

\*---------------------------------------------------------------------------*/

#ifndef Foam_FaceCellWaveFast_H
#define Foam_FaceCellWaveFast_H

#include "FaceCellWave.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{

// Forward Declarations
class cyclicAMIPolyPatch;

/*---------------------------------------------------------------------------*\
                      Class FaceCellWaveFastStats Declaration
\*---------------------------------------------------------------------------*/

//- Statistics of the last wave (per rank; the exchange counts are global)
struct FaceCellWaveFastStats
{
    label nIterations = 0;
    label nAMIPatches = 0;
    label nAMIExchangesDone = 0;
    label nAMIExchangesPossible = 0;
    label nCellEvals = 0;
    label nFaceEvals = 0;
};


/*---------------------------------------------------------------------------*\
                    Class FaceCellWaveFastControl Declaration
\*---------------------------------------------------------------------------*/

//- Debug controls (set by patchDistMethods::meshWaveFast)
struct FaceCellWaveFastControl
{
    //- Skip AMI exchanges whose sender cannot have changed (default true)
    static bool skipAMI;

    //- AMI exchange before the processor exchange, as the stock wave
    //- (default true).  The order matters: both exchanges append to the
    //- changed-face list, whose order is the processing order of the next
    //- faceToCell, and the accept-if-better-than-tolerance rule makes the
    //- result order dependent.  Processor-first gives a different (not
    //- worse) distance field in ~0.1 % of the cells.
    static bool amiFirst;

    //- Debug: evaluate skipped exchanges without applying them and
    //- report any that would have accepted an update (default false)
    static bool detectSkips;
};


/*---------------------------------------------------------------------------*\
                       Class FaceCellWaveFast Declaration
\*---------------------------------------------------------------------------*/

template<class Type, class TrackingData = int>
class FaceCellWaveFast
:
    public FaceCellWave<Type, TrackingData>
{
    typedef FaceCellWave<Type, TrackingData> baseType;

    // Private Data

        //- Mesh patch index of every cyclicAMI patch (both halves),
        //- in boundary order (identical on all ranks)
        labelList amiPatches_;

        //- For amiPatches_[i]: index into amiPatches_ of the neighbour half
        labelList amiNbrIndex_;

        //- For amiPatches_[i]: an exchange into this half changed some of
        //- its faces after the last exchange into its neighbour half (so
        //- the neighbour has not yet seen the current data).  Local
        //- information; it enters the reduced bit mask of the next pass.
        boolList amiMergedPending_;

        //- Statistics
        FaceCellWaveFastStats stats_;


    // Private Member Functions

        //- Collect the cyclicAMI patches
        void findAMIPatches();

        //- Does any face of patchi carry the changed flag (local)?
        bool anyChangedFace(const label patchi) const;

        //- Exchange across one cyclicAMI half: receive into cycPatch from
        //- its neighbour half.  Body identical to the stock
        //- FaceCellWave::handleAMICyclicPatches for one patch.
        //  \return number of faces whose information was updated
        //  (dryRun: number that would be updated, nothing applied)
        label exchangeAMI
        (
            const cyclicAMIPolyPatch& cycPatch,
            const bool dryRun = false
        );

        //- Processor + AMI exchange with the single reduction.
        //  anyChangedCell: this rank had changed cells in this pass.
        //  \return true if another pass is required: some face changed
        //  globally or an AMI exchange was performed.  Returns false
        //  without the AMI exchange when no rank had changed cells (the
        //  stock termination criterion).
        bool exchangeBoundaries(const bool anyChangedCell);

        //- No copy construct
        FaceCellWaveFast(const FaceCellWaveFast&) = delete;

        //- No copy assignment
        void operator=(const FaceCellWaveFast&) = delete;


public:

    // Constructors

        //- Construct from mesh and list of changed faces with the Type
        //  for these faces. Iterates until nothing changes or maxIter reached.
        FaceCellWaveFast
        (
            const polyMesh& mesh,
            const labelUList& initialChangedFaces,
            const UList<Type>& changedFacesInfo,
            UList<Type>& allFaceInfo,
            UList<Type>& allCellInfo,
            const label maxIter,
            TrackingData& td = FaceCellWaveBase::dummyTrackData_
        );


    //- Destructor
    virtual ~FaceCellWaveFast() = default;


    // Member Functions

        //- Statistics of the wave
        const FaceCellWaveFastStats& stats() const noexcept
        {
            return stats_;
        }

        //- Propagate from face to cell (local work only).
        //  \return local number of changed cells
        virtual label faceToCell();

        //- Propagate from cell to face (local work only, no boundary
        //- handling).
        //  \return local number of changed faces
        virtual label cellToFace();

        //- Iterate until no changes or maxIter reached.
        //  \return the number of iterations taken.
        virtual label iterate(const label maxIter);
};


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#ifdef NoRepository
    #include "FaceCellWaveFast.C"
#endif

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //
