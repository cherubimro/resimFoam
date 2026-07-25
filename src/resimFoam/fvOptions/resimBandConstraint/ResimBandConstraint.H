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
    Foam::fv::ResimBandConstraint

Group
    grpFvOptionsConstraints

Description
    Constrains fields in ghost cells to values read from extracted global
    simulation data.  Works with the resim ghost cell workflow:
    resimExtract writes cell-centre values for ghost cells each
    timestep; this fvOption reads those values and overrides the
    corresponding matrix rows via eqn.setValues().

    The ghost cell zone is identified by a cellZone (typically "ghostCells"
    created by resimInit -ghostCells).

Usage
    \verbatim
    ghostU
    {
        type            vectorResimBandConstraint;
        selectionMode   cellZone;
        cellZone        ghostCells;
        dataDir         "constant/boundaryData";
        fields          (U);
    }

    ghostP
    {
        type            scalarResimBandConstraint;
        selectionMode   cellZone;
        cellZone        ghostCells;
        dataDir         "constant/boundaryData";
        fields          (p);
    }
    \endverbatim

SourceFiles
    ResimBandConstraint.C
    resimBandConstraints.C

\*---------------------------------------------------------------------------*/

#ifndef ResimBandConstraint_H
#define ResimBandConstraint_H

#include "cellSetOption.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{
namespace fv
{

/*---------------------------------------------------------------------------*\
                     Class ResimBandConstraint Declaration
\*---------------------------------------------------------------------------*/

template<class Type>
class ResimBandConstraint
:
    public fv::cellSetOption
{
    // Private Data

        //- Path to boundaryData directory (contains ghostCells/)
        fileName dataDir_;

        //- Mapping from ghost data index to cell index in the SERIAL mesh.
        //  Read from dataDir/ghostCells/ghostCellMap.
        labelList ghostCellMap_;

        //- Per-local-ghost-cell -> data index in source ghost data file.
        //  Indexed by position in cells_ (cellSetOption's local cellZone
        //  cells).  Built in read() once cells_ is populated, using
        //  cellProcAddressing in parallel runs (local cell -> serial cell)
        //  composed with the inverse of ghostCellMap_ (serial cell -> data
        //  index).  In serial, the cellProcAddressing step is identity.
        labelList ghostDataIndex_;

        //- Cached ghost field values per field name
        mutable HashTable<Field<Type>> cachedValues_;

        //- Time name for which values are cached
        mutable word cachedTimeName_;

        //- Allow temporal interpolation when exact timestep file missing
        //  Default false (legacy: FATAL on missing file).
        bool allowTimeInterpolation_;

        //- Time interpolation scheme: "linear" or "cubic" (Catmull-Rom).
        //  Only used if allowTimeInterpolation_ is true.
        word timeInterpolationScheme_;

        //- Sponge mode: smooth weighted blend between source Dirichlet at
        //  the outermost ghost layer and subset's own PIMPLE state at the
        //  innermost ghost layer.  Default false ⇒ legacy hard Dirichlet,
        //  bit-exact preserved.  When true, the setValues constraint pins
        //  ghost cells to `w*source + (1-w)*current` instead of full src.
        bool sponge_;

        //- Sponge thickness cap (m).  Limits the effective relax range —
        //  if the observed OIF-distance span exceeds this, only the inner
        //  portion gets blended; outer cells get w=1.
        scalar spongeThickness_;

        //- Sponge profile: "linear", "cubicHermite", "sinSq".
        word spongeProfile_;

        //- Sponge minimum weight (bias).  Floor applied after profile.
        //  w_final = max(w_profile, spongeMinWeight_).  Default 0.0 ⇒ inner
        //  ghost cells go fully free.  Setting to e.g. 0.3 means no ghost
        //  cell receives less than 30% source clamp — tightens the sponge
        //  by preventing fully-free cells, at the cost of letting more
        //  source influence into the wake.
        scalar spongeMinWeight_;

        //- Mode-3 single-layer ghost (2026-06-19): with only ONE ghost layer,
        //  all ghost cells sit at ~the same OIF distance so the observed
        //  distance span (maxDist-minDist) collapses to ~0, the range-
        //  normalized ramp degenerates, and every cell would get w=1 (hard
        //  Dirichlet → outflow reflection). When this flag is true, the
        //  sponge weight is set uniformly to spongeMinWeight_ instead, giving
        //  a genuine partial-Dirichlet blend at the single layer. Default
        //  false ⇒ multi-layer mode-2 behaviour is byte-for-byte unchanged.
        bool singleLayerSponge_;

        //- Per-local-ghost-cell relax weight (matches cells_ ordering).
        //  w=1 ⇒ full source (legacy bit-exact); w=0 ⇒ subset retained.
        scalarField spongeWeight_;

        //- Strict-0 Dirichlet-row normalization (2026-07, TSG SST-SAS
        //  campaign). fvMatrix::setValues keeps the row diagonal, so the
        //  solve recovers the pinned value as (diag*v)/diag — a 1-ULP
        //  round trip through a diagonal that legitimately DIFFERS between
        //  the members of a congruent pair (subset rim assembly vs full-
        //  mesh assembly at the band rows). That ULP noise is amplified by
        //  the omega equation and breaks bit-exact SST-SAS replay. When
        //  true (and sponge is off), the constrained rows are normalized
        //  after setValues: diag = 1, source = v — the value survives the
        //  solve exactly on both members. Default false ⇒ mode-2 behaviour
        //  byte-for-byte unchanged.
        bool unitDiagDirichlet_;


    // Private Member Functions

        //- Read ghost cell data for all fields at given time
        void readGhostData(const word& timeName) const;

        //- Build sponge weights from OIF-distance + chosen profile.
        //  Parallel-safe: gathers global OIF face centres so each rank
        //  sees the true minimum distance, not just its local subset.
        //  Called from read() after cells_ and ghostDataIndex_ are built.
        void buildSpongeWeights();

        //- Centripetal Catmull-Rom interpolation at scalar timestep
        //  Returns interpolated value at t given samples at t0..t3.
        Type catmullRomCentripetal
        (
            const Type& p0, const Type& p1, const Type& p2, const Type& p3,
            scalar t0, scalar t1, scalar t2, scalar t3, scalar t
        ) const;

        //- Linear fallback when only 2 bracket points available
        Type linearInterp
        (
            const Type& a, const Type& b,
            scalar ta, scalar tb, scalar t
        ) const;

        //- No copy construct
        ResimBandConstraint(const ResimBandConstraint&) = delete;

        //- No copy assignment
        void operator=(const ResimBandConstraint&) = delete;


public:

    //- Runtime type information
    TypeName("ResimBandConstraint");


    // Constructors

        //- Construct from components
        ResimBandConstraint
        (
            const word& name,
            const word& modelType,
            const dictionary& dict,
            const fvMesh& mesh
        );


    //- Destructor
    virtual ~ResimBandConstraint() = default;


    // Member Functions

        //- Read source dictionary
        virtual bool read(const dictionary& dict);

        //- Set values on ghost cells
        virtual void constrain(fvMatrix<Type>& eqn, const label fieldi);
};


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace fv
} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#ifdef NoRepository
    #include "ResimBandConstraint.C"
#endif

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //
