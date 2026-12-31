/*---------------------------------------------------------------------------*\
  =========                 |
  \\      /  F ield         | resimFoam: 4D simulation-window reconstruction
   \\    /   O peration     | built on OpenFOAM
    \\  /    A nd           | https://github.com/cherubimro/resimFoam
     \\/     M anipulation  |
-------------------------------------------------------------------------------
    Copyright (C) 2026 Alin-Adrian Anton <alin.anton@upt.ro>
-------------------------------------------------------------------------------
License
    GPL v3 or later (see COPYING).

Class
    Foam::resimInternalFaceFvPatchScalarField

Description
    The mode-3 window face condition of a scalar (p; k, omega of a k-omega
    source) that acts as the SOURCE's INTERNAL face between the window cell
    P and the source cell N on the other side of the face:

      diffusion and the face value (mixed: refValue = N's value, refGrad 0,
          valueFraction f = dP/(dP + dN), dP = 1/deltaCoeffs on the window
          side, dN the normal distance on the source side): snGrad =
          (x_N - x_P)/(dP + dN), the centred gradient at the true cell-to-cell
          distance, the face value the source's linear interpolation;
      convection (valueInternalCoeffs / valueBoundaryCoeffs): upwind by the
          sign of the face flux (phi/|Sf| > SMALL: outflow, the own cell;
          inflow: N's value).

    N's values: the store's neighbour tables <dataDir>/<patch>/<time>/nbr<field>
    with the distances <dataDir>/<patch>/nbrDistance, written by the extractor
    (resimExtract, extractNeighbours); time interpolation as
    resimValue (exact frame, else centripetal Catmull-Rom, linear at the
    ends).  Fallback for stores without the tables: the first band layer of
    a mode-2 store (ghostCells/<time>/<field>) through a face-to-band-cell map
    <mapFile> with the distances <distanceFile>.

Usage
    oldInternalFaces
    {
        type                    resimInternalFace;
        dataDir                 "constant/boundaryData";
        allowTimeInterpolation  true;
        timeInterpolationScheme cubic;
        value                   ...;    // resimInit: the first store frame
    }

\*---------------------------------------------------------------------------*/

#ifndef resimInternalFaceFvPatchScalarField_H
#define resimInternalFaceFvPatchScalarField_H

#include "mixedFvPatchFields.H"
#include "resimRimScheme.H"
#include "resimWindowRecipe.H"
#include <vector>
#include <string>
#include <map>

namespace Foam
{

class resimInternalFaceFvPatchScalarField
:
    public mixedFvPatchScalarField
{
    // Private data

        fileName dataDir_;
        word fieldTableName_;
        word mapFile_;
        word distanceFile_;
        bool allowTimeInterpolation_;
        bool cubic_;
        word phiName_;

        // the frames (times and directory names of <dataDir>/ghostCells, or of
        // <dataDir>/<patch> with the neighbour tables nbr<field>)
        mutable bool init_;
        mutable bool nbrTable_ = false;
        mutable std::vector<scalar> times_;
        mutable std::vector<std::string> names_;
        mutable std::vector<label> map_;
        mutable scalarField dN_;
        // brief 5 (2026-11-19): the outflow face value as the source's internal face (resimRimScheme.H), for the
        // convected scalars.  outflowMode_: exact (default) | scheme | full (PIMPLE rimOutflowCorrection; the last
        // two: the own cell, as before); lam_ / corr_: per face, computed at the first use after updateCoeffs
        mutable word outflowMode_;
        mutable resimRimScheme scheme_;
        mutable bool schemeDirty_ = true;
        mutable scalarField lam_, corr_;
        mutable vectorField nbrC_;
        // brief 6 (2026-11-19): the store's neighbour-gradient table of the schemes that need it (filteredLinear2 ...,
        // limitedCubic: nbrGrad<field>; cubic: nbrGaussGrad<field>), see resimRimScheme.H
        mutable resimRimNbrGrad nbrGrad_;
        // a refined / coarsened window (resimInit -refineLevel / -coarsenLevel): the store's tables have nS_ source
        // faces, another count than the patch; the spatial recipe (resimWindowRecipe) carries the
        // time-interpolated tables to the patch faces.  Tables of the patch size: no recipe.
        word recipeMethod_{"surface"};
        mutable bool interp_ = false;
        mutable label nS_ = 0;
        mutable resimWindowRecipe recipe_;
        // limiter auto (default: on for k, omega, epsilon, nuTilda) | on | off: with a recipe, every value is kept
        // within the smallest and the largest source value of its row (negative weights cannot make it negative)
        word limiter_{"auto"};
        mutable bool bounded_ = false;
        mutable label nLimSeen_ = 0, nLimited_ = 0, nLimNonPos_ = 0;
        mutable scalar limExcess_ = 0, limRawMin_ = GREAT;
        // two layers (resimWindowRecipe twoLayer): the face table of a frame beside the neighbour table
        mutable bool wantFace_ = false;
        mutable std::map<label, scalarField> cacheF_;
        mutable std::vector<double> work_;
        // the gathered band values of a frame (nf values) by frame index
        mutable std::map<label, scalarField> cache_;


    // Private Member Functions

        void init() const;

        void readOutflowMode() const;
        void rimSchemeCoeffs(const scalarField& N, scalarField& lam, scalarField& corr, const scalar t) const;
        //- the neighbour-gradient table at time t on the patch faces (3 doubles per face)
        void nbrGradAt(const scalar t, std::vector<double>& out) const;
        //- lam_ / corr_ of the present update (exact mode with a scheme other than upwind), else empty
        void ensureSchemeCoeffs() const;

        //- the gathered band values of frame i (cached)
        const scalarField& frame(label i) const;

        //- the source value of the faces at time t (the resimValue bracket)
        tmp<scalarField> sourceValue(scalar t) const;

        //- the same per source face (nS_ values; the patch faces unless the window is refined / coarsened)
        tmp<scalarField> sourceValueS(scalar t) const;

        static scalar crBG
        (
            scalar p0, scalar p1, scalar p2, scalar p3,
            scalar t0, scalar t1, scalar t2, scalar t3, scalar t
        );


public:

    //- Runtime type information
    TypeName("resimInternalFace");


    // Constructors

        //- Construct from patch and internal field
        resimInternalFaceFvPatchScalarField
        (
            const fvPatch&,
            const DimensionedField<scalar, volMesh>&
        );

        //- Construct from patch, internal field and dictionary
        resimInternalFaceFvPatchScalarField
        (
            const fvPatch&,
            const DimensionedField<scalar, volMesh>&,
            const dictionary&
        );

        //- Construct by mapping given field onto a new patch
        resimInternalFaceFvPatchScalarField
        (
            const resimInternalFaceFvPatchScalarField&,
            const fvPatch&,
            const DimensionedField<scalar, volMesh>&,
            const fvPatchFieldMapper&
        );

        //- Construct as copy
        resimInternalFaceFvPatchScalarField
        (
            const resimInternalFaceFvPatchScalarField&
        );

        //- Construct as copy setting internal field reference
        resimInternalFaceFvPatchScalarField
        (
            const resimInternalFaceFvPatchScalarField&,
            const DimensionedField<scalar, volMesh>&
        );

        //- Construct and return a clone
        virtual tmp<fvPatchScalarField> clone() const
        {
            return tmp<fvPatchScalarField>
            (
                new resimInternalFaceFvPatchScalarField(*this)
            );
        }

        //- Construct and return a clone setting internal field reference
        virtual tmp<fvPatchScalarField> clone
        (
            const DimensionedField<scalar, volMesh>& iF
        ) const
        {
            return tmp<fvPatchScalarField>
            (
                new resimInternalFaceFvPatchScalarField(*this, iF)
            );
        }


    // Member Functions

        //- Update the coefficients associated with the patch field
        virtual void updateCoeffs();

        //- Convection: upwind by the flux sign (own cell on outflow, the band
        //  cell on inflow)
        virtual tmp<scalarField> valueInternalCoeffs(const tmp<scalarField>&) const;
        virtual tmp<scalarField> valueBoundaryCoeffs(const tmp<scalarField>&) const;

        //- brief 5: the exact outflow face value of every face with the neighbour values of time t and the
        //  present cell values (the check against the source's face value, resimRimFaceCheck)
        tmp<scalarField> rimOutflowValue(const scalar t) const;

        //- Write
        virtual void write(Ostream&) const;
};

} // End namespace Foam

#endif
