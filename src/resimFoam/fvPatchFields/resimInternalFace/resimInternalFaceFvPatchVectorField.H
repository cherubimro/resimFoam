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
    Foam::resimInternalFaceFvPatchVectorField

Description
    The mode-3 window face condition of the velocity that acts as the
    SOURCE's INTERNAL face between the window cell P and the source cell N on
    the other side of the face:

      diffusion and the face value (mixed: refValue = N's value, refGrad 0,
          valueFraction f = dP/(dP + dN), dP = 1/deltaCoeffs on the window
          side, dN the normal distance on the source side): snGrad =
          (x_N - x_P)/(dP + dN), the centred gradient at the true cell-to-cell
          distance, the face value the source's linear interpolation;
      convection (valueInternalCoeffs / valueBoundaryCoeffs): upwind by the
          sign of the face flux (phi/|Sf| > SMALL: outflow);
          convectionOrder second (default) -- inflow: the face TABLE of the
          store (the source's own face value); outflow: U_P + (Cf - C_P) &
          grad(U)_P, a linearUpwind deferred correction with the window's
          grad(U) scheme; convectionOrder first -- inflow U_N, outflow U_P;
      the face HbyA for the pressure flux (rimHbyA, applied by the solver
          before phiHbyA = flux(HbyA)): (1 - f) HbyA_P + f U_N.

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
        convectionOrder         second;
        dataDir                 "constant/boundaryData";
        allowTimeInterpolation  true;
        timeInterpolationScheme cubic;
        value                   ...;    // resimInit: the first store frame
    }

\*---------------------------------------------------------------------------*/

#ifndef resimInternalFaceFvPatchVectorField_H
#define resimInternalFaceFvPatchVectorField_H

#include "mixedFvPatchFields.H"
#include "resimRimScheme.H"
#include "resimWindowRecipe.H"
#include <vector>
#include <string>
#include <map>

namespace Foam
{

class resimInternalFaceFvPatchVectorField
:
    public mixedFvPatchVectorField
{
    // Private data

        fileName dataDir_;
        word fieldTableName_;
        word mapFile_;
        word distanceFile_;
        bool allowTimeInterpolation_;
        bool cubic_;
        word phiName_;
        bool secondOrder_;

        // the frames (times and directory names of <dataDir>/<patch>)
        mutable bool init_;
        mutable bool nbrTable_;
        mutable std::vector<scalar> times_;
        mutable std::vector<std::string> names_;
        mutable std::vector<label> map_;
        mutable scalarField dN_;
        // a refined / coarsened window (resimInit -refineLevel / -coarsenLevel): the store's tables have nS_ source
        // faces, another count than the patch; the spatial recipe (resimWindowRecipe) carries the
        // time-interpolated tables to the patch faces.  Tables of the patch size: no recipe.
        word recipeMethod_{"surface"};
        // snGradForm (2026-11-18, the development line; keyword snGradForm, default stored): the surface-normal
        // gradient from the STORED face value, deltaCoeffs*(value - cell), as fvPatchField::snGrad -- the value of
        // the last evaluation, as the source's internal face has it at the first outer iteration of a step.  mixed:
        // the formula of mixedFvPatchField, which takes refValue, already moved to the new time by updateCoeffs
        // (the form of the development line).  The two differ only in
        // the boundary value of grad(U) of the explicit part of the viscous term, until the next evaluation.
        word snGradForm_{"stored"};
        mutable bool interp_ = false;
        mutable label nS_ = 0;
        mutable resimWindowRecipe recipe_;
        mutable std::vector<double> work_;
        // the neighbour values (nf vectors) and the face table of a frame, by frame index
        mutable std::map<label, vectorField> cacheN_;
        mutable std::map<label, vectorField> cacheT_;
        // the current step's face table (second order, inflow) and outflow deferred correction
        mutable vectorField tab_;
        mutable vectorField corr_;
        // brief 5 (2026-11-19): the outflow face value as the source's internal face (resimRimScheme.H).
        // outflowMode_: exact (default) | scheme | full (PIMPLE rimOutflowCorrection); lam_: the weight of the
        // neighbour value per face (exact mode); nbrC_: the centres of the neighbour cells (the store's nbrPoints,
        // same mesh, static), else empty and the neighbour is placed at Cf + dN n
        mutable word outflowMode_;
        mutable resimRimScheme scheme_;
        mutable scalarField lam_;
        mutable vectorField nbrC_;
        // brief 6 (2026-11-19): the store's neighbour-gradient table of the schemes that need it (filteredLinear2 ...:
        // nbrGradMagSqr<U>; the V forms: nbrGrad<U>; cubic: nbrGaussGrad<U>), see resimRimScheme.H
        mutable resimRimNbrGrad nbrGrad_;


    // Private Member Functions

        void init() const;

        //- PIMPLE rimOutflowCorrection and, in the exact mode, the div scheme of the field (once)
        void readOutflowMode() const;

        //- the exact outflow face value (1 - lam) U_P + lam U_N + corr of every face, U_N given
        void rimSchemeCoeffs(const vectorField& UN, scalarField& lam, vectorField& corr, const scalar t) const;

        //- the neighbour-gradient table at time t on the patch faces (nbrGrad_.nc doubles per face)
        void nbrGradAt(const scalar t, std::vector<double>& out) const;

        //- the neighbour values of frame i (cached)
        const vectorField& frameN(label i) const;

        //- the face table of frame i (cached)
        const vectorField& frameT(label i) const;

        //- the value of the faces at time t (the resimValue bracket), neighbour or table
        tmp<vectorField> sourceValue(scalar t, bool table) const;

        //- the same per source face (nS_ values; the patch faces unless the window is refined / coarsened)
        tmp<vectorField> sourceValueS(scalar t, bool table) const;

        static scalar crBG
        (
            scalar p0, scalar p1, scalar p2, scalar p3,
            scalar t0, scalar t1, scalar t2, scalar t3, scalar t
        );


public:

    //- Runtime type information
    TypeName("resimInternalFace");


    // Constructors

        resimInternalFaceFvPatchVectorField
        (
            const fvPatch&,
            const DimensionedField<vector, volMesh>&
        );

        resimInternalFaceFvPatchVectorField
        (
            const fvPatch&,
            const DimensionedField<vector, volMesh>&,
            const dictionary&
        );

        resimInternalFaceFvPatchVectorField
        (
            const resimInternalFaceFvPatchVectorField&,
            const fvPatch&,
            const DimensionedField<vector, volMesh>&,
            const fvPatchFieldMapper&
        );

        resimInternalFaceFvPatchVectorField
        (
            const resimInternalFaceFvPatchVectorField&
        );

        resimInternalFaceFvPatchVectorField
        (
            const resimInternalFaceFvPatchVectorField&,
            const DimensionedField<vector, volMesh>&
        );

        virtual tmp<fvPatchVectorField> clone() const
        {
            return tmp<fvPatchVectorField>
            (
                new resimInternalFaceFvPatchVectorField(*this)
            );
        }

        virtual tmp<fvPatchVectorField> clone
        (
            const DimensionedField<vector, volMesh>& iF
        ) const
        {
            return tmp<fvPatchVectorField>
            (
                new resimInternalFaceFvPatchVectorField(*this, iF)
            );
        }


    // Member Functions

        //- Update the coefficients associated with the patch field
        virtual void updateCoeffs();

        //- The surface-normal gradient (snGradForm: from the stored face value, or the mixed formula)
        virtual tmp<Field<vector>> snGrad() const;

        //- Convection: upwind by the flux sign (first / second order, see above)
        virtual tmp<Field<vector>> valueInternalCoeffs(const tmp<scalarField>&) const;
        virtual tmp<Field<vector>> valueBoundaryCoeffs(const tmp<scalarField>&) const;

        //- The rim HbyA for the pressure flux: (1 - f) HbyA_P + f U_N
        //  (HbyAInternal: HbyA at the patch's face cells)
        tmp<vectorField> rimHbyA(const vectorField& HbyAInternal) const;

        bool secondOrder() const noexcept { return secondOrder_; }

        //- brief 5: the exact outflow face value of every face with the neighbour values of time t and the
        //  present cell values (the check against the source's face value, resimRimFaceCheck)
        tmp<vectorField> rimOutflowValue(const scalar t) const;

        //- true when the store is taken through the spatial recipe (a refined or coarsened window: the store's
        //  face count differs from the patch); reads the store on the first call
        bool usesRecipe() const { init(); return interp_; }

        //- Write
        virtual void write(Ostream&) const;
};

} // End namespace Foam

#endif
