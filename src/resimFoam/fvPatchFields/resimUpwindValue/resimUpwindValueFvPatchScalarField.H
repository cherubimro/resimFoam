/*---------------------------------------------------------------------------*\
  resimFoam -- resimUpwindValue (stage 38, 2026-10-21): the mode-3 rim condition
  of a transported scalar (k, omega) that reproduces the SOURCE's convective
  flux through the rim.  The source transports k / omega with an upwind scheme:
  through a rim face the convective flux carries the upwind CELL value -- the
  cell outside the window on an inflow face, the window's own cell on an
  outflow face -- while the face tables of resimValue / resim impose the
  interpolated FACE value (the window then receives 6 % less k through the
  draft-tube rim, stage 38).  Here:

    inflow face  (phi <= 0): Dirichlet, value = the source's band cell adjacent
                             to the face (ghostCells/<time>/<field> of the
                             store, the first band layer, through the map
                             <dataDir>/<patch>/<mapFile>: band cell per face),
                             interpolated in time as resimValue (exact frame,
                             linear, or centripetal Catmull-Rom (Barry-Goldman)
                             with allowTimeInterpolation / timeInterpolationScheme);
    outflow face (phi > 0):  zeroGradient (valueFraction 0, refGrad 0): the
                             convective outflux carries the cell value as the
                             source's upwind scheme does.

  The map comes from the store's one-time files.
\*---------------------------------------------------------------------------*/

#ifndef resimUpwindValueFvPatchScalarField_H
#define resimUpwindValueFvPatchScalarField_H

#include "mixedFvPatchFields.H"
#include <vector>
#include <string>
#include <map>

namespace Foam
{

class resimUpwindValueFvPatchScalarField
:
    public mixedFvPatchScalarField
{
    // Private data

        fileName dataDir_;
        word fieldTableName_;
        word mapFile_;
        bool allowTimeInterpolation_;
        bool cubic_;
        word phiName_;

        // the frames (times and directory names of <dataDir>/ghostCells)
        mutable bool init_;
        mutable std::vector<scalar> times_;
        mutable std::vector<std::string> names_;
        mutable std::vector<label> map_;
        // the gathered band values of a frame (nf values) by frame index
        mutable std::map<label, scalarField> cache_;


    // Private Member Functions

        void init() const;

        //- the gathered band values of frame i (cached)
        const scalarField& frame(label i) const;

        //- the source value of the faces at time t (the resimValue bracket)
        tmp<scalarField> sourceValue(scalar t) const;

        static scalar crBG
        (
            scalar p0, scalar p1, scalar p2, scalar p3,
            scalar t0, scalar t1, scalar t2, scalar t3, scalar t
        );


public:

    //- Runtime type information
    TypeName("resimUpwindValue");


    // Constructors

        //- Construct from patch and internal field
        resimUpwindValueFvPatchScalarField
        (
            const fvPatch&,
            const DimensionedField<scalar, volMesh>&
        );

        //- Construct from patch, internal field and dictionary
        resimUpwindValueFvPatchScalarField
        (
            const fvPatch&,
            const DimensionedField<scalar, volMesh>&,
            const dictionary&
        );

        //- Construct by mapping given field onto a new patch
        resimUpwindValueFvPatchScalarField
        (
            const resimUpwindValueFvPatchScalarField&,
            const fvPatch&,
            const DimensionedField<scalar, volMesh>&,
            const fvPatchFieldMapper&
        );

        //- Construct as copy
        resimUpwindValueFvPatchScalarField
        (
            const resimUpwindValueFvPatchScalarField&
        );

        //- Construct as copy setting internal field reference
        resimUpwindValueFvPatchScalarField
        (
            const resimUpwindValueFvPatchScalarField&,
            const DimensionedField<scalar, volMesh>&
        );

        //- Construct and return a clone
        virtual tmp<fvPatchScalarField> clone() const
        {
            return tmp<fvPatchScalarField>
            (
                new resimUpwindValueFvPatchScalarField(*this)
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
                new resimUpwindValueFvPatchScalarField(*this, iF)
            );
        }


    // Member Functions

        //- Update the coefficients associated with the patch field
        virtual void updateCoeffs();

        //- Write
        virtual void write(Ostream&) const;
};

} // End namespace Foam

#endif
