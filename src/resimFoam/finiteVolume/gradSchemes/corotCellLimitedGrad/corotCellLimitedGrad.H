/*---------------------------------------------------------------------------*\
  =========                 |
  \\      /  F ield         | resimFoam: 4D simulation-window reconstruction
   \\    /   O peration     | built on OpenFOAM
    \\  /    A nd           | https://dev.cs.upt.ro/alin.anton/resimFoam
     \\/     M anipulation  |
-------------------------------------------------------------------------------
    Copyright (C) 2026 Alin-Adrian Anton <alin.anton@upt.ro>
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
    Foam::fv::corotCellLimitedGrad

Description
    The source's component-wise limited gradient (cellLimited Gauss linear 1)
    of a VECTOR field computed in the FIXED (absolute) basis for a
    co-rotating window replay (corotFrame, variant A): OpenFOAM's cellLimited
    limits every Cartesian component separately, so its result depends on
    the basis -- the only non-covariant element of the source's
    discretisation (measured, co-rotating frame stage 2: with the limiter the
    co-rotating replay differs from the kinematic one by 3e-6 of U at the
    first step, without it by 3e-11).  Here the field is rotated into the
    fixed basis with R(theta_n - theta_ref) (the registered corotThetaRel and
    corotAxis of corotFrame), the limited gradient taken there with the
    scheme named after this one's name, and the gradient tensor rotated back:
    G_rot = R^T G_fix R.  Without an active frame (no registered angle) the
    scheme is the inner one.  Scalars are not rotated (covariant anyway).

        gradSchemes
        {
            grad(U)     corotCellLimited Gauss linear 1;   // = cellLimited Gauss linear 1 in the fixed basis
        }

SourceFiles
    corotCellLimitedGrad.C
    corotCellLimitedGrads.C

\*---------------------------------------------------------------------------*/

#ifndef corotCellLimitedGrad_H
#define corotCellLimitedGrad_H

#include "gradScheme.H"
#include "ITstream.H"
#include "tokenList.H"

namespace Foam
{
namespace fv
{

template<class Type>
class corotCellLimitedGrad
:
    public fv::gradScheme<Type>
{
    // Private data

        //- The inner limited scheme: "cellLimited" + the rest of the entry
        tmp<fv::gradScheme<Type>> basicGradScheme_;


    // Private Member Functions

        //- No copy construct
        corotCellLimitedGrad(const corotCellLimitedGrad&) = delete;

        //- No copy assignment
        void operator=(const corotCellLimitedGrad&) = delete;


public:

    //- Runtime type information
    TypeName("corotCellLimited");


    // Constructors

        //- Construct from mesh and schemeData
        corotCellLimitedGrad(const fvMesh& mesh, Istream& schemeData)
        :
            gradScheme<Type>(mesh),
            basicGradScheme_(nullptr)
        {
            tokenList toks;
            while (!schemeData.eof())
            {
                token t(schemeData);
                if (!t.good()) break;
                toks.append(t);
            }
            tokenList inner(toks.size() + 1);
            inner[0] = token(word("cellLimited"));
            forAll(toks, i) inner[i + 1] = toks[i];
            ITstream is("corotCellLimited", inner);
            basicGradScheme_ = fv::gradScheme<Type>::New(mesh, is);
        }


    // Member Functions

        //- Return the gradient of the given field calculated in the fixed
        //  basis (vectors) with the inner cellLimited scheme
        virtual tmp
        <
            GeometricField
            <typename outerProduct<vector, Type>::type, fvPatchField, volMesh>
        > calcGrad
        (
            const GeometricField<Type, fvPatchField, volMesh>& vsf,
            const word& name
        ) const;
};

} // End namespace fv
} // End namespace Foam

#ifdef NoRepository
    #include "corotCellLimitedGrad.C"
#endif

#endif

// ************************************************************************* //
