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

\*---------------------------------------------------------------------------*/

#include "corotCellLimitedGrad.H"
#include "fvMesh.H"
#include "volFields.H"
#include "uniformDimensionedFields.H"
#include "quaternion.H"
#include "transformField.H"
#include "gaussGrad.H"
#include <type_traits>

// * * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * //

template<class Type>
Foam::tmp
<
    Foam::GeometricField
    <
        typename Foam::outerProduct<Foam::vector, Type>::type,
        Foam::fvPatchField,
        Foam::volMesh
    >
>
Foam::fv::corotCellLimitedGrad<Type>::calcGrad
(
    const GeometricField<Type, fvPatchField, volMesh>& vsf,
    const word& name
) const
{
    typedef typename outerProduct<vector, Type>::type GradType;
    typedef GeometricField<GradType, fvPatchField, volMesh> GradFieldType;

    const fvMesh& mesh = this->mesh();
    const objectRegistry& db = mesh.thisDb();

    if constexpr (std::is_same<Type, vector>::value)
    {
        if
        (
            db.foundObject<uniformDimensionedScalarField>("corotThetaRel")
         && db.foundObject<uniformDimensionedVectorField>("corotAxis")
        )
        {
            const scalar th =
                db.lookupObject<uniformDimensionedScalarField>("corotThetaRel").value();
            const vector ax =
                db.lookupObject<uniformDimensionedVectorField>("corotAxis").value();
            const quaternion q(ax, th);
            const tensor R(q.R());             // rotating basis -> fixed basis

            // the field in the fixed basis (the same patch types: the patch
            // values are assigned, the limiter reads them)
            GeometricField<Type, fvPatchField, volMesh> vfix
            (
                IOobject
                (
                    vsf.name() + "_corotFixed",
                    vsf.instance(),
                    db,
                    IOobject::NO_READ,
                    IOobject::NO_WRITE,
                    IOobject::NO_REGISTER
                ),
                vsf
            );
            vfix.primitiveFieldRef() = transform(R, vsf.primitiveField());
            typename GeometricField<Type, fvPatchField, volMesh>::Boundary& bf =
                vfix.boundaryFieldRef();
            forAll(bf, patchi)
            {
                if (bf[patchi].size())
                {
                    bf[patchi] == transform(R, vsf.boundaryField()[patchi]);
                }
            }

            tmp<GradFieldType> tG = basicGradScheme_().calcGrad(vfix, name);
            GradFieldType& G = tG.ref();
            // the derivatives are taken on the STATIC mesh (the rotating coordinates):
            // only the components of the field were rotated, so the limited gradient
            // is G' = G_rot R^T (the columns rotated), and back: G_rot = G' R.
            // (R^T G' R would also rotate the derivative index: measured, stage 3
            // session A, 1.8e-4 of U at step 1 growing to a blow-up at step 193.)
            G.primitiveFieldRef() = (G.primitiveField() & R);
            typename GradFieldType::Boundary& gbf = G.boundaryFieldRef();
            forAll(gbf, patchi)
            {
                if (gbf[patchi].size())
                {
                    gbf[patchi] == (G.boundaryField()[patchi] & R);
                }
            }
            // The normal component of the boundary gradient from the ORIGINAL
            // (rotating-basis) field: vfix is a copy of vsf whose patch values
            // were rotated but whose patch data (refValue / refGrad of the mixed
            // rim patch resimInternalFace, read from the store in the rotating
            // basis) were not, so snGrad(vfix) at the rim mixes the two bases
            // (an error growing with theta_n - theta_ref; stage 3 session B:
            // RC4F 0,52 % of U vs the full domain against 0,43 % with the
            // rotating-basis limiter, the identity of the first steps intact).
            // snGrad(vsf) in the rotating basis is exactly R^T snGrad(U_abs).
            fv::gaussGrad<Type>::correctBoundaryConditions(vsf, G);
            return tG;
        }
    }

    return basicGradScheme_().calcGrad(vsf, name);
}


// ************************************************************************* //
