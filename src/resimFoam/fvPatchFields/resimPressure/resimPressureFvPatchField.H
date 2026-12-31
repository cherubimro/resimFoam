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
    Foam::resimPressureFvPatchScalarField

Group
    grpInletBoundaryConditions

Description
    Coupled pressure boundary condition for space-time window reconstruction.

    This BC blends Dirichlet (extracted pressure) and Neumann (extracted gradient)
    conditions based on the local flux. Two blending modes are available:

    flowDirection mode (original):
    - At inflow faces: Uses more Dirichlet weight (pressure enters domain)
    - At outflow faces: Uses more Neumann weight (pressure from interior dominates)

    fluxMagnitude mode (recommended):
    - At stagnant faces (zero flux): Uses Dirichlet (safe to prescribe pressure)
    - At active flow faces: Uses Neumann (gradient for continuity compatibility)

    The blending provides proper pressure coupling at the extraction boundary,
    which is critical because pressure is governed by an elliptic equation and
    cutting the domain artificially severs the pressure influence from outside.

    Mathematical formulation (mixed BC):
    \f[
        p_f = w \cdot p_{Dirichlet} + (1-w) \cdot (p_C + \nabla p_{Neumann} \cdot d)
    \f]

    where:
    - w = blending weight (function of flux)
    - p_Dirichlet = time-interpolated extracted pressure
    - p_C = cell center value (from solver)
    - grad p_Neumann = time-interpolated extracted normal gradient
    - d = distance from cell center to face center

Usage
    \table
        Property     | Description                      | Required | Default
        dataDir      | boundaryData directory path      | no       | constant/boundaryData
        phi          | flux field name                  | no       | phi
        blendingMode | flowDirection or fluxMagnitude   | no       | fluxMagnitude
        dirichletWeight | base Dirichlet weight         | no       | 0.8
        neumannWeight | base Neumann weight             | no       | 0.8
        transitionWidth | flux transition width         | no       | 0.1
        allowTimeInterpolation | permit interpolation   | no       | true
        timeInterpolationScheme | linear or cubic       | no       | cubic
        spatialRecipe | auto, box or surface (resimFaceRecipe.H) | no  | auto
        gradpOutward | auto, true or false: turn a source-oriented gradp table outward | no | auto
        fluxTarget   | velocity or source (with inflowPressure fluxConsistent) | no | velocity
        fluxAllFaces | the source flux on every face (fluxTarget source) | no | false
        levelPin     | no reference face, the level from the p table (fluxAllFaces) | no | false
        fluxPressureGradient | table or flux: the gradient of the flux faces (fluxAllFaces) | no | table
    \endtable

    The blending weight, exactly as computed (blendingMode fluxMagnitude,
    what resimInit -mode3BC writes).  With phi the flux through the window
    face, positive along the window's OUTWARD normal (the patch flux), and
    max|phi| taken over all faces of the patch, on all processes:

        phiHat = phi / max|phi|
        w = w_D + (1 - w_N - w_D) tanh(|phiHat| / Delta_w),   0 <= w <= 1

    w is the valueFraction of the mixed condition: p_face = w p_table +
    (1 - w)(p_cell + gradp_table / deltaCoeffs).  With the defaults
    w_D = dirichletWeight 0.8, w_N = neumannWeight 0.8, Delta_w =
    transitionWidth 0.1 it goes from 0.8 on a face without flow to 0.2 on a
    face with strong flow, in either direction.  (blendingMode
    flowDirection is the signed form w = 1/2 [(w_D + 1 - w_N) - (w_D - 1 +
    w_N) tanh(phiHat / Delta_w)]: w_D at strong inflow, 1 - w_N at strong
    outflow.)  blendFlux absolute adds the mesh flux to phi on a moving
    patch.

    v1.2 (options from the development line; the flux options are off by default, gradpOutward is auto):

      spatialRecipe   a window finer or coarser than the source, or
                      decomposed, that rotates or co-rotates: the tables go
                      through the surface recipe with the store's points
                      turned to the window position (resimFaceRecipe.H);
      gradpOutward    a store whose gradp is along the source face normal
                      (resimFoam v1.1, normalGradientOrientation source):
                      the sign of every face from the store's
                      oldInternalFaces/gradpSign when present, else (only
                      with gradpOutward true) by the rule of an axis-aligned
                      box in a mesh whose face normals point along +x, +y,
                      +z.  auto (default): on when the store has the sign
                      file, off without it (the box rule is not right on
                      every mesh) and with controlDict resimLegacy;
      fluxTarget source   stage 46: the target of the flux-consistent inflow
                      faces is the source's face flux table
                      oldInternalFaces/<time>/phi (resimExtract
                      extractRimFlux true; relative, window-outward) plus the
                      mesh flux, instead of U_b & Sf;
      fluxAllFaces    stage 47: that flux on EVERY face (Neumann), the
                      pressure table on one reference face (the strongest
                      outflow face of the first step that has the table);
      levelPin        stage 48: no reference face; pimpleFoamPrecise shifts
                      the pressure after the solve so that the mean over the
                      rim faces of (owner cell p - table p) is zero.

    Example of the boundary condition specification:
    \verbatim
    <patchName>
    {
        type            resimPressure;
        dataDir         "constant/boundaryData";
        phi             phi;
        blendingMode    fluxMagnitude;
        dirichletWeight 0.8;
        neumannWeight   0.8;
        transitionWidth 0.1;
        allowTimeInterpolation  true;
        timeInterpolationScheme cubic;
        value           uniform 0;
    }
    \endverbatim

SourceFiles
    resimPressureFvPatchScalarField.C

\*---------------------------------------------------------------------------*/

#ifndef resimPressureFvPatchScalarField_H
#define resimPressureFvPatchScalarField_H

#include "mixedFvPatchFields.H"
#include "instantList.H"
#include "spatialInterpolation2D.H"
#include "resimFaceRecipe.H"
#include "boundBox.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{

/*---------------------------------------------------------------------------*\
       Class resimPressureFvPatchScalarField Declaration
\*---------------------------------------------------------------------------*/

class resimPressureFvPatchScalarField
:
    public mixedFvPatchScalarField
{
public:

    //- Time interpolation scheme enumeration
    enum class timeInterpScheme
    {
        NONE,       //!< No interpolation (exact timestep match required)
        LINEAR,     //!< Linear interpolation (2 points)
        CUBIC       //!< Catmull-Rom cubic spline (4 points)
    };

    //- Blending mode enumeration
    enum class blendingMode
    {
        FLOW_DIRECTION,  //!< Dirichlet at inflow, Neumann at outflow (original)
        FLUX_MAGNITUDE   //!< Dirichlet at stagnant faces, Neumann at flowing faces
    };

private:

    // Private Data

        //- Path to boundaryData directory
        fileName dataDir_;

        //- Name of the pressure field data file (defaults to "p")
        word pressureFieldName_;

        //- Name of the pressure gradient field data file (defaults to "gradp")
        word gradientFieldName_;

        //- Name of flux field
        word phiName_;

        //- Stage 42 (diagnostic): the blend weights by the absolute flux
        //  (phi + meshPhi on a moving patch); default the flux as found
        bool blendAbsolute_;

        //- Stage 45: inflowPressure blend (default: the Dirichlet / Neumann
        //  blend on every face) or fluxConsistent (the faces where the rim U
        //  is Dirichlet -- relative flux <= 0 -- get the Neumann gradient
        //  that makes the face flux equal to U_b & Sf, as fixedFluxPressure:
        //  the velocity and the pressure of the source are no longer both
        //  imposed on the same face; the outflow faces keep the blend)
        word inflowMode_;

        //- Stage 45: the flux-consistent gradient set by the solver
        //  (pEqn.H, after constrainPressure) for the current assembly
        scalarField fluxGrad_;
        bool fluxGradSet_;

        //- Stage 44: the rim normal gradient: table (the stored gradient
        //  field), compact ((p_band - p_face)/dN of the source per frame from
        //  the store's band cells: oldInternalFaces/upwindCell + bandDistance,
        //  ghostCells/<time>/p), auto (compact when those exist); default table
        //  (stage 44 validation: compact / oriented made the DT window p worse)
        word gradientMode_;

        //- Stage 44: -1 undecided, 0 table, 1 compact; the band map / distance
        mutable int compactState_;
        mutable labelList bandMap_;
        mutable scalarField bandDist_;

        //- Base Dirichlet weight at inflow (default 0.8)
        scalar dirichletWeight_;

        //- Base Neumann weight at outflow (default 0.8)
        scalar neumannWeight_;

        //- Flux transition width for blending (default 0.1)
        scalar transitionWidth_;

        //- Blending mode (flowDirection or fluxMagnitude)
        blendingMode blendingMode_;

        //- If true, allow temporal interpolation for missing timesteps
        bool allowTimeInterpolation_;

        //- Time interpolation scheme (none, linear, or cubic)
        timeInterpScheme timeInterpolationScheme_;

        //- List of available time directories
        mutable instantList sampleTimes_;

        //- Time indices for interpolation [i0, i1, i2, i3] for cubic.
        //  These are the (possibly strided) PRESSURE-VALUE indices.
        mutable label sampleTimeIndex0_;
        mutable label sampleTimeIndex1_;
        mutable label sampleTimeIndex2_;
        mutable label sampleTimeIndex3_;

        //- Sub-sampling stride for the pressure VALUE while gradp stays dense.
        //  Mirrors valueSubsampleStride in the advective BC: reads the DENSE
        //  boundaryData (gradp every step) but only uses every Nth knot for the
        //  p value (interpolated), while gradp is read at the EXACT step (no
        //  time interpolation). 1 (default) => byte-for-byte legacy behaviour.
        label valueSubsampleStride_;

        //- If true, gradp is ALSO sub-sampled+interpolated on the strided value
        //  knots (experiment 3: test whether gradp tolerates time interpolation
        //  even though gradU does not). If false (default) gradp is read DENSE +
        //  exact per step. Only meaningful when valueSubsampleStride_ > 1.
        bool interpolateGradP_;

        //- gradient (gradp) time indices. DENSE (exact per step) when
        //  interpolateGradP_ is false; equal to the strided value indices when
        //  interpolateGradP_ is true.
        mutable label gradTimeIndex0_;
        mutable label gradTimeIndex1_;
        mutable label gradTimeIndex2_;
        mutable label gradTimeIndex3_;

        //- Cached pressure values at the 4 time levels
        mutable scalarField sampledPressure0_;
        mutable scalarField sampledPressure1_;
        mutable scalarField sampledPressure2_;
        mutable scalarField sampledPressure3_;

        //- Cached gradient values at the 4 time levels
        mutable scalarField sampledGradient0_;
        mutable scalarField sampledGradient1_;
        mutable scalarField sampledGradient2_;
        mutable scalarField sampledGradient3_;

        //- Whether metadata has been validated
        mutable bool metadataValidated_;

        //- Spatial interpolation helper (for multi-resolution support)
        mutable autoPtr<spatialInterpolation2D> spatialInterpPtr_;

        //- Bounding box for spatial interpolation
        mutable boundBox boundingBox_;

        //- Whether spatial interpolation has been initialized
        mutable bool spatialInterpInitialized_;

        //- v1.2: the surface recipe and the rotation of the store's
        //  points (a refined, coarsened or decomposed window that rotates
        //  or co-rotates); see resimFaceRecipe.H
        mutable resimFaceRecipe faceRecipe_;

        //- v1.2: options that are off by default
        struct rimOptions
        {
            int gradpOutward = 2;        // a source-oriented gradp turned outward: 0 off, 1 on, 2 auto
            bool fluxSource = false;     // stage 46: fluxTarget source
            bool fluxAll = false;        // stage 47: fluxAllFaces
            bool levelPin = false;       // stage 48: levelPin
            bool fluxGradTable = false;  // v1.2: fluxPressureGradient table
        };
        rimOptions opt_;

        //- gradpOutward: -1 undecided, 0 not applied, 1 applied; the signs
        mutable int gradSignState_ = -1;
        mutable scalarField gradSign_;

        //- fluxTarget source: the frames of the rim flux table in use, the
        //  table of this step on the patch faces, the steps without it
        mutable labelList fluxFrameIdx_;
        mutable List<scalarField> fluxFrames_;
        mutable label fluxFrameNext_ = 0;
        mutable scalarField fluxTab_;
        mutable label fluxMiss_ = 0;

        //- the flux gradient of this assembly was formed with the source table
        bool fluxGradFromSource_ = false;

        //- fluxAllFaces: the reference face (-1 undecided, -2 on another process)
        label refFace_ = -1;

        //- levelPin: number of reports
        label levelReport_ = 0;


    // Private Member Functions

        //- Find available time directories
        void findSampleTimes() const;

        //- Read pressure field data from file
        scalarField readPressureData(const instant& timeDir) const;

        //- Read gradient field data from file
        scalarField readGradientData(const instant& timeDir) const;

        //- Stage 44: decide table / compact once (gradientMode)
        bool useCompactGradient() const;

        //- Update the sampled data
        void checkTable();

        //- Validate extraction metadata
        void validateMetadata() const;

        //- Initialize spatial interpolation if needed (for multi-resolution)
        void initSpatialInterpolation() const;

        //- gradpOutward: the sign per patch face (empty: not applied)
        const scalarField& gradSign() const;

        //- A scalar rim table of a frame; false when the frame has no such file
        bool readRimScalars(const instant& timeDir, const word& name, scalarField& out) const;

        //- Compute blending weights based on flux direction
        //  Returns valueFraction for mixed BC (1 = pure Dirichlet, 0 = pure Neumann)
        tmp<scalarField> computeBlendingWeights() const;

        //- Centripetal Catmull-Rom cubic spline interpolation
        scalar catmullRomCentripetal
        (
            scalar p0,
            scalar p1,
            scalar p2,
            scalar p3,
            scalar t0,
            scalar t1,
            scalar t2,
            scalar t3,
            scalar t
        ) const;


public:

    //- Runtime type information
    TypeName("resimPressure");


    // Constructors

        //- Construct from patch and internal field
        resimPressureFvPatchScalarField
        (
            const fvPatch&,
            const DimensionedField<scalar, volMesh>&
        );

        //- Construct from patch, internal field and dictionary
        resimPressureFvPatchScalarField
        (
            const fvPatch&,
            const DimensionedField<scalar, volMesh>&,
            const dictionary&
        );

        //- Construct by mapping given field onto a new patch
        resimPressureFvPatchScalarField
        (
            const resimPressureFvPatchScalarField&,
            const fvPatch&,
            const DimensionedField<scalar, volMesh>&,
            const fvPatchFieldMapper&
        );

        //- Construct as copy
        resimPressureFvPatchScalarField
        (
            const resimPressureFvPatchScalarField&
        );

        //- Construct and return a clone
        virtual tmp<fvPatchScalarField> clone() const
        {
            return tmp<fvPatchScalarField>
            (
                new resimPressureFvPatchScalarField(*this)
            );
        }

        //- Construct as copy setting internal field reference
        resimPressureFvPatchScalarField
        (
            const resimPressureFvPatchScalarField&,
            const DimensionedField<scalar, volMesh>&
        );

        //- Construct and return a clone setting internal field reference
        virtual tmp<fvPatchScalarField> clone
        (
            const DimensionedField<scalar, volMesh>& iF
        ) const
        {
            return tmp<fvPatchScalarField>
            (
                new resimPressureFvPatchScalarField(*this, iF)
            );
        }


    // Member Functions

        // Mapping functions

            //- Map (and resize as needed) from self given a mapping object
            virtual void autoMap(const fvPatchFieldMapper&);

            //- Reverse map the given fvPatchField onto this fvPatchField
            virtual void rmap(const fvPatchScalarField&, const labelList&);


        // Evaluation functions

            //- Update the coefficients associated with the patch field
            virtual void updateCoeffs();

            //- Stage 45: the inflow faces take the flux-consistent gradient
            bool fluxConsistentInflow() const noexcept
            {
                return inflowMode_ == "fluxConsistent";
            }

            //- Stage 45: (phiHbyA_b - target)/(|Sf| rAU_b) from the solver;
            //  fromSource: the target was the source's rim flux table
            void setFluxGradient(const scalarField& snGradp, const bool fromSource = false)
            {
                fluxGrad_ = snGradp;
                fluxGradSet_ = true;
                fluxGradFromSource_ = fromSource;
            }

            //- Stage 46: fluxTarget source
            bool fluxTargetSource() const noexcept { return opt_.fluxSource; }

            //- v1.2 (fluxPressureGradient table, with fluxAllFaces): the
            //  pressure gradient of the flux faces is the STORE's (the gradp table),
            //  and the solver makes the flux right by setting the face value of
            //  phiHbyA to  target + rAU |Sf| gradp  instead of deriving the gradient
            //  from a phiHbyA that holds only the face velocity
            bool fluxGradientFromTable() const noexcept { return opt_.fluxGradTable && fluxGradFromSource_; }

            //- Stage 46: the source's rim flux of this time on the patch
            //  faces (relative to the mesh, window-outward); an empty field
            //  when a frame needed has no phi table (the solver then keeps
            //  the velocity target for this step)
            const scalarField& sourceFluxTable();

            //- Stage 48: the level is pinned in this step
            bool levelPinActive() const noexcept
            {
                return opt_.levelPin && fluxGradFromSource_;
            }

            //- Stage 48: the mean over the rim faces (all processes) of
            //  (owner cell p - table p); the solver subtracts it from p
            scalar levelOffset() const;

            //- Stage 48: report the shift (the first steps, then rarely)
            void reportLevel(const scalar off);


        // I-O

            //- Write
            virtual void write(Ostream&) const;
};


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //
