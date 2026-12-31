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
    Foam::resimTableFvPatchField

Group
    grpInletBoundaryConditions

Description
    Boundary condition for space-time window reconstruction.

    Reads pre-computed face values from boundaryData directory structure.
    Unlike timeVaryingMappedFixedValue, this BC:
    - Does NO spatial interpolation (values are pre-computed for exact faces)
    - Only does temporal interpolation between available timesteps
    - Expects face values computed via linear cell-to-face interpolation

    The boundaryData structure:
    \verbatim
        constant/boundaryData/<patchName>/
            points              (optional, not used - no spatial mapping)
            <time1>/
                <fieldName>     (face values as Field<Type>)
            <time2>/
                <fieldName>
            ...
    \endverbatim

Usage
    \table
        Property     | Description                      | Required | Default
        dataDir      | boundaryData directory path      | no       | constant/boundaryData
        setAverage   | adjust mapped field average      | no       | false
        offset       | offset value added to field      | no       | Zero
        fixesValue   | report to adjustPhi that values are fixed | no | true
        allowTimeInterpolation | permit interpolation for missing timesteps | no | false
        timeInterpolationScheme | interpolation method: linear or cubic | no | linear
        reportFlux   | print net flux through patch (velocity field only) | no | false
    \endtable

    Note: When allowTimeInterpolation is false (default), the BC requires exact
    timestep matching and will error if the simulation time does not match an
    available sample time. When true, interpolation between available timesteps
    is permitted using the selected scheme. Extrapolation outside the extraction
    window [startTime, stopTime] is NEVER allowed regardless of this setting.

    Time interpolation schemes:
    - linear: Simple linear interpolation between 2 bracketing timesteps
    - cubic: Centripetal Catmull-Rom cubic spline using 4 timesteps. Handles
      non-uniform time spacing correctly (important for adaptive timestepping).
      Smoother than linear, better for turbulent flows. Falls back to linear
      at start/end of time range where only 2 points are available.

    Example of the boundary condition specification:
    \verbatim
    <patchName>
    {
        type            resim;
        dataDir         "constant/boundaryData";
        setAverage      false;
        offset          (0 0 0);    // For vectors
        fixesValue      true;       // Tell adjustPhi to exclude this patch
        allowTimeInterpolation  true;   // Allow interpolation for missing timesteps
        timeInterpolationScheme cubic;  // Use cubic spline (or "linear")
        value           uniform (0 0 0);
    }
    \endverbatim

SourceFiles
    resimTableFvPatchField.C

\*---------------------------------------------------------------------------*/

#ifndef resimTableFvPatchField_H
#define resimTableFvPatchField_H

#include "fixedValueFvPatchFields.H"
#include "instantList.H"
#include "spatialInterpolation2D.H"
#include "resimFaceRecipe.H"
#include "boundBox.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{

/*---------------------------------------------------------------------------*\
              Class resimTableFvPatchField Declaration
\*---------------------------------------------------------------------------*/

template<class Type>
class resimTableFvPatchField
:
    public fixedValueFvPatchField<Type>
{
public:

    //- Time interpolation scheme enumeration
    enum class timeInterpScheme
    {
        LINEAR,     //!< Linear interpolation (2 points)
        CUBIC       //!< Catmull-Rom cubic spline (4 points)
    };

private:

    // Private Data

        //- Path to boundaryData directory
        fileName dataDir_;

        //- Name of the field data file (defaults to field name)
        word fieldTableName_;

        //- If true, adjust average of mapped field to match offset
        bool setAverage_;

        //- Offset value added to field
        Type offset_;

        //- If true, report to adjustPhi that this patch fixes values
        bool fixesValue_;

        //- If true, allow temporal interpolation for missing timesteps
        //  If false (default), require exact timestep matching
        //  Note: extrapolation outside [startTime, stopTime] is NEVER allowed
        bool allowTimeInterpolation_;

        //- Time interpolation scheme (linear or cubic)
        timeInterpScheme timeInterpolationScheme_;

        //- If true, report net flux through patch at each timestep (velocity field only)
        bool reportFlux_;

        //- SPONGE 2026-06-10: source-value weight at strong-INFLOW faces.
        //  1.0 (default) = pure source value (legacy hard Dirichlet)
        scalar spongeInflowWeight_;

        //- SPONGE 2026-06-10: source-value weight at strong-OUTFLOW faces.
        //  Values < 1 relax the prescribed value toward the interior
        //  (zero-gradient) value so outgoing vortices exit instead of
        //  reflecting at the hard Dirichlet wall. 1.0 (default) = disabled
        scalar spongeOutflowWeight_;

        //- SPONGE: width of tanh transition between inflow/outflow weights
        //  (in units of normalized face flux). Default 0.1
        scalar spongeTransitionWidth_;

        //- SPONGE: name of the flux field used for flow-direction detection
        word phiName_;

        //- SPONGE: temporal relaxation factor for the per-face weights.
        //  1.0 (default) = instantaneous w(phi) (legacy). Values < 1 low-pass
        //  filter the weights: w = (1-r)*w_prev + r*w_now, suppressing the
        //  per-step inflow/outflow weight flip-flop that destabilizes faces
        //  where a vortex makes phi oscillate around zero
        scalar spongeWeightRelax_;

        //- SPONGE: previous-call per-face weights (for temporal relaxation)
        mutable scalarField spongeWeightsPrev_;

        //- SPONGE: final inflow weight after the cold-start ramp.
        //  Defaults to spongeInflowWeight (no ramp effect)
        scalar spongeInflowWeightFinal_;

        //- SPONGE: duration (s) of the linear ramp from spongeInflowWeight
        //  to spongeInflowWeightFinal, measured from the EXTRACTION WINDOW
        //  START (first sample time), so restarts are ramp-invariant.
        //  0 (default) = no ramp
        scalar spongeRampTime_;

        //- SPONGE: target inflow weight of the SECOND ramp segment
        //  (firm anchoring for the late, drift-prone window phase).
        //  Defaults to spongeInflowWeightFinal (segment inactive)
        scalar spongeInflowWeightFinal2_;

        //- SPONGE: start of the second segment, as an OFFSET (s) from the
        //  extraction window start
        scalar spongeRampStart2_;

        //- SPONGE: duration (s) of the second ramp segment. 0 (default) = off
        scalar spongeRampTime2_;

        //- ADAPTIVE SPONGE: enable drift-feedback inflow weight (portable
        //  alternative to time-scheduled ramps). The BC measures the
        //  patch-averaged normalized mismatch D = rms(psi_int - psi_src)/URef,
        //  low-pass filters it (spongeDriftTimeConst), and maps it to
        //  wIn_adapt = wMin + (wMax-wMin)*min(Dfilt/Dref, 1).
        //  Effective inflow weight = max(ramped wIn, wIn_adapt) so the
        //  cold-start ramp anchor is preserved. Default false
        bool spongeAdaptive_;

        //- ADAPTIVE: EMA time constant (s) for the drift filter — order of
        //  the dominant unsteadiness period so transients are absorbed and
        //  only secular drift moves the weight. Default 0.5
        scalar spongeDriftTimeConst_;

        //- ADAPTIVE: velocity (field) scale used to normalize the drift
        scalar spongeDriftURef_;

        //- ADAPTIVE: drift level at which the weight reaches wMax. Default 0.1
        scalar spongeDriftRef_;

        //- ADAPTIVE: weight bounds
        scalar spongeAdaptiveWMin_;
        scalar spongeAdaptiveWMax_;

        //- ADAPTIVE: report Dfilt + wIn each step on the master rank
        bool spongeReportDrift_;

        //- ADAPTIVE: filtered drift state + last filter-advance time
        mutable scalar spongeDriftFilt_;
        mutable scalar spongeDriftLastT_;

        //- GEOMETRIC sponge: key the inflow/outflow weight split off the
        //  FACE NORMAL direction relative to the mean-flow direction
        //  instead of the instantaneous flux sign. Upstream faces
        //  (outward normal against the flow) get the inflow weight
        //  (admittance), downstream faces the outflow weight (absorption),
        //  lateral faces the midpoint. Static and feedback-free.
        //  Default false (legacy flux-keyed tanh)
        bool spongeGeometricBlend_;

        //- GEOMETRIC sponge: mean-flow direction (normalized on use)
        vector spongeFlowDir_;

        //- List of available time directories
        mutable instantList sampleTimes_;

        //- Time indices for interpolation [i0, i1, i2, i3] for cubic, [i1, i2] for linear
        //  Current time falls between i1 and i2
        mutable label sampleTimeIndex0_;  // t_{i-1} for cubic
        mutable label sampleTimeIndex1_;  // t_i (lower bracket)
        mutable label sampleTimeIndex2_;  // t_{i+1} (upper bracket)
        mutable label sampleTimeIndex3_;  // t_{i+2} for cubic

        //- Cached field data at the 4 time levels (for cubic)
        //  For linear interpolation, only values1_ and values2_ are used
        mutable Field<Type> sampledValues0_;  // t_{i-1}
        mutable Field<Type> sampledValues1_;  // t_i
        mutable Field<Type> sampledValues2_;  // t_{i+1}
        mutable Field<Type> sampledValues3_;  // t_{i+2}

        //- Whether metadata has been validated
        mutable bool metadataValidated_;

        //- Spatial interpolation helper (for multi-resolution support)
        mutable autoPtr<spatialInterpolation2D> spatialInterpPtr_;

        //- Bounding box for spatial interpolation
        mutable boundBox boundingBox_;

        //- Whether spatial interpolation has been initialized
        mutable bool spatialInterpInitialized_;

        //- v1.2: the surface recipe and the rotation of the store's
        //  points for a refined, coarsened or decomposed window that rotates
        //  or co-rotates (boundary entry spatialRecipe auto | box | surface,
        //  spatialRecipeLimiter; see resimFaceRecipe.H).  A fixed window and
        //  controlDict resimLegacy keep spatialInterpolation2D (v1.1)
        mutable resimFaceRecipe faceRecipe_;


    // Private Member Functions

        //- Find available time directories
        void findSampleTimes() const;

        //- Read field data from file
        Field<Type> readFieldData(const instant& timeDir) const;

        //- Update the sampled data
        void checkTable();

        //- Validate extraction metadata against current time settings
        void validateMetadata() const;

        //- Initialize spatial interpolation if needed (for multi-resolution)
        //  Reads source points from boundaryData, compares with patch face centers,
        //  and sets up interpolation (barycentric for refinement, area-weighted for coarsening)
        void initSpatialInterpolation() const;

        //- Centripetal Catmull-Rom cubic spline interpolation
        //  Returns interpolated value at time t between t1 and t2
        //  using control points at times t0, t1, t2, t3 with values p0, p1, p2, p3
        //  Centripetal parameterization handles non-uniform time spacing correctly
        Type catmullRomCentripetal
        (
            const Type& p0,
            const Type& p1,
            const Type& p2,
            const Type& p3,
            scalar t0,
            scalar t1,
            scalar t2,
            scalar t3,
            scalar t
        ) const;


public:

    //- Runtime type information
    TypeName("resim");


    // Constructors

        //- Construct from patch and internal field
        resimTableFvPatchField
        (
            const fvPatch&,
            const DimensionedField<Type, volMesh>&
        );

        //- Construct from patch, internal field and dictionary
        resimTableFvPatchField
        (
            const fvPatch&,
            const DimensionedField<Type, volMesh>&,
            const dictionary&
        );

        //- Construct by mapping given resimTableFvPatchField
        //  onto a new patch
        resimTableFvPatchField
        (
            const resimTableFvPatchField<Type>&,
            const fvPatch&,
            const DimensionedField<Type, volMesh>&,
            const fvPatchFieldMapper&
        );

        //- Construct as copy
        resimTableFvPatchField
        (
            const resimTableFvPatchField<Type>&
        );

        //- Construct and return a clone
        virtual tmp<fvPatchField<Type>> clone() const
        {
            return tmp<fvPatchField<Type>>
            (
                new resimTableFvPatchField<Type>(*this)
            );
        }

        //- Construct as copy setting internal field reference
        resimTableFvPatchField
        (
            const resimTableFvPatchField<Type>&,
            const DimensionedField<Type, volMesh>&
        );

        //- Construct and return a clone setting internal field reference
        virtual tmp<fvPatchField<Type>> clone
        (
            const DimensionedField<Type, volMesh>& iF
        ) const
        {
            return tmp<fvPatchField<Type>>
            (
                new resimTableFvPatchField<Type>(*this, iF)
            );
        }


    // Member Functions

        // Mapping functions

            //- Map (and resize as needed) from self given a mapping object
            virtual void autoMap
            (
                const fvPatchFieldMapper&
            );

            //- Reverse map the given fvPatchField onto this fvPatchField
            virtual void rmap
            (
                const fvPatchField<Type>&,
                const labelList&
            );


        // Evaluation functions

            //- Update the coefficients associated with the patch field
            virtual void updateCoeffs();


        // I-O

            //- Return true if this patch field fixes a value
            //  Used by adjustPhi to determine flux correction strategy
            virtual bool fixesValue() const
            {
                return fixesValue_;
            }

            //- Write
            virtual void write(Ostream&) const;
};


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#ifdef NoRepository
    #include "resimTableFvPatchField.C"
#endif

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //
