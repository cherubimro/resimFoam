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
    Foam::resimValueFvPatchField

Group
    grpInletBoundaryConditions

Description
    Advective (non-reflecting) space-time window BC: at inflow faces the
    time-interpolated source value is imposed (full admittance); at outflow
    faces the field is advected out at the local convection speed with weak
    relaxation (length lInf) toward the source value — outgoing fluctuations
    leave with minimal reflection while secular drift is corrected.

    Reads pre-computed face values from boundaryData directory structure.
    - On a window whose faces are the source's faces the tables are used
      face by face; only the time is interpolated between the stored frames.
    - On a window with other faces (resimInit -refineLevel / -coarsenLevel,
      or a decomposed window) the tables are mapped in space: a fixed window
      by spatialInterpolation2D (the six faces of an axis-aligned box, as
      resimFoam v1.1), a rotating or co-rotating window by the surface
      recipe after turning the store's points to the window position
      (spatialRecipe auto | box | surface, see resimFaceRecipe.H).
    - The stored face value is the LINEAR interpolant of the two source cells
      beside the face (resimExtract), whatever convection scheme the source
      used: for a source with a centred scheme it is the value the source
      itself used on that face; for a limited or upwind-biased scheme it is
      not (measured on the article's window with limitedLinear: the limiter
      acts on 28-37 % of the window faces and the scheme's face value
      differs there from the stored one by 3-4 % of the free-stream
      velocity, 0.1-0.3 % in the flux).  The internal-face rule
      (resimInternalFace) uses the source's own scheme on the window faces.

    The boundaryData structure:
    \verbatim
        constant/boundaryData/<patchName>/
            points              (the store's face centres; used for the spatial mapping)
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
        type            resimValue;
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
    resimValueFvPatchField.C

\*---------------------------------------------------------------------------*/

#ifndef resimValueFvPatchField_H
#define resimValueFvPatchField_H

#include "mixedFvPatchFields.H"
#include "instantList.H"
#include "spatialInterpolation2D.H"
#include "resimFaceRecipe.H"
#include "boundBox.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{

/*---------------------------------------------------------------------------*\
              Class resimValueFvPatchField Declaration
\*---------------------------------------------------------------------------*/

template<class Type>
class resimValueFvPatchField
:
    public mixedFvPatchField<Type>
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

        //- Stage 38 (relativeFlux, default false): on a moving mesh classify
        //  the faces by the flux relative to the moving faces (phi -
        //  fvc::meshPhi(U)) instead of the absolute flux the pressure
        //  corrector leaves in phi when U's conditions are evaluated
        bool relativeFlux_;

        //- Stage 41: subtract the mesh flux only while phi is absolute (the
        //  solver registers resimPhiAbsolute = 1 around the U evaluation after
        //  the pressure solve); the U matrix assembly sees the relative phi
        bool relativeFluxStateAware_;

        //- Variant C (2026-11-20, d9aaf1e; keyword outflowMemory).  false: an
        //  OUTFLOW face is made without the memory of its own old values:
        //  valueFraction 0, so the face value is the own cell plus the stored
        //  normal gradient over the face distance (refGrad = the gradU table
        //  with useRefGrad; a zero gradient otherwise).  Inflow faces keep
        //  the rule (the table value, valueFraction 1); the inflow / outflow
        //  decision is unchanged.  true: the resimFoam v1.1 rule (the
        //  advective relaxation from the face's own old values).
        //  Default in v1.2 (defaultOutflowMemory): false for the VELOCITY
        //  (variant C, the rule validated on the rotor windows and on the
        //  square cylinder), true for scalars (k, omega ...: variant C was
        //  not tested on them) and for everything with controlDict
        //  resimLegacy true.
        bool outflowMemory_;

        //- The default of outflowMemory (see above)
        static bool defaultOutflowMemory(const Time& runTime);

        //- ADVECTIVE: relaxation length scale toward the source value at
        //  outflow faces (k = w*dt/lInf). Larger = more transmissive,
        //  smaller = stronger source tracking. Required > 0
        scalar advLInf_;

        //- PHI-AGNOSTIC INFLOW: persistent source-tracking pull, active
        //  at EVERY face regardless of the flux sign. Fixes the failure
        //  mode where the upstream boundary sits inside the wake's
        //  recirculation zone: during instantaneous backflow excursions
        //  (phi briefly reverses), the legacy detector treats incoming
        //  vortex content as outflow and evacuates it. The persistent
        //  pull admits the source signal regardless. Defaults to GREAT
        //  (term inactive). Smaller = stronger admittance everywhere
        scalar advLInflow_;

        //- PHI-AGNOSTIC INFLOW: reference velocity scale for the persistent
        //  admit term (k_inflow = U_ref*dt/lInflow). Default 1.0
        scalar advUInflow_;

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

        //- Option A (mode-3.5): enable injection of source wall-normal
        //  velocity gradient as refGrad. When true, BC reads the per-step
        //  vector file <refGradFieldName> (e.g., gradU) and pins it via
        //  the mixed-BC refGrad slot. When false (default), refGrad stays
        //  Zero (legacy behavior).
        bool useRefGrad_;

        //- Option A: name of the per-step normal-gradient file. Default "gradU"
        word refGradFieldName_;

        //- Option A (mode-3.5, far-wake): interpret refGradFieldName_ as the
        //  FULL velocity-gradient TENSOR (fullGradU) rather than the
        //  pre-contracted normal-gradient VECTOR (gradU). When true (set via
        //  `refGradType tensor`), the BC reads a tensorField per step and
        //  contracts it with the outward face normal at read time:
        //  refGrad = nf() & fullGradU = d U/dn (outward). NOTE: this yields
        //  the SAME normal-gradient vector gradU carries (differs only by
        //  Gauss-vs-FD discretization); the contraction DISCARDS the tensor's
        //  6 tangential-derivative components, so it does NOT add the far-wake
        //  u'v' info and is kept mainly as scaffolding / a Gauss-gradient
        //  alternative for d U/dn. Using the tangential/cross terms requires a
        //  stress-injection consumer (nu_eff(gradU+gradU^T)&n in the momentum
        //  predictor), not this refGrad slot. Stored into the existing vector
        //  sampledRefGrad{0..3}_ buffers, so all downstream time-interp +
        //  injection is unchanged. Default false (vector gradU). Only
        //  meaningful for Type==vector (guarded by if constexpr).
        bool refGradIsTensor_;

        //- RESURRECTED 2026-06-20 (was reverted 2026-06-18 under a corrupted
        //  case state + GAMG, never fairly tested). DYNAMIC "effective
        //  gradient": instead of pinning refGrad to the static source ∂U/∂n
        //  (useRefGrad), recompute it each updateCoeffs from the CURRENT
        //  interior value so it stays consistent across PIMPLE inner
        //  correctors. Recorded formula:
        //    refGrad = effectiveBlend * ((U_src - U_int)*deltaCoeffs + gradU_src)
        //  where U_src = imposed source value, U_int = patchInternalField()
        //  (stored in a stable Field — patchInternalField() returns a tmp<>,
        //  the dangling-ref bug that bit the 06-18 attempt), gradU_src = the
        //  same time-interpolated source gradient useRefGrad uses.
        //  SEPARATE knob, default false: when false, the useRefGrad / legacy
        //  paths are byte-for-byte unchanged. If both set, useEffectiveGrad
        //  takes precedence (warned at read).
        bool useEffectiveGrad_;

        //- Blend factor for the effective-gradient formula (default 1.0).
        scalar effectiveBlend_;

        //- Decoupled sub-sampling of the VALUE while the GRADIENT stays dense.
        //  Reads the DENSE boundaryData (gradU/gradp dumped every step) but only
        //  uses every Nth time level as a knot for the U/HbyA value (cubic/
        //  linear time-interp between those strided knots), while refGrad
        //  (gradU) is read at the EXACT current step from the dense dumps with
        //  NO time interpolation. Motivation: at sparse sampling (N=25, 0.02s)
        //  cubic interpolation of the stiff normal gradient overshoots/rings far
        //  more than the value does; this isolates whether gradient-interp error
        //  (not value-interp error) is what breaks sparse face-only runs, while
        //  keeping the gradient at full source fidelity (which we DO have on
        //  disk). N==1 (default) => byte-for-byte unchanged.
        label valueSubsampleStride_;

        //- DENSE gradient time indices [g0,g1,g2,g3], decoupled from the
        //  (possibly strided) value indices sampleTimeIndex{0..3}_. When
        //  valueSubsampleStride_==1 these equal the value indices exactly.
        label gradTimeIndex0_;
        label gradTimeIndex1_;
        label gradTimeIndex2_;
        label gradTimeIndex3_;

        //- Option A: cached refGrad data at the 4 time levels (cubic) or
        //  2 (linear). Mirrors sampledValues{0..3}_ but stores source's
        //  wall-normal gradient vector at each face.
        mutable Field<Type> sampledRefGrad0_;
        mutable Field<Type> sampledRefGrad1_;
        mutable Field<Type> sampledRefGrad2_;
        mutable Field<Type> sampledRefGrad3_;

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

        //- Option A (mode-3.5): read a named field from the boundary time
        //  dir using the same reader as readFieldData (used to fetch
        //  the per-step source refGrad).
        Field<Type> readFieldDataNamed
        (
            const instant& timeDir,
            const word& fieldName
        ) const;

        //- Option A (mode-3.5, far-wake): read a named TENSOR field
        //  (fullGradU) from the boundary time dir. Standard OpenFOAM
        //  (FoamFile ascii/binary) or raw format, with the same spatial
        //  interpolation fallback as readFieldDataNamed. Returns a
        //  tensorField (concrete type, independent of the class Type).
        tensorField readTensorFieldNamed
        (
            const instant& timeDir,
            const word& fieldName
        ) const;

        //- Option A: fetch the source refGrad at a sample time as a
        //  Field<Type>. Vector path: read refGradFieldName_ directly
        //  (gradU). Tensor path (refGradIsTensor_, Type==vector only):
        //  read the tensor (fullGradU) and contract with the outward
        //  normal -> nf() & fullGradU. Centralizes the vector/tensor
        //  choice so checkTable stays a single call site.
        Field<Type> readRefGrad(const instant& timeDir) const;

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
    TypeName("resimValue");


    // Constructors

        //- Construct from patch and internal field
        resimValueFvPatchField
        (
            const fvPatch&,
            const DimensionedField<Type, volMesh>&
        );

        //- Construct from patch, internal field and dictionary
        resimValueFvPatchField
        (
            const fvPatch&,
            const DimensionedField<Type, volMesh>&,
            const dictionary&
        );

        //- Construct by mapping given resimValueFvPatchField
        //  onto a new patch
        resimValueFvPatchField
        (
            const resimValueFvPatchField<Type>&,
            const fvPatch&,
            const DimensionedField<Type, volMesh>&,
            const fvPatchFieldMapper&
        );

        //- Construct as copy
        resimValueFvPatchField
        (
            const resimValueFvPatchField<Type>&
        );

        //- Construct and return a clone
        virtual tmp<fvPatchField<Type>> clone() const
        {
            return tmp<fvPatchField<Type>>
            (
                new resimValueFvPatchField<Type>(*this)
            );
        }

        //- Construct as copy setting internal field reference
        resimValueFvPatchField
        (
            const resimValueFvPatchField<Type>&,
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
                new resimValueFvPatchField<Type>(*this, iF)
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
    #include "resimValueFvPatchField.C"
#endif

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //
