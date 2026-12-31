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
    Foam::corotFrame

Description
    CO-ROTATING window replay, VARIANT A (stages 2-3, 2026-10-24):
    the ABSOLUTE velocity with its components expressed in the basis that
    rotates with the rotor, on a STATIC mesh (the window at its start-time
    position).  No centrifugal, Coriolis or Euler source: the rotation
    enters exactly as in the source's moving-mesh discretisation, through

      (1) the rotation of the working fields and their OLD time levels into
          the new basis at every step: U, U0, U00, Uf, Uf0, Uf00 <-
          R(-dTheta_n) (.), dTheta_n = theta(t_n) - theta(t_(n-1)) -- the
          source's ddt of U_abs at a cell that moved, in the new basis;
      (2) the entrainment flux E_f = face::sweptVol(R(-dTheta_n) P, P)/dt on
          every face of the static mesh (the role of meshPhi) and its
          previous value E0; fvc::makeRelative subtracts the ddt scheme's
          combination meshPhi(U) (backward: coefftn_0 E - coefft0_00 E0);
      (3) the wall velocity (corotWallVelocity): the movingWallVelocity
          formula with the normal component from that combination;
      (4) the store's U tables rotated into the start-time basis offline
          (corotcase.py: R(-(theta_k - theta_ref)) on U, nbrU, gradU of the
          rim frames and U of the band frames; p, k, omega untouched);
      (5) optional: the source's component-wise cellLimited gradient of U
          computed in the FIXED basis (grad(U) corotCellLimited ...): the
          only non-covariant element of the source's discretisation.

    theta(t) = the integral of the source's omega table (Function1, exact
    for the piecewise-linear table) -- the definition of the store's
    frameAngles column thetaTable; the list is read and
    checked against it (fatal above 1e-8 rad).  Never omega*t.

    Dictionary constant/corotFrameProperties (written by corotcase.py from
    the store's frameRotating header):

        active      true;
        origin      (0 0 0);
        axis        (0 0 1);
        omega       table ((0 -34.83) (0.39 -34.83) (0.89 -42.54) (100 -42.54));
        frameAngles "constant/boundaryData/frameAngles";   // optional
        thetaRef    <scalar>;   // optional: theta of the window geometry
                                // (default: theta(startTime))

    Registered on the mesh (read by corotWallVelocity and corotCellLimited):
    corotMeshPhi, corotMeshPhi_0 (surfaceScalarField; only with the host E),
    corotDTheta, corotThetaRel (uniformDimensionedScalarField: dTheta_n and
    theta_n - theta_ref), corotAxis, corotOrigin (uniformDimensionedVector).
    With hostE false a caller supplies E itself (the swept volumes of the
    rigid scheme) and uses this object for theta, dTheta, the rotations and
    the solid-body septernion of theta_n - theta_ref.

SourceFiles
    corotFrame.C

\*---------------------------------------------------------------------------*/

#ifndef corotFrame_H
#define corotFrame_H

#include "fvMesh.H"
#include "Time.H"
#include "volFields.H"
#include "surfaceFields.H"
#include "uniformDimensionedFields.H"
#include "Function1.H"
#include "septernion.H"
#include "autoPtr.H"
#include <vector>

namespace Foam
{

class corotFrame
{
    // Private data

        const fvMesh& mesh_;
        const Time& time_;
        bool active_;
        bool hostE_;
        bool movingTwin_;
        vector axis_;
        vector origin_;
        autoPtr<Function1<scalar>> omega_;
        std::vector<scalar> faT_;
        std::vector<scalar> faTheta_;
        scalar thetaRef_;
        scalar thetaPrev_;
        scalar thetaNow_;
        scalar dTheta_;
        tensor Rback_;
        tensor Rfwd_;
        label nUpdates_;
        //- the start directory held corotMeshPhi (a restart): the flux read
        //  is the old flux of the first step
        bool restartE_;
        autoPtr<surfaceScalarField> E_;
        autoPtr<surfaceScalarField> E0_;
        autoPtr<uniformDimensionedScalarField> dThetaField_;
        autoPtr<uniformDimensionedScalarField> thetaRelField_;
        autoPtr<uniformDimensionedVectorField> axisField_;
        autoPtr<uniformDimensionedVectorField> originField_;


    // Private member functions

        void readFrameAngles(const fileName& path);
        void checkFrameAngles() const;


public:

    // Constructors

        //- hostE: the entrainment flux E / E0 formed here (the default);
        //  false when the caller supplies E (swept volumes)
        corotFrame(const fvMesh& mesh, const Time& time, bool hostE = true);


    // Member functions

        bool active() const noexcept { return active_; }

        //- True when the co-rotating replay stands for a MOVING kinematic
        //  window (the frame rotates); false for a frame that never rotates
        //  (omega identically zero over the run, the omega = 0 control):
        //  then the replay starts and steps exactly as the STATIC replay
        //  (no stage-37 exemption of the initial Uf, no boundary refresh at
        //  the start of the step)
        bool movingTwin() const noexcept { return movingTwin_; }

        //- movingTwin from constant/corotFrameProperties without building
        //  the frame (key movingTwin; default: omega not identically zero
        //  at the start, at the end time and in its integral over the run);
        //  false without an active dictionary
        static bool readMovingTwin(const fvMesh& mesh, const Time& time);
        scalar theta(scalar t) const;
        scalar thetaRef() const noexcept { return thetaRef_; }
        scalar thetaNow() const noexcept { return thetaNow_; }
        scalar thetaRel() const noexcept { return thetaNow_ - thetaRef_; }
        scalar dTheta() const noexcept { return dTheta_; }
        scalar omegaNow() const { return omega_->value(time_.value()); }
        const vector& axis() const noexcept { return axis_; }
        const vector& origin() const noexcept { return origin_; }

        //- R(-dTheta_n): the old levels / working fields into the new basis
        const tensor& Rback() const noexcept { return Rback_; }

        //- R(theta_n - theta_ref): rotating-basis components -> fixed basis
        const tensor& Rfwd() const noexcept { return Rfwd_; }

        //- The solid-body transformation of the rotor since the start,
        //  septernion(-origin)*quaternion(axis, theta_n - theta_ref)*
        //  septernion(origin) as solidBodyMotionFunctions::rotatingMotion
        septernion transformation() const;

        //- The same for the previous time level, theta_(n-1) - theta_ref: the rotor
        //  position the entrainment sweep of the first step starts from (a restart
        //  at t_n must sweep from theta_n, not from the window geometry's theta_ref)
        septernion transformationPrev() const;

        const surfaceScalarField& E() const { return *E_; }
        const surfaceScalarField& E0() const { return *E0_; }

        //- The ddt scheme's mesh flux of fvc::meshPhi(U) (host E only)
        tmp<surfaceScalarField> meshPhi(const volVectorField& U) const;

        //- The frame of the new time level: dTheta_n, R(-dTheta_n), the
        //  registered angles, (host E: E and E0)
        void update();

        //- The working fields and their old levels into the new basis
        void rotateOldTimes(volVectorField& U, autoPtr<surfaceVectorField>& Uf) const;

        //- fvc::correctUf for a static mesh
        static void correctUf
        (
            surfaceVectorField& Uf,
            const volVectorField& U,
            const surfaceScalarField& phi
        );

        //- R(angle) about the unit axis (the quaternion convention)
        static tensor rotation(const vector& axis, scalar angle);
};

} // End namespace Foam

#endif

// ************************************************************************* //
