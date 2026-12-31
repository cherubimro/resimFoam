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

#include "corotFrame.H"
#include "IOdictionary.H"
#include "quaternion.H"
#include "surfaceInterpolate.H"
#include <fstream>
#include <sstream>
#include <string>

// * * * * * * * * * * * * * Private Member Functions  * * * * * * * * * * * //

void Foam::corotFrame::readFrameAngles(const fileName& path)
{
    std::ifstream is(path.c_str());
    if (!is.good())
    {
        WarningInFunction
            << "corotFrame: frameAngles list " << path
            << " not readable: theta(t) from the omega table only" << endl;
        return;
    }
    std::string line;
    while (std::getline(is, line))
    {
        if (line.empty() || line[0] == '#') continue;
        std::istringstream ss(line);
        double t = 0, th = 0;
        if (!(ss >> t >> th)) continue;
        faT_.push_back(t);
        faTheta_.push_back(th);
    }
}


void Foam::corotFrame::checkFrameAngles() const
{
    if (faT_.empty()) return;
    scalar maxDev = 0;
    label iMax = -1;
    for (size_t i = 0; i < faT_.size(); ++i)
    {
        const scalar d = mag(faTheta_[i] - omega_->integrate(0, faT_[i]));
        if (d > maxDev) { maxDev = d; iMax = i; }
    }
    Info<< "corotFrame: frameAngles " << faT_.size() << " frames ["
        << faT_.front() << ", " << faT_.back() << "], thetaTable vs the"
        << " omega-table integral: max deviation " << maxDev << " rad";
    if (iMax >= 0) Info<< " at t " << faT_[iMax];
    Info<< endl;
    if (maxDev > 1e-8)
    {
        FatalErrorInFunction
            << "corotFrame: the store's frameAngles disagree with the omega"
            << " table of corotFrameProperties (max " << maxDev
            << " rad): wrong table or wrong store" << exit(FatalError);
    }
}


// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

Foam::corotFrame::corotFrame(const fvMesh& mesh, const Time& time, bool hostE)
:
    mesh_(mesh),
    time_(time),
    active_(false),
    hostE_(hostE),
    movingTwin_(true),
    axis_(0, 0, 1),
    origin_(Zero),
    omega_(nullptr),
    thetaRef_(0),
    thetaPrev_(0),
    thetaNow_(0),
    dTheta_(0),
    Rback_(tensor::I),
    Rfwd_(tensor::I),
    nUpdates_(0),
    restartE_(false)
{
    IOobject hdr
    (
        "corotFrameProperties",
        time.constant(),
        mesh,
        IOobject::MUST_READ,
        IOobject::NO_WRITE
    );

    if (!hdr.typeHeaderOk<IOdictionary>(true))
    {
        return;
    }

    IOdictionary dict(hdr);
    active_ = dict.getOrDefault<Switch>("active", Switch::ON);
    if (!active_)
    {
        Info<< "corotFrame: constant/corotFrameProperties present, active false" << endl;
        return;
    }

    origin_ = dict.get<vector>("origin");
    axis_ = normalised(dict.get<vector>("axis"));
    omega_ = Function1<scalar>::New("omega", dict, &mesh_);

    if (mesh_.dynamic())
    {
        FatalErrorInFunction
            << "corotFrame: the co-rotating formulation needs a STATIC mesh"
            << " (the window at its start-time points); this mesh is dynamic"
            << exit(FatalError);
    }

    const fileName faPath
    (
        dict.getOrDefault<fileName>
        (
            "frameAngles", fileName("constant/boundaryData/frameAngles")
        )
    );
    fileName fa(faPath);
    if (!fa.isAbsolute())
    {
        fa = time_.rootPath()/time_.globalCaseName()/faPath;
    }
    readFrameAngles(fa);
    checkFrameAngles();

    const scalar tStart = time_.value();
    movingTwin_ = readMovingTwin(mesh_, time_);
    thetaRef_ = dict.getOrDefault<scalar>("thetaRef", theta(tStart));
    thetaPrev_ = thetaNow_ = thetaRef_;

    if (hostE_)
    {
        E_.reset
        (
            new surfaceScalarField
            (
                IOobject
                (
                    "corotMeshPhi",
                    time_.timeName(),
                    mesh_,
                    IOobject::READ_IF_PRESENT,
                    IOobject::AUTO_WRITE
                ),
                mesh_,
                dimensionedScalar(dimVolume/dimTime, Zero)
            )
        );
        // v1.2 (the restart continues the history): the entrainment
        // flux is written
        // with the state (AUTO_WRITE, as a moving mesh writes meshPhi).  A
        // restart finds the flux of the LAST step in its start directory: it
        // becomes the old flux E0 of the first step, as in the uninterrupted
        // run.  Without it (a fresh window) the first step takes E0 = E, as
        // fvMesh does for meshPhi.  The two differ when omega changes in time.
        restartE_ = E_->headerOk();
        if (restartE_)
        {
            Info<< "corotFrame: the entrainment flux of the last step read from "
                << time_.timeName() << "/corotMeshPhi (a restart: it is the old"
                << " flux of the first step)" << endl;
        }
        E0_.reset
        (
            new surfaceScalarField
            (
                IOobject
                (
                    "corotMeshPhi_0",
                    time_.timeName(),
                    mesh_,
                    IOobject::NO_READ,
                    IOobject::NO_WRITE
                ),
                mesh_,
                dimensionedScalar(dimVolume/dimTime, Zero)
            )
        );
        // the entrainment fluxes are face fluxes (oriented), so that their
        // combination can be subtracted from the oriented phi / phiHbyA
        E_->setOriented(true);
        E0_->setOriented(true);
    }
    dThetaField_.reset
    (
        new uniformDimensionedScalarField
        (
            IOobject("corotDTheta", time_.constant(), mesh_, IOobject::NO_READ, IOobject::NO_WRITE),
            dimensionedScalar(dimless, Zero)
        )
    );
    thetaRelField_.reset
    (
        new uniformDimensionedScalarField
        (
            IOobject("corotThetaRel", time_.constant(), mesh_, IOobject::NO_READ, IOobject::NO_WRITE),
            dimensionedScalar(dimless, Zero)
        )
    );
    axisField_.reset
    (
        new uniformDimensionedVectorField
        (
            IOobject("corotAxis", time_.constant(), mesh_, IOobject::NO_READ, IOobject::NO_WRITE),
            dimensionedVector(dimless, axis_)
        )
    );
    originField_.reset
    (
        new uniformDimensionedVectorField
        (
            IOobject("corotOrigin", time_.constant(), mesh_, IOobject::NO_READ, IOobject::NO_WRITE),
            dimensionedVector(dimLength, origin_)
        )
    );

    Info<< "corotFrame ACTIVE (variant A: absolute velocity in the co-rotating"
        << " basis, static mesh): axis " << axis_ << ", origin " << origin_
        << ", omega(t_start) " << omega_->value(tStart) << " rad/s, theta(t_start) "
        << theta(tStart) << " rad, thetaRef " << thetaRef_ << " rad; "
        << (faT_.empty() ? "no frameAngles list" : "frameAngles list checked")
        << "; twin " << (movingTwin_ ? "MOVING kinematic window" : "STATIC window (the frame never rotates: exact no-op)")
        << nl
        << "    the working fields and the old time levels of U and Uf are rotated"
        << " by R(-dTheta_n) at every step; the entrainment flux E (swept volumes)"
        << " replaces meshPhi; the walls use corotWallVelocity; no body force" << endl;
}


// * * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * //

Foam::scalar Foam::corotFrame::theta(scalar t) const
{
    return omega_->integrate(0, t);
}


bool Foam::corotFrame::readMovingTwin(const fvMesh& mesh, const Time& time)
{
    IOobject hdr
    (
        "corotFrameProperties",
        time.constant(),
        mesh,
        IOobject::MUST_READ,
        IOobject::NO_WRITE
    );
    if (!hdr.typeHeaderOk<IOdictionary>(true)) return false;
    IOdictionary dict(hdr);
    if (!dict.getOrDefault<Switch>("active", Switch::ON)) return false;
    if (dict.found("movingTwin")) return dict.get<Switch>("movingTwin");
    autoPtr<Function1<scalar>> w(Function1<scalar>::New("omega", dict, &mesh));
    const scalar t0 = time.value(), t1 = max(time.endTime().value(), t0);
    return !(w->value(t0) == 0 && w->value(t1) == 0 && w->integrate(t0, t1) == 0);
}


Foam::tensor Foam::corotFrame::rotation(const vector& axis, scalar angle)
{
    // an EXACT identity at zero angle (the omega = 0 control: no rounding)
    if (angle == 0) return tensor::I;
    const quaternion q(axis, angle);
    return q.R();
}


Foam::septernion Foam::corotFrame::transformation() const
{
    const quaternion R(axis_, thetaRel());
    return septernion(-origin_)*R*septernion(origin_);
}


Foam::septernion Foam::corotFrame::transformationPrev() const
{
    const quaternion R(axis_, thetaPrev_ - thetaRef_);
    return septernion(-origin_)*R*septernion(origin_);
}


Foam::tmp<Foam::surfaceScalarField> Foam::corotFrame::meshPhi
(
    const volVectorField& U
) const
{
    if (!hostE_)
    {
        FatalErrorInFunction
            << "corotFrame::meshPhi: the entrainment flux has no host copy"
            << exit(FatalError);
    }
    word ddtName;
    {
        ITstream& is = mesh_.ddtScheme("ddt(" + U.name() + ')');
        is >> ddtName;
    }
    if (ddtName == "backward")
    {
        const scalar deltaT = time_.deltaTValue();
        const scalar deltaT0 =
            (U.nOldTimes() < 2) ? GREAT : time_.deltaT0Value();
        const scalar c000 = deltaT/(deltaT + deltaT0);
        const scalar cn0 = 1 + c000;
        return cn0*(*E_) - c000*(*E0_);
    }
    else if (ddtName == "Euler")
    {
        return tmp<surfaceScalarField>::New(*E_);
    }
    FatalErrorInFunction
        << "corotFrame: ddt(" << U.name() << ") scheme " << ddtName
        << " not supported (backward or Euler)" << exit(FatalError);
    return tmp<surfaceScalarField>::New(*E_);
}


void Foam::corotFrame::update()
{
    const scalar t = time_.value();
    const scalar dt = time_.deltaTValue();
    thetaPrev_ = theta(t - dt);
    thetaNow_ = theta(t);
    dTheta_ = thetaNow_ - thetaPrev_;
    Rback_ = rotation(axis_, -dTheta_);
    Rfwd_ = rotation(axis_, thetaRel());
    dThetaField_->value() = dTheta_;
    thetaRelField_->value() = thetaRel();

    scalar maxE = 0;
    if (hostE_)
    {
        // the previous entrainment flux (the first step: fvMesh creates
        // meshPhi's old time as a copy of the first value)
        if (nUpdates_ > 0 || restartE_)
        {
            *E0_ = *E_;
        }

        if (dTheta_ == 0)
        {
            // no rotation in this step: the entrainment flux is exactly zero
            // (no swept volumes of coincident points evaluated in rounding)
            *E_ = dimensionedScalar(E_->dimensions(), Zero);
            if (nUpdates_ == 0 && !restartE_) *E0_ = *E_;
        }
        else
        {
        const pointField& P = mesh_.points();
        pointField Pold(P.size());
        forAll(P, i)
        {
            Pold[i] = origin_ + (Rback_ & (P[i] - origin_));
        }

        const faceList& faces = mesh_.faces();
        const scalar rDt = 1.0/dt;
        surfaceScalarField& E = *E_;
        scalarField& Ei = E.primitiveFieldRef();
        const label nIF = mesh_.nInternalFaces();
        for (label f = 0; f < nIF; ++f)
        {
            Ei[f] = faces[f].sweptVol(Pold, P)*rDt;
        }
        surfaceScalarField::Boundary& Eb = E.boundaryFieldRef();
        forAll(Eb, patchi)
        {
            fvsPatchScalarField& pE = Eb[patchi];
            const label start = mesh_.boundaryMesh()[patchi].start();
            forAll(pE, i)
            {
                pE[i] = faces[start + i].sweptVol(Pold, P)*rDt;
            }
        }

        if (nUpdates_ == 0 && !restartE_)
        {
            *E0_ = *E_;
        }
        forAll(Ei, f) maxE = max(maxE, mag(Ei[f]));
        }
    }
    ++nUpdates_;

    if (nUpdates_ <= 3 || nUpdates_ % 50 == 0)
    {
        Info<< "COROT step " << nUpdates_ << " t=" << time_.timeName()
            << " theta " << thetaNow_ << " dTheta " << dTheta_
            << " omega " << omega_->value(t);
        if (hostE_) Info<< " maxE " << maxE;
        Info<< endl;
    }
}


void Foam::corotFrame::rotateOldTimes
(
    volVectorField& U,
    autoPtr<surfaceVectorField>& Uf
) const
{
    // no rotation in this step (the omega = 0 control): an exact no-op,
    // the boundary values not re-assigned either
    if (dTheta_ == 0) return;

    const tensor& R = Rback_;

    auto rotVol = [&](volVectorField& f)
    {
        vectorField& fi = f.primitiveFieldRef();
        forAll(fi, i) fi[i] = R & fi[i];
        volVectorField::Boundary& bf = f.boundaryFieldRef();
        forAll(bf, patchi)
        {
            fvPatchVectorField& pf = bf[patchi];
            if (pf.size())
            {
                vectorField v(pf);
                forAll(v, i) v[i] = R & v[i];
                pf == v;
            }
        }
    };
    auto rotSurf = [&](surfaceVectorField& f)
    {
        vectorField& fi = f.primitiveFieldRef();
        forAll(fi, i) fi[i] = R & fi[i];
        surfaceVectorField::Boundary& bf = f.boundaryFieldRef();
        forAll(bf, patchi)
        {
            fvsPatchVectorField& pf = bf[patchi];
            if (pf.size())
            {
                vectorField v(pf);
                forAll(v, i) v[i] = R & v[i];
                pf == v;
            }
        }
    };

    // U: oldTime() stores the old levels of the new time index first
    // (storeOldTimes), then the working field and both stored levels are
    // rotated; the second level only if it already exists (its creation
    // here would turn the first backward step of a cold start into a full
    // backward step).  The working fields themselves too: at the start of
    // step n they hold the solution of step n-1 in the basis of theta_(n-1);
    // the explicit terms of the first outer iteration (grad(U) of the stress
    // and of the LUST correction, HbyA, the initial guess) must see it in the
    // new basis, exactly as the kinematic twin (one fixed basis) does
    // (measured: without it the first Uz residual of step 1 differed by 7e-5
    // and the fields by 5e-4 ... 9e-4 of U; RU_CHANNEL4, 40 steps at 1e-13)
    {
        volVectorField& U0 = U.oldTime();
        rotVol(U);
        rotVol(U0);
        if (U.nOldTimes() >= 2)
        {
            rotVol(U0.oldTime());
        }
    }
    if (Uf.valid())
    {
        surfaceVectorField& Uf0 = Uf().oldTime();
        rotSurf(Uf());
        rotSurf(Uf0);
        if (Uf().nOldTimes() >= 2)
        {
            rotSurf(Uf0.oldTime());
        }
    }
}


void Foam::corotFrame::correctUf
(
    surfaceVectorField& Uf,
    const volVectorField& U,
    const surfaceScalarField& phi
)
{
    const fvMesh& mesh = U.mesh();
    Uf = fvc::interpolate(U);
    surfaceVectorField n(mesh.Sf()/mesh.magSf());
    Uf += n*(phi/mesh.magSf() - (n & Uf));
}


// ************************************************************************* //
