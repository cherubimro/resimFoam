/*---------------------------------------------------------------------------*\
  resimFoam unit test: corotFrame -- the rotating frame of a co-rotating
  window (theta(t), the rotation tensors, the entrainment flux).  On a static
  block of cells with constant/corotFrameProperties (omega piecewise linear,
  an axis off the origin).  Properties:
    theta(t) = the integral of omega from 0 (piecewise linear: exact)
    a frameAngles list that disagrees with omega is refused
    Rfwd, Rback orthonormal with determinant 1, the axis unchanged;
    Rfwd(n) Rback(n) = Rfwd(n-1); Rfwd is the rotation by thetaRel
    transformation() moves points as Rfwd does (or as its inverse: reported)
    the entrainment flux of every closed cell sums to zero (the geometric
    conservation law of a rigid rotation)
\*---------------------------------------------------------------------------*/

#include "fvCFD.H"
#include "corotFrame.H"
#include "unitCheck.H"
#include <fstream>

using namespace resimUnit;

// the integral of omega = table ((0 -34.83) (0.39 -34.83) (0.89 -42.54) (100 -42.54)) from 0 to t
static double thetaExact(const double t)
{
    const double w0 = -34.83, w1 = -42.54, ta = 0.39, tb = 0.89;
    if (t <= ta) return w0*t;
    if (t <= tb) { const double s = t - ta; return w0*ta + w0*s + 0.5*(w1 - w0)/(tb - ta)*s*s; }
    return w0*ta + 0.5*(w0 + w1)*(tb - ta) + w1*(t - tb);
}

static tensor rodrigues(const vector& a, const double th)
{
    const double c = std::cos(th), s = std::sin(th);
    const tensor K(0, -a.z(), a.y(), a.z(), 0, -a.x(), -a.y(), a.x(), 0);
    return c*tensor::I + s*K + (1 - c)*(a*a);
}

int main(int argc, char *argv[])
{
    argList::noParallel();
    #include "setRootCase.H"
    #include "createTime.H"
    #include "createMesh.H"

    const fileName fa = runTime.path()/"constant"/"boundaryData"/"frameAngles";
    mkDir(fa.path());
    auto writeAngles = [&](const double err)
    {
        std::ofstream os(fa.c_str()); os.precision(17);
        os << "# t theta\n";
        for (int k = 0; k <= 20; ++k) { const double t = 0.05*k; os << t << " " << thetaExact(t) + (k == 7 ? err : 0) << "\n"; }
    };

    Info<< "### a frameAngles list that disagrees with omega (1e-6 rad at one time)" << endl;
    writeAngles(1e-6);
    check(throwsFatal([&]{ corotFrame bad(mesh, runTime); }), "refused (FatalError)");

    writeAngles(0);
    corotFrame F(mesh, runTime);
    check(F.active(), "the frame is active (constant/corotFrameProperties, frameAngles consistent)");
    const vector ax = F.axis();
    check(near(mag(ax), 1, 1e-15) && near(ax.z(), 1, 1e-15), "the axis normalised: (0 0 2) -> (0 0 1)");

    Info<< "### theta(t)" << endl;
    double wt = 0;
    for (const double t : {0.0, 0.1, 0.39, 0.5, 0.64, 0.89, 1.0, 7.5}) wt = std::fmax(wt, std::fabs(F.theta(t) - thetaExact(t))/std::fmax(1.0, std::fabs(thetaExact(t))));
    check(wt < 1e-12, "the integral of the piecewise linear omega, through the ramp (max relative error " + num(wt) + ")");
    check(near(F.thetaRef(), F.theta(runTime.value()), 1e-15), "thetaRef = theta(start)");

    Info<< "### 50 steps of 1 ms" << endl;
    double wOrth = 0, wDet = 0, wAx = 0, wComp = 0, wRod = 0, wRodInv = 0, wSep = 0, wSepInv = 0, wGcl = 0, maxE = 0, wDt = 0;
    tensor Rprev = tensor::I;
    const pointField pts(pointField(mesh.points()));
    for (int n = 0; n < 50; ++n)
    {
        ++runTime;
        F.update();
        const tensor R = F.Rfwd(), B = F.Rback();
        wOrth = std::fmax(wOrth, std::fmax(mag((R & R.T()) - tensor::I), mag((B & B.T()) - tensor::I)));
        wDet = std::fmax(wDet, std::fmax(std::fabs(det(R) - 1), std::fabs(det(B) - 1)));
        wAx = std::fmax(wAx, mag((R & ax) - ax));
        wComp = std::fmax(wComp, mag((R & B) - Rprev));
        wDt = std::fmax(wDt, std::fabs(F.dTheta() - (F.theta(runTime.value()) - F.theta(runTime.value() - runTime.deltaTValue()))));
        wRod = std::fmax(wRod, mag(R - rodrigues(ax, F.thetaRel())));
        wRodInv = std::fmax(wRodInv, mag(R - rodrigues(ax, -F.thetaRel())));
        const septernion S = F.transformation();
        for (label i = 0; i < pts.size(); i += 7)
        {
            const vector byR = F.origin() + (R & (pts[i] - F.origin()));
            const vector byRinv = F.origin() + (R.T() & (pts[i] - F.origin()));
            wSep = std::fmax(wSep, mag(S.transformPoint(pts[i]) - byR));
            wSepInv = std::fmax(wSepInv, mag(S.transformPoint(pts[i]) - byRinv));
        }
        // the geometric conservation law: the swept volumes of the faces of every cell sum to zero
        const surfaceScalarField& E = mesh.lookupObject<surfaceScalarField>("corotMeshPhi");
        scalarField s(mesh.nCells(), Zero);
        const labelList& own = mesh.faceOwner(); const labelList& nei = mesh.faceNeighbour();
        forAll(nei, f) { s[own[f]] += E[f]; s[nei[f]] -= E[f]; }
        forAll(E.boundaryField(), pi) { const fvsPatchScalarField& pE = E.boundaryField()[pi]; const labelUList& fc = mesh.boundary()[pi].faceCells(); forAll(pE, i) s[fc[i]] += pE[i]; }
        const scalar mE = max(gMax(mag(E.primitiveField())), 1e-300);
        maxE = std::fmax(maxE, mE);
        wGcl = std::fmax(wGcl, gMax(mag(s))/mE);
        Rprev = R;
    }
    check(wOrth < 1e-14 && wDet < 1e-14, "Rfwd and Rback orthonormal (" + num(wOrth) + "), determinant 1 (" + num(wDet) + ")");
    check(wAx < 1e-14, "the axis unchanged by Rfwd (" + num(wAx) + ")");
    check(wComp < 1e-13, "Rfwd(n) Rback(n) = Rfwd(n-1) (" + num(wComp) + ")");
    check(wDt < 1e-13, "dTheta = theta(t) - theta(t - dt) (" + num(wDt) + ")");
    check(std::fmin(wRod, wRodInv) < 1e-13, std::string("Rfwd is the rotation by ") + (wRod <= wRodInv ? "+" : "-") + "thetaRel about the axis (" + num(std::fmin(wRod, wRodInv)) + ")");
    Info<< "    transformation() against Rfwd: " << wSep << ", against its inverse: " << wSepInv << endl;
    check(std::fmin(wSep, wSepInv) < 1e-13, std::string("transformation() moves points as ") + (wSep <= wSepInv ? "Rfwd" : "the inverse of Rfwd") + " (" + num(std::fmin(wSep, wSepInv)) + ")");
    check(maxE > 0 && wGcl < 1e-10, "entrainment flux: largest " + num(maxE) + " m3/s, every closed cell sums to zero (" + num(wGcl) + " of it)");

    return unitSummary("corotFrame");
}
