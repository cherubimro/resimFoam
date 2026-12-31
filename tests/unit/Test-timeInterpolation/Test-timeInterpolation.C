/*---------------------------------------------------------------------------*\
  resimFoam unit test: the time interpolation of the store between frames.
  The centripetal Catmull-Rom (Barry-Goldman) formula is written out in nine
  places (the table conditions resim / resimValue / resimInletOutlet /
  resimPressure, the band constraint, resimUpwindValue, the two internal-face
  conditions, the outer flux of pimpleFoamPrecise).  Each copy is called on
  the same inputs and compared with a reference written here; properties:
    eight copies are the same formula (Barry-Goldman, centripetal knots, a
    SMALL in the denominators): equal to each other to the bit, and to the
    reference within 1e-10 (the SMALL of 1e-15 over frame gaps of 1e-3 s)
    resimPressure is another cubic (Hermite with tangents from the square
    roots of the gaps): equal to the others for evenly spaced frames; its
    difference on unevenly spaced frames is reported
    the frame values at the frame times, a constant, a linear history at
    equal frame spacing
  The member functions are private: their addresses are taken through an
  explicit template instantiation, where the standard does not check access
  (this file only; the classes are not changed).
\*---------------------------------------------------------------------------*/

#include "fvCFD.H"
#include "cellSetOption.H"
#include "mixedFvPatchFields.H"
#include <functional>
#include <map>
#include <memory>
#include <random>
#include <sstream>
#include <fstream>
#include <cstring>
#include <string>
#include <vector>
#include "unitCheck.H"

#include "resimTableFvPatchField.H"
#include "resimValueFvPatchField.H"
#include "resimInletOutletFvPatchField.H"
#include "resimPressureFvPatchField.H"
#include "ResimBandConstraint.H"
#include "resimUpwindValueFvPatchScalarField.H"
#include "resimInternalFaceFvPatchScalarField.H"
#include "resimInternalFaceFvPatchVectorField.H"
#include "resimOuterFlux.H"

// ---- access to the private copies: an explicit instantiation may name a private member ([temp.explicit])
template<class Tag, typename Tag::type M>
struct Rob { friend typename Tag::type get(Tag) { return M; } };
#define RESIM_ROB(NAME, TYPE, PTR) struct NAME { typedef TYPE type; friend type get(NAME); }; template struct Rob<NAME, PTR>;

typedef Foam::scalar (*StaticCr)(Foam::scalar, Foam::scalar, Foam::scalar, Foam::scalar, Foam::scalar, Foam::scalar, Foam::scalar, Foam::scalar, Foam::scalar);
template<class C, class T> using MemberCr = T (C::*)(const T&, const T&, const T&, const T&, Foam::scalar, Foam::scalar, Foam::scalar, Foam::scalar, Foam::scalar) const;
typedef Foam::scalar (Foam::resimPressureFvPatchScalarField::*PressureCr)(Foam::scalar, Foam::scalar, Foam::scalar, Foam::scalar, Foam::scalar, Foam::scalar, Foam::scalar, Foam::scalar, Foam::scalar) const;
typedef MemberCr<Foam::resimTableFvPatchField<Foam::scalar>, Foam::scalar> TableCr;
typedef MemberCr<Foam::resimTableFvPatchField<Foam::vector>, Foam::vector> TableCrV;
typedef MemberCr<Foam::resimValueFvPatchField<Foam::scalar>, Foam::scalar> ValueCr;
typedef MemberCr<Foam::resimInletOutletFvPatchField<Foam::scalar>, Foam::scalar> IOCr;
typedef MemberCr<Foam::fv::ResimBandConstraint<Foam::scalar>, Foam::scalar> BandCr;
RESIM_ROB(TagTable, TableCr, &Foam::resimTableFvPatchField<Foam::scalar>::catmullRomCentripetal)
RESIM_ROB(TagTableV, TableCrV, &Foam::resimTableFvPatchField<Foam::vector>::catmullRomCentripetal)
RESIM_ROB(TagValue, ValueCr, &Foam::resimValueFvPatchField<Foam::scalar>::catmullRomCentripetal)
RESIM_ROB(TagIO, IOCr, &Foam::resimInletOutletFvPatchField<Foam::scalar>::catmullRomCentripetal)
RESIM_ROB(TagPressure, PressureCr, &Foam::resimPressureFvPatchScalarField::catmullRomCentripetal)
RESIM_ROB(TagBand, BandCr, &Foam::fv::ResimBandConstraint<Foam::scalar>::catmullRomCentripetal)
RESIM_ROB(TagUpwind, StaticCr, &Foam::resimUpwindValueFvPatchScalarField::crBG)
RESIM_ROB(TagIntS, StaticCr, &Foam::resimInternalFaceFvPatchScalarField::crBG)
RESIM_ROB(TagIntV, StaticCr, &Foam::resimInternalFaceFvPatchVectorField::crBG)
RESIM_ROB(TagOuter, StaticCr, &Foam::resimOuterFlux::crBG)

using namespace resimUnit;

// the reference: centripetal Catmull-Rom, Barry and Goldman's pyramid, knots from the square roots of the frame gaps
static double ref(double p0, double p1, double p2, double p3, double t0, double t1, double t2, double t3, double t)
{
    const double k0 = 0, k1 = std::sqrt(std::fabs(t1 - t0)), k2 = k1 + std::sqrt(std::fabs(t2 - t1)), k3 = k2 + std::sqrt(std::fabs(t3 - t2));
    const double u = k1 + (t - t1)/(t2 - t1)*(k2 - k1);
    const double A1 = (k1 - u)/(k1 - k0)*p0 + (u - k0)/(k1 - k0)*p1;
    const double A2 = (k2 - u)/(k2 - k1)*p1 + (u - k1)/(k2 - k1)*p2;
    const double A3 = (k3 - u)/(k3 - k2)*p2 + (u - k2)/(k3 - k2)*p3;
    const double B1 = (k2 - u)/(k2 - k0)*A1 + (u - k0)/(k2 - k0)*A2;
    const double B2 = (k3 - u)/(k3 - k1)*A2 + (u - k1)/(k3 - k1)*A3;
    return (k2 - u)/(k2 - k1)*B1 + (u - k1)/(k2 - k1)*B2;
}

int main(int argc, char *argv[])
{
    argList::noParallel();
    #include "setRootCase.H"
    #include "createTime.H"
    #include "createMesh.H"

    volScalarField T(IOobject("T", runTime.timeName(), mesh, IOobject::NO_READ, IOobject::NO_WRITE), mesh, dimensionedScalar(dimless, Zero));
    volVectorField V(IOobject("V", runTime.timeName(), mesh, IOobject::NO_READ, IOobject::NO_WRITE), mesh, dimensionedVector(dimless, Zero));
    const fvPatch& P = mesh.boundary()[0];

    // one object of every class that holds a copy (the patch / internal-field constructors read nothing)
    resimTableFvPatchField<scalar> tab(P, T.internalField());
    resimTableFvPatchField<vector> tabV(P, V.internalField());
    resimValueFvPatchField<scalar> val(P, T.internalField());
    resimInletOutletFvPatchField<scalar> io(P, T.internalField());
    resimPressureFvPatchScalarField pr(P, T.internalField());
    dictionary bd;
    bd.add("selectionMode", "all");
    bd.add("dataDir", fileName("constant/boundaryData"));
    bd.add("fields", wordList(1, "T"));
    fv::ResimBandConstraint<scalar> band("band", "scalarResimBandConstraint", bd, mesh);

    typedef std::function<double(double, double, double, double, double, double, double, double, double)> F;
    const std::vector<std::pair<std::string, F>> copies =
    {
        {"resim (resimTable)",       [&](double a, double b, double c, double d, double t0, double t1, double t2, double t3, double t) { return (tab.*get(TagTable()))(a, b, c, d, t0, t1, t2, t3, t); }},
        {"resimValue",               [&](double a, double b, double c, double d, double t0, double t1, double t2, double t3, double t) { return (val.*get(TagValue()))(a, b, c, d, t0, t1, t2, t3, t); }},
        {"resimInletOutlet",         [&](double a, double b, double c, double d, double t0, double t1, double t2, double t3, double t) { return (io.*get(TagIO()))(a, b, c, d, t0, t1, t2, t3, t); }},
        {"resimPressure",            [&](double a, double b, double c, double d, double t0, double t1, double t2, double t3, double t) { return (pr.*get(TagPressure()))(a, b, c, d, t0, t1, t2, t3, t); }},
        {"ResimBandConstraint",      [&](double a, double b, double c, double d, double t0, double t1, double t2, double t3, double t) { return (band.*get(TagBand()))(a, b, c, d, t0, t1, t2, t3, t); }},
        {"resimUpwindValue",         [](double a, double b, double c, double d, double t0, double t1, double t2, double t3, double t) { return get(TagUpwind())(a, b, c, d, t0, t1, t2, t3, t); }},
        {"resimInternalFace scalar", [](double a, double b, double c, double d, double t0, double t1, double t2, double t3, double t) { return get(TagIntS())(a, b, c, d, t0, t1, t2, t3, t); }},
        {"resimInternalFace vector", [](double a, double b, double c, double d, double t0, double t1, double t2, double t3, double t) { return get(TagIntV())(a, b, c, d, t0, t1, t2, t3, t); }},
        {"resimOuterFlux",           [](double a, double b, double c, double d, double t0, double t1, double t2, double t3, double t) { return get(TagOuter())(a, b, c, d, t0, t1, t2, t3, t); }},
    };

    std::mt19937 g(4242);
    auto uni = [&](double a, double b) { return a + (b - a)*double(g())/4294967296.0; };

    Info<< "### every copy against the reference and against resim: 5000 random brackets, frame gaps 0.3 to 3 ms" << endl;
    struct Case { double p[4], t[4], t_; };
    std::vector<Case> cases(5000);
    for (Case& c : cases)
    {
        c.t[0] = uni(0, 1); for (int k = 1; k < 4; ++k) c.t[k] = c.t[k - 1] + uni(3e-4, 3e-3);
        for (int k = 0; k < 4; ++k) c.p[k] = uni(-2, 2);
        c.t_ = c.t[1] + uni(0, 1)*(c.t[2] - c.t[1]);
    }
    for (const auto& cp : copies)
    {
        double worst = 0; long notBit = 0;
        for (const Case& c : cases)
        {
            const double r = ref(c.p[0], c.p[1], c.p[2], c.p[3], c.t[0], c.t[1], c.t[2], c.t[3], c.t_);
            const double v = cp.second(c.p[0], c.p[1], c.p[2], c.p[3], c.t[0], c.t[1], c.t[2], c.t[3], c.t_);
            const double v0 = copies[0].second(c.p[0], c.p[1], c.p[2], c.p[3], c.t[0], c.t[1], c.t[2], c.t[3], c.t_);
            worst = std::fmax(worst, std::isfinite(v) ? std::fabs(v - r) : 1e300);
            if (std::memcmp(&v, &v0, 8) != 0) ++notBit;
        }
        if (cp.first == "resimPressure")
        {
            Info<< "    INFO: resimPressure (Hermite) on unevenly spaced frames: max |difference from the others| " << worst
                << " on values of order 1 (gaps varying up to 10:1); " << notBit << " of 5000 differ" << endl;
            continue;
        }
        check(worst <= 1e-10 && notBit == 0, cp.first + ": equal to resim to the bit in all 5000 (" + std::to_string(notBit) + " differ), to the reference within " + num(worst));
    }
    {
        double worst = 0;
        for (const Case& c : cases)
        {
            const double h = c.t[1] - c.t[0], t0 = c.t[0];
            const double tt = t0 + h + uni(0, 1)*h;
            worst = std::fmax(worst, std::fabs(copies[3].second(c.p[0], c.p[1], c.p[2], c.p[3], t0, t0 + h, t0 + 2*h, t0 + 3*h, tt)
                                            - copies[0].second(c.p[0], c.p[1], c.p[2], c.p[3], t0, t0 + h, t0 + 2*h, t0 + 3*h, tt)));
        }
        check(worst <= 1e-10, "resimPressure equals resim on evenly spaced frames, any values (max " + num(worst) + ")");
    }

    Info<< "### the frame values at the frame times" << endl;
    for (const auto& cp : copies)
    {
        double w1 = 0, w2 = 0;
        for (const Case& c : cases)
        {
            w1 = std::fmax(w1, std::fabs(cp.second(c.p[0], c.p[1], c.p[2], c.p[3], c.t[0], c.t[1], c.t[2], c.t[3], c.t[1]) - c.p[1]));
            w2 = std::fmax(w2, std::fabs(cp.second(c.p[0], c.p[1], c.p[2], c.p[3], c.t[0], c.t[1], c.t[2], c.t[3], c.t[2]) - c.p[2]));
        }
        check(w1 <= 1e-10 && w2 <= 1e-10, cp.first + ": at the first frame " + num(w1) + ", at the second " + num(w2));
    }

    Info<< "### a constant, and a linear history at equal frame spacing" << endl;
    for (const auto& cp : copies)
    {
        double wc = 0, wl = 0;
        for (const Case& c : cases)
        {
            wc = std::fmax(wc, std::fabs(cp.second(0.7, 0.7, 0.7, 0.7, c.t[0], c.t[1], c.t[2], c.t[3], c.t_) - 0.7));
            const double h = c.t[1] - c.t[0], t0 = c.t[0], a = c.p[0], b = c.p[1]*1e3;
            const double tt = t0 + h + uni(0, 1)*h;
            const double v = cp.second(a + b*t0, a + b*(t0 + h), a + b*(t0 + 2*h), a + b*(t0 + 3*h), t0, t0 + h, t0 + 2*h, t0 + 3*h, tt);
            wl = std::fmax(wl, std::fabs(v - (a + b*tt))/std::fmax(1.0, std::fabs(a + b*tt)));
        }
        check(wc <= 1e-12 && wl <= 1e-10, cp.first + ": constant " + num(wc) + ", linear " + num(wl));
    }

    Info<< "### the vector table condition, component by component" << endl;
    {
        double w = 0;
        for (const Case& c : cases)
        {
            const vector v = (tabV.*get(TagTableV()))(vector(c.p[0], 2*c.p[0], -c.p[0]), vector(c.p[1], 2*c.p[1], -c.p[1]),
                vector(c.p[2], 2*c.p[2], -c.p[2]), vector(c.p[3], 2*c.p[3], -c.p[3]), c.t[0], c.t[1], c.t[2], c.t[3], c.t_);
            const double s = (tab.*get(TagTable()))(c.p[0], c.p[1], c.p[2], c.p[3], c.t[0], c.t[1], c.t[2], c.t[3], c.t_);
            w = std::fmax(w, mag(v - vector(s, 2*s, -s)));
        }
        check(w <= 1e-14, "resim<vector> equals resim<scalar> per component (max " + num(w) + ")");
    }

    return unitSummary("timeInterpolation");
}
