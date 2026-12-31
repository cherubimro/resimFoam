/*---------------------------------------------------------------------------*\
    Copyright (C) 2026 Alin-Adrian Anton <alin.anton@upt.ro>
    Part of resimFoam (GPLv3, see COPYING), built on OpenFOAM.  See resimInternalFaceFvPatchVectorField.H.
\*---------------------------------------------------------------------------*/

#include "resimInternalFaceFvPatchVectorField.H"
#include "addToRunTimeSelectionTable.H"
#include "fvPatchFieldMapper.H"
#include "volFields.H"
#include "surfaceFields.H"
#include "fvcGrad.H"
#include "gaussGrad.H"
#include "Time.H"
#include <fstream>
#include <sstream>
#include <algorithm>
#include <cstring>
#include <cctype>

// * * * * * * * * * * * * * * Static Data Members * * * * * * * * * * * * * //

namespace Foam
{
    makePatchTypeField
    (
        fvPatchVectorField,
        resimInternalFaceFvPatchVectorField
    );
}


// * * * * * * * * * * * * * Private Member Functions  * * * * * * * * * * * //

namespace
{

// a store list file (ascii or binary): the count after the FoamFile header, then
// nc doubles per entry (the byte layout of the store's tables)
bool readStoreDoubles(const Foam::fileName& f, int nc, std::vector<double>& out, size_t& count)
{
    std::ifstream is(f.c_str(), std::ios::binary);
    if (!is.good()) return false;
    std::string d((std::istreambuf_iterator<char>(is)), std::istreambuf_iterator<char>());
    const size_t hb = d.find("FoamFile");
    const size_t hdr = (hb == std::string::npos) ? 0 : d.find('}', hb) + 1;
    const bool binary = d.substr(0, hdr).find("binary") != std::string::npos;
    size_t i = hdr;
    while (i < d.size() && !std::isdigit(static_cast<unsigned char>(d[i]))) ++i;
    size_t j = i;
    while (j < d.size() && std::isdigit(static_cast<unsigned char>(d[j]))) ++j;
    if (j == i) return false;
    count = std::stoul(d.substr(i, j - i));
    const size_t k = d.find('(', j) + 1;
    out.resize(count*size_t(nc));
    if (binary)
    {
        if (k + out.size()*sizeof(double) > d.size()) return false;
        std::memcpy(out.data(), d.data() + k, out.size()*sizeof(double));
    }
    else
    {
        std::string body = d.substr(k);
        for (char& c : body) if (c == '(' || c == ')') c = ' ';
        std::istringstream ss(body);
        for (size_t a = 0; a < out.size(); ++a) ss >> out[a];
    }
    return true;
}

bool readStoreLabels(const Foam::fileName& f, std::vector<Foam::label>& out)
{
    std::ifstream is(f.c_str(), std::ios::binary);
    if (!is.good()) return false;
    std::string d((std::istreambuf_iterator<char>(is)), std::istreambuf_iterator<char>());
    const size_t hb = d.find("FoamFile");
    const size_t hdr = (hb == std::string::npos) ? 0 : d.find('}', hb) + 1;
    const bool binary = d.substr(0, hdr).find("binary") != std::string::npos;
    size_t i = hdr;
    while (i < d.size() && !std::isdigit(static_cast<unsigned char>(d[i]))) ++i;
    size_t j = i;
    while (j < d.size() && std::isdigit(static_cast<unsigned char>(d[j]))) ++j;
    if (j == i) return false;
    const size_t cnt = std::stoul(d.substr(i, j - i));
    const size_t k = d.find('(', j) + 1;
    out.resize(cnt);
    if (binary)
    {
        if (k + cnt*sizeof(Foam::label) > d.size()) return false;
        std::memcpy(out.data(), d.data() + k, cnt*sizeof(Foam::label));
    }
    else
    {
        std::string body = d.substr(k);
        for (char& c : body) if (c == '(' || c == ')') c = ' ';
        std::istringstream ss(body);
        for (size_t a = 0; a < cnt; ++a) ss >> out[a];
    }
    return true;
}

// the case directory (the store lives there; on several processes time().path() is the processor directory)
inline Foam::fileName resimCasePath(const Foam::Time& t)
{
    return Foam::Pstream::parRun() ? t.globalPath() : t.path();
}

} // anonymous namespace


void Foam::resimInternalFaceFvPatchVectorField::init() const
{
    if (init_) return;
    const fileName base = resimCasePath(db().time())/dataDir_;
    const fileName pdir = base/patch().name();
    fileNameList dirs = readDir(pdir, fileName::DIRECTORY);
    std::vector<std::pair<scalar, std::string>> tl;
    for (const fileName& d : dirs)
    {
        scalar v;
        if (readScalar(d, v)) tl.push_back({v, d});
    }
    std::sort(tl.begin(), tl.end());
    times_.clear(); names_.clear();
    for (const auto& q : tl) { times_.push_back(q.first); names_.push_back(q.second); }
    if (times_.size() < 2)
    {
        FatalErrorInFunction
            << "resimInternalFace (U) on " << patch().name() << ": fewer than 2 frames in " << pdir << exit(FatalError);
    }
    // the neighbour tables of the extractor , else the band map 
    std::vector<double> dn; size_t cnt = 0;
    const bool haveNbr = readStoreDoubles(pdir/"nbrDistance", 1, dn, cnt)
             && isFile(pdir/names_.front()/("nbr" + fieldTableName_));
    // (several processes: always through the recipe, built on the window faces of all processes -- with the same
    //  mesh every face finds its source face, weight 1)
    nbrTable_ = haveNbr && label(cnt) == patch().size() && !Pstream::parRun();
    nS_ = patch().size(); interp_ = false;
    if (haveNbr && !nbrTable_)
    {
        // a refined / coarsened window: the spatial recipe from the store's face centres to the patch faces;
        // nbrDistance is a per-face constant, copied from the parent source face (not rescaled)
        const vectorField tgtSf(patch().Sf());
        // a rotating window: the store's points brought to the present position of the patch first
        recipe_.rotationFromCase
        (
            patch().boundaryMesh().mesh(), patch().faceCells(), pdir, Info.stream(), "resimInternalFace (U)"
        );
        recipe_.buildFromStoreParallel(pdir, patch().Cf(), tgtSf, recipeMethod_);
        if (recipe_.nSrc != label(cnt) || !recipe_.active())
        {
            FatalErrorInFunction << "resimInternalFace (U) on " << patch().name() << ": the store's points list has "
                << recipe_.nSrc << " entries, nbrDistance " << cnt << ", the patch " << patch().size()
                << " faces: no spatial recipe" << exit(FatalError);
        }
        recipe_.report(Info.stream(), "resimInternalFace (U)");
        std::vector<double> dw(patch().size());
        recipe_.copyFromParent(dn.data(), dw.data(), 1);
        dn.swap(dw);
        nS_ = label(cnt); interp_ = true; nbrTable_ = true;
    }
    if (!nbrTable_)
    {
        std::vector<label> m;
        if (!readStoreLabels(pdir/mapFile_, m) || label(m.size()) != patch().size())
        {
            FatalErrorInFunction
                << "resimInternalFace (U) on " << patch().name() << ": neither the neighbour table "
                << pdir/"nbrDistance" << " (the extractor) nor the band-cell map "
                << pdir/mapFile_ << " with " << patch().size() << " faces" << exit(FatalError);
        }
        map_ = m;
        if (!readStoreDoubles(pdir/distanceFile_, 1, dn, cnt) || label(cnt) != patch().size())
        {
            FatalErrorInFunction
                << "resimInternalFace (U) on " << patch().name() << ": the band-side distances "
                << pdir/distanceFile_ << " are missing or have " << cnt << " entries for " << patch().size() << " faces" << exit(FatalError);
        }
    }
    nbrC_.clear();
    if (nbrTable_ && !interp_ && !patch().boundaryMesh().mesh().moving())
    {
        // the same mesh, static: the true centres of the neighbour cells (d = C_N - C_P of the limiters)
        resimRimScheme::readNbrPoints(pdir/"nbrPoints", patch().size(), nbrC_);
    }
    dN_.setSize(patch().size());
    forAll(dN_, i)
    {
        if (!(dn[i] > 0))
        {
            FatalErrorInFunction << "resimInternalFace (U) on " << patch().name() << ": neighbour-side distance "
                << dn[i] << " of face " << i << " (must be > 0)" << exit(FatalError);
        }
        dN_[i] = dn[i];
    }
    init_ = true;
    Info<< "resimInternalFace (U) on " << patch().name() << ": " << times_.size() << " frames ["
        << times_.front() << ", " << times_.back() << "], neighbour values from "
        << (nbrTable_ ? "the extractor's nbr tables" : "the band frames through the face-to-band-cell map")
        << ", convection " << (secondOrder_ ? "second order (table on inflow, own cell + deferred correction on outflow)"
                                            : "first order (neighbour on inflow, own cell on outflow)") << endl;
}


const Foam::vectorField& Foam::resimInternalFaceFvPatchVectorField::frameN(label i) const
{
    auto it = cacheN_.find(i);
    if (it != cacheN_.end()) return it->second;
    if (cacheN_.size() >= 8) cacheN_.erase(cacheN_.begin());
    vectorField& g = cacheN_[i];
    g.setSize(nS_);
    std::vector<double> v; size_t cnt = 0;
    if (nbrTable_)
    {
        const fileName f = resimCasePath(db().time())/dataDir_/patch().name()/names_[i]/("nbr" + fieldTableName_);
        if (!readStoreDoubles(f, 3, v, cnt) || label(cnt) != nS_)
        {
            FatalErrorInFunction << "resimInternalFace (U): cannot read " << f << " (" << cnt << " of " << nS_ << " faces)" << exit(FatalError);
        }
        forAll(g, k) g[k] = vector(v[3*k], v[3*k + 1], v[3*k + 2]);
        return g;
    }
    const fileName f = resimCasePath(db().time())/dataDir_/"ghostCells"/names_[i]/fieldTableName_;
    if (!readStoreDoubles(f, 3, v, cnt))
    {
        FatalErrorInFunction << "resimInternalFace (U): cannot read " << f << exit(FatalError);
    }
    forAll(g, k)
    {
        const label c = map_[k];
        if (c < 0 || c >= label(cnt))
        {
            FatalErrorInFunction << "resimInternalFace (U): band cell " << c << " of face " << k
                << " outside " << f << " (" << cnt << " cells)" << exit(FatalError);
        }
        g[k] = vector(v[3*c], v[3*c + 1], v[3*c + 2]);
    }
    return g;
}


const Foam::vectorField& Foam::resimInternalFaceFvPatchVectorField::frameT(label i) const
{
    auto it = cacheT_.find(i);
    if (it != cacheT_.end()) return it->second;
    if (cacheT_.size() >= 8) cacheT_.erase(cacheT_.begin());
    vectorField& g = cacheT_[i];
    g.setSize(nS_);
    std::vector<double> v; size_t cnt = 0;
    const fileName f = resimCasePath(db().time())/dataDir_/patch().name()/names_[i]/fieldTableName_;
    if (!readStoreDoubles(f, 3, v, cnt) || label(cnt) != nS_)
    {
        FatalErrorInFunction << "resimInternalFace (U): cannot read the face table " << f << " (" << cnt << " of " << nS_ << " faces)" << exit(FatalError);
    }
    forAll(g, k) g[k] = vector(v[3*k], v[3*k + 1], v[3*k + 2]);
    return g;
}


Foam::scalar Foam::resimInternalFaceFvPatchVectorField::crBG
(
    scalar p0, scalar p1, scalar p2, scalar p3,
    scalar t0, scalar t1, scalar t2, scalar t3, scalar t
)
{
    const scalar dt01 = Foam::sqrt(Foam::mag(t1 - t0));
    const scalar dt12 = Foam::sqrt(Foam::mag(t2 - t1));
    const scalar dt23 = Foam::sqrt(Foam::mag(t3 - t2));
    const scalar eps = SMALL;
    const scalar k0 = 0.0;
    const scalar k1 = k0 + Foam::max(dt01, eps);
    const scalar k2 = k1 + Foam::max(dt12, eps);
    const scalar k3 = k2 + Foam::max(dt23, eps);
    const scalar alpha = (t - t1)/(t2 - t1 + eps);
    const scalar u = k1 + alpha*(k2 - k1);
    const scalar A1 = (k1 - u)/(k1 - k0 + eps)*p0 + (u - k0)/(k1 - k0 + eps)*p1;
    const scalar A2 = (k2 - u)/(k2 - k1 + eps)*p1 + (u - k1)/(k2 - k1 + eps)*p2;
    const scalar A3 = (k3 - u)/(k3 - k2 + eps)*p2 + (u - k2)/(k3 - k2 + eps)*p3;
    const scalar B1 = (k2 - u)/(k2 - k0 + eps)*A1 + (u - k0)/(k2 - k0 + eps)*A2;
    const scalar B2 = (k3 - u)/(k3 - k1 + eps)*A2 + (u - k1)/(k3 - k1 + eps)*A3;
    return (k2 - u)/(k2 - k1 + eps)*B1 + (u - k1)/(k2 - k1 + eps)*B2;
}


Foam::tmp<Foam::vectorField> Foam::resimInternalFaceFvPatchVectorField::sourceValue(scalar t, bool table) const
{
    tmp<vectorField> ts(sourceValueS(t, table));
    if (!interp_) return ts;
    // a refined / coarsened window: the recipe's rows on the time-interpolated source table
    tmp<vectorField> to(new vectorField(patch().size()));
    if (!recipe_.twoLayer)
    {
        recipe_.apply
        (
            reinterpret_cast<const double*>(ts().cdata()), reinterpret_cast<double*>(to.ref().data()), 3
        );
        return to;
    }
    // two layers: the rows over [face table ; neighbour table]
    const vectorField other(sourceValueS(t, !table));
    const vectorField& face = table ? ts() : other;
    const vectorField& nbr = table ? other : ts();
    recipe_.applyTables
    (
        reinterpret_cast<const double*>(face.cdata()), reinterpret_cast<const double*>(nbr.cdata()),
        reinterpret_cast<double*>(to.ref().data()), 3, !table, false, work_
    );
    return to;
}


Foam::tmp<Foam::vectorField> Foam::resimInternalFaceFvPatchVectorField::sourceValueS(scalar t, bool table) const
{
    {
        const scalar tol = 0.5*db().time().deltaTValue();
        if (t > times_.back() && t - times_.back() <= tol) t = times_.back();
        if (t < times_.front() && times_.front() - t <= tol) t = times_.front();
    }
    const label N = times_.size();
    label i1 = -1, i2 = -1;
    for (label i = 0; i < N; ++i)
    {
        if (times_[i] <= t) i1 = i;
        if (i2 < 0 && times_[i] >= t) i2 = i;
    }
    if (i1 < 0 || i2 < 0)
    {
        FatalErrorInFunction << "resimInternalFace (U): time " << t
            << " outside the frames [" << times_.front() << ", " << times_.back() << "]" << exit(FatalError);
    }
    auto get = [&](label i) -> const vectorField& { return table ? frameT(i) : frameN(i); };
    tmp<vectorField> tsv(new vectorField(nS_));
    vectorField& sv = tsv.ref();
    if (i1 == i2)
    {
        sv = get(i1);
        return tsv;
    }
    if (!allowTimeInterpolation_)
    {
        FatalErrorInFunction << "resimInternalFace (U): time " << t
            << " is not a frame and allowTimeInterpolation is off" << exit(FatalError);
    }
    const label i0 = max(i1 - 1, label(0)), i3 = min(i2 + 1, N - 1);
    const scalar t1 = times_[i1], t2 = times_[i2];
    const bool cubic = cubic_ && (i0 != i1) && (i2 != i3);
    const scalar alpha = (t - t1)/(t2 - t1 + SMALL);
    const vectorField& f1 = get(i1);
    const vectorField& f2 = get(i2);
    if (cubic)
    {
        const vectorField& f0 = get(i0);
        const vectorField& f3 = get(i3);
        const scalar t0 = times_[i0], t3 = times_[i3];
        forAll(sv, k)
        {
            for (direction c = 0; c < 3; ++c)
            {
                sv[k][c] = crBG(f0[k][c], f1[k][c], f2[k][c], f3[k][c], t0, t1, t2, t3, t);
            }
        }
    }
    else
    {
        forAll(sv, k) sv[k] = (1.0 - alpha)*f1[k] + alpha*f2[k];
    }
    return tsv;
}


// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

Foam::resimInternalFaceFvPatchVectorField::resimInternalFaceFvPatchVectorField
(
    const fvPatch& p,
    const DimensionedField<vector, volMesh>& iF
)
:
    mixedFvPatchVectorField(p, iF),
    dataDir_("constant/boundaryData"),
    fieldTableName_(iF.name()),
    mapFile_("upwindCell"),
    distanceFile_("bandDistance"),
    allowTimeInterpolation_(false),
    cubic_(false),
    phiName_("phi"),
    secondOrder_(true),
    init_(false),
    nbrTable_(false)
{
    refValue() = Zero;
    refGrad() = Zero;
    valueFraction() = 1.0;
}


Foam::resimInternalFaceFvPatchVectorField::resimInternalFaceFvPatchVectorField
(
    const fvPatch& p,
    const DimensionedField<vector, volMesh>& iF,
    const dictionary& dict
)
:
    mixedFvPatchVectorField(p, iF),
    dataDir_(dict.getOrDefault<fileName>("dataDir", "constant/boundaryData")),
    fieldTableName_(dict.getOrDefault<word>("fieldTableName", iF.name())),
    mapFile_(dict.getOrDefault<word>("mapFile", "upwindCell")),
    distanceFile_(dict.getOrDefault<word>("distanceFile", "bandDistance")),
    allowTimeInterpolation_(dict.getOrDefault("allowTimeInterpolation", false)),
    cubic_(dict.getOrDefault<word>("timeInterpolationScheme", "linear") == "cubic"),
    phiName_(dict.getOrDefault<word>("phi", "phi")),
    secondOrder_(dict.getOrDefault<word>("convectionOrder", "second") == "second"),
    init_(false),
    nbrTable_(false)
{
    recipeMethod_ = dict.getOrDefault<word>("spatialRecipe", "surface");
    snGradForm_ = dict.getOrDefault<word>("snGradForm", "stored");
    if (snGradForm_ != "stored" && snGradForm_ != "mixed")
    {
        FatalIOErrorInFunction(dict)
            << "snGradForm " << snGradForm_ << ": stored or mixed" << exit(FatalIOError);
    }
    if (dict.found("value"))
    {
        fvPatchVectorField::operator=(vectorField("value", dict, p.size()));
    }
    else
    {
        fvPatchVectorField::operator=(patchInternalField());
    }
    refValue() = *this;
    refGrad() = Zero;
    valueFraction() = 1.0;
}


Foam::resimInternalFaceFvPatchVectorField::resimInternalFaceFvPatchVectorField
(
    const resimInternalFaceFvPatchVectorField& ptf,
    const fvPatch& p,
    const DimensionedField<vector, volMesh>& iF,
    const fvPatchFieldMapper& mapper
)
:
    mixedFvPatchVectorField(ptf, p, iF, mapper),
    dataDir_(ptf.dataDir_),
    fieldTableName_(ptf.fieldTableName_),
    mapFile_(ptf.mapFile_),
    distanceFile_(ptf.distanceFile_),
    allowTimeInterpolation_(ptf.allowTimeInterpolation_),
    cubic_(ptf.cubic_),
    phiName_(ptf.phiName_),
    secondOrder_(ptf.secondOrder_),
    init_(false),
    nbrTable_(false)
{
    recipeMethod_ = ptf.recipeMethod_;
    snGradForm_ = ptf.snGradForm_;
}


Foam::resimInternalFaceFvPatchVectorField::resimInternalFaceFvPatchVectorField
(
    const resimInternalFaceFvPatchVectorField& ptf
)
:
    mixedFvPatchVectorField(ptf),
    dataDir_(ptf.dataDir_),
    fieldTableName_(ptf.fieldTableName_),
    mapFile_(ptf.mapFile_),
    distanceFile_(ptf.distanceFile_),
    allowTimeInterpolation_(ptf.allowTimeInterpolation_),
    cubic_(ptf.cubic_),
    phiName_(ptf.phiName_),
    secondOrder_(ptf.secondOrder_),
    init_(false),
    nbrTable_(false)
{
    recipeMethod_ = ptf.recipeMethod_;
    snGradForm_ = ptf.snGradForm_;
}


Foam::resimInternalFaceFvPatchVectorField::resimInternalFaceFvPatchVectorField
(
    const resimInternalFaceFvPatchVectorField& ptf,
    const DimensionedField<vector, volMesh>& iF
)
:
    mixedFvPatchVectorField(ptf, iF),
    dataDir_(ptf.dataDir_),
    fieldTableName_(ptf.fieldTableName_),
    mapFile_(ptf.mapFile_),
    distanceFile_(ptf.distanceFile_),
    allowTimeInterpolation_(ptf.allowTimeInterpolation_),
    cubic_(ptf.cubic_),
    phiName_(ptf.phiName_),
    secondOrder_(ptf.secondOrder_),
    init_(false),
    nbrTable_(false)
{
    recipeMethod_ = ptf.recipeMethod_;
    snGradForm_ = ptf.snGradForm_;
}


// * * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * //

void Foam::resimInternalFaceFvPatchVectorField::updateCoeffs()
{
    if (updated())
    {
        return;
    }
    init();
    const scalar t = db().time().value();

    // the neighbour cell's velocity on every face; the internal-face weights:
    // value = (1 - f) U_P + f U_N, f = dP/(dP + dN), snGrad = (U_N - U_P)/(dP + dN)
    refValue() = sourceValue(t, false);
    refGrad() = Zero;
    const scalarField& dc = patch().deltaCoeffs();
    scalarField& vf = valueFraction();
    forAll(vf, i)
    {
        const scalar dP = 1.0/dc[i];
        vf[i] = dP/(dP + dN_[i]);
    }

    if (secondOrder_)
    {
        // inflow: the source's face value (the table); outflow (brief 5, 2026-11-19): the face value of the
        // source's internal face with the scheme of div(phi,U) (resimRimScheme.H), the neighbour from the store
        tab_ = sourceValue(t, true);
        readOutflowMode();
        if (outflowMode_ == "exact")
        {
            rimSchemeCoeffs(refValue(), lam_, corr_, t);
        }
        else
        {
            // the former approximations, for comparisons: the own cell plus the deferred correction
            // (Cf - C_P) & grad(U)_P, whole (full) or times the upwind-biased share of the scheme (scheme)
            lam_.clear();
            const volVectorField& Uv = db().lookupObject<volVectorField>(internalField().name());
            const tmp<volTensorField> tG = fvc::grad(Uv);
            const tensorField Gp(tG().primitiveField(), patch().faceCells());
            const vectorField d(patch().Cf() - patch().Cn());
            corr_.setSize(patch().size());
            scalar rimOutflowFactor = 1;
            if (outflowMode_ == "scheme")
            {
                const fvMesh& fm = patch().boundaryMesh().mesh();
                ITstream& is = fm.divScheme("div(" + phiName_ + ',' + internalField().name() + ')');
                std::string sw;
                forAll(is, ti) if (is[ti].isWord()) { sw += is[ti].wordToken(); sw += ' '; }
                if (sw.find("LUST") != std::string::npos) rimOutflowFactor = 0.25;
                else if (sw.find("linearUpwind") != std::string::npos) rimOutflowFactor = 1;
                else if (sw == "Gauss linear " || sw == "bounded Gauss linear ") rimOutflowFactor = 0;
            }
            forAll(corr_, i) corr_[i] = rimOutflowFactor*(d[i] & Gp[i]);
        }
    }

    mixedFvPatchVectorField::updateCoeffs();
}


Foam::tmp<Foam::Field<Foam::vector>>
Foam::resimInternalFaceFvPatchVectorField::snGrad() const
{
    if (snGradForm_ == "mixed")
    {
        return mixedFvPatchVectorField::snGrad();
    }
    return patch().deltaCoeffs()*(*this - patchInternalField());
}


Foam::tmp<Foam::Field<Foam::vector>>
Foam::resimInternalFaceFvPatchVectorField::valueInternalCoeffs(const tmp<scalarField>&) const
{
    const scalarField& phip = patch().lookupPatchField<surfaceScalarField>(phiName_);
    const scalarField& magSf = patch().magSf();
    tmp<Field<vector>> tc(new Field<vector>(size(), Zero));
    Field<vector>& c = tc.ref();
    // outflow when phi/|Sf| > SMALL
    const bool exact = secondOrder_ && lam_.size() == size();
    forAll(c, i)
    {
        if (phip[i]/magSf[i] > SMALL) c[i] = (exact && lam_[i] != 0) ? (1.0 - lam_[i])*vector::one : vector::one;
        else c[i] = vector::zero;
    }
    return tc;
}


Foam::tmp<Foam::Field<Foam::vector>>
Foam::resimInternalFaceFvPatchVectorField::valueBoundaryCoeffs(const tmp<scalarField>&) const
{
    const scalarField& phip = patch().lookupPatchField<surfaceScalarField>(phiName_);
    const scalarField& magSf = patch().magSf();
    tmp<Field<vector>> tc(new Field<vector>(size(), Zero));
    Field<vector>& c = tc.ref();
    const vectorField& rv = refValue();
    const bool second = secondOrder_ && tab_.size() == size() && corr_.size() == size();
    forAll(c, i)
    {
        const bool out = phip[i]/magSf[i] > SMALL;
        if (out)
        {
            if (!second) c[i] = vector::zero;
            else if (lam_.size() == size() && lam_[i] != 0) c[i] = lam_[i]*rv[i] + corr_[i];
            else c[i] = corr_[i];
        }
        else c[i] = second ? tab_[i] : rv[i];
    }
    return tc;
}


void Foam::resimInternalFaceFvPatchVectorField::readOutflowMode() const
{
    if (outflowMode_.size()) return;
    const fvMesh& fm = patch().boundaryMesh().mesh();
    outflowMode_ = fm.solutionDict().subOrEmptyDict("PIMPLE").getOrDefault<word>("rimOutflowCorrection", "exact");
    if (outflowMode_ != "exact" && outflowMode_ != "scheme" && outflowMode_ != "full")
    {
        FatalErrorInFunction << "PIMPLE rimOutflowCorrection " << outflowMode_ << " (exact, scheme, full)" << exit(FatalError);
    }
    const word divName("div(" + phiName_ + ',' + internalField().name() + ')');
    if (outflowMode_ == "exact")
    {
        scheme_ = resimRimScheme::parse(fm, divName, true);
        const resimRimScheme::nbrGradType g = scheme_.nbrGradKind(true);
        nbrGrad_.nc = resimRimScheme::nbrGradComponents(g, true);
        if (nbrGrad_.active())
        {
            nbrGrad_.table = resimRimScheme::nbrGradTable(g, fieldTableName_);
            nbrGrad_.require
            (
                resimCasePath(db().time())/dataDir_/patch().name(), names_.front(),
                "resimInternalFace (" + internalField().name() + ") on " + patch().name(), divName + " " + scheme_.text
            );
        }
    }
    if (!resimRimScheme::firstSay("U " + internalField().name() + " " + patch().name())) return;
    Info<< "resimInternalFace (" << internalField().name() << ") on " << patch().name() << ": outflow faces ";
    if (outflowMode_ == "exact")
    {
        Info<< "as the source's internal face, " << divName << " " << scheme_.text.c_str()
            << "(neighbour centres: " << (nbrC_.size() ? "the store's nbrPoints" : "Cf + dN n") << ")";
        if (nbrGrad_.active()) Info<< ", the neighbour's gradient from the store's " << nbrGrad_.table;
    }
    else Info<< "own cell + deferred correction, PIMPLE rimOutflowCorrection " << outflowMode_ << " (comparison only)";
    Info<< endl;
}


void Foam::resimInternalFaceFvPatchVectorField::nbrGradAt(const scalar t, std::vector<double>& out) const
{
    std::vector<double> s;
    nbrGrad_.at
    (
        resimCasePath(db().time())/dataDir_/patch().name(), times_, names_, t, 0.5*db().time().deltaTValue(),
        allowTimeInterpolation_, cubic_, &crBG, nS_, s
    );
    if (!interp_) { out.swap(s); return; }
    // a refined / coarsened window: the recipe's rows, as for the neighbour values
    if (recipe_.twoLayer)
    {
        FatalErrorInFunction << "resimInternalFace (U) on " << patch().name() << ": the neighbour-gradient table "
            << nbrGrad_.table << " through a two-layer recipe is not implemented (spatialRecipe surfaceFaces)" << exit(FatalError);
    }
    out.resize(size_t(patch().size())*nbrGrad_.nc);
    recipe_.apply(s.data(), out.data(), nbrGrad_.nc);
}


void Foam::resimInternalFaceFvPatchVectorField::rimSchemeCoeffs
(
    const vectorField& UN, scalarField& lam, vectorField& corr, const scalar t
) const
{
    typedef resimRimScheme RS;
    const RS& s = scheme_;
    const label n = patch().size();
    lam.setSize(n); corr.setSize(n);
    lam = 0.0; corr = Zero;
    if (s.kind == RS::UPWIND) return;

    // f: the linear weight of the neighbour, dP/(dP + dN) (the valueFraction)
    const scalarField& dc = patch().deltaCoeffs();
    scalarField f(n);
    forAll(f, i) { const scalar dP = 1.0/dc[i]; f[i] = dP/(dP + dN_[i]); }
    if (s.kind == RS::LINEAR) { lam = f; return; }

    const volVectorField& Uv = db().lookupObject<volVectorField>(internalField().name());
    const vectorField UP(patchInternalField());
    const vectorField dF(patch().Cf() - patch().Cn());

    if (s.kind == RS::LINEARUPWIND || s.kind == RS::LINEARUPWINDV || s.kind == RS::LUST)
    {
        const tmp<volTensorField> tG = fvc::grad(Uv, s.gradName);
        const tensorField Gp(tG().primitiveField(), patch().faceCells());
        forAll(corr, i)
        {
            vector c = dF[i] & Gp[i];
            if (s.kind == RS::LINEARUPWINDV)
            {
                // linearUpwindV<vector>::correction with the window cell upwind
                const vector maxCorr = f[i]*(UN[i] - UP[i]);
                const scalar sfCorrs = magSqr(c);
                const scalar maxCorrs = c & maxCorr;
                if (sfCorrs > 0)
                {
                    if (maxCorrs < 0) c = Zero;
                    else if (sfCorrs > maxCorrs) c *= maxCorrs/(sfCorrs + VSMALL);
                }
            }
            else if (s.kind == RS::LUST)
            {
                lam[i] = 0.75*f[i];
                c *= 0.25;
            }
            corr[i] = c;
        }
        return;
    }

    // limited schemes and cubic: d = C_N - C_P
    vectorField d(n);
    if (nbrC_.size() == n) d = nbrC_ - patch().Cn();
    else d = dF + dN_*patch().nf();
    // brief 6: the gradient of the neighbour cell from the store (the schemes that take both gradients)
    std::vector<double> gN;
    if (nbrGrad_.active()) nbrGradAt(t, gN);
    auto tensorN = [&](const label i)
    {
        const double* T = &gN[9*size_t(i)];
        return tensor(T[0], T[1], T[2], T[3], T[4], T[5], T[6], T[7], T[8]);
    };
    if (s.kind == RS::CUBIC)
    {
        // cubic = linear + cubic::correction (the Gauss linear gradients of the two cells)
        lam = f;
        const tmp<volTensorField> tG = fv::gaussGrad<vector>(patch().boundaryMesh().mesh()).grad(Uv);
        const tensorField Gp(tG().primitiveField(), patch().faceCells());
        const vectorField nf(patch().nf());
        forAll(corr, i)
        {
            const vector e(RS::cubicDir(nf[i], d[i]));
            corr[i] = RS::cubicCorr<vector>(1.0 - f[i], UP[i] - UN[i], e & Gp[i], e & tensorN(i), mag(d[i]));
        }
        return;
    }
    const bool nbrL = s.nbrLimiter();
    if (s.V)
    {
        const tmp<volTensorField> tG = fvc::grad(Uv);
        const tensorField Gp(tG().primitiveField(), patch().faceCells());
        forAll(lam, i)
        {
            if (nbrL || s.lim == RS::QUICK)
            {
                // filteredLinear2V, filteredLinear3V, limitedCubicV (both gradients), QUICKV (the window cell's)
                const vector dGD(nbrL ? vector(d[i] & tensorN(i)) : vector(Zero));
                lam[i] = s.limiterNbrV(1.0 - f[i], UP[i], UN[i], d[i] & Gp[i], dGD)*f[i];
                continue;
            }
            const vector gradfV = UN[i] - UP[i];
            const scalar gradf = gradfV & gradfV;
            const scalar gradcf = gradfV & (d[i] & Gp[i]);
            lam[i] = s.limiter(1.0 - f[i], 0, 0, gradf, gradcf)*f[i];
        }
        return;
    }
    // the limiter on magSqr(U) (LimitFuncs::magSqr).  The rim value of magSqr(U) that enters its gradient is the
    // source's linear interpolation of the two cells' magSqr, not magSqr of the interpolated velocity
    volScalarField lPhi(magSqr(Uv));
    forAll(Uv.boundaryField(), pi)
    {
        if (!isA<resimInternalFaceFvPatchVectorField>(Uv.boundaryField()[pi])) continue;
        const auto& rp = refCast<const resimInternalFaceFvPatchVectorField>(Uv.boundaryField()[pi]);
        const vectorField Ub(rp);
        const vectorField Ui(rp.patchInternalField());
        const scalarField& fr = rp.valueFraction();
        scalarField& lb = lPhi.boundaryFieldRef()[pi];
        forAll(lb, i)
        {
            const scalar ff = fr[i];
            if (ff > SMALL && ff < 1)
            {
                const vector UNo = (Ub[i] - (1.0 - ff)*Ui[i])/ff;
                lb[i] = (1.0 - ff)*magSqr(Ui[i]) + ff*magSqr(UNo);
            }
        }
    }
    const tmp<volVectorField> tg = fvc::grad(lPhi);
    const vectorField gp(tg().primitiveField(), patch().faceCells());
    forAll(lam, i)
    {
        const scalar phiP = magSqr(UP[i]), phiN = magSqr(UN[i]);
        if (nbrL)
        {
            // filteredLinear, filteredLinear2, filteredLinear3, limitedCubic: grad(magSqr(U)) of both cells
            const vector gD(gN[3*size_t(i)], gN[3*size_t(i) + 1], gN[3*size_t(i) + 2]);
            lam[i] = s.limiterNbr(1.0 - f[i], phiP, phiN, d[i] & gp[i], d[i] & gD)*f[i];
        }
        else lam[i] = s.limiter(1.0 - f[i], phiP, phiN, phiN - phiP, d[i] & gp[i])*f[i];
    }
}


Foam::tmp<Foam::vectorField>
Foam::resimInternalFaceFvPatchVectorField::rimOutflowValue(const scalar t) const
{
    init();
    readOutflowMode();
    if (outflowMode_ != "exact")
    {
        FatalErrorInFunction << "rimOutflowValue: PIMPLE rimOutflowCorrection must be exact" << exit(FatalError);
    }
    const vectorField UN(sourceValue(t, false));
    scalarField lam; vectorField corr;
    rimSchemeCoeffs(UN, lam, corr, t);
    const vectorField UP(patchInternalField());
    tmp<vectorField> tv(new vectorField(size()));
    vectorField& v = tv.ref();
    forAll(v, i) v[i] = (1.0 - lam[i])*UP[i] + lam[i]*UN[i] + corr[i];
    return tv;
}


Foam::tmp<Foam::vectorField>
Foam::resimInternalFaceFvPatchVectorField::rimHbyA(const vectorField& HbyAInternal) const
{
    const scalarField& vf = valueFraction();
    const vectorField& rv = refValue();
    tmp<vectorField> th(new vectorField(size()));
    vectorField& h = th.ref();
    forAll(h, i) h[i] = (1.0 - vf[i])*HbyAInternal[i] + vf[i]*rv[i];
    return th;
}


void Foam::resimInternalFaceFvPatchVectorField::write(Ostream& os) const
{
    mixedFvPatchVectorField::write(os);
    os.writeEntry("dataDir", dataDir_);
    os.writeEntry("fieldTableName", fieldTableName_);
    os.writeEntry("mapFile", mapFile_);
    os.writeEntry("distanceFile", distanceFile_);
    os.writeEntry("allowTimeInterpolation", allowTimeInterpolation_);
    os.writeEntry("timeInterpolationScheme", word(cubic_ ? "cubic" : "linear"));
    os.writeEntry("phi", phiName_);
    os.writeEntry("convectionOrder", word(secondOrder_ ? "second" : "first"));
    os.writeEntryIfDifferent<word>("spatialRecipe", "surface", recipeMethod_);
    os.writeEntryIfDifferent<word>("snGradForm", "stored", snGradForm_);
}
