/*---------------------------------------------------------------------------*\
    Copyright (C) 2026 Alin-Adrian Anton <alin.anton@upt.ro>
    Part of resimFoam (GPLv3, see COPYING), built on OpenFOAM.  See resimInternalFaceFvPatchScalarField.H.
\*---------------------------------------------------------------------------*/

#include "resimInternalFaceFvPatchScalarField.H"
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
        fvPatchScalarField,
        resimInternalFaceFvPatchScalarField
    );
}


// * * * * * * * * * * * * * Private Member Functions  * * * * * * * * * * * //

namespace
{

// a store list file (scalarField / labelList, ascii or binary): the count,
// then the values (the byte layout of the store's tables)
template<class T>
bool readStoreList(const Foam::fileName& f, std::vector<T>& out)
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
        if (k + cnt*sizeof(T) > d.size()) return false;
        std::memcpy(out.data(), d.data() + k, cnt*sizeof(T));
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


void Foam::resimInternalFaceFvPatchScalarField::init() const
{
    if (init_) return;
    const fileName base = resimCasePath(db().time())/dataDir_;
    const fileName pdir = base/patch().name();
    // the extractor's neighbour tables (<patch>/<time>/nbr<field>, <patch>/nbrDistance) when present,
    // else the band frames of ghostCells through the face-to-band-cell map
    std::vector<double> dn;
    const bool haveDn = isFile(pdir/"nbrDistance") && readStoreList<double>(pdir/"nbrDistance", dn);
    // (several processes: always through the recipe, built on the window faces of all processes -- with the same
    //  mesh every face finds its source face, weight 1)
    nbrTable_ = haveDn && label(dn.size()) == patch().size() && !Pstream::parRun();
    nS_ = patch().size(); interp_ = false;
    if (haveDn && !nbrTable_)
    {
        // a refined / coarsened window: the spatial recipe from the store's face centres to the patch faces;
        // nbrDistance is a per-face constant, copied from the parent source face (not rescaled)
        const label nSrc = label(dn.size());
        const vectorField tgtSf(patch().Sf());
        // a rotating window: the store's points brought to the present position of the patch first
        recipe_.rotationFromCase
        (
            patch().boundaryMesh().mesh(), patch().faceCells(), pdir, Info.stream(),
            ("resimInternalFace (" + internalField().name() + ")").c_str()
        );
        recipe_.buildFromStoreParallel(pdir, patch().Cf(), tgtSf, recipeMethod_);
        if (recipe_.nSrc != nSrc || !recipe_.active())
        {
            FatalErrorInFunction << "resimInternalFace (" << internalField().name() << ") on " << patch().name()
                << ": the store's points list has " << recipe_.nSrc << " entries, nbrDistance " << nSrc << ", the patch "
                << patch().size() << " faces: no spatial recipe" << exit(FatalError);
        }
        Info<< "resimInternalFace (" << internalField().name() << ") on " << patch().name() << ": spatial recipe "
            << recipe_.mode << " (method " << recipe_.method << "), " << nSrc << " source faces -> " << patch().size()
            << " faces, built in " << recipe_.buildSeconds << " s" << endl;
        std::vector<double> dw(patch().size());
        recipe_.copyFromParent(dn.data(), dw.data(), 1);
        dn.swap(dw);
        nS_ = nSrc; interp_ = true; nbrTable_ = true;
        // the limiter: a transported positive quantity keeps the bounds of the source values of its row
        bounded_ = (limiter_ == "on")
         || (limiter_ == "auto" && (internalField().name() == "k" || internalField().name() == "omega"
             || internalField().name() == "epsilon" || internalField().name() == "nuTilda"));
        Info<< "resimInternalFace (" << internalField().name() << ") on " << patch().name() << ": limiter "
            << (bounded_ ? "on (every value within the smallest and the largest source value of its row)" : "off")
            << (recipe_.twoLayer ? "; two layers (face table + neighbour table)" : "") << endl;
    }
    fileNameList dirs = readDir(nbrTable_ ? pdir : base/"ghostCells", fileName::DIRECTORY);
    std::vector<std::pair<scalar, std::string>> tl;
    for (const fileName& d : dirs)
    {
        scalar v;
        if (readScalar(d, v) && (!nbrTable_ || isFile(pdir/d/("nbr" + fieldTableName_)))) tl.push_back({v, d});
    }
    std::sort(tl.begin(), tl.end());
    times_.clear(); names_.clear();
    for (const auto& q : tl) { times_.push_back(q.first); names_.push_back(q.second); }
    if (times_.size() < 2)
    {
        FatalErrorInFunction
            << "resimInternalFace on " << patch().name() << ": fewer than 2 band frames in "
            << (nbrTable_ ? pdir : base/"ghostCells") << exit(FatalError);
    }
    nbrC_.clear();
    if (nbrTable_ && !interp_ && !patch().boundaryMesh().mesh().moving())
    {
        // the same mesh, static: the true centres of the neighbour cells (d = C_N - C_P of the limiters)
        resimRimScheme::readNbrPoints(pdir/"nbrPoints", patch().size(), nbrC_);
    }
    if (nbrTable_)
    {
        dN_.setSize(patch().size());
        forAll(dN_, i)
        {
            if (!(dn[i] > 0))
            {
                FatalErrorInFunction << "resimInternalFace on " << patch().name() << ": neighbour-side distance "
                    << dn[i] << " of face " << i << " (must be > 0)" << exit(FatalError);
            }
            dN_[i] = dn[i];
        }
        init_ = true;
        return;
    }
    std::vector<Foam::label> m;
    if (!readStoreList<Foam::label>(base/patch().name()/mapFile_, m) || label(m.size()) != patch().size())
    {
        FatalErrorInFunction
            << "resimInternalFace on " << patch().name() << ": the band-cell map "
            << base/patch().name()/mapFile_ << " is missing or has " << m.size()
            << " entries for " << patch().size() << " faces (face-to-band-cell map)" << exit(FatalError);
    }
    map_ = m;
    if (!readStoreList<double>(base/patch().name()/distanceFile_, dn) || label(dn.size()) != patch().size())
    {
        FatalErrorInFunction
            << "resimInternalFace on " << patch().name() << ": the band-side distances "
            << base/patch().name()/distanceFile_ << " are missing or have " << dn.size()
            << " entries for " << patch().size() << " faces (face-to-band-cell map)" << exit(FatalError);
    }
    dN_.setSize(patch().size());
    forAll(dN_, i)
    {
        if (!(dn[i] > 0))
        {
            FatalErrorInFunction << "resimInternalFace on " << patch().name() << ": band-side distance "
                << dn[i] << " of face " << i << " (must be > 0)" << exit(FatalError);
        }
        dN_[i] = dn[i];
    }
    init_ = true;
}


const Foam::scalarField& Foam::resimInternalFaceFvPatchScalarField::frame(label i) const
{
    // wantFace_ (two layers): the face table of the frame instead of the neighbour table
    std::map<label, scalarField>& cache_ = wantFace_ ? cacheF_ : this->cache_;
    auto it = cache_.find(i);
    if (it != cache_.end()) return it->second;
    if (cache_.size() >= 8) cache_.erase(cache_.begin());
    const fileName f = nbrTable_
        ? resimCasePath(db().time())/dataDir_/patch().name()/names_[i]/(wantFace_ ? fieldTableName_ : word("nbr" + fieldTableName_))
        : resimCasePath(db().time())/dataDir_/"ghostCells"/names_[i]/fieldTableName_;
    std::vector<double> v;
    if (!readStoreList<double>(f, v))
    {
        FatalErrorInFunction << "resimInternalFace: cannot read " << f << exit(FatalError);
    }
    scalarField& g = cache_[i];
    g.setSize(nS_);
    if (nbrTable_)
    {
        // the table is per face already
        if (label(v.size()) != nS_)
        {
            FatalErrorInFunction << "resimInternalFace: " << f << " has " << v.size() << " entries for "
                << nS_ << " faces" << exit(FatalError);
        }
        forAll(g, k) g[k] = v[k];
        return g;
    }
    forAll(g, k)
    {
        const label c = map_[k];
        if (c < 0 || c >= label(v.size()))
        {
            FatalErrorInFunction << "resimInternalFace: band cell " << c << " of face " << k
                << " outside " << f << " (" << v.size() << " cells)" << exit(FatalError);
        }
        g[k] = v[c];
    }
    return g;
}


Foam::scalar Foam::resimInternalFaceFvPatchScalarField::crBG
(
    scalar p0, scalar p1, scalar p2, scalar p3,
    scalar t0, scalar t1, scalar t2, scalar t3, scalar t
)
{
    // as resimValue: centripetal Catmull-Rom (Barry-Goldman)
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


Foam::tmp<Foam::scalarField> Foam::resimInternalFaceFvPatchScalarField::sourceValue(scalar t) const
{
    tmp<scalarField> ts(sourceValueS(t));
    if (!interp_) return ts;
    // a refined / coarsened window: the recipe's rows on the time-interpolated source table
    tmp<scalarField> to(new scalarField(patch().size()));
    if (!recipe_.twoLayer && !bounded_)
    {
        recipe_.apply(ts().cdata(), to.ref().data(), 1);
        return to;
    }
    // two layers: the face table too; the limiter: the bounds of the row's source values
    scalarField face;
    if (recipe_.twoLayer) { wantFace_ = true; face = sourceValueS(t); wantFace_ = false; }
    const double* fp = recipe_.twoLayer ? face.cdata() : ts().cdata();
    recipe_.applyTables(fp, ts().cdata(), to.ref().data(), 1, true, bounded_, work_);
    if (bounded_)
    {
        // what the limiter did (reported by write())
        scalarField raw(patch().size());
        recipe_.applyTables(fp, ts().cdata(), raw.data(), 1, true, false, work_);
        const scalarField& o = to();
        forAll(raw, i)
        {
            ++nLimSeen_;
            if (mag(raw[i] - o[i]) > 1e-12*max(mag(raw[i]), scalar(1e-30))) { ++nLimited_; limExcess_ = max(limExcess_, mag(raw[i] - o[i])); }
            if (raw[i] <= 0) ++nLimNonPos_;
            limRawMin_ = min(limRawMin_, raw[i]);
        }
    }
    return to;
}


Foam::tmp<Foam::scalarField> Foam::resimInternalFaceFvPatchScalarField::sourceValueS(scalar t) const
{
    // the bracket (last <= t, first >= t), exact / cubic / linear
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
        FatalErrorInFunction << "resimInternalFace (" << internalField().name() << "): time " << t
            << " outside the band frames [" << times_.front() << ", " << times_.back() << "]" << exit(FatalError);
    }
    tmp<scalarField> tsv(new scalarField(nS_));
    scalarField& sv = tsv.ref();
    if (i1 == i2)
    {
        sv = frame(i1);
        return tsv;
    }
    if (!allowTimeInterpolation_)
    {
        FatalErrorInFunction << "resimInternalFace (" << internalField().name() << "): time " << t
            << " is not a band frame and allowTimeInterpolation is off" << exit(FatalError);
    }
    const label i0 = max(i1 - 1, label(0)), i3 = min(i2 + 1, N - 1);
    const scalar t1 = times_[i1], t2 = times_[i2];
    const bool cubic = cubic_ && (i0 != i1) && (i2 != i3);
    const scalar alpha = (t - t1)/(t2 - t1 + SMALL);
    const scalarField& f1 = frame(i1);
    const scalarField& f2 = frame(i2);
    if (cubic)
    {
        const scalarField& f0 = frame(i0);
        const scalarField& f3 = frame(i3);
        const scalar t0 = times_[i0], t3 = times_[i3];
        forAll(sv, k) sv[k] = crBG(f0[k], f1[k], f2[k], f3[k], t0, t1, t2, t3, t);
    }
    else
    {
        forAll(sv, k) sv[k] = (1.0 - alpha)*f1[k] + alpha*f2[k];
    }
    return tsv;
}


// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

Foam::resimInternalFaceFvPatchScalarField::resimInternalFaceFvPatchScalarField
(
    const fvPatch& p,
    const DimensionedField<scalar, volMesh>& iF
)
:
    mixedFvPatchScalarField(p, iF),
    dataDir_("constant/boundaryData"),
    fieldTableName_(iF.name()),
    mapFile_("upwindCell"),
    distanceFile_("bandDistance"),
    allowTimeInterpolation_(false),
    cubic_(false),
    phiName_("phi"),
    init_(false)
{
    refValue() = Zero;
    refGrad() = Zero;
    valueFraction() = 1.0;
}


Foam::resimInternalFaceFvPatchScalarField::resimInternalFaceFvPatchScalarField
(
    const fvPatch& p,
    const DimensionedField<scalar, volMesh>& iF,
    const dictionary& dict
)
:
    mixedFvPatchScalarField(p, iF),
    dataDir_(dict.getOrDefault<fileName>("dataDir", "constant/boundaryData")),
    fieldTableName_(dict.getOrDefault<word>("fieldTableName", iF.name())),
    mapFile_(dict.getOrDefault<word>("mapFile", "upwindCell")),
    distanceFile_(dict.getOrDefault<word>("distanceFile", "bandDistance")),
    allowTimeInterpolation_(dict.getOrDefault("allowTimeInterpolation", false)),
    cubic_(dict.getOrDefault<word>("timeInterpolationScheme", "linear") == "cubic"),
    phiName_(dict.getOrDefault<word>("phi", "phi")),
    init_(false)
{
    recipeMethod_ = dict.getOrDefault<word>("spatialRecipe", "surface");
    limiter_ = dict.getOrDefault<word>("limiter", "auto");
    if (limiter_ != "auto" && limiter_ != "on" && limiter_ != "off")
    {
        FatalIOErrorInFunction(dict) << "limiter " << limiter_ << " (auto, on, off)" << exit(FatalIOError);
    }
    if (dict.found("value"))
    {
        fvPatchScalarField::operator=(scalarField("value", dict, p.size()));
    }
    else
    {
        fvPatchScalarField::operator=(patchInternalField());
    }
    refValue() = *this;
    refGrad() = Zero;
    valueFraction() = 1.0;
}


Foam::resimInternalFaceFvPatchScalarField::resimInternalFaceFvPatchScalarField
(
    const resimInternalFaceFvPatchScalarField& ptf,
    const fvPatch& p,
    const DimensionedField<scalar, volMesh>& iF,
    const fvPatchFieldMapper& mapper
)
:
    mixedFvPatchScalarField(ptf, p, iF, mapper),
    dataDir_(ptf.dataDir_),
    fieldTableName_(ptf.fieldTableName_),
    mapFile_(ptf.mapFile_),
    distanceFile_(ptf.distanceFile_),
    allowTimeInterpolation_(ptf.allowTimeInterpolation_),
    cubic_(ptf.cubic_),
    phiName_(ptf.phiName_),
    init_(false)
{
    recipeMethod_ = ptf.recipeMethod_;
    limiter_ = ptf.limiter_;
}


Foam::resimInternalFaceFvPatchScalarField::resimInternalFaceFvPatchScalarField
(
    const resimInternalFaceFvPatchScalarField& ptf
)
:
    mixedFvPatchScalarField(ptf),
    dataDir_(ptf.dataDir_),
    fieldTableName_(ptf.fieldTableName_),
    mapFile_(ptf.mapFile_),
    distanceFile_(ptf.distanceFile_),
    allowTimeInterpolation_(ptf.allowTimeInterpolation_),
    cubic_(ptf.cubic_),
    phiName_(ptf.phiName_),
    init_(false)
{
    recipeMethod_ = ptf.recipeMethod_;
    limiter_ = ptf.limiter_;
}


Foam::resimInternalFaceFvPatchScalarField::resimInternalFaceFvPatchScalarField
(
    const resimInternalFaceFvPatchScalarField& ptf,
    const DimensionedField<scalar, volMesh>& iF
)
:
    mixedFvPatchScalarField(ptf, iF),
    dataDir_(ptf.dataDir_),
    fieldTableName_(ptf.fieldTableName_),
    mapFile_(ptf.mapFile_),
    distanceFile_(ptf.distanceFile_),
    allowTimeInterpolation_(ptf.allowTimeInterpolation_),
    cubic_(ptf.cubic_),
    phiName_(ptf.phiName_),
    init_(false)
{
    recipeMethod_ = ptf.recipeMethod_;
    limiter_ = ptf.limiter_;
}


// * * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * //

void Foam::resimInternalFaceFvPatchScalarField::updateCoeffs()
{
    if (updated())
    {
        return;
    }
    init();

    // the band cell's value on every face; the internal-face weights: value =
    // w k_P + (1 - w) k_N with w = dN/(dP + dN), snGrad = (k_N - k_P)/(dP + dN)
    refValue() = sourceValue(db().time().value());
    refGrad() = Zero;
    const scalarField& dc = patch().deltaCoeffs();
    scalarField& vf = valueFraction();
    forAll(vf, i)
    {
        const scalar dP = 1.0/dc[i];
        vf[i] = dP/(dP + dN_[i]);
    }

    schemeDirty_ = true;

    mixedFvPatchScalarField::updateCoeffs();
}


Foam::tmp<Foam::scalarField>
Foam::resimInternalFaceFvPatchScalarField::valueInternalCoeffs(const tmp<scalarField>&) const
{
    const scalarField& phip = patch().lookupPatchField<surfaceScalarField>(phiName_);
    const scalarField& magSf = patch().magSf();
    tmp<scalarField> tc(new scalarField(size(), Zero));
    scalarField& c = tc.ref();
    // outflow when phi/|Sf| > SMALL
    ensureSchemeCoeffs();
    const bool exact = lam_.size() == size();
    forAll(c, i)
    {
        if (phip[i]/magSf[i] > SMALL) c[i] = (exact && lam_[i] != 0) ? 1.0 - lam_[i] : 1.0;
        else c[i] = 0.0;
    }
    return tc;
}


Foam::tmp<Foam::scalarField>
Foam::resimInternalFaceFvPatchScalarField::valueBoundaryCoeffs(const tmp<scalarField>&) const
{
    const scalarField& phip = patch().lookupPatchField<surfaceScalarField>(phiName_);
    const scalarField& magSf = patch().magSf();
    tmp<scalarField> tc(new scalarField(size(), Zero));
    scalarField& c = tc.ref();
    const scalarField& rv = refValue();
    ensureSchemeCoeffs();
    const bool exact = lam_.size() == size();
    forAll(c, i)
    {
        if (phip[i]/magSf[i] > SMALL) c[i] = exact ? ((lam_[i] != 0 ? lam_[i]*rv[i] : 0.0) + corr_[i]) : 0.0;
        else c[i] = rv[i];
    }
    return tc;
}


void Foam::resimInternalFaceFvPatchScalarField::readOutflowMode() const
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
        scheme_ = resimRimScheme::parse(fm, divName, false);
        const resimRimScheme::nbrGradType g = scheme_.nbrGradKind(false);
        nbrGrad_.nc = resimRimScheme::nbrGradComponents(g, false);
        if (nbrGrad_.active())
        {
            nbrGrad_.table = resimRimScheme::nbrGradTable(g, fieldTableName_);
            if (!nbrTable_)
            {
                FatalErrorInFunction << "resimInternalFace (" << internalField().name() << ") on " << patch().name() << ": "
                    << divName << " " << scheme_.text.c_str() << " needs the gradient of the neighbour cell (the extractor's table "
                    << nbrGrad_.table << "); the band frames of ghostCells do not hold it" << exit(FatalError);
            }
            nbrGrad_.require
            (
                resimCasePath(db().time())/dataDir_/patch().name(), names_.front(),
                "resimInternalFace (" + internalField().name() + ") on " + patch().name(), divName + " " + scheme_.text
            );
        }
    }
    if (!resimRimScheme::firstSay("s " + internalField().name() + " " + patch().name())) return;
    Info<< "resimInternalFace (" << internalField().name() << ") on " << patch().name() << ": outflow faces ";
    if (outflowMode_ == "exact")
    {
        Info<< "as the source's internal face, " << divName << " " << scheme_.text.c_str()
            << "(neighbour centres: " << (nbrC_.size() ? "the store's nbrPoints" : "Cf + dN n") << ")";
        if (nbrGrad_.active()) Info<< ", the neighbour's gradient from the store's " << nbrGrad_.table;
    }
    else Info<< "the own cell (PIMPLE rimOutflowCorrection " << outflowMode_ << ", comparison only)";
    Info<< endl;
}


void Foam::resimInternalFaceFvPatchScalarField::nbrGradAt(const scalar t, std::vector<double>& out) const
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
        FatalErrorInFunction << "resimInternalFace (" << internalField().name() << ") on " << patch().name()
            << ": the neighbour-gradient table " << nbrGrad_.table
            << " through a two-layer recipe is not implemented (spatialRecipe surfaceFaces)" << exit(FatalError);
    }
    out.resize(size_t(patch().size())*3);
    recipe_.apply(s.data(), out.data(), 3);
}


void Foam::resimInternalFaceFvPatchScalarField::rimSchemeCoeffs
(
    const scalarField& N, scalarField& lam, scalarField& corr, const scalar t
) const
{
    typedef resimRimScheme RS;
    const RS& s = scheme_;
    const label n = patch().size();
    lam.setSize(n); corr.setSize(n);
    lam = 0.0; corr = 0.0;
    if (s.kind == RS::UPWIND) return;

    const scalarField& dc = patch().deltaCoeffs();
    scalarField f(n);
    forAll(f, i) { const scalar dP = 1.0/dc[i]; f[i] = dP/(dP + dN_[i]); }
    if (s.kind == RS::LINEAR) { lam = f; return; }

    const volScalarField& kv = db().lookupObject<volScalarField>(internalField().name());
    const scalarField P(patchInternalField());
    const vectorField dF(patch().Cf() - patch().Cn());

    if (s.kind == RS::LINEARUPWIND || s.kind == RS::LUST)
    {
        const tmp<volVectorField> tg = fvc::grad(kv, s.gradName);
        const vectorField gp(tg().primitiveField(), patch().faceCells());
        const scalar a = (s.kind == RS::LUST) ? 0.25 : 1.0;
        forAll(corr, i)
        {
            if (s.kind == RS::LUST) { lam[i] = 0.75*f[i]; corr[i] = a*(dF[i] & gp[i]); }
            else corr[i] = dF[i] & gp[i];
        }
        return;
    }

    // limited schemes (NVD / TVD): d = C_N - C_P, the gradient of the window cell
    vectorField d(n);
    if (nbrC_.size() == n) d = nbrC_ - patch().Cn();
    else d = dF + dN_*patch().nf();
    // brief 6: the gradient of the neighbour cell from the store (the schemes that take both gradients)
    std::vector<double> gN;
    if (nbrGrad_.active()) nbrGradAt(t, gN);
    auto vecN = [&](const label i) { return vector(gN[3*size_t(i)], gN[3*size_t(i) + 1], gN[3*size_t(i) + 2]); };
    if (s.kind == RS::CUBIC)
    {
        // cubic = linear + cubic::correction (the Gauss linear gradients of the two cells)
        lam = f;
        const tmp<volVectorField> tgg = fv::gaussGrad<scalar>(patch().boundaryMesh().mesh()).grad(kv);
        const vectorField ggp(tgg().primitiveField(), patch().faceCells());
        const vectorField nf(patch().nf());
        forAll(corr, i)
        {
            const vector e(RS::cubicDir(nf[i], d[i]));
            corr[i] = RS::cubicCorr<scalar>(1.0 - f[i], P[i] - N[i], e & ggp[i], e & vecN(i), mag(d[i]));
        }
        return;
    }
    const tmp<volVectorField> tg = fvc::grad(kv);
    const vectorField gp(tg().primitiveField(), patch().faceCells());
    const bool nbrL = s.nbrLimiter();
    forAll(lam, i)
    {
        if (nbrL) lam[i] = s.limiterNbr(1.0 - f[i], P[i], N[i], d[i] & gp[i], d[i] & vecN(i))*f[i];
        else lam[i] = s.limiter(1.0 - f[i], P[i], N[i], N[i] - P[i], d[i] & gp[i])*f[i];
    }
}


void Foam::resimInternalFaceFvPatchScalarField::ensureSchemeCoeffs() const
{
    if (!schemeDirty_) return;
    schemeDirty_ = false;
    init();
    readOutflowMode();
    if (outflowMode_ != "exact" || scheme_.kind == resimRimScheme::UPWIND)
    {
        lam_.clear(); corr_.clear();
        return;
    }
    rimSchemeCoeffs(refValue(), lam_, corr_, db().time().value());
}


Foam::tmp<Foam::scalarField>
Foam::resimInternalFaceFvPatchScalarField::rimOutflowValue(const scalar t) const
{
    init();
    readOutflowMode();
    if (outflowMode_ != "exact")
    {
        FatalErrorInFunction << "rimOutflowValue: PIMPLE rimOutflowCorrection must be exact" << exit(FatalError);
    }
    const scalarField N(sourceValue(t));
    scalarField lam, corr;
    rimSchemeCoeffs(N, lam, corr, t);
    const scalarField P(patchInternalField());
    tmp<scalarField> tv(new scalarField(size()));
    scalarField& v = tv.ref();
    forAll(v, i) v[i] = (1.0 - lam[i])*P[i] + lam[i]*N[i] + corr[i];
    return tv;
}


void Foam::resimInternalFaceFvPatchScalarField::write(Ostream& os) const
{
    mixedFvPatchScalarField::write(os);
    os.writeEntry("dataDir", dataDir_);
    os.writeEntry("fieldTableName", fieldTableName_);
    os.writeEntry("mapFile", mapFile_);
    os.writeEntry("distanceFile", distanceFile_);
    os.writeEntry("allowTimeInterpolation", allowTimeInterpolation_);
    os.writeEntry("timeInterpolationScheme", word(cubic_ ? "cubic" : "linear"));
    os.writeEntry("phi", phiName_);
    os.writeEntryIfDifferent<word>("spatialRecipe", "surface", recipeMethod_);
    os.writeEntryIfDifferent<word>("limiter", "auto", limiter_);
    if (bounded_ && nLimSeen_ > 0)
    {
        Info<< "resimInternalFace (" << internalField().name() << ") on " << patch().name() << ": limiter acted on "
            << nLimited_ << " of " << nLimSeen_ << " face values since the start (largest correction " << limExcess_
            << "); without it the smallest value would have been " << limRawMin_ << ", " << nLimNonPos_
            << " values not positive" << endl;
    }
}
