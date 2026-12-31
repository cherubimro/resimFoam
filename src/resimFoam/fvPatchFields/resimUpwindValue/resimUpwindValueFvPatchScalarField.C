/*---------------------------------------------------------------------------*\
  resimFoam -- resimUpwindValue (stage 38): see the header.
\*---------------------------------------------------------------------------*/

#include "resimUpwindValueFvPatchScalarField.H"
#include "addToRunTimeSelectionTable.H"
#include "fvPatchFieldMapper.H"
#include "volFields.H"
#include "surfaceFields.H"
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
        resimUpwindValueFvPatchScalarField
    );
}


// * * * * * * * * * * * * * Private Member Functions  * * * * * * * * * * * //

namespace
{

// a store list file (scalarField / labelList, ascii or binary): the count,
// then the values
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

} // anonymous namespace


void Foam::resimUpwindValueFvPatchScalarField::init() const
{
    if (init_) return;
    const fileName base = db().time().path()/dataDir_;
    fileNameList dirs = readDir(base/"ghostCells", fileName::DIRECTORY);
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
            << "resimUpwindValue on " << patch().name() << ": fewer than 2 band frames in "
            << base/"ghostCells" << exit(FatalError);
    }
    std::vector<Foam::label> m;
    if (!readStoreList<Foam::label>(base/patch().name()/mapFile_, m) || label(m.size()) != patch().size())
    {
        FatalErrorInFunction
            << "resimUpwindValue on " << patch().name() << ": the band-cell map "
            << base/patch().name()/mapFile_ << " is missing or has " << m.size()
            << " entries for " << patch().size() << " faces (no tool of this repository writes this map; it is made by hand)" << exit(FatalError);
    }
    map_ = m;
    init_ = true;
}


const Foam::scalarField& Foam::resimUpwindValueFvPatchScalarField::frame(label i) const
{
    auto it = cache_.find(i);
    if (it != cache_.end()) return it->second;
    if (cache_.size() >= 8) cache_.erase(cache_.begin());
    const fileName f = db().time().path()/dataDir_/"ghostCells"/names_[i]/fieldTableName_;
    std::vector<double> v;
    if (!readStoreList<double>(f, v))
    {
        FatalErrorInFunction << "resimUpwindValue: cannot read " << f << exit(FatalError);
    }
    scalarField& g = cache_[i];
    g.setSize(patch().size());
    forAll(g, k)
    {
        const label c = map_[k];
        if (c < 0 || c >= label(v.size()))
        {
            FatalErrorInFunction << "resimUpwindValue: band cell " << c << " of face " << k
                << " outside " << f << " (" << v.size() << " cells)" << exit(FatalError);
        }
        g[k] = v[c];
    }
    return g;
}


Foam::scalar Foam::resimUpwindValueFvPatchScalarField::crBG
(
    scalar p0, scalar p1, scalar p2, scalar p3,
    scalar t0, scalar t1, scalar t2, scalar t3, scalar t
)
{
    // as resimValue: Catmull-Rom (Barry-Goldman)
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


Foam::tmp<Foam::scalarField> Foam::resimUpwindValueFvPatchScalarField::sourceValue(scalar t) const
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
        FatalErrorInFunction << "resimUpwindValue (" << internalField().name() << "): time " << t
            << " outside the band frames [" << times_.front() << ", " << times_.back() << "]" << exit(FatalError);
    }
    tmp<scalarField> tsv(new scalarField(patch().size()));
    scalarField& sv = tsv.ref();
    if (i1 == i2)
    {
        sv = frame(i1);
        return tsv;
    }
    if (!allowTimeInterpolation_)
    {
        FatalErrorInFunction << "resimUpwindValue (" << internalField().name() << "): time " << t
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

Foam::resimUpwindValueFvPatchScalarField::resimUpwindValueFvPatchScalarField
(
    const fvPatch& p,
    const DimensionedField<scalar, volMesh>& iF
)
:
    mixedFvPatchScalarField(p, iF),
    dataDir_("constant/boundaryData"),
    fieldTableName_(iF.name()),
    mapFile_("upwindCell"),
    allowTimeInterpolation_(false),
    cubic_(false),
    phiName_("phi"),
    init_(false)
{
    refValue() = Zero;
    refGrad() = Zero;
    valueFraction() = 1.0;
}


Foam::resimUpwindValueFvPatchScalarField::resimUpwindValueFvPatchScalarField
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
    allowTimeInterpolation_(dict.getOrDefault("allowTimeInterpolation", false)),
    cubic_(dict.getOrDefault<word>("timeInterpolationScheme", "linear") == "cubic"),
    phiName_(dict.getOrDefault<word>("phi", "phi")),
    init_(false)
{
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


Foam::resimUpwindValueFvPatchScalarField::resimUpwindValueFvPatchScalarField
(
    const resimUpwindValueFvPatchScalarField& ptf,
    const fvPatch& p,
    const DimensionedField<scalar, volMesh>& iF,
    const fvPatchFieldMapper& mapper
)
:
    mixedFvPatchScalarField(ptf, p, iF, mapper),
    dataDir_(ptf.dataDir_),
    fieldTableName_(ptf.fieldTableName_),
    mapFile_(ptf.mapFile_),
    allowTimeInterpolation_(ptf.allowTimeInterpolation_),
    cubic_(ptf.cubic_),
    phiName_(ptf.phiName_),
    init_(false)
{}


Foam::resimUpwindValueFvPatchScalarField::resimUpwindValueFvPatchScalarField
(
    const resimUpwindValueFvPatchScalarField& ptf
)
:
    mixedFvPatchScalarField(ptf),
    dataDir_(ptf.dataDir_),
    fieldTableName_(ptf.fieldTableName_),
    mapFile_(ptf.mapFile_),
    allowTimeInterpolation_(ptf.allowTimeInterpolation_),
    cubic_(ptf.cubic_),
    phiName_(ptf.phiName_),
    init_(false)
{}


Foam::resimUpwindValueFvPatchScalarField::resimUpwindValueFvPatchScalarField
(
    const resimUpwindValueFvPatchScalarField& ptf,
    const DimensionedField<scalar, volMesh>& iF
)
:
    mixedFvPatchScalarField(ptf, iF),
    dataDir_(ptf.dataDir_),
    fieldTableName_(ptf.fieldTableName_),
    mapFile_(ptf.mapFile_),
    allowTimeInterpolation_(ptf.allowTimeInterpolation_),
    cubic_(ptf.cubic_),
    phiName_(ptf.phiName_),
    init_(false)
{}


// * * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * //

void Foam::resimUpwindValueFvPatchScalarField::updateCoeffs()
{
    if (updated())
    {
        return;
    }
    init();

    const scalarField sv(sourceValue(db().time().value()));
    const scalarField& phip = patch().lookupPatchField<surfaceScalarField>(phiName_);
    const scalarField& magSf = patch().magSf();

    scalarField& rv = refValue();
    scalarField& vf = valueFraction();
    refGrad() = Zero;
    forAll(rv, i)
    {
        // inflow when max(phi/|Sf|, 0) <= SMALL
        const scalar wSpd = Foam::max(phip[i]/magSf[i], scalar(0));
        if (wSpd <= SMALL)
        {
            rv[i] = sv[i];
            vf[i] = 1.0;
        }
        else
        {
            vf[i] = 0.0;
        }
    }

    mixedFvPatchScalarField::updateCoeffs();
}


void Foam::resimUpwindValueFvPatchScalarField::write(Ostream& os) const
{
    mixedFvPatchScalarField::write(os);
    os.writeEntry("dataDir", dataDir_);
    os.writeEntry("fieldTableName", fieldTableName_);
    os.writeEntry("mapFile", mapFile_);
    os.writeEntry("allowTimeInterpolation", allowTimeInterpolation_);
    os.writeEntry("timeInterpolationScheme", word(cubic_ ? "cubic" : "linear"));
    os.writeEntry("phi", phiName_);
}
