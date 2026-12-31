/*---------------------------------------------------------------------------*\
  =========                 |
  \\      /  F ield         | resimFoam: 4D simulation-window reconstruction
   \\    /   O peration     | built on OpenFOAM
    \\  /    A nd           |
     \\/     M anipulation  |
-------------------------------------------------------------------------------
License
    This file is part of resimFoam, which builds on OpenFOAM (GPL v3+).

Description
    resimFoam v1.2: the safeguards of the PHYSICAL boundary patches
    a window keeps (the parts of the source's own boundary that lie on the
    window's edge).

    Where the window's edge is a boundary of the source, nothing is stored:
    the patch and its condition are taken over.  That is right only when the
    condition needs nothing from the part of the source that the window does
    not contain.  resimFoam v1.1 copied every condition as text and replaced
    every non-uniform value list by zeros, in silence.  Here every kept patch
    of every field is classified by the type of its condition:

      local      the condition needs only the cell beside the face and its
                 own parameters (fixedValue, zeroGradient, noSlip, slip,
                 symmetry, inletOutlet, totalPressure, wall functions ...):
                 kept;
      coupled    cyclic and AMI patches: kept only when the window holds
                 BOTH halves -- a conforming cyclic: the two halves have the
                 same number of faces in the window and no face lost its
                 pair; an AMI / ACMI pair: both patches whole;
      patch-wide the condition uses an integral or a mean over the whole
                 patch (flowRateInletVelocity, fixedMean, fanPressure ...):
                 kept only when the window holds the whole patch;
      non-local  the condition takes values from elsewhere in the source or
                 from files of the source case (mapped*, timeVaryingMapped*,
                 synthetic inflow generators with a state over the patch):
                 refused;
      memory     the condition keeps old boundary values (advective,
                 waveTransmissive, turbulentInlet): kept only when its state
                 was taken from the source at the window's start time (the
                 start-time field file of the source, its value lists mapped
                 face by face);
      unknown    any other type, coded conditions included: refused, unless
                 the user lists the type (resimInit -allowPatchTypes).

    Non-uniform value lists of the kept patches are copied as real values,
    face by face (the map window patch face -> source patch face of the
    subset).  Where that is not possible (no map: the window mesh was not
    built from the source in this run; a refined or coarsened window) a list
    that is only a start value of a condition that computes its own value is
    replaced by zeros and reported, and any other list is a refusal: no
    silent exception.

    A refusal names the patch, the field and the type, and the two ways out:
    a larger window, or the part of the boundary treated as a CUT boundary
    (resimExtract cutPatches + resimInit -cutPatches: the source's values on
    the patch are stored per frame and replayed like the window faces).

    resimInit -legacy: the v1.1 behaviour (copy as text, zeros); what would
    be refused is printed as a warning.

\*---------------------------------------------------------------------------*/

#ifndef resimPatchGuard_H
#define resimPatchGuard_H

#include "fileName.H"
#include "word.H"
#include "wordList.H"
#include "labelList.H"
#include "HashTable.H"
#include "HashSet.H"
#include "IFstream.H"
#include "dictionary.H"
#include "PtrList.H"
#include "entry.H"
#include "polyBoundaryMesh.H"
#include "OSspecific.H"
#include "messageStream.H"
#include "error.H"
#include "resimWindowRecipe.H"
#include "Field.H"
#include "vectorField.H"
#include "scalar.H"

#include <string>
#include <vector>
#include <map>
#include <sstream>
#include <iomanip>
#include <cctype>
#include <cstring>
#include <cstdlib>
#include <initializer_list>

namespace Foam
{
namespace resimPatchGuard
{

enum kind { LOCAL = 0, COUPLED, PATCHWIDE, NONLOCAL, MEMORY, UNKNOWN };

inline const char* kindName(const kind k)
{
    switch (k)
    {
        case LOCAL: return "local";
        case COUPLED: return "coupled";
        case PATCHWIDE: return "patch-wide";
        case NONLOCAL: return "non-local";
        case MEMORY: return "memory";
        default: return "unknown";
    }
}

//- A non-uniform value list taken out of a source field file
struct nuList
{
    std::string tname;
    int nc = 1;
    long long n = 0;
    std::vector<double> v;
    bool ok = false;
};

inline bool hasAny(const std::string& s, std::initializer_list<const char*> parts)
{
    for (const char* p : parts) if (s.find(p) != std::string::npos) return true;
    return false;
}

inline bool isAny(const std::string& s, std::initializer_list<const char*> names)
{
    for (const char* p : names) if (s == p) return true;
    return false;
}

//- the value of the entry 'type' of a patch entry (text); empty when absent
inline std::string entryType(const std::string& e)
{
    size_t pos = 0;
    while ((pos = e.find("type", pos)) != std::string::npos)
    {
        const bool startOk = (pos == 0) || std::isspace(static_cast<unsigned char>(e[pos - 1])) || e[pos - 1] == ';' || e[pos - 1] == '{';
        size_t q = pos + 4;
        if (!startOk || q >= e.size() || !std::isspace(static_cast<unsigned char>(e[q]))) { pos = q; continue; }
        while (q < e.size() && std::isspace(static_cast<unsigned char>(e[q]))) ++q;
        size_t r = q;
        while (r < e.size() && e[r] != ';' && !std::isspace(static_cast<unsigned char>(e[r]))) ++r;
        return e.substr(q, r - q);
    }
    return std::string();
}

//- The class of a condition type (polyType: the type of the mesh patch)
inline kind classify(const std::string& t, const std::string& polyType, const wordHashSet& userLocal)
{
    if (hasAny(polyType, {"cyclic", "Cyclic", "AMI", "processor"}) || hasAny(t, {"cyclic", "Cyclic", "AMI"}) || isAny(t, {"fan", "processor", "processorCyclic"}))
    {
        return COUPLED;
    }
    if (!t.empty() && userLocal.found(word(t, false))) return LOCAL;
    if (t.empty()) return UNKNOWN;
    if (hasAny(t, {"coded", "Coded"})) return UNKNOWN;
    if
    (
        hasAny(t, {"mapped", "Mapped", "externalCoupled", "DFSEM", "DigitalFilter", "timeVaryingMapped"})
     || isAny(t, {"turbulentMixingLengthDissipationRateInletMapped"})
    )
    {
        return NONLOCAL;
    }
    if
    (
        hasAny(t, {"advective", "Advective", "waveTransmissive", "WaveTransmissive"})
     || isAny(t, {"turbulentInlet", "waveSurfacePressure"})
    )
    {
        return MEMORY;
    }
    if
    (
        hasAny(t, {"flowRate", "FlowRate", "fixedMean", "FixedMean", "fanPressure", "FanPressure"})
     || isAny(t, {"plenumPressure", "outletPhaseMeanVelocity"})
    )
    {
        return PATCHWIDE;
    }
    if
    (
        hasAny(t, {"WallFunction", "wallFunction"})
     || isAny
        (
            t,
            {
                "fixedValue", "zeroGradient", "fixedGradient", "mixed", "noSlip", "slip", "partialSlip",
                "symmetry", "symmetryPlane", "empty", "wedge", "calculated", "extrapolatedCalculated",
                "inletOutlet", "outletInlet", "totalPressure", "totalTemperature", "fixedFluxPressure",
                "fixedFluxExtrapolatedPressure", "pressureInletOutletVelocity", "pressureInletVelocity",
                "pressureInletUniformVelocity", "pressureDirectedInletVelocity", "pressureNormalInletOutletVelocity",
                "movingWallVelocity", "movingWallVelocityFast", "rotatingWallVelocity", "translatingWallVelocity",
                "corotWallVelocity", "uniformFixedValue", "uniformFixedGradient", "uniformInletOutlet",
                "fixedProfile", "freestream", "freestreamPressure", "freestreamVelocity", "prghPressure",
                "prghTotalPressure", "fixedNormalSlip", "surfaceNormalFixedValue", "cylindricalInletVelocity",
                "fixedInternalValue", "basicSymmetry", "directionMixed", "noSlipWall", "supersonicFreestream",
                "turbulentIntensityKineticEnergyInlet", "turbulentMixingLengthDissipationRateInlet",
                "turbulentMixingLengthFrequencyInlet", "fixedNormalInletOutletVelocity", "fluxCorrectedVelocity",
                "resimValue", "resimPressure", "resim", "resimInletOutlet", "resimUpwindValue", "resimInternalFace"
            }
        )
    )
    {
        return LOCAL;
    }
    return UNKNOWN;
}

//- The entry 'value' of this type is only a start value: the condition computes the patch value itself
inline bool valueRecomputed(const std::string& t)
{
    return
        hasAny(t, {"WallFunction", "wallFunction", "cyclic", "Cyclic", "AMI"})
     || isAny
        (
            t,
            {
                "zeroGradient", "fixedGradient", "noSlip", "slip", "partialSlip", "symmetry", "symmetryPlane",
                "empty", "wedge", "calculated", "extrapolatedCalculated", "inletOutlet", "outletInlet",
                "totalPressure", "fixedFluxPressure", "fixedFluxExtrapolatedPressure", "pressureInletOutletVelocity",
                "pressureInletVelocity", "movingWallVelocity", "movingWallVelocityFast", "rotatingWallVelocity",
                "translatingWallVelocity", "corotWallVelocity", "uniformFixedValue", "uniformInletOutlet",
                "fixedProfile", "freestream", "freestreamPressure", "freestreamVelocity", "prghPressure",
                "fixedNormalSlip", "noSlipWall", "basicSymmetry"
            }
        );
}

inline int componentsOf(const std::string& tname)
{
    if (tname == "vector") return 3;
    if (tname == "symmTensor") return 6;
    if (tname == "tensor") return 9;
    return 1;
}

inline std::string zeroStub(const std::string& tname)
{
    if (tname == "vector") return "uniform (0 0 0);";
    if (tname == "symmTensor") return "uniform (0 0 0 0 0 0);";
    if (tname == "tensor") return "uniform (0 0 0 0 0 0 0 0 0);";
    return "uniform 0;";
}

inline std::string placeholder(const size_t k)
{
    std::ostringstream os;
    os << "@RESIMNU" << k << "@;";
    return os.str();
}

//- Take every 'nonuniform List<T> N ( ... );' out of the text of a field file (binary: the file's format) and leave
//  a placeholder; the lists are kept.  A list that cannot be parsed is left to the caller's older treatment.
inline void extractNonuniform(std::string& s, const bool binary, std::vector<nuList>& lists)
{
    size_t sp = 0;
    while (true)
    {
        const size_t nu = s.find("nonuniform", sp);
        if (nu == std::string::npos) break;
        const size_t lt = s.find('<', nu);
        if (lt == std::string::npos || lt - nu > 24) { sp = nu + 10; continue; }
        const size_t gt = s.find('>', lt);
        if (gt == std::string::npos) break;
        nuList L;
        L.tname = s.substr(lt + 1, gt - lt - 1);
        L.nc = componentsOf(L.tname);
        size_t ns = gt + 1;
        while (ns < s.size() && std::isspace(static_cast<unsigned char>(s[ns]))) ++ns;
        size_t ne = ns;
        while (ne < s.size() && std::isdigit(static_cast<unsigned char>(s[ne]))) ++ne;
        if (ne == ns) { sp = nu + 10; continue; }
        L.n = std::atoll(s.substr(ns, ne - ns).c_str());
        size_t op = ne;
        while (op < s.size() && std::isspace(static_cast<unsigned char>(s[op]))) ++op;
        if (op >= s.size() || (s[op] != '(' && s[op] != '{')) { sp = nu + 10; continue; }
        const size_t nDoubles = size_t(L.n)*size_t(L.nc);
        size_t close = std::string::npos;
        if (s[op] == '{')
        {
            // N{value}: a uniform list written in the list form
            close = s.find('}', op);
            if (close == std::string::npos) { sp = nu + 10; continue; }
            std::string body(s.substr(op + 1, close - op - 1));
            for (char& c : body) if (c == '(' || c == ')') c = ' ';
            std::istringstream is(body);
            std::vector<double> one(size_t(L.nc), 0.0);
            bool good = true;
            for (int k = 0; k < L.nc; ++k) if (!(is >> one[size_t(k)])) good = false;
            if (good)
            {
                L.v.resize(nDoubles);
                for (size_t i = 0; i < nDoubles; ++i) L.v[i] = one[i % size_t(L.nc)];
                L.ok = true;
            }
        }
        else if (binary && L.n > 0)
        {
            close = op + 1 + nDoubles*sizeof(double);
            if (close >= s.size() || s[close] != ')') { sp = nu + 10; continue; }
            L.v.resize(nDoubles);
            std::memcpy(L.v.data(), s.data() + op + 1, nDoubles*sizeof(double));
            L.ok = true;
        }
        else
        {
            // ascii: the matching ')'
            int depth = 0;
            size_t q = op;
            for (; q < s.size(); ++q)
            {
                if (s[q] == '(') ++depth;
                else if (s[q] == ')') { --depth; if (depth == 0) break; }
            }
            if (q >= s.size()) { sp = nu + 10; continue; }
            close = q;
            std::string body(s.substr(op + 1, close - op - 1));
            for (char& c : body) if (c == '(' || c == ')') c = ' ';
            std::istringstream is(body);
            L.v.resize(nDoubles);
            L.ok = true;
            for (size_t i = 0; i < nDoubles; ++i) if (!(is >> L.v[i])) { L.ok = false; break; }
        }
        const size_t semi = s.find(';', close);
        if (semi == std::string::npos || semi - close > 16) { sp = nu + 10; continue; }
        const std::string ph(placeholder(lists.size()));
        lists.push_back(L);
        s.replace(nu, semi - nu + 1, ph);
        sp = nu + ph.size();
    }
}

//- 'nonuniform List<T> n ( ... );' in the format of the file it goes into
inline std::string listText(const std::string& tname, const int nc, const std::vector<double>& v, const bool binary)
{
    const size_t n = v.size()/size_t(nc);
    std::ostringstream os;
    os << "nonuniform List<" << tname << "> " << n;
    if (binary && sizeof(scalar) == sizeof(double))
    {
        os << '(';
        os.write(reinterpret_cast<const char*>(v.data()), std::streamsize(v.size()*sizeof(double)));
        os << ')';
    }
    else
    {
        os << "\n(\n" << std::setprecision(17);
        for (size_t i = 0; i < n; ++i)
        {
            if (nc == 1) os << v[i] << '\n';
            else
            {
                os << '(';
                for (int k = 0; k < nc; ++k) os << (k ? " " : "") << v[size_t(nc)*i + size_t(k)];
                os << ")\n";
            }
        }
        os << ")";
    }
    os << ";";
    return os.str();
}


class guard
{
    // one row of the source's constant/polyMesh/boundary
    struct srcPatch { label nFaces = -1; std::string type, neighbour; };

    bool legacy_ = false;
    wordHashSet userLocal_;
    wordHashSet cutPatches_;
    std::map<std::string, srcPatch> src_;
    std::map<std::string, label> winSize_;
    std::map<std::string, std::string> winType_;
    std::map<std::string, labelList> faceMap_;     // window patch face -> face of the source patch
    // for a window made finer or coarser afterwards: the kept entries (placeholders unresolved) with their value
    // lists already on the window's faces, the face centres of the window's patches, the rows per patch
    struct keptEntry { std::string text; std::vector<nuList> lists; };
    std::map<std::string, keptEntry> kept_;
    std::map<std::string, vectorField> winCf_;
    std::map<std::string, resimWindowRecipe> rows_;
    bool orphanFaces_ = false;                      // the window patch oldInternalFaces holds faces without data
    std::vector<std::string> refusals_, warnings_, notes_;
    std::map<std::string, bool> coupledSeen_;
    label nMapped_ = 0, nZeroed_ = 0, nKept_ = 0;

    void refuse(const std::string& m) { (legacy_ ? warnings_ : refusals_).push_back(m); }

    static std::string where(const word& patch, const word& field, const std::string& type)
    {
        return "patch " + std::string(patch) + ", field " + std::string(field) + ", type " + (type.empty() ? std::string("(none found)") : type);
    }

public:

    void setLegacy(const bool on) { legacy_ = on; }
    void setUserLocal(const wordList& l) { userLocal_.insert(l); }
    void setCutPatches(const wordList& l) { cutPatches_.insert(l); }
    bool cut(const word& patch) const { return cutPatches_.found(patch); }
    void addCut(const word& patch) { cutPatches_.insert(patch); }
    void setOrphanFaces(const bool on) { orphanFaces_ = on; }

    //- The source's patches (constant/polyMesh/boundary, read as text)
    void readSource(const fileName& sourceCase)
    {
        const fileName bf(sourceCase/"constant"/"polyMesh"/"boundary");
        if (!isFile(bf)) return;
        IFstream is(bf);
        if (!is.good()) return;
        token t(is);
        if (t.isWord() && t.wordToken() == "FoamFile") { const dictionary hdr(is); }
        else is.putBack(t);
        const PtrList<entry> pe(is);
        forAll(pe, k)
        {
            if (!pe[k].isDict()) continue;
            const dictionary& d = pe[k].dict();
            srcPatch p;
            p.nFaces = d.getOrDefault<label>("nFaces", -1);
            p.type = d.getOrDefault<word>("type", word("patch"));
            p.neighbour = d.getOrDefault<word>("neighbourPatch", word::null);
            src_[pe[k].keyword()] = p;
        }
    }

    //- The window's patches
    void setWindow(const polyBoundaryMesh& bm)
    {
        forAll(bm, i)
        {
            winSize_[bm[i].name()] = bm[i].size();
            winType_[bm[i].name()] = bm[i].type();
            winCf_[bm[i].name()] = vectorField(bm[i].faceCentres());
        }
    }

    //- The face map of a kept patch (from the subset of the source)
    void setFaceMap(const word& patch, const labelList& map) { faceMap_[patch] = map; }

    bool haveFaceMaps() const { return !faceMap_.empty(); }

    //- A patch kept from the source, one field: classify, resolve the value lists of its entry text (placeholders
    //  of extractNonuniform), record what is refused.  refinedPass: the window mesh is no longer the subset.
    void keep
    (
        std::string& entry, const word& patch, const word& field, const std::vector<nuList>& lists,
        const bool fileBinary, const bool srcFromStart, const bool mapLists, const bool checkClass
    )
    {
        const bool refinedPass = !mapLists;
        if (checkClass) ++nKept_;
        const std::string type(entryType(entry));
        const std::string pt(winType_.count(patch) ? winType_[patch] : std::string());
        const kind k = classify(type, pt, userLocal_);
        const label nWin = winSize_.count(patch) ? winSize_[patch] : label(-1);
        const auto sp = src_.find(patch);
        const label nSrc = (sp != src_.end()) ? sp->second.nFaces : label(-1);

        // ---- the value lists
        int unmapped = 0, mapped = 0;
        keptEntry ke;
        if (!legacy_ && mapLists) ke.text = entry;
        if (!legacy_)
        {
            size_t pos = 0;
            while ((pos = entry.find("@RESIMNU", pos)) != std::string::npos)
            {
                const size_t e = entry.find("@;", pos + 8);
                if (e == std::string::npos) break;
                const size_t idx = size_t(std::atol(entry.substr(pos + 8, e - pos - 8).c_str()));
                std::string text;
                bool done = false;
                if (idx < lists.size())
                {
                    const nuList& L = lists[idx];
                    const auto fm = faceMap_.find(patch);
                    if (!refinedPass && L.ok && fm != faceMap_.end() && fm->second.size() == nWin && (nSrc < 0 || L.n == nSrc))
                    {
                        const labelList& m = fm->second;
                        std::vector<double> v(size_t(nWin)*size_t(L.nc));
                        bool inRange = true;
                        forAll(m, i)
                        {
                            if (m[i] < 0 || m[i] >= L.n) { inRange = false; break; }
                            for (int c = 0; c < L.nc; ++c) v[size_t(L.nc)*size_t(i) + size_t(c)] = L.v[size_t(L.nc)*size_t(m[i]) + size_t(c)];
                        }
                        if (inRange)
                        {
                            text = listText(L.tname, L.nc, v, fileBinary);
                            done = true;
                            ++mapped;
                            // (the list on the window's faces, under the index of its placeholder)
                            if (ke.lists.size() <= idx) ke.lists.resize(idx + 1);
                            ke.lists[idx] = L;
                            ke.lists[idx].n = nWin;
                            ke.lists[idx].v = v;
                        }
                    }
                    if (!done) text = zeroStub(L.tname);
                }
                else
                {
                    text = "uniform 0;";
                }
                if (!done) ++unmapped;
                entry.replace(pos, e - pos + 2, text);
                pos += text.size();
            }
        }
        nMapped_ += mapped;
        if (!legacy_ && mapLists && unmapped == 0) kept_[std::string(field) + "/" + std::string(patch)] = ke;
        const std::string w(where(patch, field, type));

        if (unmapped > 0)
        {
            if (valueRecomputed(type))
            {
                nZeroed_ += unmapped;
                notes_.push_back(w + ": " + std::to_string(unmapped) + " non-uniform list(s) of the source replaced by zeros"
                    " (only a start value: the condition computes its own value)");
            }
            else
            {
                refuse(w + ": the source's non-uniform values cannot be transferred to the window patch ("
                  + (refinedPass ? std::string("a refined or coarsened window")
                                 : std::string("no face map: the window mesh was not built from the source in this run"))
                  + "), and this condition uses them");
            }
        }

        // ---- the class (once per patch and field: not again on the refined mesh)
        if (!checkClass) return;
        switch (k)
        {
            case LOCAL:
                break;
            case COUPLED:
            {
                if (pt.find("processor") != std::string::npos) break;
                if (coupledSeen_.count(patch)) { if (!coupledSeen_[patch]) refuse(w + ": coupled patch not complete in the window (see above)"); break; }
                bool ok = true;
                std::string why;
                const std::string nb((sp != src_.end()) ? sp->second.neighbour : std::string());
                const label nWinNb = (!nb.empty() && winSize_.count(nb)) ? winSize_[nb] : label(-1);
                const bool ami = hasAny(pt, {"AMI"}) || hasAny(type, {"AMI"});
                if (nb.empty()) { ok = false; why = "the source's boundary file names no neighbourPatch for it"; }
                else if (nWinNb <= 0) { ok = false; why = "its other half, " + nb + ", is not in the window"; }
                else if (ami)
                {
                    const auto spn = src_.find(nb);
                    if (nSrc != nWin || spn == src_.end() || spn->second.nFaces != nWinNb)
                    {
                        ok = false;
                        why = "a non-conforming pair must be whole in the window: " + std::string(patch) + " " + std::to_string(nWin)
                          + " of " + std::to_string(nSrc) + " faces, " + nb + " " + std::to_string(nWinNb) + " of "
                          + std::to_string(spn == src_.end() ? label(-1) : spn->second.nFaces);
                    }
                }
                else if (nWinNb != nWin)
                {
                    ok = false;
                    why = "the two halves have different numbers of faces in the window (" + std::to_string(nWin) + " and "
                      + std::to_string(nWinNb) + "): faces without their pair";
                }
                else if (orphanFaces_)
                {
                    ok = false;
                    why = "the window patch oldInternalFaces holds more faces than the store has data for: faces of a coupled"
                          " patch that lost their pair were moved there";
                }
                coupledSeen_[patch] = ok;
                if (!ok) refuse(w + ": coupled patch, kept only with BOTH halves in the window -- " + why);
                break;
            }
            case PATCHWIDE:
                if (nSrc < 0 || nSrc != nWin)
                {
                    refuse(w + ": the condition uses the whole patch (an integral or a mean) and the window holds "
                      + std::to_string(nWin) + " of its " + (nSrc < 0 ? std::string("?") : std::to_string(nSrc)) + " faces");
                }
                break;
            case NONLOCAL:
                refuse(w + ": the condition takes its values from elsewhere in the source domain or from files of the source case");
                break;
            case MEMORY:
                if (!srcFromStart)
                {
                    refuse(w + ": the condition keeps old boundary values and the source has no field file at the window's"
                               " start time to take its state from");
                }
                else if (unmapped == 0)
                {
                    notes_.push_back(w + ": a condition with memory; its state was taken from the source at the start time"
                      + (mapped ? " (" + std::to_string(mapped) + " value list(s) mapped face by face)" : std::string(" (uniform values)")));
                }
                break;
            default:
                refuse(w + ": a condition type resimInit does not know to be local (-allowPatchTypes \"(" + (type.empty() ? std::string("<type>") : type)
                  + ")\" if it needs only the cell beside the face)");
        }
    }

    //- A kept patch whose entry was not found by name in the source field file
    void missing(const word& patch, const word& field)
    {
        const std::string pt(winType_.count(patch) ? winType_[patch] : std::string());
        if (hasAny(pt, {"empty", "wedge", "symmetry", "processor"})) return;
        refuse("patch " + std::string(patch) + ", field " + std::string(field) + ": no entry of that name in the source's field file"
               " (a regular expression or a group there?): the condition cannot be taken over; resimFoam v1.1 wrote noSlip /"
               " zeroGradient instead");
    }

    void note(const std::string& m) { notes_.push_back(m); }

    //- The rows that carry a per-face list of the window patch (as it was when the conditions were written) onto
    //  the faces of the same patch of the refined or coarsened window: the surface recipe of the window (a local
    //  linear fit on a finer patch, the mean of the child faces on a coarser one).  Null when the patch is unknown.
    const resimWindowRecipe* rowsOf(const word& patch, const vectorField& tgtCf, const vectorField& tgtSf)
    {
        const std::string key(patch);
        const auto cf = winCf_.find(key);
        if (cf == winCf_.end() || cf->second.empty() || tgtCf.empty()) return nullptr;
        auto it = rows_.find(key);
        if (it == rows_.end())
        {
            resimWindowRecipe R;
            R.buildSurface(cf->second, tgtCf, tgtSf);
            it = rows_.insert(std::make_pair(key, R)).first;
        }
        return &it->second;
    }

    //- A list (nc components per face) of the window patch onto the refined / coarsened patch; false: not possible
    bool resample
    (
        const word& patch, const std::vector<double>& src, const int nc,
        const vectorField& tgtCf, const vectorField& tgtSf, std::vector<double>& out
    )
    {
        const resimWindowRecipe* R = rowsOf(patch, tgtCf, tgtSf);
        if (!R || size_t(R->nSrc)*size_t(nc) != src.size()) return false;
        out.resize(size_t(tgtCf.size())*size_t(nc));
        if (!R->active())
        {
            if (out.size() != src.size()) return false;
            out = src;
            return true;
        }
        // (a scalar keeps the bounds of the source values of its row: a transported positive quantity stays positive)
        resimWindowRecipe::applyRows(R->rowStart, R->idx, R->w, R->nTgt, src.data(), out.data(), nc, nc == 1);
        return true;
    }

    //- The entry of a kept patch for the refined / coarsened window: the entry written on the unrefined window,
    //  its value lists carried to the new faces.  false: nothing remembered for this patch and field.
    bool resampleEntry
    (
        const word& field, const word& patch, const vectorField& tgtCf, const vectorField& tgtSf,
        const bool fileBinary, std::string& out
    )
    {
        const auto it = kept_.find(std::string(field) + "/" + std::string(patch));
        if (it == kept_.end()) return false;
        std::string e(it->second.text);
        size_t pos = 0;
        label n = 0;
        while ((pos = e.find("@RESIMNU", pos)) != std::string::npos)
        {
            const size_t q = e.find("@;", pos + 8);
            if (q == std::string::npos) return false;
            const size_t idx = size_t(std::atol(e.substr(pos + 8, q - pos - 8).c_str()));
            if (idx >= it->second.lists.size() || !it->second.lists[idx].ok) return false;
            const nuList& L = it->second.lists[idx];
            std::vector<double> v;
            if (!resample(patch, L.v, L.nc, tgtCf, tgtSf, v)) return false;
            const std::string text(listText(L.tname, L.nc, v, fileBinary));
            e.replace(pos, q - pos + 2, text);
            pos += text.size();
            ++n;
        }
        if (n > 0)
        {
            notes_.push_back("patch " + std::string(patch) + ", field " + std::string(field) + ": " + std::to_string(n)
              + " value list(s) of the source carried to the refined / coarsened faces (the window's surface recipe)");
        }
        out.swap(e);
        return true;
    }

    //- A refusal that is not about one condition
    void general(const std::string& m) { refuse(m); }

    //- The source has a patch of this name (false also when its boundary file could not be read)
    bool sourceHas(const word& patch) const { return src_.count(patch) > 0; }

    //- The summary; stops when something was refused
    void finish()
    {
        if (nKept_ == 0 && refusals_.empty() && warnings_.empty() && notes_.empty()) return;
        Info<< nl << "Physical boundary patches kept in the window: " << nKept_ << " patch-field entries checked; "
            << nMapped_ << " non-uniform value list(s) copied face by face, " << nZeroed_ << " start-value list(s) zeroed"
            << (legacy_ ? "  [-legacy: resimFoam v1.1, conditions copied as text]" : "") << endl;
        // every face of the window's boundary has a rule: the cut surface (stored data), a patch kept from the source
        // (classified above), or a patch treated as a cut boundary (stored data)
        for (const auto& ws : winSize_)
        {
            if (ws.second <= 0) continue;
            const std::string& nm = ws.first;
            Info<< "    " << nm.c_str() << " (" << winType_[nm].c_str() << "): " << ws.second << " faces -- "
                << (nm == "oldInternalFaces" ? "the cut surface: stored tables (mode 3) or the outer edge of the band (modes 1, 2)"
                  : cutPatches_.found(word(nm, false)) ? "a physical patch treated as a cut boundary: stored tables"
                  : "kept from the source") << endl;
        }
        for (const std::string& m : notes_) Info<< "    note: " << m.c_str() << endl;
        for (const std::string& m : warnings_)
        {
            WarningInFunction << (legacy_ ? "-legacy keeps this, resimFoam v1.2 would refuse it: " : "") << m.c_str() << endl;
        }
        if (!refusals_.empty())
        {
            FatalErrorInFunction
                << "The window keeps " << label(refusals_.size()) << " boundary condition(s) of the source that cannot be"
                << " taken over as they are (they need the part of the source the window does not contain):" << nl;
            for (const std::string& m : refusals_) FatalError << "    - " << m.c_str() << nl;
            FatalError
                << "Two ways out:" << nl
                << "    1. take a larger window, so that the condition has what it needs (a coupled patch: both halves;" << nl
                << "       a patch-wide condition: the whole patch), or a window that does not touch the patch;" << nl
                << "    2. treat that part of the boundary as a CUT boundary: extract with  cutPatches (<patch> ...);  in" << nl
                << "       resimExtract and run  resimInit -cutPatches \"(<patch> ...)\" -lInf <L>.  The source's values" << nl
                << "       on the patch are then stored per frame and replayed like the window faces.  (Not for a cyclic" << nl
                << "       patch cut on one side: only way 1.)" << nl
                << "A type you know to be local: resimInit -allowPatchTypes \"(<type> ...)\".  resimInit -legacy keeps the" << nl
                << "v1.1 behaviour (everything copied as text) and only warns.  The window case written so far is not usable."
                << exit(FatalError);
        }
    }
};

} // End namespace resimPatchGuard
} // End namespace Foam

#endif
