/*---------------------------------------------------------------------------*\
  resimFoam -- stage 54 (2026-10-23): the source's flux on the OUTER faces of
  a mode-2 band (the mode-2 window's oldInternalFaces patch), imposed on
  phiHbyA before the pressure equation (p zeroGradient there: the final flux
  equals it).

  Data: <case>/constant/boundaryData/ghostOuterMap (patch face -> index in
  the store's outer-face list, written by resimOuterMap) and the frames
  <case>/constant/boundaryData/ghostCells/<time>/outerPhi (the extractor's
  flux outward from the band, relative on a moving mesh; the table is
  interpolated in time as the band reader: exact frame, centripetal
  Catmull-Rom, linear at the ends).  On a moving mesh the mesh flux of the
  patch is added (phiHbyA is absolute at the pressure equation).
\*---------------------------------------------------------------------------*/

#ifndef resimOuterFlux_H
#define resimOuterFlux_H

#include "fvMesh.H"
#include "surfaceFields.H"
#include "Time.H"
#include "OSspecific.H"
#include "IFstream.H"
#include "labelIOList.H"
#include "PtrList.H"
#include "entry.H"
#include "polyMesh.H"
#include "Pstream.H"
#include <fstream>
#include <sstream>
#include <map>
#include <vector>
#include <string>
#include <cstring>
#include <cctype>

namespace Foam
{

class resimOuterFlux
{
    const fvMesh& mesh_;
    bool active_ = false;
    label patch_ = -1;
    fileName dataDir_;
    std::vector<label> map_;
    std::vector<scalar> times_;
    std::vector<std::string> names_;
    std::map<std::string, std::vector<double>> cache_;

    static bool readDoubles(const fileName& f, std::vector<double>& out)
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
            if (k + 8*cnt > d.size()) return false;
            std::memcpy(out.data(), d.data() + k, 8*cnt);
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

    const std::vector<double>& frame(const std::string& name)
    {
        auto it = cache_.find(name);
        if (it == cache_.end())
        {
            if (cache_.size() >= 8) cache_.erase(cache_.begin());
            std::vector<double>& v = cache_[name];
            const fileName f = dataDir_/"ghostCells"/name/"outerPhi";
            if (!readDoubles(f, v)) FatalErrorInFunction << "resimOuterFlux: cannot read " << f << exit(FatalError);
            it = cache_.find(name);
        }
        return it->second;
    }

    static scalar crBG(scalar p0, scalar p1, scalar p2, scalar p3, scalar t0, scalar t1, scalar t2, scalar t3, scalar t)
    {
        const scalar eps = SMALL;
        const scalar k0 = 0, k1 = k0 + Foam::max(Foam::sqrt(Foam::mag(t1 - t0)), eps), k2 = k1 + Foam::max(Foam::sqrt(Foam::mag(t2 - t1)), eps), k3 = k2 + Foam::max(Foam::sqrt(Foam::mag(t3 - t2)), eps);
        const scalar alpha = (t - t1)/(t2 - t1 + eps), u = k1 + alpha*(k2 - k1);
        const scalar A1 = (k1 - u)/(k1 - k0 + eps)*p0 + (u - k0)/(k1 - k0 + eps)*p1;
        const scalar A2 = (k2 - u)/(k2 - k1 + eps)*p1 + (u - k1)/(k2 - k1 + eps)*p2;
        const scalar A3 = (k3 - u)/(k3 - k2 + eps)*p2 + (u - k2)/(k3 - k2 + eps)*p3;
        const scalar B1 = (k2 - u)/(k2 - k0 + eps)*A1 + (u - k0)/(k2 - k0 + eps)*A2;
        const scalar B2 = (k3 - u)/(k3 - k1 + eps)*A2 + (u - k1)/(k3 - k1 + eps)*A3;
        return (k2 - u)/(k2 - k1 + eps)*B1 + (u - k1)/(k2 - k1 + eps)*B2;
    }

public:

    explicit resimOuterFlux(const fvMesh& mesh)
    :
        mesh_(mesh),
        dataDir_((Pstream::parRun() ? mesh.time().globalPath() : mesh.time().path())/"constant"/"boundaryData")
    {
        patch_ = mesh.boundaryMesh().findPatchID("oldInternalFaces");
        if (patch_ < 0 || !isFile(dataDir_/"ghostOuterMap")) return;
        std::vector<double> mv;
        const polyPatch& opp = mesh.boundaryMesh()[patch_];
        if (!Pstream::parRun())
        {
            if (!readDoubles(dataDir_/"ghostOuterMap", mv) || label(mv.size()) != opp.size())
            {
                FatalErrorInFunction << "resimOuterFlux: " << dataDir_/"ghostOuterMap" << " has " << mv.size() << " entries for "
                    << opp.size() << " outer faces" << exit(FatalError);
            }
            map_.resize(mv.size()); for (size_t i = 0; i < mv.size(); ++i) map_[i] = label(mv[i]);
        }
        else
        {
            // v1.2: several processes.  The map is written for the patch of the undecomposed window: a face of
            // this process is the face (faceProcAddressing) minus the patch start of the undecomposed mesh
            // (constant/polyMesh/boundary of the case)
            if (!readDoubles(dataDir_/"ghostOuterMap", mv))
            {
                FatalErrorInFunction << "resimOuterFlux: cannot read " << dataDir_/"ghostOuterMap" << exit(FatalError);
            }
            label gStart = -1, gSize = -1;
            {
                const fileName bf(mesh.time().globalPath()/"constant"/polyMesh::meshSubDir/"boundary");
                IFstream bis(bf);
                if (!bis.good()) FatalErrorInFunction << "resimOuterFlux: cannot read " << bf << exit(FatalError);
                token t(bis);
                if (t.isWord() && t.wordToken() == "FoamFile") { const dictionary hdr(bis); }
                else bis.putBack(t);
                const PtrList<entry> pe(bis);
                forAll(pe, k)
                {
                    if (pe[k].keyword() == "oldInternalFaces")
                    {
                        gStart = pe[k].dict().get<label>("startFace");
                        gSize = pe[k].dict().get<label>("nFaces");
                    }
                }
            }
            if (gStart < 0 || label(mv.size()) != gSize)
            {
                FatalErrorInFunction << "resimOuterFlux: " << dataDir_/"ghostOuterMap" << " has " << mv.size() << " entries, the"
                    " patch oldInternalFaces of the undecomposed window " << gSize << " faces" << exit(FatalError);
            }
            const labelIOList faceProcAddr
            (
                IOobject("faceProcAddressing", mesh.facesInstance(), polyMesh::meshSubDir, mesh,
                    IOobject::MUST_READ, IOobject::NO_WRITE, IOobject::NO_REGISTER)
            );
            map_.resize(opp.size());
            forAll(opp, i)
            {
                const label g = mag(faceProcAddr[opp.start() + i]) - 1 - gStart;
                if (g < 0 || g >= gSize)
                {
                    FatalErrorInFunction << "resimOuterFlux: face " << i << " of oldInternalFaces on this process is not a"
                        " face of that patch in the undecomposed window" << exit(FatalError);
                }
                map_[i] = label(mv[g]);
            }
        }
        fileNameList dirs = readDir(dataDir_/"ghostCells", fileName::DIRECTORY);
        std::vector<std::pair<scalar, std::string>> tl;
        for (const fileName& d : dirs) { scalar v; if (readScalar(d, v) && isFile(dataDir_/"ghostCells"/d/"outerPhi")) tl.push_back({v, d}); }
        std::sort(tl.begin(), tl.end());
        for (const auto& q : tl) { times_.push_back(q.first); names_.push_back(q.second); }
        if (times_.size() < 2) FatalErrorInFunction << "resimOuterFlux: fewer than 2 outerPhi frames in " << dataDir_/"ghostCells" << exit(FatalError);
        active_ = true;
        Info<< "resimOuterFlux: the source flux on the " << map_.size() << " outer faces of the band, " << times_.size()
            << " frames [" << times_.front() << ", " << times_.back() << "]; adjustGhostFlux off" << endl;
    }

    bool active() const noexcept { return active_; }

    //- phiHbyA on the outer patch := the table (relative) + the mesh flux (moving mesh)
    void impose(surfaceScalarField& phiHbyA)
    {
        if (!active_) return;
        const scalar t = mesh_.time().value();
        label i1 = -1, i2 = -1;
        for (size_t i = 0; i < times_.size(); ++i) { if (times_[i] <= t + SMALL) i1 = i; if (i2 < 0 && times_[i] >= t - SMALL) i2 = i; }
        if (i1 < 0) i1 = 0; if (i2 < 0) i2 = times_.size() - 1; if (i2 < i1) i2 = i1;
        const label i0 = (i1 > 0) ? i1 - 1 : i1, i3 = (i2 < label(times_.size()) - 1) ? i2 + 1 : i2;
        const std::vector<double>& f1 = frame(names_[i1]);
        std::vector<double> o(f1.size());
        if (i1 == i2) o = f1;
        else
        {
            const std::vector<double>& f2 = frame(names_[i2]);
            const scalar t0 = times_[i0], t1 = times_[i1], t2 = times_[i2], t3 = times_[i3];
            if ((i0 != i1) && (i2 != i3))
            {
                const std::vector<double>& f0 = frame(names_[i0]); const std::vector<double>& f3 = frame(names_[i3]);
                for (size_t k = 0; k < o.size(); ++k) o[k] = crBG(f0[k], f1[k], f2[k], f3[k], t0, t1, t2, t3, t);
            }
            else { const scalar al = (t - t1)/(t2 - t1); for (size_t k = 0; k < o.size(); ++k) o[k] = (1 - al)*f1[k] + al*f2[k]; }
        }
        fvsPatchScalarField& pb = phiHbyA.boundaryFieldRef()[patch_];
        const scalarField* mp = mesh_.moving() ? &mesh_.phi().boundaryField()[patch_] : nullptr;
        forAll(pb, i)
        {
            const label k = map_[i];
            if (k < 0) continue;   // no store face: the extrapolated flux stays
            if (k >= label(o.size())) FatalErrorInFunction << "resimOuterFlux: outer map " << k << " of face " << i << " outside the table (" << o.size() << ")" << exit(FatalError);
            pb[i] = o[k] + (mp ? (*mp)[i] : 0.0);
        }
    }
};

} // End namespace Foam

#endif
