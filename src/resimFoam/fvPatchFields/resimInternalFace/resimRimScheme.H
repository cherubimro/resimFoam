/*---------------------------------------------------------------------------*\
  resimFoam -- resimRimScheme (2026-11-19): the convective face value of an
  OUTFLOW face of the window rim, computed as the SOURCE computed it on that
  internal face.

  The window cell P is the upwind cell (value phi_P, gradient G_P); the cell
  across the face, N, has the store's neighbour value phi_N (nbr<field>).  With
  the linear weight of the neighbour f = dP/(dP + dN) (the valueFraction of
  resimInternalFace), the vector dF = Cf - C_P and the vector d = C_N - C_P:

      phi_f = (1 - lambda) phi_P + lambda phi_N + corr

      upwind          lambda = 0           corr = 0
      linear          lambda = f           corr = 0
      linearUpwind    lambda = 0           corr = dF & G_P
      linearUpwindV   lambda = 0           corr = dF & G_P, limited as OpenFOAM's linearUpwindV
      LUST            lambda = 0.75 f      corr = 0.25 (dF & G_P)
      limited (TVD / NVD: limitedLinear, vanLeer, Minmod, MUSCL, vanAlbada, SuperBee, UMIST, OSPRE, QUICK, Gamma, SFCD
      and their V forms; QUICKV: see below)
                      lambda = L f         corr = 0,   L = the scheme's limiter with the upwind cell P:
                          scalar field:           r from (phi_N - phi_P) and d & grad(phi)_P
                          vector, plain name:     the same on magSqr(U) (OpenFOAM: LimitFuncs::magSqr)
                          vector, V name:         r from (U_N - U_P) & (U_N - U_P) and (U_N - U_P) & (d & grad(U)_P)

  The formulas are those of OpenFOAM v2512 (NVDTVD.H, NVDVTVDV.H, the limiter classes, linearUpwindV.C, LUST.H), and for
  the cubic family those of the OpenFOAM the library is built against (cubic2606 below); by
  the symmetry of these expressions the result does not depend on which of the two cells was the owner in the source.
  "bounded Gauss" changes the equation (a -Sp(div(phi)) term), not the face value.

  Brief 6 (2026-11-19): schemes that need the gradient of the NEIGHBOUR cell.  The extractor (resimExtract) writes
  it per frame beside nbr<field>, when the scheme of div(phi,<field>) asks for it (nbrGradKind / nbrGradTable below):

      filteredLinear, filteredLinear2 <k> <l>, filteredLinear3 <k>, limitedCubic <k>
          scalar field:        nbrGrad<field>        (vector)  grad(<field>)_N, the scheme grad(<field>)
          vector, plain name:  nbrGradMagSqr<field>  (vector)  grad(magSqr(<field>))_N, the scheme grad(magSqr(<field>))
      filteredLinear2V <k> <l>, filteredLinear3V <k>, limitedCubicV <k>
          vector:              nbrGrad<field>        (tensor)  grad(<field>)_N
      cubic                    nbrGaussGrad<field>   (vector / tensor)  the Gauss linear gradient (cubic.H uses
                               fv::gaussGrad whatever gradSchemes says); lambda = f,
                               up to v2512: corr = kSc (phi_P - phi_N) + ((kVecP G_P + kVecN G_N) & n) |d|,
                               kSc = w (1 - w (3 - 2 w)), kVecP = (1 - w)^2 w, kVecN = w^2 (w - 1), w = 1 - f;
                               from v2606 (cubic.H rewritten): corr = kSc (phi_N - phi_P) + (kVecP G_P + kVecN G_N) & d,
                               kVecP = w^2 (1 - w), kVecN = -(1 - w)^2 w; limitedCubic[V] take the same cubic face value
                               in their limiter.  Both agree when w = 1/2 and d is along n
      QUICKV                   needs the gradient of the upwind (window) cell alone: no table

  filteredLinear2, with df = phi_N - phi_P, tdcP = 2 d & gradc_P,
  tdcN = 2 d & gradc_N, l_ = 1 + l:
      L = clamp(l_ - k min(max(df - tdcP, 0), max(df - tdcN, 0)) / (max(|df|, |tdcP|, |tdcN|) + SMALL), 0, 1)   df > 0
      L = clamp(l_ - k min(max(tdcP - df, 0), max(tdcN - df, 0)) / (max(|df|, |tdcP|, |tdcN|) + SMALL), 0, 1)   else
  (symmetric in the two cells but for df == 0 exactly, where both forms give l_ unless a gradient is non-zero).

  A scheme this file does not know stops the program (parse); nothing is chosen silently.  A store without the
  table a scheme needs (recorded before brief 6) stops the replay with the name of the missing table.

  Header-only (libresimFoam: resimInternalFace for U and for k / omega; resimExtract for the tables).
\*---------------------------------------------------------------------------*/

#ifndef resimRimScheme_H
#define resimRimScheme_H

#include "fvMesh.H"
#include "ITstream.H"
#include "token.H"
#include "vectorField.H"
#include <string>
#include <vector>
#include <set>
#include <map>
#include <fstream>
#include <sstream>
#include <cstring>
#include <cctype>

namespace Foam
{

struct resimRimScheme
{
    enum kindType { UPWIND, LINEAR, LINEARUPWIND, LINEARUPWINDV, LUST, LIMITED, CUBIC };

    //- OpenFOAM v2606 rewrote the cubic face value (cubic.H, limitedCubic.H, limitedCubicV.H): the Hermite value on
    //  non-uniform weights and the gradient term along the cell-centre vector d instead of n |d|.  The rim follows the
    //  OpenFOAM it is compiled against (wmake defines OPENFOAM=<api>); found by resimRimFaceCheck on 2606 (2026-12-09).
    #if defined(OPENFOAM) && (OPENFOAM >= 2606)
    static constexpr bool cubic2606 = true;
    #else
    static constexpr bool cubic2606 = false;
    #endif
    enum limType
    {
        LIMITEDLINEAR, VANLEER, MINMOD, MUSCL, VANALBADA, SUPERBEE, UMIST, OSPRE, QUICK, GAMMA, SFCD,
        FILTEREDLINEAR, FILTEREDLINEAR2, FILTEREDLINEAR3, LIMITEDCUBIC      // these need the neighbour's gradient
    };
    //- the neighbour-gradient table a scheme needs: none; grad(field) (vector for a scalar, tensor for a vector);
    //  grad(magSqr(field)) (vector); the Gauss linear gradient (cubic)
    enum nbrGradType { NBR_NONE, NBR_GRAD, NBR_GRADMAGSQR, NBR_GAUSSGRAD };

    kindType kind = UPWIND;
    limType lim = LIMITEDLINEAR;
    bool V = false;                 // a V scheme (the limiter in the direction of the velocity difference)
    scalar k = 1, twoByk = 2;       // limitedLinear, limitedCubic: 2/max(k, SMALL); Gamma: k = max(k/2, SMALL)
    scalar l = 1;                   // filteredLinear2: l_ = 1 + l
    word gradName;                  // linearUpwind, linearUpwindV, LUST: the gradient scheme they name
    std::string text;               // the scheme as written in fvSchemes

    bool needsGrad() const noexcept { return kind == LINEARUPWIND || kind == LINEARUPWINDV || kind == LUST || kind == LIMITED; }

    //- a limiter that takes the gradients of both cells
    bool nbrLimiter() const noexcept
    {
        return kind == LIMITED && (lim == FILTEREDLINEAR || lim == FILTEREDLINEAR2 || lim == FILTEREDLINEAR3 || lim == LIMITEDCUBIC);
    }

    //- the neighbour-gradient table this scheme needs for a vector / scalar field
    nbrGradType nbrGradKind(const bool isVector) const noexcept
    {
        if (kind == CUBIC) return NBR_GAUSSGRAD;
        if (!nbrLimiter()) return NBR_NONE;
        return (isVector && !V) ? NBR_GRADMAGSQR : NBR_GRAD;
    }

    //- the name of that table in a frame of the store, and its number of components
    static word nbrGradTable(const nbrGradType g, const word& field)
    {
        return g == NBR_GRADMAGSQR ? word("nbrGradMagSqr" + field) : g == NBR_GAUSSGRAD ? word("nbrGaussGrad" + field)
             : word("nbrGrad" + field);
    }
    static int nbrGradComponents(const nbrGradType g, const bool isVector) noexcept
    {
        return g == NBR_NONE ? 0 : (g == NBR_GRADMAGSQR || !isVector) ? 3 : 9;
    }

    //- for the extractors: the table div(phi,<field>) needs, NBR_NONE when the entry is missing, is not a scheme
    //  this file knows or needs no table (nothing fatal here: the replay stops on what it cannot do)
    static nbrGradType nbrGradNeed(const fvMesh& mesh, const word& divName, const bool isVector)
    {
        // (an entry of its own, or a default other than none)
        const dictionary& dd = mesh.schemes().divSchemes();
        if (!dd.found(divName))
        {
            if (!dd.found("default")) return NBR_NONE;
            ITstream& di = dd.lookup("default");
            if (di.size() == 0 || (di[0].isWord() && di[0].wordToken() == "none")) return NBR_NONE;
        }
        resimRimScheme s;
        std::string why;
        if (!s.read(mesh.divScheme(divName), isVector, why)) return NBR_NONE;
        return s.nbrGradKind(isVector);
    }

    //- the tokens of a div scheme -> this scheme; false with the reason when it is not one this file knows
    bool read(ITstream& is, const bool isVector, std::string& why)
    {
        resimRimScheme& s = *this;
        DynamicList<token> tk;
        s.text.clear();
        forAll(is, i)
        {
            tk.append(is[i]);
            if (is[i].isWord()) s.text += is[i].wordToken();
            else if (is[i].isNumber()) s.text += std::to_string(is[i].number());
            else s.text += "?";
            s.text += ' ';
        }
        label i = 0;
        if (i < tk.size() && tk[i].isWord() && tk[i].wordToken() == "bounded") ++i;
        if (!(i < tk.size() && tk[i].isWord() && tk[i].wordToken() == "Gauss")) { why = "not a Gauss convection scheme"; return false; }
        ++i;
        if (!(i < tk.size() && tk[i].isWord())) { why = "no interpolation scheme"; return false; }
        const word nm(tk[i].wordToken());
        ++i;
        auto gradArg = [&]() -> bool
        {
            if (!(i < tk.size() && tk[i].isWord())) { why = "the name of the gradient scheme is missing"; return false; }
            s.gradName = tk[i].wordToken();
            return true;
        };
        auto numArg = [&](scalar& v) -> bool
        {
            if (!(i < tk.size() && tk[i].isNumber())) { why = "a coefficient is missing"; return false; }
            v = tk[i].number(); ++i;
            if (v < 0 || v > 1) { why = "the coefficient must be within [0, 1]"; return false; }
            return true;
        };
        if (nm == "upwind") { s.kind = UPWIND; return true; }
        if (nm == "linear") { s.kind = LINEAR; return true; }
        if (nm == "cubic") { s.kind = CUBIC; return true; }
        if (nm == "linearUpwind") { s.kind = LINEARUPWIND; return gradArg(); }
        if (nm == "linearUpwindV")
        {
            if (!isVector) { why = "a V scheme on a scalar"; return false; }
            s.kind = LINEARUPWINDV; return gradArg();
        }
        if (nm == "LUST") { s.kind = LUST; return gradArg(); }

        static const char* const names[] =
        {
            "limitedLinear", "vanLeer", "Minmod", "MUSCL", "vanAlbada", "SuperBee", "UMIST", "OSPRE", "QUICK", "Gamma", "SFCD",
            "filteredLinear", "filteredLinear2", "filteredLinear3", "limitedCubic"
        };
        for (int q = 0; q < 15; ++q)
        {
            const std::string b(names[q]);
            const bool plain = (nm == b), vForm = (nm == b + "V");
            if (!plain && !vForm) continue;
            if (vForm && q == FILTEREDLINEAR) { why = "unknown scheme"; return false; }
            if (vForm && !isVector) { why = "a V scheme on a scalar"; return false; }
            s.kind = LIMITED; s.lim = limType(q); s.V = vForm;
            if (q == LIMITEDLINEAR || q == LIMITEDCUBIC)
            {
                if (!numArg(s.k)) return false;
                s.twoByk = 2.0/max(s.k, SMALL);
            }
            else if (q == GAMMA)
            {
                if (!numArg(s.k)) return false;
                s.k = max(s.k/2.0, SMALL);
            }
            else if (q == FILTEREDLINEAR2)
            {
                if (!numArg(s.k) || !numArg(s.l)) return false;
                s.l += 1.0;
            }
            else if (q == FILTEREDLINEAR3)
            {
                if (!numArg(s.k)) return false;
            }
            return true;
        }
        if (nm == "midPoint")
        {
            why = "midPoint is not supported by the internal-face rule (it needs no extra data; on a uniform mesh linear gives the same face value)";
        }
        else if (nm == "localBlended" || nm == "DEShybrid")
        {
            why = "this scheme needs data the store does not hold (a blending field)";
        }
        else why = "unknown scheme";
        return false;
    }

    //- div(phi,<field>) of the mesh's fvSchemes -> the scheme; stops on anything unknown
    static resimRimScheme parse(const fvMesh& mesh, const word& divName, const bool isVector)
    {
        resimRimScheme s;
        std::string why;
        if (!s.read(mesh.divScheme(divName), isVector, why))
        {
            FatalErrorInFunction
                << "resimInternalFace: " << divName << " \"" << s.text.c_str() << "\": " << why.c_str() << nl
                << "    The exact outflow face value of the window rim knows: upwind, linear, cubic, linearUpwind <grad>,"
                << " linearUpwindV <grad>, LUST <grad>, limitedLinear[V] <k>, vanLeer[V], Minmod[V], MUSCL[V],"
                << " vanAlbada[V], SuperBee[V], UMIST[V], OSPRE[V], QUICK[V], Gamma[V] <k>, SFCD[V], filteredLinear,"
                << " filteredLinear2[V] <k> <l>, filteredLinear3[V] <k>, limitedCubic[V] <k> (with Gauss or bounded Gauss)." << nl
                << "    The former approximations remain for comparisons: PIMPLE { rimOutflowCorrection scheme; } or"
                << " full." << exit(FatalError);
        }
        return s;
    }

    //- true the first time a key is seen (one log line per patch field, not one per copy of it)
    static bool firstSay(const std::string& key)
    {
        static std::set<std::string> said;
        return said.insert(key).second;
    }

    //- the store's nbrPoints (the centres of the neighbour cells of the rim faces; ascii or binary vector list):
    //  out gets the n points, or stays empty when the file is missing or has another count
    static bool readNbrPoints(const fileName& f, const label n, vectorField& out)
    {
        out.clear();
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
        if (label(cnt) != n) return false;
        const size_t k = d.find('(', j) + 1;
        std::vector<double> v(3*cnt);
        if (binary)
        {
            if (k + v.size()*sizeof(double) > d.size()) return false;
            std::memcpy(v.data(), d.data() + k, v.size()*sizeof(double));
        }
        else
        {
            std::string body = d.substr(k);
            for (char& c : body) if (c == '(' || c == ')') c = ' ';
            std::istringstream ss(body);
            for (size_t a = 0; a < v.size(); ++a) ss >> v[a];
        }
        out.setSize(n);
        forAll(out, q) out[q] = vector(v[3*q], v[3*q + 1], v[3*q + 2]);
        return true;
    }

    //- a store list file (ascii or binary): the count after the FoamFile header, then nc doubles per entry
    static bool readDoubles(const fileName& f, const int nc, std::vector<double>& out, size_t& count)
    {
        count = 0;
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

    // OpenFOAM's sign(): 1 for >= 0
    static scalar sgn(const scalar x) noexcept { return (x >= 0) ? 1 : -1; }

    //- NVDTVD::r / NVDVTVDV::r from gradf (the difference across the face) and gradcf (d & the upwind gradient)
    static scalar rOf(const scalar gradf, const scalar gradcf)
    {
        if (mag(gradcf) >= 1000*mag(gradf)) return 2*1000*sgn(gradcf)*sgn(gradf) - 1;
        return 2*(gradcf/gradf) - 1;
    }

    //- NVDTVD::phict / NVDVTVDV::phict
    static scalar phictOf(const scalar gradf, const scalar gradcf)
    {
        if (mag(gradf) >= 1000*mag(gradcf)) return 1 - 0.5*1000*sgn(gradcf)*sgn(gradf);
        return 1 - 0.5*gradf/gradcf;
    }

    //- the limiter of an outflow face.  wC: the linear weight of the upwind (window) cell, 1 - f; phiC / phiD: the
    //  limited quantity in the window cell and in the neighbour (QUICK only); gradf, gradcf: as rOf
    scalar limiter(const scalar wC, const scalar phiC, const scalar phiD, const scalar gradf, const scalar gradcf) const
    {
        switch (lim)
        {
            case LIMITEDLINEAR: return min(max(twoByk*rOf(gradf, gradcf), scalar(0)), scalar(1));
            case VANLEER: { const scalar r = rOf(gradf, gradcf); return (r + mag(r))/(1 + mag(r)); }
            case MINMOD: return min(max(rOf(gradf, gradcf), scalar(0)), scalar(1));
            case MUSCL: { const scalar r = rOf(gradf, gradcf); return min(max(min(2*r, 0.5*r + 0.5), scalar(0)), scalar(2)); }
            case VANALBADA: { const scalar r = rOf(gradf, gradcf); return r*(r + 1)/(sqr(r) + 1); }
            case SUPERBEE: { const scalar r = rOf(gradf, gradcf); return max(max(min(2*r, scalar(1)), min(r, scalar(2))), scalar(0)); }
            case UMIST: { const scalar r = rOf(gradf, gradcf); return max(min(min(min(2*r, 0.75*r + 0.25), 0.25*r + 0.75), scalar(2)), scalar(0)); }
            case OSPRE: { const scalar r = rOf(gradf, gradcf); const scalar rrp1 = r*(r + 1); return 1.5*rrp1/(rrp1 + 1); }
            case QUICK:
            {
                // QUICKLimiter<NVDTVD>, the upwind cell first: phif = 0.5 (phiCD + phiC + (1 - wC) (d & gradc_C))
                const scalar phiCD = wC*phiC + (1 - wC)*phiD;
                const scalar phif = 0.5*(phiCD + phiC + (1 - wC)*gradcf);
                const scalar q = (phif - phiC)/stabilise(phiCD - phiC, SMALL);
                return min(max(q, scalar(0)), scalar(2));
            }
            case GAMMA: return min(max(phictOf(gradf, gradcf)/k, scalar(0)), scalar(1));
            case SFCD: { const scalar lp = min(max(phictOf(gradf, gradcf), scalar(0)), scalar(0.5)); return lp/(1 - lp); }
            default: break;
        }
        return 0;
    }

    //- brief 6: the limiters that take the gradients of BOTH cells (nbrLimiter()), scalar / magSqr form.
    //  wC: the linear weight of the window cell (1 - f); phiC / phiD: the limited quantity in the window cell and in the
    //  neighbour; dgC = d & gradc_C, dgD = d & gradc_D with d = C_D - C_C (gradc_D: the store's neighbour-gradient table)
    scalar limiterNbr(const scalar wC, const scalar phiC, const scalar phiD, const scalar dgC, const scalar dgD) const
    {
        const scalar df = phiD - phiC;
        switch (lim)
        {
            case FILTEREDLINEAR:
            {
                const scalar L = 2 - 0.5*min(mag(df - dgC), mag(df - dgD))/(max(mag(dgC), mag(dgD)) + SMALL);
                return min(max(L, scalar(0.8)), scalar(1));
            }
            case FILTEREDLINEAR2: return fl2(df, 2*dgC, 2*dgD, SMALL);
            case FILTEREDLINEAR3: return fl3(df, 2*dgC, 2*dgD);
            case LIMITEDCUBIC:
            {
                // limitedCubicLimiter<NVDTVD>, the window cell upwind
                const scalar twor = twoByk*rOf(df, dgC);
                const scalar phif =
                    cubic2606
                  ? wC*phiC + (1 - wC)*phiD + wC*(1 - wC)*((1 - 2*wC)*(phiD - phiC) + wC*dgC - (1 - wC)*dgD)
                  : wC*(phiC - 0.25*dgD) + (1 - wC)*(phiD + 0.25*dgC);
                const scalar phiCD = wC*phiC + (1 - wC)*phiD;
                const scalar cubicLimiter = (phif - phiC)/stabilise(phiCD - phiC, SMALL);
                return min(max(min(twor, cubicLimiter), scalar(0)), scalar(2));
            }
            default: break;
        }
        return 0;
    }

    //- the same for the V forms (and QUICKV, which uses dGC alone).  UC / UD: the velocity in the window cell and in
    //  the neighbour; dGC = d & grad(U)_C, dGD = d & grad(U)_D
    scalar limiterNbrV(const scalar wC, const vector& UC, const vector& UD, const vector& dGC, const vector& dGD) const
    {
        const vector dfV = UD - UC;
        switch (lim)
        {
            case FILTEREDLINEAR2: return fl2(dfV & dfV, 2*(dfV & dGC), 2*(dfV & dGD), VSMALL);
            case FILTEREDLINEAR3: return fl3(dfV & dfV, 2*(dfV & dGC), 2*(dfV & dGD));
            case LIMITEDCUBIC:
            {
                // limitedCubicVLimiter<NVDVTVDV>, the window cell upwind
                const scalar twor = twoByk*rOf(dfV & dfV, dfV & dGC);
                const vector fV = wC*UC + (1.0 - wC)*UD;
                const scalar fVphiC = fV & UC, fVphiD = fV & UD;
                const scalar fVphif =
                    cubic2606
                  ? wC*fVphiC + (1 - wC)*fVphiD
                  + wC*(1 - wC)*((1 - 2*wC)*(fVphiD - fVphiC) + wC*(fV & dGC) - (1 - wC)*(fV & dGD))
                  : wC*(fVphiC - 0.25*(fV & dGD)) + (1 - wC)*(fVphiD + 0.25*(fV & dGC));
                const scalar fVphiCD = wC*fVphiC + (1 - wC)*fVphiD;
                const scalar cubicLimiter = (fVphif - fVphiC)/stabilise(fVphiCD - fVphiC, SMALL);
                return min(max(min(twor, cubicLimiter), scalar(0)), scalar(2));
            }
            case QUICK:
            {
                // QUICKVLimiter, the window cell upwind
                const scalar phiCD = dfV & (wC*UC + (1 - wC)*UD);
                const scalar phiU = dfV & UC;
                const scalar phif = 0.5*(phiCD + phiU + (1 - wC)*(dfV & dGC));
                const scalar q = (phif - phiU)/stabilise(phiCD - phiU, SMALL);
                return min(max(q, scalar(0)), scalar(2));
            }
            default: break;
        }
        return 0;
    }

    //- filteredLinear2Limiter / filteredLinear2VLimiter::limiter (sm: SMALL / VSMALL)
    scalar fl2(const scalar df, const scalar tdcP, const scalar tdcN, const scalar sm) const
    {
        scalar L;
        if (df > 0)
        {
            L = l - k*min(max(df - tdcP, scalar(0)), max(df - tdcN, scalar(0)))/(max(mag(df), max(mag(tdcP), mag(tdcN))) + sm);
        }
        else
        {
            L = l - k*min(max(tdcP - df, scalar(0)), max(tdcN - df, scalar(0)))/(max(mag(df), max(mag(tdcP), mag(tdcN))) + sm);
        }
        return min(max(L, scalar(0)), scalar(1));
    }

    //- filteredLinear3Limiter / filteredLinear3VLimiter::limiter
    scalar fl3(const scalar df, const scalar dP, const scalar dN) const
    {
        const scalar L = 1 - k*(dN - df)*(dP - df)/max(sqr(dN + dP), SMALL);
        return min(max(L, scalar(0)), scalar(1));
    }

    //- the direction of the gradient term of cubic::correction: up to v2512 the outward unit normal n (Sf/magSf),
    //  from v2606 the unit vector along d = C_D - C_C (the term is then & d = (e & G) |d|)
    static vector cubicDir(const vector& n, const vector& d)
    {
        return cubic2606 ? d/max(mag(d), VSMALL) : n;
    }

    //- cubic::correction on an outflow face, per component.  w: the linear weight of the window cell (1 - f);
    //  dPhi = phi_C - phi_D; nGC = e & gaussGrad_C, nGD = e & gaussGrad_D (e = cubicDir(n, d)); magD = |C_D - C_C|
    template<class Type>
    static Type cubicCorr(const scalar w, const Type& dPhi, const Type& nGC, const Type& nGD, const scalar magD)
    {
        const scalar kSc = w*(scalar(1) - w*(scalar(3) - scalar(2)*w));
        if (cubic2606)
        {
            return -kSc*dPhi + (sqr(w)*(scalar(1) - w)*nGC - sqr(scalar(1) - w)*w*nGD)*magD;
        }
        const scalar kVecP = sqr(scalar(1) - w)*w;
        const scalar kVecN = sqr(w)*(w - scalar(1));
        return kSc*dPhi + (kVecP*nGC + kVecN*nGD)*magD;
    }
};


/*---------------------------------------------------------------------------*\
  brief 6: the neighbour-gradient table of the store (nbrGrad<field>, nbrGradMagSqr<field>, nbrGaussGrad<field>;
  nc doubles per source face and frame), time-interpolated as the neighbour values are (exact frame; else the
  centripetal Catmull-Rom of the condition, or linear)
\*---------------------------------------------------------------------------*/
struct resimRimNbrGrad
{
    word table;
    int nc = 0;
    std::map<label, std::vector<double>> cache;

    typedef scalar (*crFn)(scalar, scalar, scalar, scalar, scalar, scalar, scalar, scalar, scalar);

    bool active() const noexcept { return nc > 0; }

    //- stop with what is missing when the store has no such table
    void require(const fileName& pdir, const std::string& firstFrame, const std::string& who, const std::string& schemeText) const
    {
        if (!active() || isFile(pdir/firstFrame/table)) return;
        FatalErrorInFunction
            << who.c_str() << ": the scheme \"" << schemeText.c_str() << "\" needs the gradient of the neighbour cell on the"
            << " outflow faces of the window rim, and the store has no table " << table << " (" << pdir/firstFrame/table << ")." << nl
            << "    The store was recorded before the extractor wrote it (2026-11-19): record the store again with the present"
            << " extractor (resimExtract writes " << table << " when the source's div scheme needs it)," << nl
            << "    or choose the former approximation, for comparisons: PIMPLE { rimOutflowCorrection full; }." << exit(FatalError);
    }

    const std::vector<double>& frame(const fileName& pdir, const std::vector<std::string>& names, const label i, const label nS)
    {
        auto it = cache.find(i);
        if (it != cache.end()) return it->second;
        if (cache.size() >= 8) cache.erase(cache.begin());
        std::vector<double>& g = cache[i];
        size_t cnt = 0;
        const fileName f = pdir/names[i]/table;
        if (!resimRimScheme::readDoubles(f, nc, g, cnt) || label(cnt) != nS)
        {
            FatalErrorInFunction << "resimInternalFace: cannot read the neighbour-gradient table " << f << " (" << label(cnt)
                << " of " << nS << " faces)" << exit(FatalError);
        }
        return g;
    }

    //- the table at time t per source face (nS*nc doubles)
    void at
    (
        const fileName& pdir, const std::vector<scalar>& times, const std::vector<std::string>& names,
        scalar t, const scalar halfDt, const bool allowTimeInterpolation, const bool cubic, crFn cr,
        const label nS, std::vector<double>& out
    )
    {
        if (t > times.back() && t - times.back() <= halfDt) t = times.back();
        if (t < times.front() && times.front() - t <= halfDt) t = times.front();
        const label N = times.size();
        label i1 = -1, i2 = -1;
        for (label i = 0; i < N; ++i)
        {
            if (times[i] <= t) i1 = i;
            if (i2 < 0 && times[i] >= t) i2 = i;
        }
        if (i1 < 0 || i2 < 0)
        {
            FatalErrorInFunction << "resimInternalFace: time " << t << " outside the frames of " << table << exit(FatalError);
        }
        if (i1 == i2) { out = frame(pdir, names, i1, nS); return; }
        if (!allowTimeInterpolation)
        {
            FatalErrorInFunction << "resimInternalFace: time " << t << " is not a frame and allowTimeInterpolation is off" << exit(FatalError);
        }
        const label i0 = max(i1 - 1, label(0)), i3 = min(i2 + 1, N - 1);
        const scalar t1 = times[i1], t2 = times[i2];
        const bool cub = cubic && (i0 != i1) && (i2 != i3);
        const scalar alpha = (t - t1)/(t2 - t1 + SMALL);
        // (copies: the cache may evict a frame while the others are read)
        const std::vector<double> f1(frame(pdir, names, i1, nS)), f2(frame(pdir, names, i2, nS));
        out.resize(f1.size());
        if (cub)
        {
            const std::vector<double> f0(frame(pdir, names, i0, nS)), f3(frame(pdir, names, i3, nS));
            const scalar t0 = times[i0], t3 = times[i3];
            for (size_t a = 0; a < out.size(); ++a) out[a] = cr(f0[a], f1[a], f2[a], f3[a], t0, t1, t2, t3, t);
        }
        else
        {
            for (size_t a = 0; a < out.size(); ++a) out[a] = (1.0 - alpha)*f1[a] + alpha*f2[a];
        }
    }
};

} // End namespace Foam

#endif
