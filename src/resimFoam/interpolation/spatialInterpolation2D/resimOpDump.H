/*---------------------------------------------------------------------------*\
  resimFoam -- resimOpDump: the operator-by-operator dump of a replay step
  (2026-11-18, mode-3 window replay).

  With the environment variable RESIM_OPDUMP=<directory>, pimpleFoamPrecise
  writes, on the first
  RESIM_OPDUMP_STEPS time steps of the run (default 1) and in the first outer
  iteration, every intermediate array of the step under the same name:

      <directory>/s<step>.c<corrector>.<name>.bin      raw doubles
      <directory>/index.txt                            "<file> <count>" in the order of writing

  corrector 0 is the momentum part, 1, 2, ... the pressure correctors, 99 the
  turbulence part.  Volume fields: <name>.i (cells) and <name>.b (all boundary
  faces in patch order); face fields: <name>.i (internal faces) and <name>.b;
  matrices: <name>.lower / .upper / .diag / .source / .IC / .BC (internalCoeffs
  and boundaryCoeffs flattened in patch order).  Two dumps are compared file by
  file (tools: refine4-opcmp.py); the first name that differs is the first
  operator where the two solvers part.

  Nothing is written, and nothing is computed, without the variable.
\*---------------------------------------------------------------------------*/

#ifndef resimOpDump_H
#define resimOpDump_H

#include <cstdlib>
#include <fstream>
#include <string>
#include "volFields.H"
#include "surfaceFields.H"
#include "fvMatrix.H"
#include "OSspecific.H"

namespace Foam
{
namespace resimOpDump
{

inline const char* dir()
{
    static const char* d = std::getenv("RESIM_OPDUMP");
    return d;
}

inline label lastStep()
{
    static const label n = std::getenv("RESIM_OPDUMP_STEPS") ? label(std::atoi(std::getenv("RESIM_OPDUMP_STEPS"))) : 1;
    return n;
}

//- true on the steps that are dumped (step = 1 for the first step of the run)
inline bool on(const label step)
{
    return dir() && step >= 1 && step <= lastStep();
}

inline void raw(const label step, const label corr, const std::string& name, const double* d, const size_t n)
{
    static bool made = false;
    if (!made) { mkDir(fileName(dir())); made = true; }
    const std::string fn = "s" + std::to_string(step) + ".c" + std::to_string(corr) + "." + name + ".bin";
    {
        std::ofstream os((std::string(dir()) + "/" + fn).c_str(), std::ios::binary);
        if (n) os.write(reinterpret_cast<const char*>(d), std::streamsize(n*sizeof(double)));
    }
    std::ofstream ix((std::string(dir()) + "/index.txt").c_str(), std::ios::app);
    ix << fn << ' ' << n << '\n';
}

template<class Type>
inline void field(const label step, const label corr, const std::string& name, const UList<Type>& f)
{
    raw(step, corr, name, reinterpret_cast<const double*>(f.cdata()), size_t(f.size())*pTraits<Type>::nComponents);
}

//- the boundary values of all patches, flattened in patch order
template<class Type, template<class> class PatchField, class GeoMesh>
inline void geo
(
    const label step, const label corr, const std::string& name,
    const GeometricField<Type, PatchField, GeoMesh>& f
)
{
    field(step, corr, name + ".i", f.primitiveField());
    label nb = 0;
    forAll(f.boundaryField(), patchi) nb += f.boundaryField()[patchi].size();
    Field<Type> b(nb);
    nb = 0;
    forAll(f.boundaryField(), patchi)
    {
        const Field<Type>& pf = f.boundaryField()[patchi];
        forAll(pf, i) b[nb++] = pf[i];
    }
    field(step, corr, name + ".b", b);
}

template<class Type>
inline void coeffs(const label step, const label corr, const std::string& name, const FieldField<Field, Type>& ff)
{
    label nb = 0;
    forAll(ff, patchi) nb += ff[patchi].size();
    Field<Type> b(nb);
    nb = 0;
    forAll(ff, patchi) { const Field<Type>& pf = ff[patchi]; forAll(pf, i) b[nb++] = pf[i]; }
    field(step, corr, name, b);
}

//- (const access only: lower() of a symmetric matrix returns its upper)
template<class Type>
inline void matrix(const label step, const label corr, const std::string& name, const fvMatrix<Type>& M)
{
    if (M.hasUpper() || M.hasLower())
    {
        field(step, corr, name + ".lower", M.lower());
        field(step, corr, name + ".upper", M.upper());
    }
    if (M.hasDiag()) field(step, corr, name + ".diag", M.diag());
    field(step, corr, name + ".source", M.source());
    coeffs(step, corr, name + ".IC", M.internalCoeffs());
    coeffs(step, corr, name + ".BC", M.boundaryCoeffs());
}

} // End namespace resimOpDump
} // End namespace Foam

#endif
