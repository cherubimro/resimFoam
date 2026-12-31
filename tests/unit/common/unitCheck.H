/*---------------------------------------------------------------------------*\
  resimFoam unit tests -- the checks every test program shares.
    check(ok, what)                    a PASS / FAIL line, counted
    near(a, b, tol)                    |a - b| <= tol (max(1, |b|))
    throwsFatal(f)                     f() ends in FatalError / FatalIOError
                                       (thrown, not exited, for the test)
    unitSummary(name)                  "UNIT <name>: n passed, m failed";
                                       the exit code of main
\*---------------------------------------------------------------------------*/
#ifndef resimUnitCheck_H
#define resimUnitCheck_H

#include "error.H"
#include "IOstreams.H"
#include <cmath>
#include <string>

namespace resimUnit
{

inline int& nPass() { static int n = 0; return n; }
inline int& nFail() { static int n = 0; return n; }

inline void check(const bool ok, const std::string& what)
{
    if (ok) { ++nPass(); Foam::Info<< "  PASS: " << what.c_str() << Foam::endl; }
    else { ++nFail(); Foam::Info<< "  FAIL: " << what.c_str() << Foam::endl; }
}

inline bool near(const double a, const double b, const double tol)
{
    return std::fabs(a - b) <= tol*std::fmax(1.0, std::fabs(b));
}

template<class F>
bool throwsFatal(F f)
{
    const bool a = Foam::FatalError.throwing(true);
    const bool b = Foam::FatalIOError.throwing(true);
    bool thrown = false;
    try { f(); }
    catch (const Foam::error&) { thrown = true; }
    Foam::FatalError.throwing(a);
    Foam::FatalIOError.throwing(b);
    return thrown;
}

inline int unitSummary(const char* name)
{
    Foam::Info<< "UNIT " << name << ": " << nPass() << " passed, " << nFail() << " failed" << Foam::endl;
    return nFail() ? 1 : 0;
}

inline std::string num(const double x)
{
    char b[64]; std::snprintf(b, sizeof(b), "%.3e", x); return b;
}

} // namespace resimUnit

#endif
