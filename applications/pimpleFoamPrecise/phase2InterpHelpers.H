/*---------------------------------------------------------------------------*\
  =========                 |
  \\      /  F ield         | resimFoam: 4D simulation-window reconstruction
   \\    /   O peration     | built on OpenFOAM
    \\  /    A nd           | https://dev.cs.upt.ro/alin.anton/resimFoam
     \\/     M anipulation  |
-------------------------------------------------------------------------------
    Copyright (C) 2024-2026 Alin-Adrian Anton <alin.anton@upt.ro>
-------------------------------------------------------------------------------
License
    This file is part of resimFoam, which builds on OpenFOAM.

    resimFoam is free software: you can redistribute it and/or modify it
    under the terms of the GNU General Public License as published by
    the Free Software Foundation, either version 3 of the License, or
    (at your option) any later version.

    resimFoam is distributed in the hope that it will be useful, but
    WITHOUT ANY WARRANTY; without even the implied warranty of
    MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the GNU
    General Public License for more details.

    You should have received a copy of the GNU General Public License
    along with resimFoam.  If not, see <http://www.gnu.org/licenses/>.

\*---------------------------------------------------------------------------*/

// Phase-2 mode-2 helper lambdas for Catmull-Rom interpolation of per-iter
// ghost data from sparse-N dumps.  Lifted to time-loop scope so they're
// callable from multiple sites:
//   - overwriteGhostCellsInterp.H (outer-loop ghost overwrite)
//   - pEqn.H (HbyA, rAU, p mid-pEqn reads)
//   - any future call site that needs to read ghost data with time-interp
//     fallback when the exact-step file doesn't exist
//
// USAGE
//   At each call site, set up these locals:
//     - bool interpEnabled  (= ghostTimeInterp != "exact")
//     - fileName scanBase   (= ghostBasePath)
//     - word iterSubdir     (= currentGhostDir.name() = "pimple_N")
//     - scalar tNow         (= runTime.value())
//   Then call:
//     vectorField gV(N);   phase2InterpVec(scanBase, iterSubdir, "U", tNow, gV);
//     scalarField gS(N);   phase2InterpSca(scanBase, iterSubdir, "p", tNow, gS);
//   Both return bool: true if a valid bracket was found and gV/gS populated,
//   false if no time dirs available (caller falls back to legacy warning).
//
// CACHING
// None.  Each call rescans time dirs and reads bracket files.  At N=10 with
// 8 PIMPLE iters per step that's 8 rescans per step × ~4 file reads each.
// Disk-light; if it becomes a bottleneck, add a static cache keyed on
// (tNow, fieldName).

// Centripetal Catmull-Rom evaluation (ported from
// spaceTimeWindowFvPatchField.C; Barry & Goldman 1988).
auto phase2_crSca = [](
    scalar p0, scalar p1, scalar p2, scalar p3,
    scalar t0, scalar t1, scalar t2, scalar t3, scalar t
) -> scalar
{
    const scalar dt01 = Foam::sqrt(Foam::mag(t1 - t0));
    const scalar dt12 = Foam::sqrt(Foam::mag(t2 - t1));
    const scalar dt23 = Foam::sqrt(Foam::mag(t3 - t2));
    const scalar eps = SMALL;
    const scalar k0 = 0.0;
    const scalar k1 = k0 + Foam::max(dt01, eps);
    const scalar k2 = k1 + Foam::max(dt12, eps);
    const scalar k3 = k2 + Foam::max(dt23, eps);
    const scalar alpha = (t - t1) / (t2 - t1 + eps);
    const scalar u = k1 + alpha * (k2 - k1);
    const scalar A1 = (k1 - u)/(k1 - k0 + eps) * p0
                    + (u - k0)/(k1 - k0 + eps) * p1;
    const scalar A2 = (k2 - u)/(k2 - k1 + eps) * p1
                    + (u - k1)/(k2 - k1 + eps) * p2;
    const scalar A3 = (k3 - u)/(k3 - k2 + eps) * p2
                    + (u - k2)/(k3 - k2 + eps) * p3;
    const scalar B1 = (k2 - u)/(k2 - k0 + eps) * A1
                    + (u - k0)/(k2 - k0 + eps) * A2;
    const scalar B2 = (k3 - u)/(k3 - k1 + eps) * A2
                    + (u - k1)/(k3 - k1 + eps) * A3;
    return (k2 - u)/(k2 - k1 + eps) * B1
         + (u - k1)/(k2 - k1 + eps) * B2;
};

// Per-component cubic for vectors
auto phase2_crVec = [&phase2_crSca](
    const vector& p0, const vector& p1,
    const vector& p2, const vector& p3,
    scalar t0, scalar t1, scalar t2, scalar t3, scalar t
) -> vector
{
    return vector(
        phase2_crSca(p0.x(), p1.x(), p2.x(), p3.x(), t0, t1, t2, t3, t),
        phase2_crSca(p0.y(), p1.y(), p2.y(), p3.y(), t0, t1, t2, t3, t),
        phase2_crSca(p0.z(), p1.z(), p2.z(), p3.z(), t0, t1, t2, t3, t)
    );
};

// Linear fallback for endpoints (when haveCubic == false)
auto phase2_linSca = [](scalar a, scalar b,
                       scalar ta, scalar tb, scalar t) -> scalar
{
    if (Foam::mag(tb - ta) < SMALL) return a;
    scalar alpha = (t - ta) / (tb - ta);
    return a*(1.0 - alpha) + b*alpha;
};

auto phase2_linVec = [](const vector& a, const vector& b,
                       scalar ta, scalar tb, scalar t) -> vector
{
    if (Foam::mag(tb - ta) < SMALL) return a;
    scalar alpha = (t - ta) / (tb - ta);
    return a*(1.0 - alpha) + b*alpha;
};

// Scan ghostBasePath for available time dirs (numeric names), return sorted.
// Output: (sortedTimes, sortedDirs) parallel arrays.
auto phase2_scanTimeDirs = [](
    const fileName& scanBase,
    scalarList& outTimes,
    wordList& outDirs
) -> bool
{
    if (!isDir(scanBase))
    {
        outTimes.clear();
        outDirs.clear();
        return false;
    }
    fileNameList allDirs = readDir(scanBase, fileName::DIRECTORY);
    DynamicList<word> numericDirs;
    DynamicList<scalar> numericTimes;
    forAll(allDirs, di)
    {
        const fileName& d = allDirs[di];
        scalar v;
        if (readScalar(d, v))
        {
            numericDirs.append(d);
            numericTimes.append(v);
        }
    }
    if (numericDirs.empty())
    {
        outTimes.clear();
        outDirs.clear();
        return false;
    }
    labelList sortIdx = Foam::sortedOrder(numericTimes);
    outTimes.setSize(numericTimes.size());
    outDirs.setSize(numericDirs.size());
    forAll(sortIdx, i)
    {
        outTimes[i] = numericTimes[sortIdx[i]];
        outDirs[i] = numericDirs[sortIdx[i]];
    }
    return true;
};

// Bracket selection: given sorted dump times and tNow, return (i0,i1,i2,i3)
// with i1=largest index ≤ tNow (clamped to 0), i2=smallest ≥ tNow (clamped
// to last), i0/i3 clamped to valid range.
auto phase2_findBracket = [](
    const scalarList& sortedTimes,
    scalar tNow,
    label& i0, label& i1, label& i2, label& i3
) -> void
{
    i1 = -1; i2 = -1;
    forAll(sortedTimes, i)
    {
        if (sortedTimes[i] <= tNow + SMALL)
            i1 = i;
        if (i2 < 0 && sortedTimes[i] >= tNow - SMALL)
            i2 = i;
    }
    if (i1 < 0) i1 = 0;
    if (i2 < 0) i2 = sortedTimes.size() - 1;
    if (i2 < i1) i2 = i1;
    i0 = (i1 > 0) ? (i1 - 1) : i1;
    i3 = (i2 < sortedTimes.size() - 1) ? (i2 + 1) : i2;
};

// Read a binary or ASCII OpenFOAM scalarField from a file path.  Returns
// empty if file missing or unreadable.
auto phase2_readSca = [](const fileName& path) -> scalarField
{
    IFstream is(path);
    if (!is.good()) return scalarField();
    token t(is);
    if (t.isWord() && t.wordToken() == "FoamFile")
    {
        dictionary h(is);
        word f = h.getOrDefault<word>("format", "ascii");
        if (f == "binary") is.format(IOstreamOption::BINARY);
    }
    else
    {
        is.putBack(t);
    }
    return scalarField(is);
};

auto phase2_readVec = [](const fileName& path) -> vectorField
{
    IFstream is(path);
    if (!is.good()) return vectorField();
    token t(is);
    if (t.isWord() && t.wordToken() == "FoamFile")
    {
        dictionary h(is);
        word f = h.getOrDefault<word>("format", "ascii");
        if (f == "binary") is.format(IOstreamOption::BINARY);
    }
    else
    {
        is.putBack(t);
    }
    return vectorField(is);
};

// Top-level scalar interpolation: scan time dirs, get bracket, do
// Catmull-Rom (or linear at edges), populate out.
// Returns true if interp succeeded (out has values).  Returns false if no
// time dirs available or all reads failed (caller should fall back).
auto phase2_interpSca = [
    &phase2_scanTimeDirs, &phase2_findBracket,
    &phase2_readSca, &phase2_crSca, &phase2_linSca
](
    const fileName& scanBase,
    const word& iterSubdir,
    const word& fieldName,
    scalar tNow,
    scalarField& out
) -> bool
{
    scalarList sortedTimes;
    wordList sortedDirs;
    if (!phase2_scanTimeDirs(scanBase, sortedTimes, sortedDirs))
        return false;

    label i0, i1, i2, i3;
    phase2_findBracket(sortedTimes, tNow, i0, i1, i2, i3);

    scalarField g0 = phase2_readSca(scanBase / sortedDirs[i0] / iterSubdir / fieldName);
    scalarField g1 = phase2_readSca(scanBase / sortedDirs[i1] / iterSubdir / fieldName);
    scalarField g2 = phase2_readSca(scanBase / sortedDirs[i2] / iterSubdir / fieldName);
    scalarField g3 = phase2_readSca(scanBase / sortedDirs[i3] / iterSubdir / fieldName);

    if (g1.size() == 0 || g2.size() == 0)
        return false;

    const scalar t0 = sortedTimes[i0];
    const scalar t1 = sortedTimes[i1];
    const scalar t2 = sortedTimes[i2];
    const scalar t3 = sortedTimes[i3];
    const bool haveCubic = (i0 != i1) && (i2 != i3)
                        && (g0.size() > 0) && (g3.size() > 0);

    const label N = g1.size();
    out.setSize(N);
    for (label i = 0; i < N; i++)
    {
        if (haveCubic)
        {
            out[i] = phase2_crSca(
                g0[i], g1[i], g2[i], g3[i],
                t0, t1, t2, t3, tNow
            );
        }
        else
        {
            out[i] = phase2_linSca(g1[i], g2[i], t1, t2, tNow);
        }
    }
    return true;
};

// Top-level vector interpolation
auto phase2_interpVec = [
    &phase2_scanTimeDirs, &phase2_findBracket,
    &phase2_readVec, &phase2_crVec, &phase2_linVec
](
    const fileName& scanBase,
    const word& iterSubdir,
    const word& fieldName,
    scalar tNow,
    vectorField& out
) -> bool
{
    scalarList sortedTimes;
    wordList sortedDirs;
    if (!phase2_scanTimeDirs(scanBase, sortedTimes, sortedDirs))
        return false;

    label i0, i1, i2, i3;
    phase2_findBracket(sortedTimes, tNow, i0, i1, i2, i3);

    vectorField g0 = phase2_readVec(scanBase / sortedDirs[i0] / iterSubdir / fieldName);
    vectorField g1 = phase2_readVec(scanBase / sortedDirs[i1] / iterSubdir / fieldName);
    vectorField g2 = phase2_readVec(scanBase / sortedDirs[i2] / iterSubdir / fieldName);
    vectorField g3 = phase2_readVec(scanBase / sortedDirs[i3] / iterSubdir / fieldName);

    if (g1.size() == 0 || g2.size() == 0)
        return false;

    const scalar t0 = sortedTimes[i0];
    const scalar t1 = sortedTimes[i1];
    const scalar t2 = sortedTimes[i2];
    const scalar t3 = sortedTimes[i3];
    const bool haveCubic = (i0 != i1) && (i2 != i3)
                        && (g0.size() > 0) && (g3.size() > 0);

    const label N = g1.size();
    out.setSize(N);
    for (label i = 0; i < N; i++)
    {
        if (haveCubic)
        {
            out[i] = phase2_crVec(
                g0[i], g1[i], g2[i], g3[i],
                t0, t1, t2, t3, tNow
            );
        }
        else
        {
            out[i] = phase2_linVec(g1[i], g2[i], t1, t2, tNow);
        }
    }
    return true;
};
