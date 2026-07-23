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

// Catmull-Rom-interpolated ghost cell overwrite for phase-2 sparse-N reads.
//
// When source dumps every N steps (perIterationGhostInterval N), this reader
// scans the available time directories in ghostPerIterDir, picks the 4
// bracketing times around current runTime, reads ghost data at each, and
// interpolates per-cell-component using centripetal Catmull-Rom (matches
// spaceTimeWindowFvPatchField's implementation).
//
// Endpoint handling: if fewer than 4 points are available (start or end of
// window), falls back to linear interpolation between the 2 nearest points.
// If only 1 point is available, uses exact value (no interpolation).
//
// Activation: set `ghostTimeInterpolation cubic` in fvSolution PIMPLE block.
// If absent or set to `exact`, this header is a no-op and the existing
// overwriteGhostCells.H exact-step path runs (preserves bit-exact behaviour).
//
// IMPORTANT: This reader uses pimple_<iterNum> sub-directories matching the
// writer's naming. For mode 2 (per-iter ghost mode), 4 time dirs are scanned
// at pimple_<currentIter>. For standard mode (no per-iter subdir), 4 time
// dirs are scanned at the time level directly.
//
// Note: this is the READ side only. The WRITER (source-side) gates by
// perIterationGhostInterval N in pimpleFoamPrecise.C — only step indices
// (timeIndex - startTimeIndex) % N == 0 produce dumps. The READER doesn't
// need to know N; it just finds whatever dumps exist on disk.

{
    const word ghostTimeInterp = pimple.dict()
        .getOrDefault<word>("ghostTimeInterpolation", "exact");

    if (ghostTimeInterp != "exact" && ghostCells.size() > 0)
    {
        // The 4 bracketing times around current time
        scalar tNow = runTime.value();

        // Scan ghostPerIterDir for time directories (numeric names only)
        fileName scanBase = ghostPerIterDir;
        wordList timeDirs;
        if (isDir(scanBase))
        {
            fileNameList allDirs = readDir(scanBase, fileName::DIRECTORY);
            DynamicList<word> numericDirs;
            forAll(allDirs, di)
            {
                const fileName& d = allDirs[di];
                scalar v;
                if (readScalar(d, v))
                {
                    numericDirs.append(d);
                }
            }
            timeDirs.transfer(numericDirs);
        }

        if (timeDirs.size() == 0)
        {
            WarningInFunction
                << "ghostTimeInterpolation=" << ghostTimeInterp
                << " but no time directories under "
                << scanBase
                << ".  Falling back to exact-step (no interp)."
                << endl;
        }
        else
        {
            // Sort time directories by numeric time
            scalarList timeVals(timeDirs.size());
            forAll(timeDirs, ti)
            {
                readScalar(timeDirs[ti], timeVals[ti]);
            }
            labelList sortIdx = Foam::sortedOrder(timeVals);
            scalarList sortedTimes(timeVals.size());
            wordList sortedDirs(timeDirs.size());
            forAll(sortIdx, i)
            {
                sortedTimes[i] = timeVals[sortIdx[i]];
                sortedDirs[i] = timeDirs[sortIdx[i]];
            }

            // Find the bracket: largest i1 with sortedTimes[i1] <= tNow
            //                    smallest i2 with sortedTimes[i2] >= tNow
            label i1 = -1, i2 = -1;
            forAll(sortedTimes, i)
            {
                if (sortedTimes[i] <= tNow + SMALL)
                {
                    i1 = i;
                }
                if (i2 < 0 && sortedTimes[i] >= tNow - SMALL)
                {
                    i2 = i;
                }
            }

            if (i1 < 0) i1 = 0;
            if (i2 < 0) i2 = sortedTimes.size() - 1;
            if (i2 < i1) i2 = i1;

            // Decide interpolation order based on available points
            label i0 = (i1 > 0) ? (i1 - 1) : i1;
            label i3 = (i2 < sortedTimes.size() - 1) ? (i2 + 1) : i2;

            // Helper to read a scalar or vector field from a given time dir
            // at the current PIMPLE iter subdirectory.  Use the same
            // pimple_N basename as currentGhostDir (set by surrounding code:
            // pimple_{corr-1} at pre-UEqn site, pimple_{corr} at post-pEqn
            // site).  Previously hardcoded corr()-1 here, which produced
            // pimple_0 at post-pEqn iter 1 → read failure → NaN cascade.
            auto iterSubdir = [&](const word& timeDir) -> fileName
            {
                fileName d = scanBase / timeDir;
                if (perIterationGhost)
                {
                    d = d / currentGhostDir.name();
                }
                return d;
            };

            auto readVec = [&](const word& timeDir, const word& fld) -> vectorField
            {
                IFstream is(iterSubdir(timeDir) / fld);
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

            auto readSca = [&](const word& timeDir, const word& fld) -> scalarField
            {
                IFstream is(iterSubdir(timeDir) / fld);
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

            // Centripetal Catmull-Rom evaluation (ported from
            // spaceTimeWindowFvPatchField.C; see Barry-Goldman 1988).
            // Returns interpolated value at t given 4 samples at t0..t3.
            auto crSca = [&](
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

            // Per-component cubic interpolation for vector
            auto crVec = [&](
                const vector& p0, const vector& p1,
                const vector& p2, const vector& p3,
                scalar t0, scalar t1, scalar t2, scalar t3, scalar t
            ) -> vector
            {
                return vector(
                    crSca(p0.x(), p1.x(), p2.x(), p3.x(),
                          t0, t1, t2, t3, t),
                    crSca(p0.y(), p1.y(), p2.y(), p3.y(),
                          t0, t1, t2, t3, t),
                    crSca(p0.z(), p1.z(), p2.z(), p3.z(),
                          t0, t1, t2, t3, t)
                );
            };

            // Linear fallback (for endpoints with <4 points)
            auto linSca = [](scalar a, scalar b,
                             scalar ta, scalar tb, scalar t) -> scalar
            {
                if (Foam::mag(tb - ta) < SMALL) return a;
                scalar alpha = (t - ta) / (tb - ta);
                return a*(1.0 - alpha) + b*alpha;
            };

            auto linVec = [](const vector& a, const vector& b,
                             scalar ta, scalar tb, scalar t) -> vector
            {
                if (Foam::mag(tb - ta) < SMALL) return a;
                scalar alpha = (t - ta) / (tb - ta);
                return a*(1.0 - alpha) + b*alpha;
            };

            // Read U at the 4 bracketing times and interpolate
            const word& t0d = sortedDirs[i0];
            const word& t1d = sortedDirs[i1];
            const word& t2d = sortedDirs[i2];
            const word& t3d = sortedDirs[i3];
            const scalar t0 = sortedTimes[i0];
            const scalar t1 = sortedTimes[i1];
            const scalar t2 = sortedTimes[i2];
            const scalar t3 = sortedTimes[i3];

            const bool haveCubic =
                (ghostTimeInterp == "cubic")
             && (i0 != i1) && (i2 != i3);

            // Apply to U — gated on bitExactGhostOverwrite (clean mode-2
            // skips U overwrite; HbyA + local pEqn produce continuity-
            // consistent ghost U).
            if (bitExactGhostOverwrite)
            {
                vectorField gU0 = readVec(t0d, "U");
                vectorField gU1 = readVec(t1d, "U");
                vectorField gU2 = readVec(t2d, "U");
                vectorField gU3 = readVec(t3d, "U");
                if (gU1.size() > 0 && gU2.size() > 0)
                {
                    forAll(ghostCells, i)
                    {
                        const label ix = ghostDataIndex[i];
                        if (haveCubic)
                        {
                            U[ghostCells[i]] = crVec(
                                gU0[ix], gU1[ix], gU2[ix], gU3[ix],
                                t0, t1, t2, t3, tNow
                            );
                        }
                        else
                        {
                            U[ghostCells[i]] = linVec(
                                gU1[ix], gU2[ix],
                                t1, t2, tNow
                            );
                        }
                    }
                }
                else
                {
                    WarningInFunction
                        << "Ghost U missing for interp at one of "
                        << t0d << ", " << t1d << ", " << t2d << ", "
                        << t3d << endl;
                }
            }

            // Apply to p
            {
                scalarField gP0 = readSca(t0d, "p");
                scalarField gP1 = readSca(t1d, "p");
                scalarField gP2 = readSca(t2d, "p");
                scalarField gP3 = readSca(t3d, "p");
                if (gP1.size() > 0 && gP2.size() > 0)
                {
                    forAll(ghostCells, i)
                    {
                        const label ix = ghostDataIndex[i];
                        if (haveCubic)
                        {
                            p[ghostCells[i]] = crSca(
                                gP0[ix], gP1[ix], gP2[ix], gP3[ix],
                                t0, t1, t2, t3, tNow
                            );
                        }
                        else
                        {
                            p[ghostCells[i]] = linSca(
                                gP1[ix], gP2[ix],
                                t1, t2, tNow
                            );
                        }
                    }
                }
            }

        }
    }

    // PARALLEL FIX 2026-05-31: collective MPI op must run on every rank,
    // not just those whose partition has ghost cells. Mirror of the fix in
    // overwriteGhostCells.H. Only fires when ghostTimeInterpolation != exact.
    if (pimple.dict().getOrDefault<word>("ghostTimeInterpolation", "exact")
        != "exact")
    {
        U.correctBoundaryConditions();
        p.correctBoundaryConditions();
    }
}
