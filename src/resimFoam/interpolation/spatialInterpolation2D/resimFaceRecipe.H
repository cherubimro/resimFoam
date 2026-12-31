/*---------------------------------------------------------------------------*\
  =========                 |
  \\      /  F ield         | resimFoam: 4D simulation-window reconstruction
   \\    /   O peration     | built on OpenFOAM
    \\  /    A nd           |
     \\/     M anipulation  |
-------------------------------------------------------------------------------
License
    GPL v3 or later (as libresimFoam).

Class
    Foam::resimFaceRecipe

Description
    resimFoam v1.2: the spatial recipe of resimWindowRecipe (the
    "surface" method and the rotation of the store's points) for the rim
    conditions of resimFoam v1.1 -- resimValue (also with variant C),
    resimPressure and the 'resim' tables -- on a window whose mesh is finer
    or coarser than the source (resimInit -refineLevel / -coarsenLevel), or
    decomposed.

    resimFoam v1.1 maps the store's tables onto such a patch with
    spatialInterpolation2D: the six faces of an axis-aligned box, the store's
    points taken where they were written.  That is right for a FIXED box and
    nothing else: on a window that ROTATES (a dynamic mesh) or CO-ROTATES
    (constant/corotFrameProperties, a static mesh at the start position) the
    store's points are at the angle of the time they were written
    (oldInternalFaces/pointsTime) and the rim is not a box.

    Boundary entry (resimValue, resimPressure, resim):

        spatialRecipe   auto;     // auto | box | surface

      box      spatialInterpolation2D, as resimFoam v1.1;
      surface  resimWindowRecipe, method surfaceFaces (one layer: the tables
               of these conditions are face tables), the store's points
               turned first to the position of the window mesh
               (rotationFromCase: dynamicMeshDict, or corotFrameProperties);
      auto     (default) surface when the window rotates or co-rotates, box
               otherwise -- a fixed window keeps the v1.1 path bit for bit.

    controlDict resimLegacy true: always box (resimFoam v1.1).

    Guard (not with resimLegacy): tables with another number of faces than
    the patch (summed over the processes) are accepted only when the window's
    controlDict has resimWindowResolution (written by resimInit -refineLevel /
    -coarsenLevel); otherwise the run stops -- the patch is not the store's
    window (resimFoam v1.1 mapped the tables onto it in silence).

        spatialRecipeLimiter  true;   // default: true for scalar tables of
                                      // resimValue / resim (k, omega, nut),
                                      // false for vectors and for resimPressure

    The limiter clamps a row's value to the smallest and the largest of the
    source values the row uses (the weights of a linear fit can be negative
    beside an edge: a transported positive quantity must stay positive).

    The rows are built once, at the first table that has another size than
    the patch: they do not change in time (the window faces and the store's
    faces turn together).  Several processes: the rows are built on the
    window faces of all processes (buildFromStoreParallel), so a decomposed
    rotating window gets, face by face, the rows of the undecomposed one.

    Header-only.

\*---------------------------------------------------------------------------*/

#ifndef resimFaceRecipe_H
#define resimFaceRecipe_H

#include "resimWindowRecipe.H"
#include "resimLegacy.H"
#include "fvPatch.H"
#include "fvMesh.H"
#include "Field.H"
#include "pTraits.H"
#include "Switch.H"
#include "messageStream.H"

namespace Foam
{

class resimFaceRecipe
{
    // settings (copied with the patch field)
    word method_{"auto"};
    bool bounded_ = false;
    bool boundedDefault_ = false;

    // state (rebuilt on demand by every copy)
    resimWindowRecipe r_;
    bool tried_ = false;
    bool use_ = false;

    //- every face of the patch (all processes) axis-aligned and on a face of the patch's bounding box
    static bool isAxisBoxGlobal(const vectorField& tgt, const vectorField& tgtSf)
    {
        point lo(GREAT, GREAT, GREAT), hi(-GREAT, -GREAT, -GREAT);
        forAll(tgt, i) { lo = min(lo, tgt[i]); hi = max(hi, tgt[i]); }
        reduce(lo, minOp<point>());
        reduce(hi, maxOp<point>());
        const scalar tol = 1e-6*max(mag(hi - lo), SMALL);
        bool box = true;
        forAll(tgt, i)
        {
            const scalar a = mag(tgtSf[i]);
            int c = 0;
            for (int k = 1; k < 3; ++k) if (mag(tgtSf[i][k]) > mag(tgtSf[i][c])) c = k;
            if (mag(tgtSf[i][c]) < (1 - 1e-8)*a) { box = false; break; }
            const scalar x = tgt[i][c];
            if (mag(x - lo[c]) > tol && mag(x - hi[c]) > tol) { box = false; break; }
        }
        reduce(box, andOp<bool>());
        return box;
    }

public:

    resimFaceRecipe() = default;

    //- From the boundary entry; boundedDefault: the limiter when spatialRecipeLimiter is absent
    resimFaceRecipe(const dictionary& dict, const bool boundedDefault)
    :
        method_(dict.getOrDefault<word>("spatialRecipe", "auto")),
        bounded_(dict.getOrDefault<Switch>("spatialRecipeLimiter", Switch(boundedDefault))),
        boundedDefault_(boundedDefault)
    {
        if (method_ != "auto" && method_ != "box" && method_ != "surface")
        {
            FatalIOErrorInFunction(dict) << "spatialRecipe " << method_ << " (auto, box, surface)" << exit(FatalIOError);
        }
    }

    //- The settings only: a copy of a patch field builds its own rows when it needs them
    resimFaceRecipe(const resimFaceRecipe& o)
    :
        method_(o.method_),
        bounded_(o.bounded_),
        boundedDefault_(o.boundedDefault_)
    {}

    resimFaceRecipe& operator=(const resimFaceRecipe& o)
    {
        if (this != &o)
        {
            method_ = o.method_; bounded_ = o.bounded_; boundedDefault_ = o.boundedDefault_;
            r_ = resimWindowRecipe(); tried_ = false; use_ = false;
        }
        return *this;
    }

    //- Forget the rows (the patch was mapped or the mesh changed)
    void clear()
    {
        r_ = resimWindowRecipe(); tried_ = false; use_ = false;
    }

    //- True when the tables of this patch go through the rows below (decided once)
    bool use() const noexcept { return use_; }

    bool tried() const noexcept { return tried_; }

    const resimWindowRecipe& recipe() const noexcept { return r_; }

    //- Number of entries a store table must have
    label nSource() const noexcept { return r_.nSrc; }

    //- Decide once whether the tables of the patch go through the surface recipe, and build its rows.
    //  patchDir: <case>/<dataDir>/<patch>.  Returns use().
    bool init(const fvPatch& patch, const fileName& patchDir, const char* who)
    {
        if (tried_) return use_;
        tried_ = true;
        use_ = false;
        const fvMesh& mesh = patch.boundaryMesh().mesh();
        const Time& runTime = mesh.time();
        if (resimLegacy::on(runTime)) return false;
        if (!isFile(patchDir/"points")) return false;        // the v1.1 path reports the missing points file

        // The tables have another number of faces than the patch (all processes).  That is meant only on a window
        // made finer or coarser by resimInit, which then writes resimWindowResolution into the window's controlDict.
        // Otherwise the patch is not the store's window -- e.g. a cyclic patch cut on one side, whose unpaired faces
        // fvMeshSubset moved into this patch: resimFoam v1.1 mapped the tables onto it in silence (review analysis,
        // point 5).  Stop instead.
        {
            const label nStore = resimWindowRecipe::readPoints(patchDir/"points").size();
            const label nPatch = returnReduce(patch.size(), sumOp<label>());
            if (nStore != nPatch && !runTime.controlDict().found("resimWindowResolution"))
            {
                FatalErrorInFunction
                    << who << " on " << patch.name() << ": the store has " << nStore << " faces, the patch " << nPatch
                    << ", and the window's controlDict does not say that the window was refined or coarsened." << nl
                    << "    The patch is not the store's window (a cyclic patch cut on one side? another mesh?)." << nl
                    << "    A window made by resimInit -refineLevel / -coarsenLevel carries" << nl
                    << "        resimWindowResolution refined;   (or coarsened)" << nl
                    << "    in system/controlDict; add the entry (any word) if the window was refined by other means."
                    << exit(FatalError);
            }
        }
        if (method_ == "box") return false;

        const int rot = r_.rotationFromCase(mesh, patch.faceCells(), patchDir, Info.stream(), who);
        if (method_ == "auto" && rot == 0)
        {
            // a fixed window: resimFoam v1.1 (spatialInterpolation2D)
            return false;
        }
        const vectorField tgt(patch.Cf());
        const vectorField tgtSf(patch.Sf());
        if (rot == 0 && isAxisBoxGlobal(tgt, tgtSf))
        {
            Info<< who << " on " << patch.name() << ": spatialRecipe surface asked for a fixed axis-aligned box"
                << " (the v1.1 class spatialInterpolation2D is spatialRecipe box)" << endl;
        }
        // one layer: the tables of the v1.1 conditions are face tables
        r_.buildFromStoreParallel(patchDir, tgt, tgtSf, "surfaceFaces");
        if (!r_.active())
        {
            // one process and the store's faces are the window faces in the same order: nothing to do
            Info<< who << " on " << patch.name() << ": the store's faces are the window faces (no spatial recipe)" << endl;
            return false;
        }
        use_ = true;
        r_.report(Info.stream(), who);
        Info<< who << " on " << patch.name() << ": the tables go through the surface recipe"
            << (rot == 1 ? " (store points turned to the window position)" : "")
            << (rot == -1 ? " (store points NOT turned: no pointsTime in the store)" : "")
            << ", limiter " << (bounded_ ? "on" : "off") << endl;
        return true;
    }

    //- A store table (nSource() entries) onto the patch faces
    template<class Type>
    tmp<Field<Type>> interpolate(const Field<Type>& src) const
    {
        static_assert(sizeof(scalar) == sizeof(double), "resimFaceRecipe needs double-precision scalars");
        if (!use_)
        {
            FatalErrorInFunction << "resimFaceRecipe: no rows (init not called, or the v1.1 path applies)" << abort(FatalError);
        }
        if (src.size() != r_.nSrc)
        {
            FatalErrorInFunction << "resimFaceRecipe: a table of " << src.size() << " entries, the store's points list has "
                << r_.nSrc << exit(FatalError);
        }
        auto tout = tmp<Field<Type>>::New(r_.nTgt);
        if (r_.nTgt > 0)
        {
            resimWindowRecipe::applyRows
            (
                r_.rowStart, r_.idx, r_.w, r_.nTgt,
                reinterpret_cast<const double*>(src.cdata()),
                reinterpret_cast<double*>(tout.ref().data()),
                int(pTraits<Type>::nComponents), bounded_
            );
        }
        return tout;
    }

    //- A per-face constant of the store (a sign, a distance) copied from the parent source face
    tmp<scalarField> fromParent(const scalarField& src) const
    {
        if (!use_ || src.size() != r_.nSrc)
        {
            FatalErrorInFunction << "resimFaceRecipe: a per-face list of " << src.size() << " entries, the store has "
                << r_.nSrc << " faces" << exit(FatalError);
        }
        auto tout = tmp<scalarField>::New(r_.nTgt);
        if (r_.nTgt > 0) r_.copyFromParent(src.cdata(), tout.ref().data(), 1);
        return tout;
    }

    void write(Ostream& os) const
    {
        os.writeEntryIfDifferent<word>("spatialRecipe", "auto", method_);
        if (bounded_ != boundedDefault_) os.writeEntry("spatialRecipeLimiter", Switch(bounded_));
    }
};

}

#endif
