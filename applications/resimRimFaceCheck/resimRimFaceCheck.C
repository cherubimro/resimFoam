/*---------------------------------------------------------------------------*\
  resimFoam -- resimRimFaceCheck (brief 5, 2026-11-19): the test of the exact
  outflow face value of the window rim (resimRimScheme.H) against the face
  value OpenFOAM's own convection scheme gives on the same face of the source.

    resimRimFaceCheck -source -fields "(U k omega)" -out src.txt
        in the SOURCE case, at its start time: for every internal face, the
        face value of div(phi,<field>)'s interpolation scheme (the library
        classes: fv::convectionScheme<Type>::interpolate) twice -- with a
        flux that makes the owner the upwind cell and with one that makes the
        neighbour the upwind cell.
        Line:  S <field> <Cf> <C_owner> <value, owner upwind> <value, neighbour upwind>

    resimRimFaceCheck -fields "(U k omega)" -out win.txt
        in the WINDOW case, at its start time: the fields are read, their
        boundary conditions evaluated (the rim value = the linear
        interpolation between the cell and the store's neighbour of that
        time), then every face of a resimInternalFace patch gives its outflow
        face value (rimOutflowValue: the window cell upwind, the neighbour of
        the start time from the store).
        Line:  W <field> <Cf> <C_P> <value>

    -faceFields "(p)" (with or without -fields; 2026-12-09): a scalar that
        no convection scheme carries (the pressure).  Its rim face enters the
        solver through the face value (the Gauss gradient) and the normal
        gradient (the Laplacian), so these two are written:
        source, every internal face: the interpolation interpolate(<field>)
        (interpolationSchemes) and snGrad (snGradSchemes, owner to
        neighbour);
        Line:  P <field> <Cf> <C_owner> <face value> <snGrad>
        window, every rim face: the evaluated boundary value and the
        boundary snGrad (outward, from the window cell).
        Line:  Q <field> <Cf> <C_P> <face value> <snGrad>

    -box "((x0 y0 z0) (x1 y1 z1))" (source, 2026-12-10): only the internal
        faces between a window cell and an outside cell, the window's cells
        selected as resimExtract does (all vertices inside the box), so
        that a source of millions of cells writes a few thousand lines.

    -mismatch (source, with -box, 2026-12-10): the scheme's face value with
        the REAL flux of the state (phi of the time directory) against the
        linear interpolation (the central value the store holds), on every
        cut face, for each of -fields.  The face is an outflow face of the
        window when the flux leaves the cell inside the box.
        Line:  M <field> <Cf> <outflow 1 / inflow 0> <|scheme - linear|> <|linear|>
        (the level-2 column of the scheme table for the reviewer: how far the
        scheme's face value is from the stored one, inflow and outflow apart.)

  tests/rim-face-cmp.py pairs the lines by face centre and takes, of the two
  source values, the one whose upwind cell is the window cell (for snGrad,
  the sign that points out of the window cell).  No solver is involved: the
  state need not have been produced with the scheme under test.
\*---------------------------------------------------------------------------*/

#include "fvCFD.H"
#include "convectionScheme.H"
#include "resimInternalFaceFvPatchScalarField.H"
#include "resimInternalFaceFvPatchVectorField.H"
#include <cstdio>
#include <memory>

using namespace Foam;

//- the window's cells as resimExtract selects them: all vertices of the cell inside the box
static bitSet insideCells(const fvMesh& mesh, const boundBox& bb)
{
    const pointField& pts = mesh.points();
    const faceList& fcs = mesh.faces();
    const cellList& cls = mesh.cells();
    bitSet in(mesh.nCells());
    forAll(cls, celli)
    {
        bool all = true;
        for (const label facei : cls[celli])
        {
            for (const label pointi : fcs[facei]) if (!bb.contains(pts[pointi])) { all = false; break; }
            if (!all) break;
        }
        if (all) in.set(celli);
    }
    return in;
}

//- the internal faces to write: all, or (with -box) those between a window cell and an outside cell (the rim)
static labelList facesToWrite(const fvMesh& mesh, const bitSet* in)
{
    const labelUList& own = mesh.owner();
    if (!in) return identity(own.size());
    const labelUList& nei = mesh.neighbour();
    DynamicList<label> fl;
    forAll(own, f) if (in->test(own[f]) != in->test(nei[f])) fl.append(f);
    return labelList(std::move(fl));
}

static void put(FILE* fo, const scalar& v) { std::fprintf(fo, " %.17g", v); }
static void put(FILE* fo, const vector& v) { std::fprintf(fo, " %.17g %.17g %.17g", v.x(), v.y(), v.z()); }

template<class Type>
void sourceFaces(const fvMesh& mesh, const word& fn, FILE* fo, const labelList& fw)
{
    typedef GeometricField<Type, fvPatchField, volMesh> VF;
    typedef GeometricField<Type, fvsPatchField, surfaceMesh> SF;
    const Time& runTime = mesh.time();
    VF vf(IOobject(fn, runTime.timeName(), mesh, IOobject::MUST_READ, IOobject::NO_WRITE), mesh);
    const word divName("div(phi," + fn + ')');
    tmp<SF> tv[2];
    for (int q = 0; q < 2; ++q)
    {
        const surfaceScalarField flux
        (
            IOobject("phi", runTime.timeName(), mesh, IOobject::NO_READ, IOobject::NO_WRITE, IOobject::NO_REGISTER),
            mesh,
            dimensionedScalar("f", dimVelocity*dimArea, q == 0 ? 1.0 : -1.0)
        );
        tv[q] = fv::convectionScheme<Type>::New(mesh, flux, mesh.divScheme(divName))().interpolate(flux, vf);
    }
    const vectorField& Cf = mesh.Cf();
    const vectorField& C = mesh.C();
    const labelUList& own = mesh.owner();
    for (const label f : fw)
    {
        std::fprintf(fo, "S %s", fn.c_str());
        put(fo, Cf[f]); put(fo, C[own[f]]); put(fo, tv[0]()[f]); put(fo, tv[1]()[f]);
        std::fprintf(fo, "\n");
    }
    Info<< "source: " << fn << ", " << divName << ", " << fw.size() << " of " << own.size() << " internal faces" << endl;
}

// -mismatch: the scheme with the state's own flux against the linear interpolation, on the cut faces
template<class Type>
void sourceMismatch(const fvMesh& mesh, const word& fn, FILE* fo, const labelList& fw, const bitSet& in)
{
    typedef GeometricField<Type, fvPatchField, volMesh> VF;
    typedef GeometricField<Type, fvsPatchField, surfaceMesh> SF;
    const Time& runTime = mesh.time();
    VF vf(IOobject(fn, runTime.timeName(), mesh, IOobject::MUST_READ, IOobject::NO_WRITE), mesh);
    const surfaceScalarField phi(IOobject("phi", runTime.timeName(), mesh, IOobject::MUST_READ, IOobject::NO_WRITE), mesh);
    const word divName("div(phi," + fn + ')');
    const tmp<SF> ts(fv::convectionScheme<Type>::New(mesh, phi, mesh.divScheme(divName))().interpolate(phi, vf));
    const tmp<SF> tl(linearInterpolate(vf));
    const vectorField& Cf = mesh.Cf();
    const labelUList& own = mesh.owner();
    label nOut = 0;
    for (const label f : fw)
    {
        const bool ownIn = in.test(own[f]);
        const bool out = ownIn ? (phi[f] > 0) : (phi[f] < 0);
        nOut += out;
        std::fprintf(fo, "M %s", fn.c_str());
        put(fo, Cf[f]);
        std::fprintf(fo, " %d %.17g %.17g\n", int(out), double(mag(ts()[f] - tl()[f])), double(mag(tl()[f])));
    }
    Info<< "mismatch: " << fn << ", " << divName << ", " << fw.size() << " cut faces (" << nOut << " outflow)" << endl;
}

template<class Type, class RimPatch>
void windowFaces(const fvMesh& mesh, const word& fn, FILE* fo)
{
    typedef GeometricField<Type, fvPatchField, volMesh> VF;
    const Time& runTime = mesh.time();
    VF vf(IOobject(fn, runTime.timeName(), mesh, IOobject::MUST_READ, IOobject::NO_WRITE), mesh);
    // the rim patches alone are evaluated (wall functions of other, possibly empty, patches would ask for a model)
    forAll(vf.boundaryField(), pi)
    {
        if (isA<RimPatch>(vf.boundaryField()[pi])) vf.boundaryFieldRef()[pi].evaluate();
    }
    label n = 0;
    forAll(vf.boundaryField(), pi)
    {
        if (!isA<RimPatch>(vf.boundaryField()[pi])) continue;
        const RimPatch& rp = refCast<const RimPatch>(vf.boundaryField()[pi]);
        const Field<Type> v(rp.rimOutflowValue(runTime.value()));
        const vectorField Cf(rp.patch().Cf());
        const vectorField Cn(rp.patch().Cn());
        forAll(v, i)
        {
            std::fprintf(fo, "W %s", fn.c_str());
            put(fo, Cf[i]); put(fo, Cn[i]); put(fo, v[i]);
            std::fprintf(fo, "\n");
        }
        n += v.size();
    }
    Info<< "window: " << fn << ", " << n << " rim faces" << endl;
}

// a field no convection scheme carries (p): the source's face value and normal gradient on every internal face
void sourceFacesDiff(const fvMesh& mesh, const word& fn, FILE* fo, const labelList& fw)
{
    const Time& runTime = mesh.time();
    volScalarField vf(IOobject(fn, runTime.timeName(), mesh, IOobject::MUST_READ, IOobject::NO_WRITE), mesh);
    const surfaceScalarField vface(fvc::interpolate(vf));
    const surfaceScalarField sng(fvc::snGrad(vf));
    const vectorField& Cf = mesh.Cf();
    const vectorField& C = mesh.C();
    const labelUList& own = mesh.owner();
    for (const label f : fw)
    {
        std::fprintf(fo, "P %s", fn.c_str());
        put(fo, Cf[f]); put(fo, C[own[f]]); put(fo, vface[f]); put(fo, sng[f]);
        std::fprintf(fo, "\n");
    }
    Info<< "source: " << fn << ", face value and snGrad, " << fw.size() << " of " << own.size() << " internal faces" << endl;
}
// the same on the window rim: the evaluated boundary value and the boundary snGrad
void windowFacesDiff(const fvMesh& mesh, const word& fn, FILE* fo)
{
    const Time& runTime = mesh.time();
    volScalarField vf(IOobject(fn, runTime.timeName(), mesh, IOobject::MUST_READ, IOobject::NO_WRITE), mesh);
    label n = 0;
    forAll(vf.boundaryField(), pi)
    {
        if (!isA<resimInternalFaceFvPatchScalarField>(vf.boundaryField()[pi])) continue;
        fvPatchScalarField& pf = vf.boundaryFieldRef()[pi];
        pf.evaluate();
        const scalarField sg(pf.snGrad());
        const vectorField Cf(pf.patch().Cf());
        const vectorField Cn(pf.patch().Cn());
        forAll(pf, i)
        {
            std::fprintf(fo, "Q %s", fn.c_str());
            put(fo, Cf[i]); put(fo, Cn[i]); put(fo, pf[i]); put(fo, sg[i]);
            std::fprintf(fo, "\n");
        }
        n += pf.size();
    }
    if (n == 0) FatalErrorInFunction << fn << ": no resimInternalFace patch in the window" << exit(FatalError);
    Info<< "window: " << fn << ", face value and snGrad, " << n << " rim faces" << endl;
}

int main(int argc, char *argv[])
{
    argList::addBoolOption("source", "the source case: the library scheme's face values of every internal face");
    argList::addOption("fields", "list", "the convected fields, e.g. \"(U k omega)\"");
    argList::addOption("faceFields", "list", "scalars no convection scheme carries, e.g. \"(p)\": face value and snGrad");
    argList::addOption("out", "file", "the output text file");
    argList::addOption("box", "((x0 y0 z0) (x1 y1 z1))", "source: only the internal faces cut by this box (the window rim)");
    argList::addBoolOption("mismatch", "source, with -box: the scheme with the real flux against linear on the cut faces");
    #include "setRootCase.H"
    #include "createTime.H"
    #include "createMesh.H"

    const wordList fields(args.getOrDefault<wordList>("fields", wordList()));
    const wordList faceFields(args.getOrDefault<wordList>("faceFields", wordList()));
    if (fields.empty() && faceFields.empty()) FatalErrorInFunction << "give -fields and/or -faceFields" << exit(FatalError);
    const fileName out(args.get<fileName>("out"));
    FILE* fo = std::fopen(out.c_str(), "w");
    if (!fo) FatalErrorInFunction << "cannot write " << out << exit(FatalError);
    Info<< "resimRimFaceCheck at time " << runTime.timeName() << (args.found("source") ? " (source)" : " (window)") << endl;
    std::unique_ptr<boundBox> bb;
    if (args.found("box"))
    {
        const List<vector> bl(args.getList<vector>("box"));
        if (bl.size() != 2) FatalErrorInFunction << "-box needs two points" << exit(FatalError);
        bb.reset(new boundBox(bl[0], bl[1]));
    }
    const bool mism = args.found("mismatch");
    if (mism && !(bb && args.found("source"))) FatalErrorInFunction << "-mismatch needs -source and -box" << exit(FatalError);
    std::unique_ptr<bitSet> inside;
    if (bb) inside.reset(new bitSet(insideCells(mesh, *bb)));
    const labelList fw(args.found("source") ? facesToWrite(mesh, inside.get()) : labelList());
    if (inside) Info<< "box: " << inside->count() << " window cells (all vertices inside), " << fw.size() << " rim faces" << endl;
    for (const word& fn : fields)
    {
        IOobject io(fn, runTime.timeName(), mesh, IOobject::MUST_READ, IOobject::NO_WRITE);
        const bool isVec = io.typeHeaderOk<volVectorField>(true);
        if (args.found("source"))
        {
            if (mism)
            {
                if (isVec) sourceMismatch<vector>(mesh, fn, fo, fw, *inside); else sourceMismatch<scalar>(mesh, fn, fo, fw, *inside);
            }
            else if (isVec) sourceFaces<vector>(mesh, fn, fo, fw); else sourceFaces<scalar>(mesh, fn, fo, fw);
        }
        else
        {
            if (isVec) windowFaces<vector, resimInternalFaceFvPatchVectorField>(mesh, fn, fo);
            else windowFaces<scalar, resimInternalFaceFvPatchScalarField>(mesh, fn, fo);
        }
    }
    for (const word& fn : faceFields)
    {
        if (args.found("source")) sourceFacesDiff(mesh, fn, fo, fw); else windowFacesDiff(mesh, fn, fo);
    }
    std::fclose(fo);
    Info<< "End" << endl;
    return 0;
}
