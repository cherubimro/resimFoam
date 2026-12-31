/*---------------------------------------------------------------------------*\
    resimFoam | createCorotFrame.H (pimpleFoamPrecise, co-rotating frame, stage 2)

    The co-rotating frame of VARIANT A (see corotFrame.H): absolute velocity
    in the basis rotating with the rotor, static mesh.  Active when
    constant/corotFrameProperties exists with active true; otherwise the
    solver is bit-identical to the unmodified path.

    The ddtCorr form: the source (pimpleFoam on a moving mesh) uses the Uf
    form of ddtCorr (fvcDdtUfCorr: Sf & Uf.oldTime(), stage 17 of TODO.md);
    on a static mesh fvc::ddtCorr(U, phi, Uf) dispatches to the phi form.
    PIMPLE ddtCorrForm (phi | Uf, default phi; Uf forced by the frame) selects
    the form explicitly, so that (a) the co-rotating window uses the source's
    form and (b) a static replay can be run with the Uf form as the
    bit-identity reference of the omega = 0 control.  With the Uf form on a
    static mesh Uf is created here (as createUfIfPresent does on a dynamic
    mesh) and corrected after every pressure corrector (corotFrame::correctUf,
    the fvc::correctUf formula, which is gated by mesh.dynamic()).
\*---------------------------------------------------------------------------*/

corotFrame corot(mesh, runTime);

const word ddtCorrForm
(
    pimple.dict().getOrDefault<word>("ddtCorrForm", corot.active() ? word("Uf") : word("phi"))
);
if (ddtCorrForm != "phi" && ddtCorrForm != "Uf")
{
    FatalErrorInFunction
        << "PIMPLE ddtCorrForm must be phi or Uf, found " << ddtCorrForm
        << exit(FatalError);
}
if (corot.active() && ddtCorrForm != "Uf")
{
    FatalErrorInFunction
        << "corotFrame needs the Uf form of ddtCorr (PIMPLE ddtCorrForm Uf)"
        << exit(FatalError);
}
const bool ddtCorrUf = (ddtCorrForm == "Uf");

if (ddtCorrUf && !Uf.valid())
{
    Uf.reset
    (
        new surfaceVectorField
        (
            IOobject
            (
                "Uf",
                runTime.timeName(),
                mesh,
                IOobject::READ_IF_PRESENT,
                IOobject::AUTO_WRITE
            ),
            fvc::interpolate(U)
        )
    );
    Info<< "ddtCorr form Uf on a static mesh: Uf created"
        << (Uf().headerOk() ? " (read)" : " (interpolate(U))") << endl;
}
Info<< "ddtCorr form: " << ddtCorrForm
    << (corot.active() ? " (co-rotating frame)" : "") << endl;

// ************************************************************************* //
