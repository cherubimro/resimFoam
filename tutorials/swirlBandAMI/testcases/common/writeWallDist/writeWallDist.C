#include "fvCFD.H"
#include "wallDist.H"
int main(int argc, char *argv[])
{
    #include "setRootCase.H"
    #include "createTime.H"
    #include "createMesh.H"
    volScalarField yOut
    (
        IOobject("yWallDist", runTime.timeName(), mesh,
                 IOobject::NO_READ, IOobject::AUTO_WRITE),
        wallDist::New(mesh).y()
    );
    yOut.write();
    Info<< "wrote yWallDist at " << runTime.timeName() << nl << "End" << endl;
    return 0;
}
