// Continuum suspension module (libdemModules suspensionModel): switched on
// by constant/suspensionProperties; absent = off
autoPtr<suspensionModel> suspPtr;
{
    IOobject suspIO
    (
        "suspensionProperties", runTime.constant(), mesh,
        IOobject::MUST_READ, IOobject::NO_WRITE
    );
    if (suspIO.typeHeaderOk<IOdictionary>(true))
    {
        suspPtr.reset(new suspensionModel(mesh, alpha1));
    }
}
const scalar muLSusp =
    rho1.value()*gMax(mixture.nuModel1().nu()().primitiveField());
