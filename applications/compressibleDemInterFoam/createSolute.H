// Dissolved solids (solute) module (libdemModules soluteModel): switched on
// by constant/soluteProperties; absent = off. The continuum suspension (and
// its crust) is not in this solver yet: the precipitate is tracked but does
// not act on the fluid.
autoPtr<soluteModel> solutePtr;
{
    IOobject soluteIO
    (
        "soluteProperties", runTime.constant(), mesh,
        IOobject::MUST_READ, IOobject::NO_WRITE
    );
    if (soluteIO.typeHeaderOk<IOdictionary>(true))
    {
        // Liquid density: rhoConst liquid (the solute module assumes a
        // constant solution density)
        solutePtr.reset
        (
            new soluteModel(mesh, alpha1, gMax(rho1.primitiveField()))
        );
    }
}
