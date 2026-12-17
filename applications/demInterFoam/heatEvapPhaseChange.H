// Interface mass transfer sources (libdemModules interfaceEvaporation) and
// the moving frame, once per time step before the PIMPLE loop
if (evapActive)
{
    const volScalarField rho1V
    (
        IOobject("rho1V", runTime.timeName(), mesh), mesh, rho1
    );
    const volScalarField rho2V
    (
        IOobject("rho2V", runTime.timeName(), mesh), mesh, rho2
    );
    const volScalarField k1V
    (
        IOobject("k1V", runTime.timeName(), mesh), mesh, k1Heat
    );
    const volScalarField k2V
    (
        IOobject("k2V", runTime.timeName(), mesh), mesh, k2Heat
    );
    phaseChangePtr().correct
    (
        alpha1, alpha2, TPtr(), YvPtr(), rho1V, rho2V, k1V, k2V
    );
    coupling.addReferenceLiquidVolume
    (
        phaseChangePtr().dVliqDt*runTime.deltaTValue()
    );
}
if (holdFrame.active())
{
    holdFrame.correct
    (
        alpha1, scalarField(mesh.nCells(), rho1.value()), U, g, gh, ghf, ghRef
    );
}
