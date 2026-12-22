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
    if
    (
        suspPtr
     && (suspPtr->knudsenActive() || suspPtr->crustLimitedEvaporation())
    )
    {
        // Crust drying physics: pore (and Knudsen) factors of the crust
        const volScalarField& Tc = TPtr();
        volScalarField Dv("Dvapour", Tc);
        forAll(Dv, celli)
        {
            Dv[celli] = phaseChangePtr().evap.D
            (
                Tc[celli], phaseChangePtr().pAmbient
            );
        }
        suspPtr->updatePoreFactors(Tc, Dv);
        if (suspPtr->crustLimitedEvaporation())
        {
            phaseChangePtr().poreFactorPtr = &suspPtr->poreFactor();
        }
    }
    if (suspPtr && suspPtr->waterLimit())
    {
        // Evaporation stops at the solids volume a cell holds
        suspPtr->updateWaterFactor(alpha1);
        phaseChangePtr().waterFactorPtr = &suspPtr->waterFactor();
    }
    if (solutePtr && solutePtr->activityActive())
    {
        // Solute module: vapour pressure lowering by the water activity
        phaseChangePtr().activityPtr = &solutePtr->waterActivity();
    }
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
