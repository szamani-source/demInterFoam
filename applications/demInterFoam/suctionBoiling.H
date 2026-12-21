// Capillary suction through a continuum crust (suspensionProperties
// capillarySuction) and bulk boiling of superheated liquid
// (evaporationProperties boiling), once per time step after the PIMPLE
// loop. Both change alpha1 (and T, c) in place, without a volume flux:
// the liquid that leaves a cell is replaced by gas of the same volume.
// Absent or off: nothing is done (bit-identical).
if ((suspPtr && suspPtr->suctionActive()) || boilingPtr)
{
    if (solutePtr && runTime.timeIndex() == runTime.startTimeIndex() + 1)
    {
        WarningInFunction
            << "solute module with capillary suction/boiling: the dissolved"
            << " solute is not moved with the transferred liquid nor"
            << " concentrated by boiling" << endl;
    }
    const scalar rc1 = (rho1*cp1Heat).value();
    const scalar rc2 = (rho2*cp2Heat).value();
    if (suspPtr && suspPtr->suctionActive())
    {
        if (!evapActive)
        {
            FatalErrorInFunction
                << "capillarySuction needs the evaporation module"
                << exit(FatalError);
        }
        // Liquid volume sink of the evaporation in this step: sharp
        // (alphaSink) or smeared (Hardt-Wondra psiL)
        const interfaceEvaporation& pcS = phaseChangePtr();
        const scalarField evapSink
        (
            pcS.alphaSink.field() + pcS.psiL.primitiveField()/rho1.value()
        );
        suspPtr->capillarySuction
        (
            alpha1, muLSusp, evapSink,
            solveEnergy ? &TPtr() : nullptr, rc1, rc2
        );
    }
    if (boilingPtr)
    {
        const label nC = mesh.nCells();
        const scalarField a0(alpha1.primitiveField());
        scalarField dA(nC, Zero);
        tmp<scalarField> tres;
        if (suspPtr)
        {
            tres = suspPtr->residualFraction(alpha1);
        }
        boilingPtr->correct
        (
            alpha1, TPtr(), scalarField(nC, rc1), scalarField(nC, rc2),
            scalarField(nC, rho1.value()), phaseChangePtr().evap,
            tres.valid() ? &tres() : nullptr, &dA
        );
        if (suspPtr)
        {
            forAll(dA, celli)
            {
                if (dA[celli] != 0)
                {
                    suspPtr->concentrate(celli, a0[celli], alpha1[celli]);
                }
            }
            suspPtr->correctConcentration();
        }
        // The vapour leaves through the gas side in the next step
        phaseChangePtr().ventMass = boilingPtr->mDot();
        phaseChangePtr().ventT = boilingPtr->Tboil();
        coupling.addReferenceLiquidVolume(-boilingPtr->dVliquid());
    }
    alpha2 = 1.0 - alpha1;
    rho == alpha1*rho1 + alpha2*rho2;
    mixture.correct();
}
