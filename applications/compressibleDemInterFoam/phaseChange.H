// Interface mass transfer (libdemModules interfaceEvaporation)
if (solutePtr && solutePtr->activityActive())
{
    // Solute module: vapour pressure lowering by the water activity
    phaseChangeModel.activityPtr = &solutePtr->waterActivity();
}
phaseChangeModel.correct
(
    alpha1, alpha2, T, Yv, rho1, rho2,
    mixture.thermo1().kappa(), mixture.thermo2().kappa()
);
coupling.addReferenceLiquidVolume
(
    phaseChangeModel.dVliqDt*runTime.deltaTValue()
);
