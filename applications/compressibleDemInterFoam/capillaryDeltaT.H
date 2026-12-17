// Capillary time-step limit (libdemModules capillaryTimeStep)
if (adjustTimeStep)
{
    capillaryDt.limit
    (
        runTime,
        alpha1,
        scalarField(0.5*(rho1.primitiveField() + rho2.primitiveField()))
    );
}
