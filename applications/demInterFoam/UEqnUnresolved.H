// Volume-averaged momentum equation for unresolved (point) particles,
// "model A": the fluid carries -alphac grad p and alphac rho g, the
// particles -Vp grad p (buoyancy) and the drag.
// The resolved immersed-boundary terms are kept for blended particles.
    MRF.correctBoundaryVelocity(U);

    const volScalarField& alphac = coupling.alphac();
    const volScalarField alphacRho("alphacRho", alphac*rho);
    const surfaceScalarField alphaRhoPhic("alphaRhoPhic", alphacf*rhoPhi);

    fvVectorMatrix UEqn
    (
        fvm::ddt(alphacRho, U)
      + fvm::div(alphaRhoPhic, U)
      + MRF.DDt(alphacRho, U)
      + turbulence->divDevRhoReff(rho, U)
      + coupling.ibSource(U)
      + coupling.unresolvedDragSource(U)
     ==
        fvOptions(rho, U)
    );

    UEqn.relax();

    fvOptions.constrain(UEqn);

    if (coupling.useDirectForcing())
    {
        UEqn -= coupling.directForcing(U)();
    }

    if (pimple.momentumPredictor())
    {
        solve
        (
            UEqn
         ==
            fvc::reconstruct
            (
                alphacf
               *(
                    coupling.surfaceTensionForce(alpha1)
                  - ghf*fvc::snGrad(rho)
                  - fvc::snGrad(p_rgh)
                ) * mesh.magSf()
            )
        );

        fvOptions.correct(U);
    }
