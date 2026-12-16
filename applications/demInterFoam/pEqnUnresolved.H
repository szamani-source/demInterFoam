// Pressure equation with the fluid fraction (MPPICInterFoam form):
//   laplacian(alphac_f^2 rAU_f, p_rgh) = d(alphac)/dt + div(alphac_f phiHbyA)
// (model A: the pressure gradient on the fluid is alphac grad p)
{
    const volScalarField& alphac = coupling.alphac();

    volScalarField rAUc(1.0/UEqn.A());
    surfaceScalarField rAUcf("rAUf", fvc::interpolate(rAUc));
    volVectorField HbyA(constrainHbyA(rAUc*UEqn.H(), U, p_rgh));

    surfaceScalarField phiHbyA
    (
        "phiHbyA",
        fvc::flux(HbyA)
      + coupling.ddtCorrCoeff()*alphacf*fvc::interpolate(rho*rAUc)*fvc::ddtCorr(U, phi)
    );
    MRF.makeRelative(phiHbyA);
    adjustPhi(phiHbyA, U, p_rgh);

    // Model A: every pressure, gravity and capillary term carries alphac
    surfaceScalarField phig
    (
        alphacf
       *(
            coupling.surfaceTensionForce(alpha1)
          - ghf*fvc::snGrad(rho)
        )*rAUcf*mesh.magSf()
    );

    phiHbyA += phig;

    constrainPressure(p_rgh, U, phiHbyA, rAUcf, MRF);

    while (pimple.correctNonOrthogonal())
    {
        surfaceScalarField Dp("Dp", sqr(alphacf)*rAUcf);

        fvScalarMatrix p_rghEqn
        (
            fvm::laplacian(Dp, p_rgh)
         ==
            fvc::ddt(alphac) + fvc::div(alphacf*phiHbyA)
        );
        if (evapActive)
        {
            // Phase-change dilatation (per cell volume):
            // d(alphac)/dt + div(alphac phi) = divPC
            p_rghEqn += phaseChangePtr().divPC;
        }

        p_rghEqn.setReference(pRefCell, getRefCellValue(p_rgh, pRefCell));

        p_rghEqn.solve(p_rgh.select(pimple.finalInnerIter()));

        if (pimple.finalNonOrthogonalIter())
        {
            phi = phiHbyA - p_rghEqn.flux()/alphacf;

            p_rgh.relax();

            U = HbyA
              + rAUc*fvc::reconstruct((phig - p_rghEqn.flux()/alphacf)/rAUcf);
            U.correctBoundaryConditions();
            fvOptions.correct(U);
        }
    }

    #include "continuityErrs.H"

    p == p_rgh + rho*gh;

    if (p_rgh.needReference())
    {
        p += dimensionedScalar
        (
            "p",
            p.dimensions(),
            pRefValue - getRefCellValue(p, pRefCell)
        );
        p_rgh = p - rho*gh;
    }
}
