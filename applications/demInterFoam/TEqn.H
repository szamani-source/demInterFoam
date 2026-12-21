// Heat transfer module (incompressible form of compressibleDemInterFoam's
// conservative energy equation):
//     d(rhoCp T)/dt + div(rhoCpPhi T) - T contErrCp - div(kappa_f grad T)
//         = - L mDot + cp2 psiG (Ts - T)
// rhoCpPhi from the geometric (isoAdvector) volume fluxes; interface
// conductivity harmonic (series resistances). No pressure work.
if (solveEnergy)
{
    volScalarField& T = TPtr();
    volScalarField& rhoCp = rhoCpPtr();
    rhoCp = alpha1*rho1*cp1Heat + alpha2*rho2*cp2Heat;

    const surfaceScalarField& alphaPhi1 = advector.alphaPhi();
    surfaceScalarField rhoCpPhi
    (
        "rhoCpPhi",
        alphaPhi1*(rho1*cp1Heat) + (phi - alphaPhi1)*(rho2*cp2Heat)
    );
    const bool epsForm = coupling.unresolvedEnabled();
    if (epsForm)
    {
        // Fluid-fraction form: per unit cell volume, only the fluid
        // stores, carries and conducts heat
        rhoCp *= coupling.alphac();
        rhoCpPhi *= alphacf;
    }
    volScalarField kappaMix
    (
        "kappaMix",
        kappaMixing == "harmonic"
      ? 1.0/(alpha1/k1Heat + alpha2/k2Heat)
      : alpha1*k1Heat + alpha2*k2Heat
    );
    // Particle temperature module (constant/particleHeatProperties):
    // resolved particles join the energy equation as a solid phase
    coupling.addSolidHeat(T, rhoCp, rhoCpPhi, kappaMix, phi);
    const volScalarField::Internal contErrCp
    (
        (fvc::ddt(rhoCp) + fvc::div(rhoCpPhi))()
    );
    surfaceScalarField kappaf
    (
        "kappaf",
        kappaInterp == "harmonic"
      ? 1.0/fvc::interpolate(1.0/kappaMix)
      : fvc::interpolate(kappaMix)
    );
    if (epsForm)
    {
        kappaf *= alphacf;
    }

    fvScalarMatrix TEqn
    (
        fvm::ddt(rhoCp, T) + fvm::div(rhoCpPhi, T)
      - fvm::Sp(contErrCp, T)
      - fvm::laplacian(kappaf, T)
     ==
        fvOptions(rhoCp, T)
    );
    if (evapActive)
    {
        const interfaceEvaporation& pc = phaseChangePtr();
        TEqn += pc.QL;
        TEqn -= cp2Heat*pc.TsPsiG - fvm::Sp(cp2Heat*pc.psiG(), T);
    }
    if (coupling.particleHeatActive())
    {
        // Point particles: implicit two-way exchange (energy conserving)
        const volScalarField cpMix
        (
            "cpMix",
            (alpha1*rho1*cp1Heat + alpha2*rho2*cp2Heat)/rho
        );
        TEqn -= coupling.particleHeatSource(T, kappaMix, cpMix, mixture.mu()());
    }
    if (radiation.active())
    {
        // Condensed phase: liquid, plus the solids of a continuum crust
        volScalarField phiC("phiCondensed", alpha1);
        if (suspPtr && suspPtr->crustActive())
        {
            phiC.primitiveFieldRef() = max
            (
                alpha1.primitiveField(),
                min(suspPtr->crustSolids()().primitiveField()/0.1, 1.0)
            );
            phiC.correctBoundaryConditions();
        }
        TEqn -= radiation.source(phiC, T);
        Info<< "radiation: absorbed power " << radiation.power() << " W"
            << endl;
    }
    TEqn.relax();
    fvOptions.constrain(TEqn);
    TEqn.solve();
    fvOptions.correct(T);
    coupling.correctParticleHeat(T);
    if (coupling.particleHeatActive())
    {
        const scalar Ef = gSum((rhoCp*T)().primitiveField()*mesh.V());
        const scalar Ep = coupling.particleHeatContent();
        Info<< "particleHeat: energy fluid+resolved " << Ef
            << " point particles " << Ep << " total " << Ef + Ep << endl;
    }
}
