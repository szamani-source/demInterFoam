// Energy equation in temperature form.
//
// energyForm conservative (default):
//     d(rhoCp T)/dt + div(rhoCpPhi T) - T*contErrCp - div(kappa_f grad T)
//         = alpha2*Dp/Dt - L*mDot + cp2*psiG*(Ts - T)
// with rhoCp = sum_i alpha_i rho_i cp_i, the phase-wise heat-capacity flux
// rhoCpPhi built from the geometric (isoAdvector) volume fluxes, and the
// interface conductivity interpolated harmonically (series resistances).
// The stock compressibleInterFoam form transports rho*T with the mixture
// k/cp as diffusivity; it does not conserve energy across an interface when
// cp1 != cp2 (kept as energyForm original for comparison).

if (solveEnergy)
{
    if (energyForm == "original")
    {
        volScalarField divUp("divUp", fvc::div(fvc::absolute(phi, U), p));
        #include "TEqnOriginal.H"
    }
    else
    {
        const volScalarField cp1(mixture.thermo1().Cp());
        const volScalarField cp2(mixture.thermo2().Cp());

        rhoCp = alpha1*rho1*cp1 + alpha2*rho2*cp2;

        surfaceScalarField rhoCpPhi
        (
            "rhoCpPhi",
            alphaPhi1*fvc::interpolate(rho1*cp1)
          + alphaPhi2*fvc::interpolate(rho2*cp2)
        );

        // Cell conductivity of cut cells: harmonic (series, right for heat
        // flow normal to the interface) or arithmetic (parallel)
        volScalarField kappaMix
        (
            "kappaMix",
            kappaMixing == "harmonic"
          ? 1.0/(alpha1/mixture.thermo1().kappa() + alpha2/mixture.thermo2().kappa())
          : alpha1*mixture.thermo1().kappa() + alpha2*mixture.thermo2().kappa()
        );

        // Particle temperature module (constant/particleHeatProperties):
        // resolved particles join the energy equation as a solid phase
        coupling.addSolidHeat(T, rhoCp, rhoCpPhi, kappaMix, phi);

        const volScalarField::Internal contErrCp
        (
            (fvc::ddt(rhoCp) + fvc::div(rhoCpPhi))()
        );

        const surfaceScalarField kappaf
        (
            "kappaf",
            kappaInterp == "harmonic"
          ? 1.0/fvc::interpolate(1.0/kappaMix)
          : fvc::interpolate(kappaMix)
        );

        fvScalarMatrix TEqn
        (
            fvm::ddt(rhoCp, T) + fvm::div(rhoCpPhi, T)
          - fvm::Sp(contErrCp, T)
          - fvm::laplacian(kappaf, T)
         ==
            fvOptions(rhoCp, T)
          - QL
          + cp2()*TsPsiG - fvm::Sp(cp2()*psiG(), T)
        );

        if (pressureWork)
        {
            TEqn -= alpha2()*
            (
                fvc::ddt(p) + fvc::div(phi, p) - p*fvc::div(phi)
            )();
        }

        if (radiation.active())
        {
            TEqn -= radiation.source(alpha1, T);
            Info<< "radiation: absorbed power " << radiation.power()
                << " W" << endl;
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

        mixture.correctThermo();
        mixture.correct();
    }
}
else
{
    // Still update the mixture (interface curvature, transport properties)
    mixture.correct();
}
