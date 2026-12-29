// Geometric VoF advection of alpha1 (after interIsoFoam's alphaEqn.H).
// alpha1 already holds the contact-angle extrapolation inside the particles,
// so the PLIC reconstruction in cut cells next to the solid sees the virtual
// interface. One PIMPLE outer corrector is assumed (no prevIter averaging).
{
    if (mesh.moving())
    {
        U -= fvc::reconstruct(mesh.phi());
    }

    zeroField Sp;
    if (coupling.unresolvedEnabled())
    {
        // Advective form with a non-solenoidal flux (fluid fraction
        // alphac != 1): d(alpha)/dt + div(alpha phi) = alpha div(phi), with
        // div(phi) taken from the continuity equation,
        //   div(phi) = -(d(alphac)/dt + U.grad(alphac))/alphac,
        // which is exactly zero where alphac is uniform (fvc::div(phi) there
        // is only pressure-solver residual and seeds spurious currents)
        const volScalarField& alphac = coupling.alphac();
        if (evapActive)
        {
            // With phase change: alpha div(phi) and the sharp sink (per cell
            // volume), which acts on the fluid volume
            const volScalarField::Internal& sink =
                phaseChangePtr().alphaSink;
            volScalarField::Internal SpE
            (
                "alphaSp", 0*sink/dimensionedScalar(dimless, 1)
            );
            // alpha div(phi) from the discrete flux divergence, as in the
            // resolved evaporation branch: the advection sees exactly the
            // flux it moves alpha with (divPC of this step is not yet in
            // phi, and using it gave an odd-even oscillation of the liquid
            // pressure of 1e4 Pa)
            volScalarField::Internal SuE
            (
                "alphaSu", alpha1()*fvc::div(phi)()
            );
            forAll(sink, celli)
            {
                const scalar sc = sink[celli]/Foam::max(alphac[celli], 1e-3);
                if (sc > 0)
                {
                    SpE[celli] -= sc/Foam::max(alpha1[celli], 1e-4);
                }
                else
                {
                    SuE[celli] -= sc;
                }
            }
            advector.advect(SpE, SuE);
        }
        else
        {
        const volScalarField::Internal Su
        (
            "alphaSu",
            (
               -alpha1*(fvc::ddt(alphac) + (U & fvc::grad(alphac)))/alphac
            )()
        );
        advector.advect(Sp, Su);
        }
    }
    else if (evapActive)
    {
        // Phase change: alpha1 div(U) (the liquid sink of the Hardt-Wondra
        // form is in the continuity equation) and the optional sharp sink
        const volScalarField::Internal& sink = phaseChangePtr().alphaSink;
        volScalarField::Internal SpE("alphaSp", 0*sink/dimensionedScalar(dimless, 1));
        volScalarField::Internal SuE("alphaSu", alpha1()*fvc::div(phi)());
        forAll(sink, celli)
        {
            if (sink[celli] > 0)
            {
                SpE[celli] -= sink[celli]/Foam::max(alpha1[celli], 1e-4);
            }
            else
            {
                SuE[celli] -= sink[celli];
            }
        }
        advector.advect(SpE, SuE);
    }
    else
    {
        zeroField Su;
        advector.advect(Sp, Su);
    }

    if (mesh.moving())
    {
        U += fvc::reconstruct(mesh.phi());
    }

    coupling.correctSolidFaceTransport(alpha1);

    #include "rhofs.H"
    rhoPhi = advector.getRhoPhi(rho1f, rho2f);
    if (suspPtr)
    {
        // Immobile crust solids keep their volume (option holdCrustVolume)
        suspPtr->holdCrustVolume
        (
            alpha1, const_cast<surfaceScalarField&>(advector.alphaPhi()),
            rhoPhi, rho1f - rho2f
        );
    }

    alpha2 = 1.0 - alpha1;
    rho == alpha1*rho1 + alpha2*rho2;

    Info<< "Phase-1 volume fraction = "
        << alpha1.weightedAverage(mesh.Vsc()).value()
        << "  Min(" << alpha1.name() << ") = " << min(alpha1).value()
        << "  Max(" << alpha1.name() << ") = " << max(alpha1).value()
        << endl;
}
