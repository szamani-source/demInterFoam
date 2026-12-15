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
        const volScalarField::Internal Su
        (
            "alphaSu",
            (
               -alpha1*(fvc::ddt(alphac) + (U & fvc::grad(alphac)))/alphac
            )()
        );
        advector.advect(Sp, Su);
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

    alpha2 = 1.0 - alpha1;
    rho == alpha1*rho1 + alpha2*rho2;

    Info<< "Phase-1 volume fraction = "
        << alpha1.weightedAverage(mesh.Vsc()).value()
        << "  Min(" << alpha1.name() << ") = " << min(alpha1).value()
        << "  Max(" << alpha1.name() << ") = " << max(alpha1).value()
        << endl;
}
