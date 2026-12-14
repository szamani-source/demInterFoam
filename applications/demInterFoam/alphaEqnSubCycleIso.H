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
        // alphac != 1): d(alpha)/dt + div(alpha phi) = alpha div(phi)
        const volScalarField::Internal Su
        (
            "alphaSu",
            alpha1()*fvc::div(phi)()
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
