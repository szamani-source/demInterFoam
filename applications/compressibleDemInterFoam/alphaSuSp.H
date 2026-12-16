volScalarField::Internal Sp
(
    IOobject
    (
        "Sp",
        runTime.timeName(),
        mesh
    ),
    mesh,
    dimensionedScalar(dgdt.dimensions(), Zero)
);

volScalarField::Internal Su
(
    IOobject
    (
        "Su",
        runTime.timeName(),
        mesh
    ),
    mesh,
    dimensionedScalar(dgdt.dimensions(), Zero)
);

forAll(dgdt, celli)
{
    if (dgdt[celli] > 0.0)
    {
        Sp[celli] -= dgdt[celli]/Foam::max(1.0 - alpha1[celli], 1e-4);
        Su[celli] += dgdt[celli]/Foam::max(1.0 - alpha1[celli], 1e-4);
    }
    else if (dgdt[celli] < 0.0)
    {
        Sp[celli] += dgdt[celli]/Foam::max(alpha1[celli], 1e-4);
    }
}

volScalarField::Internal divU
(
    mesh.moving()
  ? fvc::div(phi + mesh.phi())
  : fvc::div(phi)
);
if (coupling.unresolvedEnabled())
{
    // Unresolved particles: phi is the interstitial flux, so
    //   div(phi) = D - (d(alphac)/dt + U.grad(alphac))/alphac
    // with D the dilatation of the phases, D = (d(alphac)/dt
    // + div(alphac_f phi))/alphac from the volume balance the pressure
    // equation enforces (as demInterFoam: zero where alphac is uniform and
    // the phases incompressible, apart from the pressure-solver residual)
    const volScalarField& alphac = coupling.alphac();
    divU =
    (
        (fvc::div(alphacf*phi) - (U & fvc::grad(alphac)))/alphac
    )();
}

// Interface evaporation: sharp sink of liquid volume fraction
forAll(alphaSink, celli)
{
    if (alphaSink[celli] > 0)
    {
        Sp[celli] -= alphaSink[celli]/Foam::max(alpha1[celli], 1e-4);
    }
    else
    {
        Su[celli] -= alphaSink[celli];
    }
}
