// Capillary time-step limit (Brackbill et al. 1992):
//     dt < C sqrt( (rho1 + rho2)/2 * h^3 / (2 pi sigma) )
// over interface cells, h = smallest centre-to-centre distance of the cell
// (hCell, set in createEvap.H). Exceeding it makes capillary waves grow
// without bound even on a flat interface.
// Interface cells are mixed cells AND cells next to a face where alpha
// crosses 0.5 (an interface lying exactly on a face has no mixed cell, but
// becomes one within a step). Processor and cyclic faces are included via
// patchNeighbourField, so serial and parallel runs choose the same step.
if (adjustTimeStep && capillaryDtCoeff > 0 && sigmaDt > 0)
{
    const scalarField& a = alpha1.primitiveField();
    boolList isIF(a.size(), false);
    forAll(a, celli)
    {
        isIF[celli] = (a[celli] > 1e-3 && a[celli] < 1 - 1e-3);
    }
    const labelUList& own = mesh.owner();
    const labelUList& nei = mesh.neighbour();
    forAll(nei, facei)
    {
        if ((a[own[facei]] - 0.5)*(a[nei[facei]] - 0.5) < 0)
        {
            isIF[own[facei]] = true;
            isIF[nei[facei]] = true;
        }
    }
    forAll(alpha1.boundaryField(), patchi)
    {
        const fvPatchScalarField& ap = alpha1.boundaryField()[patchi];
        if (ap.coupled())
        {
            const scalarField an(ap.patchNeighbourField());
            const labelUList& fc = ap.patch().faceCells();
            forAll(fc, i)
            {
                if ((a[fc[i]] - 0.5)*(an[i] - 0.5) < 0) isIF[fc[i]] = true;
            }
        }
    }

    scalar dtc = GREAT;
    forAll(a, celli)
    {
        if (isIF[celli])
        {
            const scalar h = hCell[celli];
            const scalar rhoAvg = 0.5*(rho1[celli] + rho2[celli]);
            dtc = min
            (
                dtc,
                Foam::sqrt
                (
                    rhoAvg*pow3(h)/(constant::mathematical::twoPi*sigmaDt)
                )
            );
        }
    }
    reduce(dtc, minOp<scalar>());
    if (dtc < GREAT)
    {
        dtc *= capillaryDtCoeff;
        if (runTime.deltaTValue() > dtc)
        {
            runTime.setDeltaT(dtc);
            Info<< "deltaT limited by capillary waves = " << dtc << endl;
        }
    }
}
