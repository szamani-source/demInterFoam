#include "capillaryTimeStep.H"
#include "mathematicalConstants.H"

Foam::capillaryTimeStep::capillaryTimeStep
(
    const fvMesh& mesh,
    scalar coeff,
    scalar sigma
)
:
    mesh_(mesh),
    coeff_(coeff),
    sigma_(sigma),
    hCell_(mesh.nCells(), GREAT)
{
    // Smallest distance between centres of neighbouring cells (also right
    // on 1D/2D meshes with empty directions)
    const scalarField& dC = mesh.deltaCoeffs();
    forAll(mesh.neighbour(), facei)
    {
        const scalar d = 1.0/dC[facei];
        const label o = mesh.owner()[facei], n = mesh.neighbour()[facei];
        hCell_[o] = min(hCell_[o], d);
        hCell_[n] = min(hCell_[n], d);
    }
    forAll(mesh.boundary(), patchi)
    {
        const fvPatch& pp = mesh.boundary()[patchi];
        if (!pp.coupled()) continue;
        const scalarField& dCp = pp.deltaCoeffs();
        forAll(pp.faceCells(), i)
        {
            hCell_[pp.faceCells()[i]] = min(hCell_[pp.faceCells()[i]], 1.0/dCp[i]);
        }
    }
    Info<< "Capillary time-step limit: sigma = " << sigma_
        << ", coefficient " << coeff_ << endl;
}


void Foam::capillaryTimeStep::limit
(
    Time& runTime,
    const volScalarField& alpha1,
    const scalarField& rhoAvg
) const
{
    if (coeff_ <= 0 || sigma_ <= 0) return;

    const scalarField& a = alpha1.primitiveField();
    boolList isIF(a.size(), false);
    forAll(a, celli)
    {
        isIF[celli] = (a[celli] > 1e-3 && a[celli] < 1 - 1e-3);
    }
    const labelUList& own = mesh_.owner();
    const labelUList& nei = mesh_.neighbour();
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
            dtc = min
            (
                dtc,
                Foam::sqrt
                (
                    rhoAvg[celli]*pow3(hCell_[celli])
                   /(constant::mathematical::twoPi*sigma_)
                )
            );
        }
    }
    reduce(dtc, minOp<scalar>());
    if (dtc < GREAT)
    {
        dtc *= coeff_;
        if (runTime.deltaTValue() > dtc)
        {
            runTime.setDeltaT(dtc);
            Info<< "deltaT limited by capillary waves = " << dtc << endl;
        }
    }
}
