/*---------------------------------------------------------------------------*\
Class
    Foam::suspensionModel

Description
    Continuum ("sticky fluid") model of a particle suspension carried by the
    liquid phase of a VoF solver. Module of libdemModules, switched on by
    constant/suspensionProperties (absent: off).

    Unknown c: solids volume per LIQUID volume (cell solids fraction
    s = alpha c). Transport, solved after the alpha advection:

        d(alpha c)/dt + div(alphaPhi c) + div(phiSettle c)
      - div(D_f grad c) = 0

    - alphaPhi: the liquid volume flux of the advection, so the solids move
      with the liquid and never cross the free surface. Liquid removed by
      evaporation leaves its solids behind: c rises at a receding surface.
    - phiSettle: hindered settling (Richardson-Zaki) u0 (1 - c)^n along g.
    - D_f: packing pressure as a diffusivity (continuum MP-PIC / granular
      pressure), D = D0 (c/cMax)^beta / max(1 - c/cMax, eps): keeps c at or
      below random close packing cMax and pushes solids out of draining
      interface cells into the liquid behind them.
    Faces carry the solids terms only between cells that hold liquid
    (old or new alpha above alphaMin), so solids stay in the liquid.

    Mixture viscosity (Krieger-Dougherty) in the liquid:
        mu = muL (1 - c/cMax)^(-[eta] cMax), capped at muCap muL,
    added to the momentum equation as -laplacian(muExtra, U) with
    muExtra = alpha (mu - muL).

    suspensionProperties:
        cMax       0.6;     // random close packing
        c0         0.1;     // initial c where alpha > 0.5 (if no 0/cS)
        u0         (0 0 0); // Stokes settling velocity vector [m/s]
        nRZ        4.65;    // Richardson-Zaki exponent
        D0         1e-7;    // packing diffusivity scale [m2/s]
        beta       3;
        packEps    0.01;
        viscosity  true;    // Krieger-Dougherty
        etaIntr    2.5;
        muCap      1e3;
        alphaMin   1e-3;
        nIter      2;       // Picard passes on D(c), (1 - c)^n

    Parallel: face terms are surfaceFields (processor and cyclic faces
    included); cS carries cyclic patches where the mesh has them.

\*---------------------------------------------------------------------------*/

#ifndef Foam_suspensionModel_H
#define Foam_suspensionModel_H

#include "volFields.H"
#include "surfaceFields.H"
#include "fvMesh.H"
#include "fvMatrices.H"

namespace Foam
{

class suspensionModel
{
    const fvMesh& mesh_;
    dictionary dict_;
    scalar cMax_, c0_;
    vector u0_;
    scalar nRZ_, D0_, beta_, packEps_;
    bool viscosity_;
    scalar etaIntr_, muCap_, alphaMin_;
    label nIter_;
    volScalarField cS_;
    volScalarField muExtra_;

public:

    suspensionModel(const fvMesh& mesh, const volScalarField& alpha1);

    //- Transport the solids with the liquid flux of the step just taken
    void correct
    (
        const volScalarField& alpha1,
        const surfaceScalarField& alphaPhi,
        const scalar muL
    );

    //- Extra viscous term for the momentum equation
    tmp<fvVectorMatrix> divExtraStress(volVectorField& U) const;

    const volScalarField& c() const { return cS_; }
};

}

#endif
