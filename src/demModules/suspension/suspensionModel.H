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
        DBrownian  0;       // constant (Brownian / collective) diffusivity
                            // added to D_f [m2/s]; 0 = off (colloids:
                            // Stokes-Einstein kT/(6 pi mu a), times the
                            // drying acceleration F of a scaled run)
        packEps    0.01;
        viscosity  true;    // Krieger-Dougherty
        etaIntr    2.5;
        muCap      1e3;
        alphaMin   1e-3;
        nIter      2;       // Picard passes on D(c), (1 - c)^n

    Crust (locking, milestone M1), crust true:
        A cell that is mostly liquid (alpha >= 0.5), whose c has reached
        cLock*cMax and that touches a cell below alpha 0.5 (the surface) or
        a crust cell locks (thin surface films, where c rises first, do not
        lock: their solids are pushed into the cell behind): its solids alpha*c move to
        the immobile crust field sCrust (solids volume per cell volume) and
        c = 0 there. Solids faces into and out of crust cells are closed, so
        the crust filters the solids of the liquid that still passes through
        it and grows inward; the liquid itself recedes freely through the
        crust. Solids left in a cell that dries out are deposited in sCrust
        (no solids lost). Fluid feedback: Kozeny-Carman drag
        180 mu s^2/(d^2 (1-s)^3) U in crust cells (darcy) and vapour
        diffusion rho D (1 - s)^n (diffusionExponent) in YEqn.
        crust       false;
        cLock       0.95;     // fraction of cMax
        dCrust      3e-6;     // particle diameter for the drag
        darcy       true;
        diffusionExponent 1.5;

    Crust drying physics (M4, all default off; need crust true and the
    evaporation module):
        knudsen     false;  // vapour diffusion in crust pores in series with
                            // Knudsen diffusion: D_eff = D/(1 + D/D_K),
                            // D_K = d_pore/3 sqrt(8 R T/(pi M)),
                            // d_pore = (2/3) (1 - s)/s dCrust (or dPore)
        molWeightVapour 18.015;  // kg/kmol
        dPore       0;      // > 0: fixed pore diameter [m]
        crustLimitedEvaporation false;
                            // interface (meniscus) flux of the evaporation
                            // module sees the pore factor (1 - s)^n f_K of
                            // the gas-side cell, as the YEqn diffusion does;
                            // off: a meniscus inside the crust evaporates as
                            // a free surface (v0.6.4 behaviour)

    Solute precipitate (soluteModel, constant/soluteProperties): with crust
    true its crystal volume fraction sSolute is added to sCrust wherever
    the fluid sees the crust (Kozeny-Carman drag, pore diffusion, Knudsen,
    crust-limited evaporation); the particle locking is unchanged.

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
    scalar nRZ_, D0_, beta_, DBrownian_, packEps_;
    bool viscosity_;
    scalar etaIntr_, muCap_, alphaMin_;
    label nIter_;
    volScalarField cS_;
    volScalarField muExtra_;

    // Crust (locking) option
    bool crust_;
    scalar cLock_, dCrust_, diffusionExponent_;
    bool darcy_;
    autoPtr<volScalarField> sCrustPtr_;

    // Crust drying physics
    bool knudsen_, crustLimitedEvaporation_;
    scalar molWeightVapour_, dPore_;
    autoPtr<volScalarField> knudsenFactorPtr_;
    autoPtr<volScalarField> poreFactorPtr_;

    //- Extra immobile solids of other modules (solute precipitate), added
    //  to the crust solids the fluid sees (nullptr: none)
    const volScalarField* extraSolidsPtr_ = nullptr;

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

    //- Crust option on
    bool crustActive() const { return crust_; }

    //- Locked solids volume per cell volume (crust option)
    const volScalarField& sCrust() const { return sCrustPtr_(); }

    //- Crust solids seen by the fluid (Darcy drag, pore diffusion,
    //  Knudsen): sCrust plus any extra solids (solute precipitate)
    tmp<volScalarField> crustSolids() const;

    //- Add the immobile solids of another module (solute precipitate) to
    //  the crust solids seen by the fluid
    void setExtraSolids(const volScalarField& s) { extraSolidsPtr_ = &s; }

    scalar crustDiffusionExponent() const { return diffusionExponent_; }

    //- Knudsen option on
    bool knudsenActive() const { return crust_ && knudsen_; }

    //- Crust-limited interface evaporation on
    bool crustLimitedEvaporation() const
    {
        return crust_ && crustLimitedEvaporation_;
    }

    //- Update the pore factors from the gas temperature and the molecular
    //  vapour diffusivity D [m2/s] (cell fields)
    void updatePoreFactors(const volScalarField& T, const volScalarField& D);

    //- Knudsen factor f_K = 1/(1 + D/D_K) (1 outside the crust)
    const volScalarField& knudsenFactor() const { return knudsenFactorPtr_(); }

    //- Pore factor (1 - s)^n f_K (1 outside the crust)
    const volScalarField& poreFactor() const { return poreFactorPtr_(); }
};

}

#endif
