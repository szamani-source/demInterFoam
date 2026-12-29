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
        crustMinSolids 0;     // drag and pore factors only where sCrust is
                              // at least this x cLock cMax (0: everywhere).
                              // The receding surface leaves traces of solids
                              // (~1e-4) in the gas; with dCrust 16 nm their
                              // drag alone stops the gas there. 0.1 is the
                              // crust-cell threshold of the suction model
        resuspendTraces false; // solids below the crustMinSolids level are
                              // traces, not crust: they do not filter the
                              // solids out of liquid that flows over them,
                              // do not count as a crust neighbour for the
                              // lock, and go back into suspension when the
                              // cell holds liquid again. Off: any trace is
                              // a filter, and solids pile up behind it
        holdCrustVolume false; // the VoF advection may not carry the volume
                              // of immobile solids out of a cell (alpha of
                              // a crust cell includes it): outflow is held
                              // back so that alpha >= sCrust. Conservative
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

    Capillary suction through the crust (all default off; needs crust
    true and the evaporation module), capillarySuction true:
        Liquid held in the crust pores is pulled to the evaporating outer
        surface by capillary pressure, and the wet core drains to feed it,
        so the crust stays wet (constant-rate drying continues) while a
        void opens in the core. Sub-grid model, once per step: every crust
        cell gets back the liquid that evaporation took out of it (the
        evaporation module's liquid sink, sharp or smeared), at most up to
        its saturated level alphaSat = sCrust/(cLock cMax), the suspension
        fraction it had when it locked. Only evaporated liquid is replaced
        (liquid that leaves a crust cell by advection is not), so the
        suction cannot pump liquid through the crust. The same volume is
        drained from the core (non-crust cells), nearest to the void centre
        first (closed crust, see below). A fluid core cell (c below the gel/lock level cLock cMax)
        drains as a suspension: its solids go with the liquid and are
        filtered at the inner face of the crust (liquid core cells next to
        the crust take them, up to cMax), so a clean void opens
        (suctionSolids carry). A gel cell (or suctionSolids stay) drains
        its liquid only, down to packing c = cMax. The transfer conserves
        the liquid volume exactly and is divergence-free (gas replaces the
        drained liquid, as in a cavitating or air-entry void), so the
        pressure equation is untouched; the liquid carries its enthalpy.
        It is capped by the Darcy flow that the capillary pressure can
        drive through the crust:
            Q_max = scale k P_c A^2/(mu V_crust),
            k = dCrust^2 (1 - s)^3/(180 s^2)  (Kozeny-Carman, mean s of
                crustSolids(), precipitate included),
            P_c = 4 sigma cos(theta)/d_pore,
        A = meniscus area in the crust (faces where alpha crosses 0.5 with
        a crust cell on either side), V_crust/A = crust thickness. When
        the cap or an empty core limits the supply, the meniscus recedes
        into the crust as before (falling rate). While the crust is open
        (crust on fewer than suctionCoverage of the interface faces), the
        free part of the surface feeds it instead: its liquid cells give
        the volume evenly (solids stay, the free surface recedes) and no
        void opens. Once the coverage is reached the crust counts as closed
        (latched, state in <time>/uniform/capillarySuction) and the core
        drains from the void centre. Dissolved
        solute (soluteModel) is not moved with the transferred liquid.
        capillarySuction    false;
        suctionSigma        0.072;  // N/m, surface tension in the pores
        suctionContactAngle 0;      // deg, liquid-solid contact angle
        suctionScale        1;      // multiplies Q_max: set to the drying
                                    // acceleration F of a scaled run
                                    // (rho/F makes the volume demand F
                                    // times larger; Darcy flow is not
                                    // sped up)
        suctionCoverage     0.9;    // crust share of the interface faces
                                    // at which the crust counts as closed
        suctionSolids       carry;  // or stay (solids never move)
        voidCentre          auto;   // or (x y z): where the void opens;
                                    // auto = centroid of the core liquid,
                                    // projected onto the symmetry planes
                                    // that cut it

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
#include "IOdictionary.H"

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
    //- Cells with sCrust below this fraction of cLock cMax get no crust drag
    //  and no pore factor (0: every cell with any solids, as before)
    scalar crustMinSolids_;
    //- Treat deposits below that level as traces that liquid picks up again
    bool resuspendTraces_;
    //- Keep the volume of immobile solids in its cell during VoF advection
    bool holdCrustVolume_;
    autoPtr<volScalarField> sCrustPtr_;

    // Crust drying physics
    bool knudsen_, crustLimitedEvaporation_;
    scalar molWeightVapour_, dPore_;
    autoPtr<volScalarField> knudsenFactorPtr_;
    autoPtr<volScalarField> poreFactorPtr_;
    //- Water limit option: evaporation stops at the solids volume
    bool waterLimit_;
    scalar waterRamp_;
    autoPtr<volScalarField> waterFactorPtr_;

    // Capillary suction through the crust
    bool suction_;
    scalar suctionSigma_, suctionTheta_, suctionScale_, suctionCoverage_;
    //- Crust cell for suction: sCrust above this fraction of cLock cMax
    scalar suctionMinSolids_;
    bool voidCentreAuto_;
    word suctionSolids_;
    //- Suction state (on, void centre, drained volume), written to
    //  <time>/uniform/capillarySuction
    autoPtr<IOdictionary> suctionStatePtr_;
    //- Extra immobile solids of other modules (solute precipitate), added
    //  to the crust solids the fluid sees (nullptr: none)
    const volScalarField* extraSolidsPtr_ = nullptr;

    //- Does the cell hold crust (with resuspendTraces: more than traces)
    bool crustCell(const label celli) const
    {
        return
            crust_
         && sCrustPtr_()[celli]
          > (resuspendTraces_ ? crustMinSolids_*cLock_*cMax_ : 0.0);
    }

public:

    //- Limit the liquid flux out of crust cells to what is above their
    //  solids volume; corrects alpha1, its face flux and the mass flux
    void holdCrustVolume
    (
        volScalarField& alpha1,
        surfaceScalarField& alphaPhi,
        surfaceScalarField& rhoPhi,
        const dimensionedScalar& dRho
    ) const;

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

    //- Capillary suction option on
    bool suctionActive() const { return crust_ && suction_; }

    //- Capillary suction step (after correct): give the crust cells back
    //  the liquid they evaporated (evapRate: liquid volume sink of the
    //  evaporation per cell volume in this step [1/s]), drained
    //  from the core, capped by the Darcy capacity. alpha1 and
    //  c are changed in place; T (optional, may be nullptr) gets the
    //  enthalpy carried by the liquid. rhoCp1/rhoCp2: volumetric heat
    //  capacities of the phases. Returns the transferred volume [m3].
    scalar capillarySuction
    (
        volScalarField& alpha1,
        const scalar muL,
        const scalarField& evapRate,
        volScalarField* T,
        const scalar rhoCp1,
        const scalar rhoCp2
    );

    //- Volume fraction of a cell that cannot boil or drain: the solids
    //  packing alpha c/cMax of a suspension cell (0 in crust cells, whose
    //  alpha is the wetness of the pores, as for the evaporation)
    tmp<scalarField> residualFraction(const volScalarField& alpha1) const;

    //- Keep the solids of a cell whose alpha changed from a0 to a1
    //  (c = a0 c0/a1); crust cells are untouched
    void concentrate(const label celli, const scalar a0, const scalar a1);

    //- Coupled values of c after concentrate()
    void correctConcentration() { cS_.correctBoundaryConditions(); }

    //- Update the pore factors from the gas temperature and the molecular
    //  vapour diffusivity D [m2/s] (cell fields)
    void updatePoreFactors(const volScalarField& T, const volScalarField& D);

    //- Knudsen factor f_K = 1/(1 + D/D_K) (1 outside the crust)
    const volScalarField& knudsenFactor() const { return knudsenFactorPtr_(); }

    //- Pore factor (1 - s)^n f_K (1 outside the crust)
    const volScalarField& poreFactor() const { return poreFactorPtr_(); }

    //- Water limit option on (needs crust)
    bool waterLimit() const { return crust_ && waterLimit_; }

    //- Update the water factor (1 while the cell holds water, ramping to
    //  0 as alpha reaches the solids volume crustSolids + alpha c it holds)
    //  and lock the solids of cells that have dried (into sCrust)
    void updateWaterFactor(const volScalarField& alpha1);

    const volScalarField& waterFactor() const { return waterFactorPtr_(); }
};

}

#endif
