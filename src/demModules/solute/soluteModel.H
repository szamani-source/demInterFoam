/*---------------------------------------------------------------------------*\
Class
    Foam::soluteModel

Description
    Dissolved solids (solute) module of libdemModules (roadmap item D4b),
    switched on by constant/soluteProperties (absent: off, solvers
    bit-identical to the version without the module).

    Unknown w: solute mass fraction of the liquid solution (kg solute per kg
    solution, field wSolute), liquid density rho1 constant. Dissolved
    solute per cell rho1 alpha w V. Transport, solved after the alpha
    advection of the step with the liquid volume flux of that advection:

        d(alpha w)/dt + div(alphaPhi w) - div(D_f grad w) = 0

    - The solute moves with the liquid and never crosses the free surface:
      face terms act only between cells that hold liquid (old or new alpha
      above alphaMin), as in the suspension module. Water removed by
      evaporation (sharp or Hardt-Wondra sink) leaves its solute behind, so
      w rises at a receding surface (surface enrichment; solute Peclet
      number Pe = kappa/(8 D) of a d2-law drop).
    - Solute is conserved to round-off (log: postProcessing/solute).
    - Hardt-Wondra sink (evaporation module, liquidSink HardtWondra): the
      evaporated liquid volume vanishes in pure liquid cells about two
      cells below the surface, and the liquid between surface and sink
      layer drifts into them. Carried with that flux, the solute would pile
      up at the sink layer instead of at the surface (1D film test: peak
      two cells deep, surface cells depleted). hardtWondraCorrection (default
      true) removes the drift from the solute flux: phi_d = wetf grad(psi).Sf
      with laplacian(wetf, psi) = (mDot - psiL)/rho1 on the liquid cells, so
      the solute sees the liquid leave where the evaporation module puts the
      sharp interface flux (mDot); solute flux (alphaPhi - phi_d) w. No
      effect without evaporation or with liquidSink sharp.

    Water activity (vapour pressure lowering) at the evaporating surface:
    the interface evaporation module multiplies the saturation pressure of
    each liquid cell by a_w(w) of that cell:
        activity none;            // a_w = 1 (default)
        activity raoult;          // a_w = x_water, i ions per formula unit:
                                  //   x_w = (1-w)/Mw / ((1-w)/Mw + i w/Ms)
        activity norrish;         // a_w = x_w exp(-K (1 - x_w)^2)
        activity constant;        // a_w = activityValue (tests)
        activity table;           // activityTable ((w a_w) ...), linear
        molWeightSolute  58.44;   // Ms [kg/kmol]
        molWeightSolvent 18.015;  // Mw
        vantHoff         1;       // i (2 for NaCl in Raoult's law)
        norrishK         0;
        activityValue    1;

    Solubility and precipitation (precipitation true):
        wSat(T) = wSat + dWSatdT (T - TSat0)   (T of the cell, if solved)
        A liquid cell nucleates when w >= supersaturation*wSat and either
        it touches the surface (a cell with alpha < 0.5; nucleation surface,
        default) or nucleation anywhere is set; a liquid cell holding
        precipitate, or next to a cell holding at least sGrowthMin, grows it
        (heterogeneous growth) as soon as w > wSat (the thin dry residue a
        receding surface leaves in each cell it empties, ~alphaMin w
        rho1/rhoCrystal, does not count as a nucleus). In nucleated
        cells the excess solute rho1 alpha (w - wSat) V precipitates,
        instantly (precipitationTime 0) or relaxed over precipitationTime,
        into the immobile crystal field sSolute (crystal volume per cell
        volume, density rhoCrystal). Precipitate does not redissolve.
        Solute left in a cell that dries out (alpha < alphaMin) is
        deposited into sSolute too (dry residue), whether or not
        precipitation is on, so no solute is lost.

    Crust (porous shell) feedback reuses the continuum crust of the
    suspension module: with constant/suspensionProperties crust true (c0 0
    for a drop without insoluble particles), sSolute is added to the crust
    solids seen by the fluid (Kozeny-Carman drag, vapour diffusion through
    pores (1 - s)^n, Knudsen and crust-limited evaporation options). The
    particle locking of the suspension crust is unchanged.

    Solutal Marangoni stress: surfaceTensionProperties soluteField wSolute;
    dSigmadC [N/m per unit mass fraction]; c0 (reference w).

    soluteProperties:
        D             1e-9;      // solute diffusivity in the liquid [m2/s]
        w0            0.05;      // initial w where alpha > alphaMin
                                 // (if there is no 0/wSolute)
        alphaMin      1e-3;
        transport     true;      // false: w frozen (tests)
        hardtWondraCorrection true;
        // activity ... (above)
        precipitation false;
        wSat          0.264;
        dWSatdT       0;         // [1/K]
        TSat0         298.15;
        supersaturation 1;       // critical w/wSat for nucleation
        nucleation    surface;   // surface | anywhere
        rhoCrystal    2165;
        precipitationTime 0;     // [s]
        sGrowthMin    1e-3;      // crystal fraction of a growth nucleus
        TName         T;

    Limitations: constant solution density and viscosity; precipitation
    does not reduce the solution volume; the activity uses the cell-average
    w of the surface cell (resolve the enrichment layer, cell Peclet number
    v dx/D below ~1, or scale D with any drying acceleration F).

    Parallel: face terms are surfaceFields (processor and cyclic faces
    included); neighbour states across coupled faces via
    patchNeighbourField.

\*---------------------------------------------------------------------------*/

#ifndef Foam_soluteModel_H
#define Foam_soluteModel_H

#include "volFields.H"
#include "surfaceFields.H"
#include "fvMesh.H"
#include "fvMatrices.H"
#include "Tuple2.H"
#include "OFstream.H"
#include "interfaceEvaporation.H"

namespace Foam
{

class soluteModel
{
    const fvMesh& mesh_;
    dictionary dict_;
    scalar rhoL_;
    scalar D_, w0_, alphaMin_;
    bool transport_;
    bool hwCorrection_;

    word activity_;
    scalar Ms_, Mw_, vantHoff_, norrishK_, activityValue_;
    List<Tuple2<scalar, scalar>> activityTable_;

    bool precipitation_;
    scalar wSat0_, dWSatdT_, TSat0_, supersaturation_;
    word nucleation_;
    scalar rhoCrystal_, precipitationTime_, sGrowthMin_;
    word TName_;

    volScalarField w_;
    volScalarField sSolute_;
    volScalarField aw_;

    autoPtr<OFstream> logPtr_;

    //- Water activity of a solution of mass fraction w
    scalar activityOf(const scalar w) const;

    //- Saturation mass fraction at the temperature of a cell
    scalar wSat(const label celli) const;

    void writeLog(const volScalarField& alpha1, label nPrecipitated);

public:

    soluteModel
    (
        const fvMesh& mesh,
        const volScalarField& alpha1,
        const scalar rhoLiquid
    );

    //- Transport the solute with the liquid flux of the step just taken,
    //  precipitate, deposit the residue of dried cells, update a_w
    void correct
    (
        const volScalarField& alpha1,
        const surfaceScalarField& alphaPhi,
        const interfaceEvaporation* evapPtr = nullptr
    );

    //- Solute mass fraction field
    const volScalarField& w() const { return w_; }

    //- Precipitated crystal volume per cell volume
    const volScalarField& sSolute() const { return sSolute_; }

    //- Water activity per cell (1 outside the liquid)
    const volScalarField& waterActivity() const { return aw_; }

    //- Activity model other than none
    bool activityActive() const { return activity_ != "none"; }
};

}

#endif
