/*---------------------------------------------------------------------------*\
    demInterFoam - shared modules (libdemModules)

Class
    Foam::variableSurfaceTension

Description
    Variable surface tension sigma(T, c) and the Marangoni (tangential)
    stress, switched on by constant/surfaceTensionProperties (absent = off:
    constant sigma, solvers bit-identical to v0.4.0).

    sigma(T, c) = sigma0 + sigmaTScale [g(T) - g(T0)] + dSigmadC (c - c0)

      model linear : g(T) = dSigmadT T
      model water  : g(T) = IAPWS (1994) water surface tension
                     235.8e-3 tau^1.256 (1 - 0.625 tau), tau = 1 - T/647.096
      model constant: sigma0 everywhere (Marangoni stress zero)

    sigma0 defaults to the case sigma (resolvedCouplingProperties,
    transportProperties or thermophysicalProperties), which stays the
    reference value for time-step limits. sigmaTScale multiplies the
    temperature dependence only (accelerated-drying cases scale it with the
    acceleration factor F, so that the Marangoni number and the ratio of
    Marangoni speed to surface recession speed are kept).

    The surface force with variable sigma (Brackbill et al. 1992;
    Seric, Afkhami & Kondic 2018) is
        f = sigma kappa grad(alpha) + grad_s(sigma) |grad(alpha)|,
        grad_s = (I - n n) grad.
    The normal part keeps the validated demInterFoam treatment (paraboloid
    curvature, potential form mu = sigma K with the PLIC face fraction), with
    the local sigma. The tangential part is added as a face force, the
    face-normal component of the cell force (fvc::reconstruct in the
    momentum equation returns it):
      marangoniForm cell (default):
        f_c = (I - n_c n_c).grad(sigma)_c |grad(alpha)|_c,
        F_f = f_f . S_f/|S_f|;
        tangential by construction: no normal force from the normal
        variation of sigma.
      marangoniForm face:
        F_f = [snGrad(sigma) - (S_f/|S_f| . n_f)(n_f . grad(sigma)_f)]
              |grad(alpha)|_f.
        The compact snGrad and the interpolated cell gradient differ where
        sigma has a kink across the interface (surfaceTemperature liquid);
        the remainder is a normal force varying along the surface. In the
        two-layer benchmark it drove a pressure-driven circulation (return
        flow 23% too strong in one layer, independent of the mesh).

    Temperature seen by the surface (surfaceTemperature):
      liquid (default): T of the liquid cells (alpha >= alphaLiquid),
              extended across the interface into the gas by nLayers
              point-neighbour layers. In an evaporating drop the gas side has
              normal temperature gradients ~100 times the tangential ones; a
              few degrees of error in the interface normal would leak them
              into grad_s(sigma). The liquid conducts ~20x better, so its
              normal gradient (and the leak) is small.
      cell  : T of every cell (exact when T is smooth across the interface,
              e.g. the two-layer benchmark).
    normalForce reference is for accelerated cases whose sigma0 was lowered
    (test 2: sigma0 = 0.002 N/m): with sigmaTScale = F the Marangoni stress
    is right, but the relative variation of sigma (and of the capillary
    pressure) would be F*0.072/sigma0 ~ 1800 times the real one. In water
    the real variation is ~2e-4 per 0.1 K, so dropping it from the normal
    force is exact to that order.

    liquidDepth: the first liquid layer next to a staircase interface takes
    the latent-heat sink unevenly; the sample can start liquidDepth point-
    neighbour layers deeper (the extension then covers nLayers +
    liquidDepth layers). Default 0: sampling deeper biases the surface
    temperature towards the interior, which does not converge away on a
    fixed number of layers (two-layer benchmark interface speed +8.6/+5.6%
    at N 16/32 with liquidDepth 1, against -10.9/-4.7% with 0).

    nSmooth: the liquid cells next to a staircase interface sit at depths
    of 0 to 1.6 cells and receive the latent-heat sink unevenly, so their
    temperature carries cell-scale noise (0.5 K peak to peak, 0.15 K rms
    for the drying drop at 5 cells per radius, symmetric case), as large
    as the ~0.1 K front-to-rear difference of a drop in a 1 m/s stream.
    Each pass replaces the band values by the mean over point neighbours in
    the band (processor/cyclic-synchronised); a mode-1 variation over a
    5-cell radius loses ~1-2% per pass, cell-scale noise is removed.
    Symmetric drying drop (still air, sigmaTScale 50), mean spurious
    interface speed at 0.25 ms: 0.20 m/s with no smoothing, 0.07 m/s with
    nSmooth 4, 0.034 m/s with nSmooth 8 (default), 0.024 m/s with
    nSmooth 16, 0.012 m/s with liquidDepth 1 + nSmooth 8 (Marangoni off:
    0.002 m/s). Two-layer benchmark interface speed with nSmooth 8:
    -8.8/-2.1% at N 16/32 (first order, as without smoothing).

    Concentration (solutal Marangoni, later solute module): the field named
    by soluteField is sampled the same way.

    The extension and all stencils run through syncPointList and coupled
    patch evaluation: identical on processor, cyclic and processorCyclic
    boundaries.

    Dictionary (constant/surfaceTensionProperties):
        model              linear;   // constant | linear | water
        T0                 309.5;    // reference temperature [K]
        dSigmadT           -1.6e-4;  // linear model [N/m/K]
        sigma0             0.072;    // optional, default the case sigma
        sigmaTScale        1;
        marangoni          true;     // tangential stress (false: sigma(T)
                                     // in the normal force only)
        marangoniForm      cell;     // cell | face, see above
        marangoniNetForce  keep;     // keep | remove: remove takes the net
                                     // Marangoni force out (uniform force
                                     // along the interface band), keeping
                                     // the surface flow; for F-scaled drops,
                                     // whose migration force relative to
                                     // drag is ~F times too large
        marangoniStart     0;        // [s] stress off before this time,
        marangoniRamp      0;        // [s] then raised linearly over this
                                     // time (skips the impulsive start of
                                     // a drop put into hot gas)
        normalForce        variable; // variable: local sigma in the normal
                                     // (curvature) force and the point-
                                     // particle capillary force; reference:
                                     // sigma0 there, sigma(T, c) only in
                                     // the Marangoni stress
        surfaceTemperature liquid;   // liquid | cell
        alphaLiquid        0.99;
        nLayers            3;
        liquidDepth        0;        // liquid layers skipped next to the
                                     // interface (liquid mode)
        nSmooth            8;        // smoothing passes of the surface
                                     // value (liquid mode), see below
        TName              T;
        soluteField        none;     // field name of c (none: off)
        dSigmadC           0;        // [N/m per unit of c]
        c0                 0;
        sigmaMin           0;        // floor [N/m] (normalForce variable only)
        writeFields        true;     // write sigmaST at write times

\*---------------------------------------------------------------------------*/

#ifndef variableSurfaceTension_H
#define variableSurfaceTension_H

#include "fvCFD.H"

namespace Foam
{

class variableSurfaceTension
{
    const fvMesh& mesh_;
    word model_;
    scalar sigma0_;
    scalar T0_;
    scalar dSigmadT_;
    scalar sigmaTScale_;
    bool marangoni_;
    word marangoniForm_;
    bool removeNetForce_;
    scalar marangoniStart_;
    scalar marangoniRamp_;
    bool variableNormal_;
    word surfaceTemperature_;
    scalar alphaLiquid_;
    label nLayers_;
    label nSmooth_;
    label liquidDepth_;
    word TName_;
    word soluteField_;
    scalar dSigmadC_;
    scalar c0_;
    scalar sigmaMin_;

    //- Surface tension field (cells), extended surface values
    mutable volScalarField sigma_;

    //- Time index of the last update
    mutable label timeIndex_;

    //- Temperature part g(T)
    scalar g(const scalar T) const;

    //- Liquid-side value of a cell field extended across the interface
    tmp<volScalarField> surfaceValue
    (
        const volScalarField& f,
        const volScalarField& alpha1
    ) const;

public:

    variableSurfaceTension(const fvMesh& mesh, const dictionary& dict, scalar sigmaCase);

    //- Selector: null pointer when constant/surfaceTensionProperties is absent
    static autoPtr<variableSurfaceTension> New(const fvMesh& mesh, scalar sigmaCase);

    //- sigma(T, c)
    scalar sigma(const scalar T, const scalar c = 0) const;

    //- Update the sigma field (once per time step)
    void correct(const volScalarField& alpha1) const;

    //- Surface tension field (call correct first)
    const volScalarField& sigmaField() const { return sigma_; }

    //- Ramp factor of the Marangoni stress at the current time
    scalar marangoniFactor() const;

    bool marangoni() const
    {
        return marangoni_ && (model_ != "constant" || soluteField_ != "none");
    }

    //- Local sigma in the normal force (else sigma0)
    bool variableNormal() const { return variableNormal_; }
    bool removeNetForce() const { return removeNetForce_; }

    //- Face Marangoni force (per unit volume, face-normal component)
    tmp<surfaceScalarField> marangoniForce
    (
        const volScalarField& alpha1,
        const surfaceVectorField& nHatf,
        const surfaceVectorField& gradAlphaf
    ) const;

    scalar sigma0() const { return sigma0_; }
};

} // End namespace Foam

#endif
