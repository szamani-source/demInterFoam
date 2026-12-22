/*---------------------------------------------------------------------------*\
Class
    Foam::interfaceEvaporation

Description
    Interface mass transfer module of libdemModules: diffusion-limited
    evaporation of the liquid (phase 1) into the gas (phase 2), one-field
    vapour approach of DropletSMOKE++ (Saufi et al. 2019), volumetric source
    smeared and shifted off the interface as in Hardt & Wondra (2008).
    Settings from the solver's evaporationProperties (see README in
    docs/evaporation). Used by compressibleDemInterFoam; solver-agnostic:
    the densities and conductivities are passed as cell fields.

\*---------------------------------------------------------------------------*/

#ifndef Foam_interfaceEvaporation_H
#define Foam_interfaceEvaporation_H

#include "volFields.H"
#include "surfaceFields.H"
#include "fvMesh.H"
#include "waterProperties.H"

namespace Foam
{

class interfaceEvaporation
{
public:

    const fvMesh& mesh_;
    bool evapActive;
    bool latentHeatActive;
    word interfaceDistance;
    scalar thetaMin;
    scalar smearWidth;
    scalar smearCutoff;
    word liquidSink;
    bool smearSource;
    //- Evaporate isolated liquid fragments: cells with
    //  residualAlphaMin < alpha <= 0.5 and no liquid (alpha > 0.5) face
    //  neighbour have no interface face, so the face model never dries
    //  them (default false: unchanged)
    bool residualEvaporation;
    scalar residualAlphaMin;
    scalar pAmbient;
    //- Rate of change of the liquid volume by phase change [m3/s]
    //  (-sum mDot V/rho_l, updated by correct()); solvers pass it to the
    //  particle coupling's liquid-volume conservation
    scalar dVliqDt = 0;
    evapCoeffs evap;
    //- Optional pore factor of a crust (suspension crustLimitedEvaporation):
    //  the interface coupling coefficient of a face is multiplied by the
    //  factor of its gas-side cell, as the YEqn diffusion is (nullptr:
    //  unchanged)
    const volScalarField* poreFactorPtr = nullptr;
    //- Vapour vented by bulk boiling (bulkBoiling) in the previous step
    //  [kg/s], added to the gas-side vapour source with the shape of the
    //  evaporation source, as pure vapour at ventT (0: unchanged)
    scalar ventMass = 0;
    scalar ventT = 373.15;
    //- Optional water activity of the liquid (solute module): the
    //  saturation pressure of a liquid cell is multiplied by its activity
    //  (nullptr: pure liquid, unchanged)
    const volScalarField* activityPtr = nullptr;
    //- Optional water factor (suspension waterLimit): 1 while a cell holds
    //  water, ramping to 0 as its liquid fraction reaches the solids volume
    //  it holds. A face's coupling coefficient is multiplied by the factor
    //  of its liquid-side cell, the gas-side cell's share of the sharp sink
    //  by the factor of the gas-side cell, residual evaporation and the
    //  Hardt-Wondra liquid sink by the cell's own factor (nullptr: unchanged)
    const volScalarField* waterFactorPtr = nullptr;

    volScalarField mDot;
    volScalarField psiG;
    volScalarField psiL;
    volScalarField::Internal divPC;
    volScalarField::Internal alphaSink;
    volScalarField::Internal YsPsiG;
    volScalarField::Internal TsPsiG;
    volScalarField::Internal QL;
    volScalarField::Internal YcG;
    volScalarField::Internal YcYsG;
    surfaceScalarField interfaceFace;
    labelList liquidCells;
    scalarList liquidYs;

    interfaceEvaporation(const fvMesh& mesh, const dictionary& dict);

    //- Recompute all sources. rho1/rho2: phase densities, kappa1/kappa2:
    //  phase conductivities (cell fields with coupled boundary values)
    void correct
    (
        const volScalarField& alpha1,
        const volScalarField& alpha2,
        const volScalarField& T,
        const volScalarField& Yv,
        const volScalarField& rho1,
        const volScalarField& rho2,
        const volScalarField& kappa1,
        const volScalarField& kappa2
    );
};

} // End namespace Foam

#endif
