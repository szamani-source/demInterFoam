/*---------------------------------------------------------------------------*\
Class
    Foam::bulkBoiling

Description
    Bulk (volumetric) boiling of the liquid, module of libdemModules. Once
    the liquid inside a drop is shielded from the gas (a crust that limits
    the surface evaporation, or a core that has heated through), the heat
    that still flows in can raise it above the boiling point. The interface
    evaporation model cannot remove it there: its surface vapour pressure is
    capped below the ambient pressure, and a liquid cell inside the drop has
    no interface. This module boils it off:

        in every liquid cell (alpha >= alphaMin) with T > T_b, the excess
        sensible heat is turned into latent heat. The boiled mass m brings
        the cell back to T_b (or empties its boilable liquid):
            m = rhoCp V (T - T_b)/(L(T_b) + (rhoCp1 - rhoCp2)(T - T_b)/rho1)
        (the vapour leaves the cell; gas of the same volume takes the place
        of the liquid, so a void opens in the core and the step is
        divergence-free). Energy: liquid enthalpy and latent heat leave the
        cell exactly.

    T_b = T_sat(p_boil) + superheat, T_sat from the evaporation module's
    pSat model (IAPWS by default) inverted by bisection; p_boil is the
    ambient pressure unless given (e.g. the pressure in a core sealed by a
    crust).

    The vapour is vented: the evaporation module adds the boiled mass rate
    of the step to its gas-side vapour source of the next step (pure vapour
    at T_b, same shape as the evaporation source), so it humidifies and
    pushes the gas near the drop as the surface evaporation does, and it is
    logged as "Boiling: mDot = ... kg/s" (count it with the evaporation
    rate for the mass loss).

    Off unless evaporationProperties holds a boiling subdictionary with
    active true:

        boiling
        {
            active      true;
            pressure    101325;   // Pa, default: pAmbient
            superheat   0;        // K above T_sat before boiling starts
            alphaMin    0.5;      // only cells that are mostly liquid boil:
                                  // the gas-side fringe of the interface
                                  // (one temperature with the hot gas) is
                                  // left to the evaporation model
        }

    Applied once per time step after the PIMPLE loop (alpha1 and T are
    changed in place). Cell-local, so serial and parallel runs agree.

\*---------------------------------------------------------------------------*/

#ifndef Foam_bulkBoiling_H
#define Foam_bulkBoiling_H

#include "volFields.H"
#include "fvMesh.H"
#include "waterProperties.H"

namespace Foam
{

class bulkBoiling
{
    const fvMesh& mesh_;
    bool active_;
    scalar pBoil_;
    scalar superheat_;
    scalar alphaMin_;
    scalar Tb_;
    //- Boiled mass rate of the last step [kg/s] and volume [m3]
    scalar mDot_;
    scalar dVliq_;
    scalar mTotal_;

public:

    bulkBoiling
    (
        const fvMesh& mesh,
        const dictionary& evapDict,
        const evapCoeffs& evap,
        const scalar pAmbient
    );

    bool active() const { return active_; }

    //- Boiling temperature [K]
    scalar Tboil() const { return Tb_; }

    //- Boil the superheated liquid. rhoCp1/rhoCp2: volumetric heat
    //  capacities of the phases (cells); rho1: liquid density (cells);
    //  residual (optional): volume fraction that cannot boil (solids
    //  packing); dAlpha (optional, sized nCells): set to the alpha change
    //  of each cell. Returns the boiled mass [kg].
    scalar correct
    (
        volScalarField& alpha1,
        volScalarField& T,
        const scalarField& rhoCp1,
        const scalarField& rhoCp2,
        const scalarField& rho1,
        const evapCoeffs& evap,
        const scalarField* residual = nullptr,
        scalarField* dAlpha = nullptr
    );

    //- Boiled mass rate of the last step [kg/s]
    scalar mDot() const { return mDot_; }

    //- Liquid volume boiled in the last step [m3]
    scalar dVliquid() const { return dVliq_; }

    //- Saturation temperature at pressure p [K]
    static scalar Tsat(const evapCoeffs& evap, const scalar p);
};

}

#endif
