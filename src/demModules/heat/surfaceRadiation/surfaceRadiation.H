/*---------------------------------------------------------------------------*\
Class
    Foam::surfaceRadiation

Description
    Grey radiation exchange between the condensed phase (drop, crust) and
    distant surroundings at Tsurroundings (heated walls of a drying chamber,
    hot-air duct): q = emissivity sigma (Tw^4 - Ts^4) per unit drop surface.
    The gas is transparent. The surface is the area density of the
    condensed fraction phi (liquid alpha1, plus the crust solids where a
    suspension crust is on): a = 2 phi |grad phi|, whose volume integral is
    the surface area and which puts the heat on the liquid side of the
    interface. Linearised implicitly about the current T:
        S = eps sigma a (Tw^4 + 3 T*^4) - 4 eps sigma a T*^3 T.

    Off unless evaporationProperties holds a radiation subdictionary with
    active true:

        radiation
        {
            active          true;
            emissivity      0.95;
            Tsurroundings   374.15;   // K
        }

    Parallel: fvc::grad uses the coupled (processor, cyclic) values of phi.

\*---------------------------------------------------------------------------*/

#ifndef Foam_surfaceRadiation_H
#define Foam_surfaceRadiation_H

#include "volFields.H"
#include "fvMatrices.H"
#include "fvMesh.H"

namespace Foam
{

class surfaceRadiation
{
    const fvMesh& mesh_;
    bool active_;
    scalar emissivity_;
    scalar Tw_;
    //- Radiative power absorbed in the last call [W]
    mutable scalar power_;

public:

    surfaceRadiation(const fvMesh& mesh, const dictionary& parentDict);

    bool active() const { return active_; }

    //- Source term S(T) [W/m3] for the energy equation (TEqn -= source)
    tmp<fvScalarMatrix> source
    (
        const volScalarField& phi,
        const volScalarField& T
    ) const;

    scalar power() const { return power_; }
};

}

#endif
