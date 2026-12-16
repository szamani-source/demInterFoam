/*---------------------------------------------------------------------------*\
Class
    Foam::capillaryTimeStep

Description
    Capillary time-step limit (Brackbill et al. 1992), module of
    libdemModules:
        dt < C sqrt( (rho1 + rho2)/2 h^3 / (2 pi sigma) )
    over interface cells, h the smallest centre-to-centre distance of the
    cell. Interface cells are mixed cells and cells next to a face where
    alpha crosses 0.5, processor and cyclic faces included, so serial and
    parallel runs choose the same step.

\*---------------------------------------------------------------------------*/

#ifndef Foam_capillaryTimeStep_H
#define Foam_capillaryTimeStep_H

#include "volFields.H"
#include "surfaceFields.H"
#include "fvMesh.H"

namespace Foam
{

class capillaryTimeStep
{
    const fvMesh& mesh_;
    scalar coeff_;
    scalar sigma_;
    scalarField hCell_;

public:

    capillaryTimeStep(const fvMesh& mesh, scalar coeff, scalar sigma);

    //- Limit runTime's deltaT. rhoAvg: (rho1 + rho2)/2 per cell
    void limit
    (
        Time& runTime,
        const volScalarField& alpha1,
        const scalarField& rhoAvg
    ) const;
};

} // End namespace Foam

#endif
