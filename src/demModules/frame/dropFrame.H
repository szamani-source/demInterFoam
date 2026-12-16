/*---------------------------------------------------------------------------*\
Class
    Foam::dropFrame

Description
    Keeps a drop (phase 1) centred in a uniform stream. Module of
    libdemModules, used by demInterFoam and compressibleDemInterFoam.

    Dictionary (sub-dictionary holdDrop of the solver's case file):
        active     true;
        mode       frame;      // frame | force
        direction  (1 0 0);
        origin     (0 0 0);
        tau        1e-4;       // recentring time constant [s]
        g0         0;          // initial frame acceleration guess
        Uair       5;          // frame: lab air speed [m/s]
        Vf0        0;          // frame: initial frame velocity
        inletPatch inlet;      // frame: patch whose velocity is Uair - Vf

    mode force: a uniform body acceleration (through g) holds the drop in a
    fixed stream (terminal-velocity frame). mode frame: the domain moves with
    the drop; its velocity Vf(t) follows the drop, the inlet velocity is
    Uair - Vf and every cell feels the frame acceleration -dVf/dt (through g).
    The acceleration is set by a PID law on the liquid centroid.

\*---------------------------------------------------------------------------*/

#ifndef Foam_dropFrame_H
#define Foam_dropFrame_H

#include "volFields.H"
#include "surfaceFields.H"
#include "fvMesh.H"
#include "gravityMeshObject.H"

namespace Foam
{

class dropFrame
{
    const fvMesh& mesh_;
    bool active_;
    vector dir_;
    vector origin_;
    scalar tau_;
    scalar gI_;
    scalar g_;
    scalar xOld_;
    scalar u_;
    vector gBase_;
    bool frame_;
    scalar Uair_;
    scalar Vf_;
    label inlet_;

public:

    dropFrame(const fvMesh& mesh, const dictionary& dict, const vector& gBase);

    bool active() const { return active_; }

    //- Update the frame acceleration (in g), gh, ghf and the inlet velocity.
    //  rhoL: liquid density (cell values). Returns the liquid mass.
    scalar correct
    (
        const volScalarField& alpha1,
        const scalarField& rhoL,
        volVectorField& U,
        const meshObjects::gravity& g,
        volScalarField& gh,
        surfaceScalarField& ghf,
        const dimensionedScalar& ghRef
    );
};

} // End namespace Foam

#endif
