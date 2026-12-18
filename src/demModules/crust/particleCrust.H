/*---------------------------------------------------------------------------*\
    demInterFoam - crust / locking module for point particles (libdemModules)

Class
    Foam::particleCrust

Description
    Locking of a particle shell on a drying drop (milestone M1).

    While a particle-laden drop dries, the receding surface sweeps particles
    into a shell. Once the shell is jammed (the "locking point", R/R0 ~ 0.55
    for test 2) it cannot shrink any further: the outer radius of the grain
    is fixed and the liquid surface recedes into the pores of the shell.
    Without this module the sub-cell capillary force keeps pulling the
    point particles inward with the receding surface, the shell is
    compressed and particles are expelled.

    Model (cell-scale porous shell, resolved in 3D):
      - criterion coverage (default): the skin of particles cut by the
        liquid surface is jammed once its coverage (projected particle area
        over the area of the sphere through their centres, within the
        domain) has stayed above coverageLock (default 0.8; random close
        packing of frictional discs ~0.77-0.84) for nLockSteps steps. Then
        every surface particle with a contact locks, and the network below
        locks through particles with at least zLock (default 3) contacts
        that touch a locked one; particles caught later lock when they
        touch the crust. One drop per case (radii from 'centre').
      - criterion contacts (local, locks small clusters early): a particle
        is jammed when it has at least zLock contacts
        (centre distance < (R1 + R2)(1 + contactTol), mirror images across
        symmetry planes and periodic images included), or, with
        criterion solidsFraction, when the kernel solids fraction around it
        is at least phiLock (MP-PIC parcels have no contacts).
      - A jammed particle locks after it has been jammed for nLockSteps
        consecutive steps and it is either cut by the liquid surface (the
        shell skin) or touches a locked particle (the rest of the jammed
        network). Locking propagates through the network in the same step.
      - A locked particle is a fixed part of the rigid shell: the parcel is
        made inactive (OpenFOAM's active flag, written with the cloud, so
        locks survive restarts and decomposition), its velocity is zero and
        it is an immovable body in sphereContact. It keeps its volume in the
        fluid fraction and its drag (a fixed porous medium for the liquid
        and gas, two-way coupled) and the sub-cell capillary reaction on the
        liquid.
      - The VoF liquid surface is free to recede through the locked shell
        (the pores are sub-cell); in dry shell cells the vapour diffuses
        through the pore space: rho D eps^diffusionExponent (default 1, the
        fluid-fraction form already in YEqn; 1.5 = Bruggeman tortuosity).

    Output (postProcessing/crust/crust.dat, quantities for the 1D model):
      t, locked and total particle counts, locked fraction, mean radius of
      the locked particles, crust inner and outer radius (10th/90th
      percentiles of r -/+ R_p over locked particles), crust porosity,
      receding-front radius (|grad alpha|-weighted mean radius of the liquid
      surface), liquid volume, equivalent liquid radius, and the lock time
      and lock radius (first time the locked fraction reaches lockFraction).
      Radii are measured from 'centre'; the domain solid-angle fraction
      (1/8 for an octant) is found from the symmetry planes through it.

    constant/crustProperties (absent: module off)
        criterion       coverage;   // coverage | contacts | solidsFraction
        coverageLock    0.8;        // coverage criterion
        zLock           3;          // contacts (4 for criterion contacts)
        contactTol      0.02;       // gap tolerance (fraction of R1 + R2)
        phiLock         0.55;       // solidsFraction criterion
        nLockSteps      5;          // consecutive jammed steps before lock
        lockFraction    0.5;        // locked fraction that defines t_lock
        centre          (0 0 0);    // drop centre for the radii
        diffusionExponent 1;        // vapour diffusion rho D eps^n
        writeInterval   10;         // steps between crust.dat lines

\*---------------------------------------------------------------------------*/

#ifndef particleCrust_H
#define particleCrust_H

#include "fvMesh.H"
#include "IOdictionary.H"
#include "volFields.H"
#include "OFstream.H"
#include "HashTable.H"
#include "labelPair.H"
#include "periodicImages.H"

namespace Foam
{

class particleCrust
{
    const fvMesh& mesh_;
    IOdictionary dict_;

    word criterion_;
    label zLock_;
    scalar contactTol_;
    scalar phiLock_;
    scalar coverageLock_;
    label nLockSteps_;
    scalar lockFraction_;
    point centre_;
    scalar diffusionExponent_;
    label writeInterval_;

    //- Symmetry planes (point, unit normal)
    List<point> symP_;
    List<vector> symN_;

    //- Fraction of the full sphere around centre covered by the domain
    scalar fDomain_;

    //- Coverage criterion: skin jammed, consecutive steps above
    //  coverageLock, last coverage and number of surface particles
    bool jammed_;
    label jamSteps_;
    scalar coverage_;
    label nSurface_ = 0;

    //- Consecutive jammed steps, by (origProc, origId)
    HashTable<label, labelPair, labelPair::hasher> jamCount_;

    scalar tLock_;
    bool lockedAtStart_ = false;
    scalar RLock_;
    label nCalls_;

    autoPtr<OFstream> os_;

    //- Contacts of each particle (indices into the global list) and the
    //  number of mirror (symmetry-plane) contacts
    void contacts
    (
        const List<point>& x,
        const scalarList& d,
        const periodicImages& periodic,
        List<DynamicList<label>>& nbr,
        labelList& nMirror
    ) const;

public:

    particleCrust(const fvMesh& mesh);

    //- Module present (constant/crustProperties exists)
    static bool present(const fvMesh& mesh);

    const word& criterion() const { return criterion_; }
    scalar diffusionExponent() const { return diffusionExponent_; }

    //- Update the locks. All lists are global (same on every processor).
    //  locked: in = current locks, out = current + new. Returns the number
    //  of newly locked particles.
    label update
    (
        const labelList& procId,
        const labelList& id,
        const List<point>& x,
        const scalarList& d,
        const boolList& atSurface,
        const scalarList& solids,
        const periodicImages& periodic,
        boolList& locked
    );

    //- Write the crust state (master; collective for the field sums)
    void write
    (
        const List<point>& x,
        const scalarList& d,
        const boolList& locked,
        const volScalarField& alpha,
        const volScalarField& alphac
    );
};

} // End namespace Foam

#endif
