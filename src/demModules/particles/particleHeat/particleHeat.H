/*---------------------------------------------------------------------------*\
    demInterFoam - particle temperature module (libdemModules)

Class
    Foam::particleHeat

Description
    Particle temperature and two-way heat exchange with the fluid, for point
    (unresolved) and resolved particles. Switched on by the file
    constant/particleHeatProperties (absent = off: particles thermally
    passive, results unchanged). Needs the energy equation (solveEnergy).

    Point particles (lumped capacity, Biot << 1 for um particles):
        m cp dTp/dt = hA (Tf - Tp),   hA = Nu k_f pi d
    with Tf the kernel-averaged fluid temperature, k_f the mixture
    conductivity at the particle and Nu from Ranz-Marshall
    (2 + 0.6 Re^1/2 Pr^1/3) or pure conduction (Nu = 2). The fluid receives
    -hA (Tf - Tp) spread with the particle's kernel weights. Both sides are
    integrated with backward Euler in one step (partial elimination, as the
    implicit drag), which is unconditionally stable for particle thermal
    response times far below the time step and conserves energy exactly:
        fluid source  hA' (Tp^n - T),  hA' = hA C/(C + hA dt),  C = m cp
        particle      Tp' = (C Tp^n + hA dt Tf')/(C + hA dt)
    Unsteady conduction (history true, default): the quasi-steady Nu law
    misses the heat stored in the fluid boundary layer, which dominates for
    t ~ tau when rho_p cp_p is not much larger than rho_f cp_f (40% error in
    Tp against exact conduction for silica in water). The exact Laplace-space
    solution for an isothermal sphere in a conducting fluid,
    q = 4 pi k R (1 + R sqrt(s/alpha)) dT, gives the heat analogue of the
    Basset force:
        Q = hA dT + 4 pi k R  R/sqrt(pi alpha) int_0^t (d dT/ds)/sqrt(t - s) ds
    (dT = Tf - Tp, alpha = k/(rho cp) of the fluid at the particle; initial
    jump included). The integral is evaluated exactly for piecewise linear
    dT over the last historyWindow steps; its newest interval is implicit.
    The history is not written at restart (it restarts empty).
    Coarse-grained parcels (coarseGrainRatio l) exchange as l^3 particles
    of diameter d/l: hA scales by l^2.

    Resolved particles (fictitious domain): the energy equation is solved
    in the particle too, the solid being a third "phase" of volume fraction
    lambda (Feng & Michaelides 2009 style):
        rhoCp   = (1 - lambda) rhoCp_fluid + lambda rho_p cp_p
        kappa   = harmonic mix of the fluid and particle conductivities
        flux    = (1 - lambda_f) rhoCpPhi_fluid + lambda_f rho_p cp_p phi
    The particle temperature is the lambda rho cp weighted mean over its
    cells. Interface conduction, particle heat capacity and the two-way
    exchange then follow from the energy equation itself.

    Dictionary constant/particleHeatProperties:
        cpParticle   700;     // [J/kg/K]  (silica ~ 730)
        kParticle    1.4;     // [W/m/K]   (silica ~ 1.4)
        T0           -1;      // initial particle T [K]; < 0: fluid T at
                              // the particle on the first step
        nusselt      ranzMarshall;  // or conduction (Nu = 2)
        history      true;    // unsteady conduction (history) term
        historyWindow 1000;   // steps kept in the history
        resolvedSolid true;   // lambda mixing for resolved particles
        stencil      auto;    // point particles: fluid temperature and heat
                              // deposit in the particle's own cell (cell),
                              // over the drag kernel (kernel), or cell when
                              // d < cell size else kernel (auto, default).
                              // The kernel (width max(3h, 3d)) reaches far
                              // beyond a sub-cell particle: at an interface
                              // it bridges hot gas and liquid over 3 cells
                              // and makes a drop dry ~30% too fast.

    State: particle temperatures keyed by (origProc, origId), kept on every
    processor (computed from reduced data) and written to
    <time>/uniform/particleTemperature, so restarts and decomposePar keep
    them.

\*---------------------------------------------------------------------------*/

#ifndef particleHeat_H
#define particleHeat_H

#include "fvCFD.H"
#include "HashTable.H"
#include "labelPair.H"
#include "regIOobject.H"

namespace Foam
{

class particleHeat
:
    public regIOobject
{
public:

    typedef HashTable<scalar, labelPair, labelPair::hasher> tableType;

private:

    const fvMesh& mesh_;

    scalar cp_;
    scalar k_;
    scalar T0_;
    word nusselt_;
    word stencil_;
    bool resolvedSolid_;

    //- Current particle temperatures
    tableType Tp_;

    //- History of dT = Tf - Tp (unsteady conduction term)
    struct history
    {
        scalar t0 = 0;      // first time the particle was seen
        scalar J0 = 0;      // dT jump at t0
        DynamicList<scalar> t;
        DynamicList<scalar> dT;
    };
    bool history_;
    label historyWindow_;
    HashTable<history, labelPair, labelPair::hasher> hist_;

    //- Temperatures at the start of the current time step
    tableType Tp0_;
    label timeIndex0_;

public:

    TypeName("particleHeat");

    particleHeat(const fvMesh& mesh, const dictionary& dict);

    //- Construct from constant/particleHeatProperties if present (else null)
    static autoPtr<particleHeat> New(const fvMesh& mesh);

    virtual ~particleHeat() = default;

    scalar cp() const { return cp_; }
    scalar k() const { return k_; }
    bool resolvedSolid() const { return resolvedSolid_; }
    const word& stencil() const { return stencil_; }

    bool historyOn() const { return history_; }

    //- History integral int (d dT/ds)/sqrt(tNew - s) ds over the stored
    //  intervals (up to time tn), and the last stored point (tn, dTn).
    //  Creates the history (jump dTstart at tStart) if the particle is new.
    scalar historyIntegral
    (
        const labelPair& key,
        const scalar tNew,
        const scalar tStart,
        const scalar dTstart,
        scalar& dTn
    );

    //- Store dT at time t (replaces the last point if t is unchanged)
    void recordHistory(const labelPair& key, const scalar t, const scalar dT);

    //- Nusselt number for a particle Reynolds and Prandtl number
    scalar Nu(const scalar Re, const scalar Pr) const;

    //- Store the start-of-step temperatures once per time step
    void beginStep();

    //- Start-of-step temperature of a particle (Tinit if unknown: T0, or
    //  the supplied fluid temperature when T0 < 0)
    scalar Tp0(const labelPair& key, const scalar Tfluid) const;

    //- Current temperature (Tfluid if unknown)
    scalar Tp(const labelPair& key, const scalar Tfluid) const;

    void set(const labelPair& key, const scalar T) { Tp_.set(key, T); }

    const tableType& table() const { return Tp_; }

    //- Drop particles that no longer exist
    void retain(const List<labelPair>& keys);

    virtual bool writeData(Ostream& os) const;
    virtual bool readData(Istream& is);
};

} // End namespace Foam

#endif
