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
        resolvedSolid true;   // lambda mixing for resolved particles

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
    bool resolvedSolid_;

    //- Current particle temperatures
    tableType Tp_;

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
