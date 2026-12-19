/*---------------------------------------------------------------------------*\
    demInterFoam - resolved CFD-DEM coupling for VOF flows (ESI OpenFOAM v2606)

Class
    Foam::resolvedCoupling

Description
    Fictitious-domain / direct-forcing immersed boundary coupling between an
    incompressible two-phase VOF flow and the spherical parcels of an
    OpenFOAM colliding (DEM) cloud.

    Per time step:
      1. moveParticles(): half impulse with the stored hydrodynamic force,
         DEM evolve (contacts, velocity-Verlet), second half impulse.
      2. updateSolidFraction(): lambda (0..1) per cell, sub-cell sampling in
         cut cells, nearest particle id, outward surface normal.
      3. extrapolateAlpha(): overwrite alpha inside the particles so that the
         virtual interface meets the particle surface at the contact angle.
      4. (fluid PIMPLE solve by the solver)
      5. correctVelocity(): rigid-body velocity imposed in solid cells,
         momentum-exchange force and torque on each particle, projection to
         restore a divergence-free flux.

    Hydrodynamic force on particle k (stored, applied in the next step):
        F_k = sum_c lambda rho (U* - U_t) V/dt          (momentum exchange)
            - g sum_c lambda rho V                      (hydrostatic buoyancy)
            + d/dt( sum_c lambda rho V U_t )            (internal fluid inertia)
    Surface tension (CSF) acts on the fictitious fluid and therefore enters
    the momentum-exchange term: capillary forces need no separate model.

\*---------------------------------------------------------------------------*/

#ifndef resolvedCoupling_H
#define resolvedCoupling_H

#include "fvCFD.H"
#include "vector2D.H"
#include "basicKinematicCollidingCloud.H"
#include "periodicImages.H"
#include "particleCrust.H"
#include "particleHeat.H"
#include "variableSurfaceTension.H"
#include "OFstream.H"
#include "indexedOctree.H"
#include "treeDataPoint.H"

namespace Foam
{

class resolvedCoupling
{
public:

    struct particleInfo
    {
        label procId;
        label id;
        point x;
        vector U;
        vector omega;
        scalar d;
        scalar mass;
        //- Locked into a rigid crust (parcel inactive), crust module
        bool locked;
    };

private:

    const fvMesh& mesh_;
    basicKinematicCollidingCloud& cloud_;
    const volScalarField& rho_;
    const uniformDimensionedVectorField& g_;

    IOdictionary dict_;

    //- Contact angle through the liquid (alpha1 phase) [rad]
    scalar theta_;

    //- Sub-cell samples per direction for cut cells
    label nSample_;

    //- Number of alpha extrapolation passes
    label nExtrapolation_;

    //- Extrapolation model: directional (Xia/Kamlah A) or fujita (model B)
    word extrapolationModel_;

    //- Pseudo-time iterations for the fujita model
    label nPseudo_;

    //- Apply the projection after the forcing (explicit mode only)
    bool project_;

    //- Coupling mode:
    //  directForcing : explicit IB force f = lambda rho (Ut - U~)/dt added
    //                  to the momentum equation after the predictor and
    //                  BEFORE the density-weighted pressure equation, so
    //                  div(U) = 0 is enforced by interFoam's own p_rgh solve
    //  penalization  : implicit Brinkman penalization (experimental)
    //  explicitPost  : forcing + unweighted projection after PIMPLE (v0.1)
    word mode_;
    bool penalization_;
    bool directForcing_;

    //- Stored IB force density from the last directForcing call
    volVectorField fIB_;

    //- Direct forcing from the forcing-free predictor (Uhlmann 2005):
    //  the previous force is removed from the current velocity before the
    //  new force is computed, f = lambda (f_old + rho (Ut - U)/dt), so the
    //  rigid velocity is reached where lambda = 1 and partial cells blend
    bool forcingMemory_;

    //- Solid-fraction method: "sampling" (n^3 points per cell) or
    //  "cutCell" (signed distance at the cell points, cell clipped along
    //  its iso-surface, Roenby et al. 2016; exact for planes, second order
    //  for the sphere, any polyhedral cell)
    word solidFractionMethod_;

    //- Weight of fvc::ddtCorr in phiHbyA (1: standard)
    scalar ddtCorrCoeff_;

    //- Penalty factor beta: source = beta*lambda*rho/dt*(Ut - U)
    scalar beta_;

    //- Rigid-body target velocity in particle cells
    volVectorField Ut_;

    //- Surface tension coefficient (constant)
    scalar sigma_;

    //- Correct the interface normal near particle surfaces
    bool correctNormal_;

    //- Half-width of the normal-correction band [cell sizes]
    scalar bandWidth_;

    //- Apply the normal correction only on the faces that separate solid
    //  (lambda >= 0.5) from fluid cells: staircase analogue of the
    //  constantAlphaContactAngle wall condition
    bool surfaceFacesOnly_;

    //- Remove the CSF force on faces inside the particle (lambda_f > 0.5)
    bool zeroCSFInSolid_;

    //- Use the contact-line capillary force (else CSF inside the solid)
    bool contactLine_;

    //- Sphere surface sampling for the contact line (azimuth, polar)
    label nPhi_;
    label nTheta_;

    //- Alpha field pointer (set by surfaceTensionForce for correctVelocity)
    mutable const volScalarField* alphaPtr_;

    //- Curvature model: csf (-div(nHat)) or paraboloid (Jibben et al. 2019
    //  least-squares paraboloid through the PLIC facet centres)
    word curvatureModel_;

    //- Add contact-angle ghost points to the paraboloid fit near particles
    bool contactGhost_;

    //- Hold the particles in place (forces still computed)
    bool fixedParticles_;
    //- Velocity of fixed particles (prescribed motion test)
    vector prescribedU_;

    //- Do not integrate particle rotation (test option)
    bool lockRotation_;

    //- Virtual-mass stabilisation for light resolved particles (Schwarz,
    //  Kempe and Froehlich 2015, J. Comput. Phys. 281): both sides of the
    //  particle equation get Cv rho_f V dU/dt, implicit on the left and
    //  lagged (previous step) on the right,
    //    (m + Cv rho_f V)(U^n+1 - U^n)/dt = F + Cv rho_f V (U^n - U^n-1)/dt,
    //  and likewise for the rotation. Explicit direct forcing is unstable
    //  below a density ratio of about 1.2 (ten Cate E4: 1.17) without it.
    //  virtualMassCoeff Cv (default 0 = off; Schwarz et al. use 1)
    scalar virtualMassCv_;

    //- Velocity and angular velocity of each resolved particle at the
    //  previous step (virtual-mass stabilisation), keyed by
    //  (origProc, origId)
    HashTable<vector, labelPair, labelPair::hasher> vmU0_;
    HashTable<vector, labelPair, labelPair::hasher> vmW0_;
    bool debugIB_;

    //- Sharp forcing: cells with lambda >= this are forced fully (0: off)
    scalar forcingThreshold_;

    //- Linear velocity reconstruction in the first fluid layer
    bool forcingReconstruct_;

    //- Number of forcing passes per momentum predictor (>1 re-applies the
    //  forcing to the re-solved velocity so no-slip holds at large dt)
    label nForcingIter_;

    //- A particle whose neighbouring fluid has alpha below this (or above
    //  1 - this) everywhere is treated as dry (wet): uniform interior alpha,
    //  no contact-angle extrapolation
    scalar dryWetTol_;

    //- Reconstructed forcing imposes only the normal velocity in
    //  free-surface cells next to a particle (alpha within tolerance of
    //  neither 0 nor 1), so contact lines are not pinned
    bool contactLineSlip_;
    scalar clSlipTol_;
    label nSlipLayers_;
    scalar interiorAlpha_;
    bool solidFaceTransport_;
    bool syncRhoOld_;
    scalar reconstructBand_;

    //- Contact-line sampling radius R + offset*h
    scalar clSampleOffset_;

    //- Cached face curvature for the paraboloid model and its time index
    mutable autoPtr<surfaceScalarField> KfPtr_;
    mutable label KfTimeIndex_;

    //- Wall faces of the whole mesh (centres, unit normals) and a search
    //  tree on their centres, for the curvature wall mirror (built once)
    mutable pointField wallFc_;
    mutable vectorField wallFn_;
    mutable labelList wallSym_;
    mutable autoPtr<indexedOctree<treeDataPoint>> wallTree_;

    //- Cell curvature (written for post-processing)
    mutable volScalarField Kc_;

    //- Compute the paraboloid-fit face curvature
    void paraboloidCurvature(const volScalarField& alpha1) const;

    //- Surface-force form: csf (sigma K_f snGrad(alpha)) or potential
    //  (-alpha_f snGrad(mu), alpha_f from the advection fluxes; discrete
    //  capillary energy formulation, step 2)
    word forceForm_;

    //- Advected volume flux (alpha*phi) and flux, for the face fractions
    const surfaceScalarField* alphaPhiPtr_;
    const surfaceScalarField* phiPtr_;

    //- Capillary potential mu = sigma K, extended off the interface
    mutable volScalarField muCap_;

    //- Number of layers mu is extended away from interface cells
    label nMuLayers_;

    //- Conserve the liquid volume outside the solid after extrapolation
    bool conserveVolume_;

    //- Reference liquid volume outside the solid (negative: unset)
    scalar Vliq0_;

    //- Copy the extrapolated alpha into alpha.oldTime() (advection base)
    bool syncOldTime_;
    //- Liquid volume as alpha alphac V with point particles (default false)
    bool conserveFluidFraction_;

    //- Weight of the semi-implicit surface-tension term (0 = off)
    scalar stImplicit_;

    //- Capillary potential: curvature (sigma K) or variational (dA_h/dalpha)
    word muForm_;

    //- Geometric face fraction from the PLIC plane moved by U dt/2
    bool shiftFaceFraction_;

    //- Correct alpha in fluid interface cells so that the liquid volume
    //  outside the solid matches the reference (minus boundary outflow)
    void conserveLiquidVolume(volScalarField& alpha1);

    //- Face volume fraction in the force: linear, advective or geometric
    word faceFraction_;

    //- Velocity scale of the hybrid face fraction blend
    scalar hybridU_;

    //- Particle capillary force: contactLine or energy (-dE_h/dX)
    word particleCapForce_;

    //- Kernel width (cells) for removing interface area at the particle
    scalar capKernelWidth_;

    //- Smoothing passes of mu along the interface
    label nMuSmooth_;

    //- Maximum particle Courant number (particle travel / cell size)
    scalar maxParticleCo_;

    //- Smallest cell size
    scalar hMin_;

    //- Solid fraction
    volScalarField lambda_;

    //- Outward particle normal in cells near particles
    volVectorField nSolid_;

    //- Correction potential for the projection
    volScalarField phiIB_;

    //- Nearest particle index (into particles_), -1 if none
    labelList owner_;

    //- Cell bounding radius and bound boxes
    scalarField cellRadius_;
    List<boundBox> cellBb_;

    //- Periodic images (translational cyclics); identity without cyclics
    periodicImages periodic_;

    //- All particles (gathered on every processor)
    List<particleInfo> particles_;

    // Unresolved (point-particle) coupling, see unresolvedCoupling.C

        //- Enable the unresolved / blended regime
        bool unresolved_;

        //- Optional per-particle densities, indexed by the parcel origId
        //  (manualInjection order); overrides constantProperties rho0 so
        //  one cloud can hold particles of different materials
        scalarList particleRho_;

        //- Implicit added mass for unresolved particles: the particle
        //  acceleration part of the added-mass force is moved to the left
        //  side, (m + m_a) dv/dt = F + m_a Du/Dt. Needed for particles
        //  lighter than ~Cm times the fluid density (explicit lagging of
        //  dv/dt is unstable there)
        bool implicitAddedMass_;

        //- Added mass m_a per particle (index k), for the implicit form
        scalarList addedMass_;

        //- Implicit (backward Euler) drag for unresolved particles in the
        //  particle velocity update: (m + m_a + beta dt) v' = (m + m_a) v
        //  + dt (F + beta v), with F the force computed with v. Stable for
        //  particle response times far below the fluid time step (um
        //  particles in liquid); gives the exact terminal velocity.
        //  Off by default (explicit kick, validated cases unchanged)
        bool implicitDrag_;
        //- Stokes drag below the Re floor (default on; Sia 2026-12-17)
        bool stokesDragFloor_;

        //- Drag inside the DEM sub-steps (contactDrag, default off)
        bool contactDrag_;
        //- Scale the sub-step contact forces by m/(m + m_a) (contactDrag)
        bool contactDragAddedMass_ = true;

        //- Brownian force on point particles (brownianMotion, default
        //  off); temperature from the particle heat module if on, else
        //  brownianTemperature
        bool brownian_;
        scalar brownianT_;
        label brownianSeed_;

        //- Brownian force on particle k (index of the stored forces)
        vector brownianForce
        (
            const label k,
            const label procId,
            const label id
        ) const;

        //- Kernel weights times the fraction of the particle's own phase
        //  (alpha in the liquid, 1 - alpha in the gas), renormalised: a
        //  kernel wider than the distance to the free surface would
        //  otherwise sample the other phase's velocity and pressure (e.g.
        //  Stefan outflow around an evaporating drop pulling particles out)
        //  and deposit particle volume across the interface. Off by default
        bool kernelPhaseWeighting_;

        //- Coarse graining: each parcel of diameter D represents l^3 real
        //  particles of diameter D/l (drag summed over them); volume, mass,
        //  buoyancy and contacts use the parcel. 1 = real particles (default)
        scalar coarseGrainRatio_;

        //- MP-PIC packing stress on point particles (packingStress true;
        //  coefficients packPs (Pa), packBeta, packThetaCp, packEps).
        //  Off by default; normally used with the contact model off
        //  packModel harrisCrighton (default): tau = Ps theta^beta
        //  /max(thetaCp - theta, eps (1 - theta)).
        //  packModel srivastavaSundaresan: frictional pressure
        //  tau = Fr (theta - thetaMin)^n/max(thetaMax - theta, eps (1 - theta))^p
        //  above thetaMin, 0 below (Srivastava & Sundaresan 2003; used in
        //  MP-PIC by Verma & Padding 2020); coefficients packFr (Pa), packN,
        //  packP, packThetaMin, packThetaMax
        bool packingStress_;
        scalar packPs_, packBeta_, packThetaCp_, packEps_;
        word packModel_;
        scalar packFr_, packN_, packP_, packThetaMin_, packThetaMax_;
        scalarList packTheta_;

        //- Drag coefficient beta (kg/s) per particle (index k), point part
        scalarList dragCoeff_;

        //- Non-drag force on each point particle (pressure, added mass,
        //  capillary, gravity), for the partial elimination of the drag in
        //  the fluid equation when implicitDrag is on
        List<vector> Fother_;

        //- Pressure gradient at each point particle in the previous step
        //  (relaxation of the lagged pressure force, implicitDrag only)
        List<vector> gPprev_, gPdynPrev_;

        //- Spread the reaction of the sub-cell capillary force with
        //  density-weighted kernel weights (to the liquid side)
        bool capMassWeighted_;

        //- Pressure gradient seen by unresolved particles: point | kernel
        word pGradSample_;

        //- Unresolved particles see the physical pressure gradient
        //  grad(p) - f_st: with the potential surface force p is the
        //  physical pressure minus alpha*mu, and with CSF grad(p) carries
        //  the smeared Laplace jump; neither acts on a particle in bulk
        //  liquid (the sub-cell capillary model handles cut particles)
        bool physicalGradP_;

        //- Last surface-tension face force (per unit area)
        mutable autoPtr<surfaceScalarField> lastSTF_;

        //- Regime limits in d/h: resolved weight 0 below, 1 above
        scalar dhUnresolved_;
        scalar dhResolved_;

        //- Smooth (blended IB + point force) or sharp regime switch
        bool smoothBlend_;

        //- Minimum kernel width in particle diameters (semi-resolved)
        scalar kernelDiameters_;

        //- Kernel: gaussian (per particle) or diffusion (deposit + smooth)
        word kernelMethod_;
        label nSmoothSteps_;
        dictionary smoothSolverDict_;

        //- Cell holding each particle on this processor (-1 elsewhere)
        labelList pCell_;

        //- Cells with alpha outside [tol, 1-tol] are left out of the paraboloid fit
        scalar paraboloidAlphaTol_;

        //- Mirror fit points through walls (90 deg wall contact angle)
        bool wallMirror_;
    bool mirrorSymmetry_;

    //- Remove the net capillary force (zeroNetCapillaryForce, default false):
    //  a closed interface carries zero net surface-tension force, which the
    //  discrete forms only satisfy up to curvature errors. The residual is
    //  subtracted as a uniform force density on the interface band, in the
    //  directions not normal to symmetry/wedge/empty patches.
    bool zeroNetForce_;

    //- Net capillary force removed in the last call (diagnostic)
    mutable vector netForceRemoved_;

        //- Retraction of the solid-fraction sphere, in cells
        scalar retraction_;

        //- Paraboloid fit through cell centres projected onto the PLIC planes
        bool projectedFitPoints_;

        //- Kernel width in cells (w = max(kernelCells h, d))
        scalar kernelCells_;

        //- Lower bound of the fluid fraction
        scalar alphacMin_;

        //- Time scale of the fluid-fraction relaxation (0: off). Damps the
        //  d(alphac)/dt noise of dense, jittering beds
        scalar alphacTau_;

        //- Patches where the fluid fraction is 1 (inlets/distributors), so
        //  the inlet velocity is the superficial velocity
        wordList clearPatches_;

        //- Resolved weight per particle (0 = point particle, 1 = IB)
        scalarList wResolved_;

        //- Local cell size at each particle
        scalarList hP_;

        //- Number of particles at the previous fluid-fraction update
        label npPrev_;

        //- Fluid volume fraction (1 - unresolved particle volume fraction)
        volScalarField alphac_;

        //- Kernel cells and normalised weights per particle (this processor)
        List<labelList> kCells_;
        List<scalarField> kWeights_;

        //- Kernel cell lists kept between steps (Verlet-style skin): the
        //  cell search uses rCut + skin and is repeated only when the
        //  particle has moved more than skin; cells in the skin get zero
        //  weight, so results are unchanged. kernelSkin is the skin in
        //  local cell sizes (0 = search every step, the default)
        scalar kernelSkin_;
        List<labelList> kCand_;
        List<point> kCandX_;
        labelList kCandId_;
        labelList kCandProc_;
        scalarList kCandR_;

        //- Implicit drag coefficient per volume and the kernel-averaged
        //  particle velocity it drives the fluid towards
        volScalarField Kdrag_;
        volVectorField Udrag_;

        //- Previous particle velocities (explicit added-mass term)
        List<vector> Uprev_;

        //- Drag coefficient (force/relative velocity) and kernel-averaged
        //  fluid velocity per particle
        scalarList beta_k_;

        //- Entry-impulse model and the previous fluid density at each
        //  particle
        bool entryImpulse_;
        scalarList rhoPrev_;
        List<vector> UfP_;

        //- Sub-cell capillary model for unresolved particles cut by the
        //  interface (flat-interface contact-angle force, Washino et al.
        //  2021 type) and geometric buoyancy of the submerged cap
        bool unresolvedCapillary_;

        //- Single-particle drag curve in the Di Felice model
        word dragCd_;

        //- Dynamic contact angle (Cox-Voinov) for the sub-cell capillary
        //  force: theta_d^3 = theta_s^3 +- 9 Ca ln(L/lambda)
        bool dynamicCA_;
        scalar cvLogRatio_;
        scalar muL_;
        scalarList thetaD_;

        //- Contact angle of resolved particle k this step (Cox-Voinov when
        //  dynamicContactAngle is on, else the static angle)
        scalarList thetaR_;
        scalar thetaP(const label k) const
        {
            return (k >= 0 && k < thetaR_.size()) ? thetaR_[k] : theta_;
        }

        //- Cox-Voinov angle for a contact-line normal speed un (un < 0:
        //  liquid advancing over the solid)
        scalar coxVoinov(const scalar un) const;

        //- Update thetaR_ from the particle velocities
        void updateDynamicAngles();

        //- Liquid viscosity (first phase in transportProperties)
        scalar liquidViscosity();

        //- Particles already warned of an under-resolved boundary layer
        labelHashSet reWarned_;
        volVectorField fCapF_;
        List<vector> Fcap_;
        scalarList capPhi_;

        //- Crust / locking module (constant/crustProperties; absent = off)
        autoPtr<particleCrust> crust_;

        //- Lock jammed shell particles and write the crust state
        void updateCrust();

        //- Variable surface tension / Marangoni stress
        //  (constant/surfaceTensionProperties; absent = constant sigma)
        autoPtr<variableSurfaceTension> stModel_;

        //- Particle temperature module (constant/particleHeatProperties;
        //  absent = off), see particleHeatCoupling.C
        autoPtr<particleHeat> heat_;

        //- Point-particle conductance hA (W/K) and heat capacity m cp
        //  (J/K) of the current step
        scalarList heatHA_;
        scalarList heatC_;
        //- Explicit (history) part of the point-particle heat flow (W)
        scalarList heatQx_;

        //- Particle temperature log (master)
        autoPtr<OFstream> heatLog_;

        //- Kernel-weighted average of a cell field at each particle
        //  (reduced over processors)
        scalarList kernelAverage(const volScalarField& f) const;

        //- Fluid temperature seen by each point particle for the heat
        //  exchange (particleHeat stencil). depCell[k]: >= 0 deposit into
        //  this local cell, -1 cell stencil but owned by another processor,
        //  -2 kernel stencil (reduced over processors)
        scalarList heatFluidT
        (
            const volScalarField& T,
            labelList& depCell
        ) const;

        //- Diffusion smoothing of deposited fields
        scalar smoothingBandwidth() const;
        void smoothScalar(scalarField& f) const;
        void smoothVector(vectorField& f) const;

        //- Di Felice drag coefficient beta (kg/s)
        scalar dragCoeff
        (
            const scalar d,
            const scalar Ur,
            const scalar rho,
            const scalar mu,
            const scalar eps
        ) const;

        //- Regime weights from d/h (called after gatherParticles)
        void computeRegimeWeights();

    //- Stored hydrodynamic force / torque per particle (global list order)
    List<vector> force_;
    List<vector> torque_;

    //- Internal fluid momentum / angular momentum from previous step
    List<vector> momInt0_;

    //- Particle force from a surface integral (pressure, viscous stress,
    //  momentum flux) on a sphere surfaceOffset cells outside each particle
    //  plus the fluid shell between it and the particle, instead of the
    //  sum of the forcing. The forcing sum also collects the free-surface
    //  terms (gh grad(rho), surface tension) of the forced cells.
    word forceMethod_;

    //- Internal-fluid inertia: moving (d/dt of the imposed interior
    //  momentum) or residual (discrete ddt + convection of the solved
    //  momentum equation over the body cells)
    word inertiaForce_;

    //- Probe distance from the surface (cells) for forceMethod probe
    scalar probeOffset_;


    //- Probe force: extrapolate pressure and shear to the surface from
    //  two probes (at probeOffset and probeOffset + 1 cells)
    bool probeExtrapolate_;
    //- Probe force: subtract the mean surface pressure (removes the
    //  discretisation error of a uniform pressure level)
    bool probeGaugePressure_;

    //- forceMethod auto: particle Reynolds numbers between which the force
    //  goes from the forcing sum (low Re) to the surface probe (high Re)
    vector2D blendRe_;
    scalar surfaceOffset_;
    bool shellST_;
    List<vector> shellMom0_, shellAngMom0_;
    bool haveShell0_;
    autoPtr<volScalarField> muIB_;

    void surfaceIntegralForce
    (
        const volVectorField& U,
        List<vector>& F,
        List<vector>& T,
        List<vector>& Mshell,
        List<vector>& Lshell
    );
    List<vector> angMomInt0_;
    bool haveMomInt0_;

    //- Map (procId,id) -> stored force index
    HashTable<label, labelPair, labelPair::hasher> forceIndex_;

    // Private Member Functions

        void gatherParticles();

        //- Restart state (restartState.C): read <time>/uniform/
        //  resolvedCouplingState if present (constructor), and the
        //  particle order it was written in, to remap the per-particle
        //  lists on the first gather
        void readState();
        List<labelPair> restartKeys_;
        void remapRestartLists();

        static labelPair key(label procId, label id)
        {
            return labelPair(procId, id);
        }

public:

    resolvedCoupling
    (
        const fvMesh& mesh,
        basicKinematicCollidingCloud& cloud,
        const volScalarField& rho,
        const uniformDimensionedVectorField& g
    );

    // Member Functions

        //- Half impulse, DEM evolve, half impulse
        void moveParticles();

        //- Recompute solid fraction from current particle positions
        void updateSolidFraction();

        //- Regime weights and the fluid fraction from the unresolved
        //  particles (Gaussian kernel, normalised to the particle volume)
        void updateFluidFraction
        (
            const volVectorField& U,
            const volScalarField& mu
        );

        //- Implicit drag source on the fluid (unresolved particles)
        tmp<fvVectorMatrix> unresolvedDragSource(volVectorField& U) const;

        //- Blend the unresolved particle forces (drag, pressure gradient,
        //  added mass) into the stored hydrodynamic force
        void addUnresolvedForces
        (
            const volVectorField& U,
            const volScalarField& p
        );

        //- Crust module (nullptr when off)
        const particleCrust* crust() const
        {
            return crust_.get();
        }

        // Particle temperature (particleHeatCoupling.C)

            //- Particle heat module active
            bool particleHeatActive() const
            {
                return heat_.valid();
            }

            //- Resolved particles as a solid phase in the energy equation:
            //  rhoCp, kappa and the heat-capacity flux mixed with lambda;
            //  sets T in newly seen resolved particles to T0 (if given)
            void addSolidHeat
            (
                volScalarField& T,
                volScalarField& rhoCp,
                surfaceScalarField& rhoCpPhi,
                volScalarField& kappaMix,
                const surfaceScalarField& phi
            );

            //- Implicit point-particle heat exchange (source Su - K T on
            //  the right-hand side of the energy equation)
            tmp<fvScalarMatrix> particleHeatSource
            (
                volScalarField& T,
                const volScalarField& kappa,
                const volScalarField& cp,
                const volScalarField& mu
            );

            //- Update the particle temperatures after the energy solve
            void correctParticleHeat(const volScalarField& T);

            //- Heat content sum m cp Tp of the point particles [J]
            scalar particleHeatContent() const;

            //- Temperature of particle k (-1 if unknown / module off)
            scalar particleTemperature(const label k) const;

        //- Unresolved coupling enabled
        bool unresolvedEnabled() const
        {
            return unresolved_;
        }

        //- Fluid volume fraction
        const volScalarField& alphac() const
        {
            return alphac_;
        }

        //- True if any particle is (partly) unresolved
        bool unresolvedActive() const;

        //- Impose contact angle by extrapolating alpha into the particles
        void extrapolateAlpha(volScalarField& alpha1);

        //- Extrapolation only (no volume correction)
        void extrapolateAlphaImpl(volScalarField& alpha1);

        //- Impose rigid-body motion, compute force/torque, project
        void correctVelocity
        (
            volVectorField& U,
            surfaceScalarField& phi,
            volScalarField& p_rgh
        );

        //- Surface-tension face force (sigma K snGrad(alpha)) with the
        //  interface normal corrected to the contact angle on faces next
        //  to the particle surfaces. Replaces mixture.surfaceTensionForce().
        tmp<surfaceScalarField> surfaceTensionForce
        (
            const volScalarField& alpha1
        ) const;

        //- Capillary force and torque on each particle from the contact
        //  line found on the sphere surface: F = sigma * sum(nu dl)
        void contactLineForce
        (
            const volScalarField& alpha1,
            List<vector>& F,
            List<vector>& T
        ) const;

        //- Capillary force as minus the position derivative of the
        //  discrete interface + wetting energy
        void energyCapillaryForce
        (
            const volScalarField& alpha1,
            List<vector>& F,
            List<vector>& T
        ) const;

        //- Direct forcing: compute (and store) f = lambda rho (Ut - U)/dt
        //  from the predicted velocity U
        tmp<volVectorField> directForcing
        (
            const volVectorField& U,
            const bool accumulate = false
        );

        label nForcingIter() const
        {
            return nForcingIter_;
        }

        //- Weight of the ddtCorr (Rhie-Chow time) term in the flux
        scalar ddtCorrCoeff() const { return ddtCorrCoeff_; }

        bool useDirectForcing() const
        {
            return directForcing_;
        }

        //- Implicit penalization source for the momentum equation
        tmp<fvVectorMatrix> ibSource(volVectorField& U) const;

        //- Semi-implicit surface tension (Hysing 2006 type): implicit
        //  interfacial diffusion  -div(gamma sigma dt |grad alpha|_f grad U)
        //  restricted to fluid faces. Zero matrix when gamma = 0.
        tmp<fvVectorMatrix> capillaryImplicitSource
        (
            volVectorField& U,
            const volScalarField& alpha1
        ) const;

        //- Largest time step allowed by the particle Courant number
        scalar maxDeltaT() const;

        //- Surface tension coefficient
        scalar sigma() const { return sigma_; }

        //- Variable surface tension module (null when off)
        const variableSurfaceTension* surfaceTension() const
        {
            return stModel_.get();
        }

        //- Capillary potential mu = sigma K (surfaceForce potential; zero
        //  otherwise). Physical pressure = p_rgh + rho gh + alpha mu.
        const vector& netCapillaryForceRemoved() const { return netForceRemoved_; }
        const volScalarField& capillaryPotential() const { return muCap_; }

        //- sigma from resolvedCouplingProperties, transportProperties or
        //  thermophysicalProperties
        static scalar readSigma(const fvMesh& mesh, const dictionary& dict);

        const volScalarField& lambda() const
        {
            return lambda_;
        }

        //- Write particle force log line
        void info() const;

        //- Write the coupling state that is not a field or a particle
        //  property (stored forces, interior momentum, reference liquid
        //  volume, lagged point-particle terms) to
        //  <time>/uniform/resolvedCouplingState at write times, so that
        //  a restart continues the run as if uninterrupted
        //  (writeRestartState, default true)
        void writeState() const;

        //- Set the advection fluxes used for the face volume fractions
        //- VOF transport across the particle surface: on faces where
        //  the flow leaves a solid cell, the volume-fraction flux carries
        //  the receiving fluid cell's own phase instead of the extrapolated
        //  interior value (the faces act as walls for the phase transport,
        //  as in ghost-cell VOF/IB methods). Corrects alpha1 and the stored
        //  alphaPhi after the advection step.
        void correctSolidFaceTransport(volScalarField& alpha1);

        //- Number of particles (all processors)
        label nParticles() const
        {
            return particles_.size();
        }

        //- Change the reference liquid volume of conserveLiquidVolume by
        //  dV (liquid evaporated or condensed during the step); without it
        //  the correction would refill an evaporating drop
        void addReferenceLiquidVolume(const scalar dV)
        {
            if (Vliq0_ >= 0)
            {
                Vliq0_ += dV;
            }
        }

        bool syncRhoOld() const
        {
            return syncRhoOld_ && !particles_.empty();
        }

        void setAdvectionFluxes
        (
            const surfaceScalarField& alphaPhi,
            const surfaceScalarField& phi
        )
        {
            alphaPhiPtr_ = &alphaPhi;
            phiPtr_ = &phi;
        }

        //- Log the energy budget (kinetic, surface, max |U|)
        void logEnergy(const volVectorField& U) const;
};

} // End namespace Foam

#endif
