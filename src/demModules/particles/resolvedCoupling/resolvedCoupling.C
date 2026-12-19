/*---------------------------------------------------------------------------*\
    demInterFoam - resolved CFD-DEM coupling for VOF flows (ESI OpenFOAM v2606)
\*---------------------------------------------------------------------------*/

#include "resolvedCoupling.H"
#include "fvcGrad.H"
#include "fvcSurfaceIntegrate.H"
#include "surfaceInterpolate.H"
#include "fvcDiv.H"
#include "fvcReconstruct.H"
#include "fvcLaplacian.H"
#include "fvcFlux.H"
#include "fvmLaplacian.H"
#include "fvmSup.H"
#include "zeroGradientFvPatchFields.H"
#include "fixedValueFvPatchFields.H"
#include "OFstream.H"
#include "mathematicalConstants.H"
#include "unitConversion.H"
#include "interpolationCellPoint.H"
#include "reconstructionSchemes.H"
#include "cutFacePLIC.H"
#include "cutCellIso.H"
#include "SquareMatrix.H"
#include "zoneDistribute.H"
#include "wallPolyPatch.H"
#include "symmetryPlanePolyPatch.H"
#include "symmetryPolyPatch.H"
#include "cyclicPolyPatch.H"
#include "processorPolyPatch.H"
#include "processorCyclicPolyPatch.H"
#include "syncTools.H"
#include "indexedOctree.H"
#include "treeDataPoint.H"
#include "contactDrag.H"

// * * * * * * * * * * * * * * * * Constructor * * * * * * * * * * * * * * * //

Foam::scalar Foam::resolvedCoupling::readSigma
(
    const fvMesh& mesh,
    const dictionary& dict
)
{
    // Surface tension coefficient: resolvedCouplingProperties (sigma), else
    // transportProperties (incompressible solver), else
    // thermophysicalProperties (compressible solver)
    if (dict.found("sigma"))
    {
        return dict.get<scalar>("sigma");
    }
    for (const word name : {"transportProperties", "thermophysicalProperties"})
    {
        IOobject io
        (
            name, mesh.time().constant(), mesh,
            IOobject::MUST_READ, IOobject::NO_WRITE, IOobject::NO_REGISTER
        );
        if (io.typeHeaderOk<IOdictionary>(true))
        {
            const IOdictionary d(io);
            if (d.found("sigma") && !d.isDict("sigma"))
            {
                return d.get<scalar>("sigma");
            }
        }
    }
    FatalErrorInFunction
        << "sigma not found in resolvedCouplingProperties, transportProperties"
        << " or thermophysicalProperties" << exit(FatalError);
    return 0;
}


Foam::resolvedCoupling::resolvedCoupling
(
    const fvMesh& mesh,
    basicKinematicCollidingCloud& cloud,
    const volScalarField& rho,
    const uniformDimensionedVectorField& g
)
:
    mesh_(mesh),
    cloud_(cloud),
    rho_(rho),
    g_(g),
    dict_
    (
        IOobject
        (
            "resolvedCouplingProperties",
            mesh.time().constant(),
            mesh,
            IOobject::MUST_READ,
            IOobject::NO_WRITE
        )
    ),
    theta_
    (
        Foam::degToRad(scalar(dict_.getOrDefault<scalar>("contactAngle", 90.0)))
    ),
    nSample_(dict_.getOrDefault<label>("nSample", 5)),
    nExtrapolation_(dict_.getOrDefault<label>("nExtrapolation", 2)),
    extrapolationModel_
    (
        dict_.getOrDefault<word>("extrapolation", "directional")
    ),
    nPseudo_(dict_.getOrDefault<label>("nPseudo", 20)),
    project_(dict_.getOrDefault<bool>("projection", true)),
    mode_(dict_.getOrDefault<word>("forcing", "directForcing")),
    penalization_(mode_ == "penalization"),
    directForcing_(mode_ == "directForcing"),
    fIB_
    (
        IOobject
        (
            "fIB",
            mesh.time().timeName(),
            mesh,
            IOobject::NO_READ,
            IOobject::NO_WRITE
        ),
        mesh,
        dimensionedVector(dimForce/dimVolume, Zero),
        fvPatchFieldBase::zeroGradientType()
    ),
    forcingMemory_(dict_.getOrDefault<bool>("forcingMemory", false)),
    solidFractionMethod_(dict_.getOrDefault<word>("solidFraction", "sampling")),
    ddtCorrCoeff_(dict_.getOrDefault<scalar>("ddtCorrCoeff", 1)),
    beta_(dict_.getOrDefault<scalar>("beta", 1000)),
    Ut_
    (
        IOobject
        (
            "Ut",
            mesh.time().timeName(),
            mesh,
            IOobject::NO_READ,
            IOobject::NO_WRITE
        ),
        mesh,
        dimensionedVector(dimVelocity, Zero),
        fvPatchFieldBase::zeroGradientType()
    ),
    sigma_(readSigma(mesh, dict_)),
    correctNormal_(dict_.getOrDefault<bool>("correctNormal", true)),
    bandWidth_(dict_.getOrDefault<scalar>("bandWidth", 1.5)),
    surfaceFacesOnly_(dict_.getOrDefault<bool>("surfaceFacesOnly", false)),
    zeroCSFInSolid_(dict_.getOrDefault<bool>("zeroCSFInSolid", false)),
    contactLine_(dict_.getOrDefault<bool>("contactLineForce", true)),
    nPhi_(dict_.getOrDefault<label>("nPhi", 64)),
    nTheta_(dict_.getOrDefault<label>("nTheta", 64)),
    alphaPtr_(nullptr),
    curvatureModel_(dict_.getOrDefault<word>("curvature", "csf")),
    contactGhost_(dict_.getOrDefault<bool>("contactGhost", true)),
    fixedParticles_(dict_.getOrDefault<bool>("fixedParticles", false)),
    prescribedU_(dict_.getOrDefault<vector>("prescribedVelocity", Zero)),
    lockRotation_(dict_.getOrDefault<bool>("lockRotation", false)),
    virtualMassCv_(dict_.getOrDefault<scalar>("virtualMassCoeff", 0)),
    debugIB_(dict_.getOrDefault<bool>("debugIB", false)),
    forcingThreshold_(dict_.getOrDefault<scalar>("forcingThreshold", 0)),
    forcingReconstruct_(dict_.getOrDefault<bool>("forcingReconstruct", true)),
    reconstructBand_(dict_.getOrDefault<scalar>("reconstructBand", 1.0)),
    nForcingIter_(dict_.getOrDefault<label>("nForcingIter", 2)),
    dryWetTol_(dict_.getOrDefault<scalar>("dryWetTolerance", 0.01)),
    contactLineSlip_(dict_.getOrDefault<bool>("contactLineSlip", false)),
    forceMethod_(dict_.getOrDefault<word>("forceMethod", "auto")),
    inertiaForce_(dict_.getOrDefault<word>("inertiaForce", "moving")),
    probeOffset_(dict_.getOrDefault<scalar>("probeOffset", 1.5)),
    probeExtrapolate_(dict_.getOrDefault<bool>("probeExtrapolate", true)),
    probeGaugePressure_(dict_.getOrDefault<bool>("probeGaugePressure", true)),
    blendRe_(dict_.getOrDefault<vector2D>("forceBlendRe", vector2D(10, 100))),
    surfaceOffset_(dict_.getOrDefault<scalar>("surfaceOffset", 1.5)),
    shellST_(dict_.getOrDefault<bool>("shellSurfaceTension", true)),
    haveShell0_(false),
    clSlipTol_(dict_.getOrDefault<scalar>("contactLineSlipTolerance", 0.01)),
    nSlipLayers_(dict_.getOrDefault<label>("contactLineSlipLayers", 3)),
    interiorAlpha_(dict_.getOrDefault<scalar>("interiorAlpha", -1)),
    solidFaceTransport_(dict_.getOrDefault<bool>("solidFaceTransport", false)),
    syncRhoOld_(dict_.getOrDefault<bool>("syncRhoOld", true)),
    clSampleOffset_(dict_.getOrDefault<scalar>("contactLineSampleOffset", 1.0)),
    KfPtr_(nullptr),
    KfTimeIndex_(-1),
    Kc_
    (
        IOobject
        (
            "Kparaboloid",
            mesh.time().timeName(),
            mesh,
            IOobject::NO_READ,
            IOobject::AUTO_WRITE
        ),
        mesh,
        dimensionedScalar(dimless/dimLength, Zero)
    ),
    forceForm_(dict_.getOrDefault<word>("surfaceForce", "csf")),
    alphaPhiPtr_(nullptr),
    phiPtr_(nullptr),
    muCap_
    (
        IOobject
        (
            "muCap",
            mesh.time().timeName(),
            mesh,
            IOobject::NO_READ,
            IOobject::AUTO_WRITE
        ),
        mesh,
        dimensionedScalar(dimPressure, Zero),
        // zero gradient: a calculated patch kept mu = 0 on the walls, so
        // -alpha_f snGrad(mu) put a spurious force on every wall face
        fvPatchFieldBase::zeroGradientType()
    ),
    nMuLayers_(dict_.getOrDefault<label>("nMuLayers", 3)),
    conserveVolume_(dict_.getOrDefault<bool>("conserveLiquidVolume", true)),
    Vliq0_(-1),
    syncOldTime_(dict_.getOrDefault<bool>("syncOldTime", true)),
    conserveFluidFraction_
    (
        dict_.getOrDefault<bool>("conserveLiquidVolumeFluidFraction", true)
    ),
    stImplicit_(dict_.getOrDefault<scalar>("semiImplicitSurfaceTension", 0)),
    muForm_(dict_.getOrDefault<word>("muForm", "curvature")),
    shiftFaceFraction_(dict_.getOrDefault<bool>("shiftFaceFraction", false)),
    faceFraction_(dict_.getOrDefault<word>("faceFraction", "geometric")),
    hybridU_(dict_.getOrDefault<scalar>("hybridVelocity", 1e-3)),
    particleCapForce_
    (
        dict_.getOrDefault<word>("particleCapillaryForce", "contactLine")
    ),
    capKernelWidth_(dict_.getOrDefault<scalar>("capillaryKernelWidth", 2.0)),
    nMuSmooth_(dict_.getOrDefault<label>("nMuSmooth", 0)),
    maxParticleCo_(dict_.getOrDefault<scalar>("maxParticleCo", 0.2)),
    hMin_(GREAT),
    lambda_
    (
        IOobject
        (
            "lambda",
            mesh.time().timeName(),
            mesh,
            IOobject::NO_READ,
            IOobject::AUTO_WRITE
        ),
        mesh,
        dimensionedScalar(dimless, Zero),
        fvPatchFieldBase::zeroGradientType()
    ),
    nSolid_
    (
        IOobject
        (
            "nSolid",
            mesh.time().timeName(),
            mesh,
            IOobject::NO_READ,
            IOobject::NO_WRITE
        ),
        mesh,
        dimensionedVector(dimless, Zero),
        fvPatchFieldBase::zeroGradientType()
    ),
    phiIB_
    (
        IOobject
        (
            "phiIB",
            mesh.time().timeName(),
            mesh,
            IOobject::NO_READ,
            IOobject::NO_WRITE
        ),
        mesh,
        dimensionedScalar(dimLength*dimLength/dimTime, Zero),
        [&]()
        {
            const volScalarField& p =
                mesh.lookupObject<volScalarField>("p_rgh");
            wordList types(p.boundaryField().size());
            forAll(types, patchi)
            {
                const auto& pp = p.boundaryField()[patchi];
                if (pp.fixesValue() || pp.type() == "totalPressure")
                {
                    types[patchi] = fixedValueFvPatchScalarField::typeName;
                }
                else if (pp.patch().coupled() || pp.constraintOverride())
                {
                    types[patchi] = pp.patch().type();
                }
                else
                {
                    types[patchi] = zeroGradientFvPatchScalarField::typeName;
                }
            }
            return types;
        }()
    ),
    owner_(mesh.nCells(), -1),
    cellRadius_(mesh.nCells(), Zero),
    cellBb_(mesh.nCells()),
    periodic_(mesh),
    unresolved_(dict_.getOrDefault<bool>("unresolved", false)),
    dhUnresolved_(dict_.getOrDefault<scalar>("dhUnresolved", 1.0)),
    dhResolved_(dict_.getOrDefault<scalar>("dhResolved", 5.0)),
    smoothBlend_(dict_.getOrDefault<bool>("smoothBlend", false)),
    kernelDiameters_(dict_.getOrDefault<scalar>("kernelDiameters", 3.0)),
    kernelMethod_(dict_.getOrDefault<word>("kernel", "gaussian")),
    nSmoothSteps_(dict_.getOrDefault<label>("nSmoothSteps", 2)),
    smoothSolverDict_
    (
        dict_.subOrEmptyDict("smoothSolver").size()
      ? dict_.subOrEmptyDict("smoothSolver")
      : dictionary
        (
            IStringStream
            (
                "solver PCG; preconditioner DIC; tolerance 1e-10; relTol 0;"
            )()
        )
    ),
    pCell_(),
    paraboloidAlphaTol_(dict_.getOrDefault<scalar>("paraboloidAlphaTol", 0.05)),
    wallMirror_(dict_.getOrDefault<bool>("wallMirror", true)),
    mirrorSymmetry_(dict_.getOrDefault<bool>("mirrorSymmetryPlanes", true)),
    zeroNetForce_(dict_.getOrDefault<bool>("zeroNetCapillaryForce", false)),
    netForceRemoved_(Zero),
    retraction_
    (
        dict_.getOrDefault<scalar>
        (
            "surfaceRetraction",
            dict_.getOrDefault<bool>("forcingReconstruct", true) ? 0 : 0.3
        )
    ),
    projectedFitPoints_(dict_.getOrDefault<bool>("projectedFitPoints", true)),
    kernelCells_(dict_.getOrDefault<scalar>("kernelCells", 3.0)),
    alphacMin_(dict_.getOrDefault<scalar>("alphacMin", 0.3)),
    alphacTau_(dict_.getOrDefault<scalar>("alphacTimeScale", 0)),
    clearPatches_(dict_.getOrDefault<wordList>("clearPatches", wordList())),
    wResolved_(),
    hP_(),
    npPrev_(0),
    alphac_
    (
        IOobject
        (
            "alphac",
            mesh.time().timeName(),
            mesh,
            IOobject::NO_READ,
            IOobject::AUTO_WRITE
        ),
        mesh,
        dimensionedScalar(dimless, 1.0),
        fvPatchFieldBase::zeroGradientType()
    ),
    kCells_(),
    kWeights_(),
    Kdrag_
    (
        IOobject("Kdrag", mesh.time().timeName(), mesh),
        mesh,
        dimensionedScalar(dimDensity/dimTime, Zero),
        fvPatchFieldBase::zeroGradientType()
    ),
    Udrag_
    (
        IOobject("Udrag", mesh.time().timeName(), mesh),
        mesh,
        dimensionedVector(dimVelocity, Zero),
        fvPatchFieldBase::zeroGradientType()
    ),
    Uprev_(),
    beta_k_(),
    entryImpulse_(dict_.getOrDefault<bool>("entryImpulse", true)),
    rhoPrev_(),
    UfP_(),
    unresolvedCapillary_(dict_.getOrDefault<bool>("unresolvedCapillary", true)),
    dragCd_(dict_.getOrDefault<word>("dragCd", "CliftGauvin")),
    dynamicCA_(dict_.getOrDefault<bool>("dynamicContactAngle", false)),
    cvLogRatio_(dict_.getOrDefault<scalar>("coxVoinovLogRatio", 10)),
    muL_(dict_.getOrDefault<scalar>("liquidViscosity", -1)),
    thetaD_(),
    thetaR_(),
    fCapF_
    (
        IOobject("fCapUnresolved", mesh.time().timeName(), mesh),
        mesh,
        dimensionedVector(dimForce/dimVolume, Zero),
        fvPatchFieldBase::zeroGradientType()
    ),
    Fcap_(),
    capPhi_(),
    haveMomInt0_(false)
{
    const pointField& pts = mesh_.points();
    const cellList& cells = mesh_.cells();
    const faceList& faces = mesh_.faces();

    forAll(cells, celli)
    {
        const labelList cPts(cells[celli].labels(faces));
        boundBox bb(pts, cPts, false);
        cellBb_[celli] = bb;
        cellRadius_[celli] = 0.5*mag(bb.span());
        hMin_ = min(hMin_, cmptMin(bb.span()));
    }
    reduce(hMin_, minOp<scalar>());

    const_cast<fvMesh&>(mesh_).setFluxRequired(phiIB_.name());

    implicitAddedMass_ =
        dict_.getOrDefault<bool>("implicitAddedMass", false);
    if (implicitAddedMass_)
    {
        Info<< "resolvedCoupling: implicit added mass (unresolved)" << endl;
    }
    implicitDrag_ = dict_.getOrDefault<bool>("implicitDrag", false);
    // Drag in the DEM sub-steps (milestone M2, default off; needs
    // implicitDrag), see contactDrag.H
    contactDrag_ = dict_.getOrDefault<bool>("contactDrag", false);
    // Sub-step contact/liquid forces see the added mass too (see
    // contactDrag.H); false reproduces v0.5.1
    contactDragAddedMass_ =
        dict_.getOrDefault<bool>("contactDragAddedMass", true);
    if (contactDrag_ && !implicitDrag_)
    {
        FatalIOErrorInFunction(dict_)
            << "contactDrag needs implicitDrag true" << exit(FatalIOError);
    }
    // Brownian motion of point particles (milestone M2, default off)
    brownian_ = dict_.getOrDefault<bool>("brownianMotion", false);
    brownianT_ = dict_.getOrDefault<scalar>("brownianTemperature", 293.15);
    brownianSeed_ = dict_.getOrDefault<label>("brownianSeed", 1);
    if (brownian_)
    {
        Info<< "resolvedCoupling: Brownian force on point particles,"
            << " F = sqrt(2 kB T beta/dt) xi (T from particleHeat if on,"
            << " else " << brownianT_ << " K)" << endl;
    }
    stokesDragFloor_ = dict_.getOrDefault<bool>("stokesDragFloor", true);
    kernelPhaseWeighting_ =
        dict_.getOrDefault<bool>("kernelPhaseWeighting", false);
    kernelSkin_ = dict_.getOrDefault<scalar>("kernelSkin", 0);
    coarseGrainRatio_ = dict_.getOrDefault<scalar>("coarseGrainRatio", 1);
    packingStress_ = dict_.getOrDefault<bool>("packingStress", false);
    packPs_ = dict_.getOrDefault<scalar>("packPs", 1);
    packBeta_ = dict_.getOrDefault<scalar>("packBeta", 3);
    packThetaCp_ = dict_.getOrDefault<scalar>("packThetaCp", 0.6);
    packEps_ = dict_.getOrDefault<scalar>("packEps", 1e-7);
    packModel_ = dict_.getOrDefault<word>("packModel", "harrisCrighton");
    packFr_ = dict_.getOrDefault<scalar>("packFr", 0.05);
    packN_ = dict_.getOrDefault<scalar>("packN", 2);
    packP_ = dict_.getOrDefault<scalar>("packP", 5);
    packThetaMin_ = dict_.getOrDefault<scalar>("packThetaMin", 0.5);
    packThetaMax_ = dict_.getOrDefault<scalar>("packThetaMax", 0.63);
    if (packModel_ != "harrisCrighton" && packModel_ != "srivastavaSundaresan")
    {
        FatalIOErrorInFunction(dict_)
            << "packModel " << packModel_ << " unknown; valid: "
            << "harrisCrighton srivastavaSundaresan" << exit(FatalIOError);
    }
    if (packingStress_ && packModel_ == "harrisCrighton")
    {
        Info<< "resolvedCoupling: MP-PIC packing stress, Ps " << packPs_
            << " beta " << packBeta_ << " thetaCp " << packThetaCp_ << endl;
    }
    else if (packingStress_)
    {
        Info<< "resolvedCoupling: MP-PIC packing stress srivastavaSundaresan,"
            << " Fr " << packFr_ << " n " << packN_ << " p " << packP_
            << " thetaMin " << packThetaMin_ << " thetaMax "
            << packThetaMax_ << endl;
    }
    if (coarseGrainRatio_ != 1)
    {
        Info<< "resolvedCoupling: coarse-grained parcels, ratio "
            << coarseGrainRatio_ << endl;
    }
    if (implicitDrag_)
    {
        Info<< "resolvedCoupling: implicit drag in the particle update"
            << " (unresolved)" << endl;
    }
    capMassWeighted_ =
        dict_.getOrDefault<bool>("capillaryReactionMassWeighted", false);
    pGradSample_ =
        dict_.getOrDefault<word>("particlePressureGradient", "point");
    physicalGradP_ =
        dict_.getOrDefault<bool>("physicalPressureGradient", true);

    if (dict_.readIfPresent("particleDensities", particleRho_))
    {
        Info<< "resolvedCoupling: " << particleRho_.size()
            << " per-particle densities (by origId)" << endl;
    }

    Info<< "resolvedCoupling: contactAngle = " << (theta_*180.0/constant::mathematical::pi)
        << " deg, nSample = " << nSample_
        << ", nExtrapolation = " << nExtrapolation_
        << ", extrapolation = " << extrapolationModel_
        << ", curvature = " << curvatureModel_
        << ", projection = " << project_ << nl << endl;
    if (virtualMassCv_ > 0)
    {
        Info<< "resolvedCoupling: virtual-mass stabilisation, Cv = "
            << virtualMassCv_ << endl;
    }

    // Crust / locking module (milestone M1): constant/crustProperties
    if (particleCrust::present(mesh_))
    {
        if (!unresolved_ || !unresolvedCapillary_)
        {
            FatalErrorInFunction
                << "constant/crustProperties needs point particles with the"
                << " sub-cell capillary model (unresolved true;"
                << " unresolvedCapillary true;)" << exit(FatalError);
        }
        crust_.reset(new particleCrust(mesh_));
    }

    // Particle temperature module (milestone M2):
    // constant/particleHeatProperties
    heat_ = particleHeat::New(mesh_);
    stModel_ = variableSurfaceTension::New(mesh_, sigma_);

    readState();
}


// * * * * * * * * * * * * * Private Member Functions  * * * * * * * * * * * //

void Foam::resolvedCoupling::gatherParticles()
{
    // Pack local parcels: procId id x(3) U(3) omega(3) d mass locked
    // = 14 values
    const label nv = 14;

    List<scalarList> all(Pstream::nProcs());
    scalarList& mine = all[Pstream::myProcNo()];
    mine.setSize(nv*cloud_.size());

    // Per-particle densities (by origId) for clouds of mixed materials
    if (particleRho_.size())
    {
        // origId counts injection order only for parcels injected on
        // processor 0 (inject in serial, then decompose: see the
        // bubbleColumnInversion Allrun)
        bool otherProc = false;
        for (auto& p : cloud_)
        {
            const label id = p.origId();
            if (p.origProc() != 0)
            {
                otherProc = true;
            }
            else if (id >= 0 && id < particleRho_.size())
            {
                p.rho() = particleRho_[id];
            }
        }
        if (returnReduceOr(otherProc))
        {
            WarningInFunction
                << "particleDensities: parcels injected on processors other"
                << " than 0 keep rho0 (inject in serial, then decompose)"
                << endl;
        }
    }

    label i = 0;
    for (const auto& p : cloud_)
    {
        const point x(p.position());
        const vector om(p.omega());
        mine[i++] = p.origProc();
        mine[i++] = p.origId();
        mine[i++] = x.x();  mine[i++] = x.y();  mine[i++] = x.z();
        mine[i++] = p.U().x(); mine[i++] = p.U().y(); mine[i++] = p.U().z();
        mine[i++] = om.x(); mine[i++] = om.y(); mine[i++] = om.z();
        mine[i++] = p.d();
        mine[i++] = p.nParticle()*p.mass();
        mine[i++] = p.active() ? 0 : 1;
    }

    Pstream::allGatherList(all);

    DynamicList<particleInfo> parts;
    for (const scalarList& l : all)
    {
        for (label j = 0; j < l.size(); j += nv)
        {
            particleInfo pi;
            pi.procId = label(l[j] + 0.5);
            pi.id = label(l[j+1] + 0.5);
            pi.x = point(l[j+2], l[j+3], l[j+4]);
            pi.U = vector(l[j+5], l[j+6], l[j+7]);
            pi.omega = vector(l[j+8], l[j+9], l[j+10]);
            pi.d = l[j+11];
            pi.mass = l[j+12];
            pi.locked = (l[j+13] > 0.5);
            parts.append(pi);
        }
    }

    particles_.transfer(parts);

    remapRestartLists();
}


// * * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * //

Foam::vector Foam::resolvedCoupling::brownianForce
(
    const label k,
    const label procId,
    const label id
) const
{
    // Fluctuating force of the Langevin equation for a point particle with
    // drag coefficient beta (fluctuation-dissipation): impulse over dt with
    // variance 2 kB T beta dt per component, F = sqrt(2 kB T beta/dt) xi.
    // The normal deviates xi come from a counter-based generator keyed on
    // (seed, origProc, origId, time index), so the force does not depend on
    // the decomposition or the parcel order.
    if (k < 0 || k >= beta_k_.size() || k >= particles_.size())
    {
        return Zero;
    }
    const scalar wP = 1 - (k < wResolved_.size() ? wResolved_[k] : 1.0);
    if (wP <= 0)
    {
        return Zero;
    }
    const scalar beta = wP*beta_k_[k];
    if (beta <= 0)
    {
        return Zero;
    }
    scalar Tk = particleTemperature(k);
    if (Tk <= 0) Tk = brownianT_;
    const scalar kB = 1.380649e-23;
    const scalar dt = mesh_.time().deltaTValue();
    const scalar amp = Foam::sqrt(2*kB*Tk*beta/dt);

    auto mix = [](uint64_t z)
    {
        z += 0x9e3779b97f4a7c15ULL;
        z = (z ^ (z >> 30))*0xbf58476d1ce4e5b9ULL;
        z = (z ^ (z >> 27))*0x94d049bb133111ebULL;
        return z ^ (z >> 31);
    };
    uint64_t h = mix(uint64_t(brownianSeed_));
    h = mix(h ^ uint64_t(procId));
    h = mix(h ^ uint64_t(id));
    h = mix(h ^ uint64_t(mesh_.time().timeIndex()));
    auto uniform = [&]()
    {
        h = mix(h);
        return (scalar((h >> 11) + 1))/scalar(9007199254740993.0);
    };
    vector xi;
    for (direction c = 0; c < 3; ++c)
    {
        const scalar u1 = uniform(), u2 = uniform();
        xi[c] =
            Foam::sqrt(-2*Foam::log(u1))
           *Foam::cos(constant::mathematical::twoPi*u2);
    }
    return amp*xi;
}


void Foam::resolvedCoupling::moveParticles()
{
    const scalar dt = mesh_.time().deltaTValue();
    const vector g(g_.value());

    auto impulse = [&](const scalar frac)
    {
        for (auto& p : cloud_)
        {
            if (crust_ && !p.active())
            {
                // Locked into the crust: no motion
                p.U() = Zero;
                p.angularMomentum() = Zero;
                continue;
            }
            const scalar m = p.nParticle()*p.mass();
            vector F(m*g);
            vector T(Zero);
            scalar ma = 0;
            scalar beta = 0;

            const auto iter = forceIndex_.cfind(key(p.origProc(), p.origId()));
            if (iter.good())
            {
                F += force_[iter.val()];
                T += torque_[iter.val()];
                if (brownian_)
                {
                    F += brownianForce(iter.val(), p.origProc(), p.origId());
                }
                if (implicitAddedMass_ && iter.val() < addedMass_.size())
                {
                    ma = addedMass_[iter.val()];
                }
                if (implicitDrag_ && iter.val() < dragCoeff_.size())
                {
                    beta = dragCoeff_[iter.val()];
                }
            }

            if (beta > 0 && contactDrag_)
            {
                // Drag in the DEM sub-steps (contactDrag.H): the parcel
                // relaxes there towards its drag-limited velocity
                // Ut = u + F_other/beta (F + beta v = beta u + F_other) at
                // the rate beta/(m + m_a), together with the contact and
                // liquid-phase forces; no kick here
                const scalar me = m + ma;
                contactDrag::table().set
                (
                    labelPair(p.origProc(), p.origId()),
                    contactDrag::entry
                    {
                        beta*p.mass()/me,
                        (F + beta*p.U())/beta,
                        contactDragAddedMass_ ? p.mass()/me : 1.0
                    }
                );
            }
            else if (beta > 0)
            {
                // Backward Euler in the drag
                const scalar me = m + ma;
                p.U() =
                    (me*p.U() + frac*dt*(F + beta*p.U()))
                   /(me + frac*dt*beta);
            }
            else if (virtualMassCv_ > 0 && iter.good()
                  && iter.val() < wResolved_.size()
                  && wResolved_[iter.val()] > 0)
            {
                // Virtual-mass stabilisation (resolved particles): mass
                // m + mv on the left, mv times the previous acceleration
                // on the right; rotation with the same density ratio
                const labelPair kk(p.origProc(), p.origId());
                const scalar rhoF =
                    (p.cell() >= 0) ? rho_[p.cell()] : p.rho();
                const scalar Vp =
                    constant::mathematical::pi/6*pow3(p.d())*p.nParticle();
                const scalar mv =
                    wResolved_[iter.val()]*virtualMassCv_*rhoF*Vp;
                const auto u0 = vmU0_.cfind(kk);
                const vector Un(p.U());
                const vector aPrev
                (
                    u0.good() ? vector((Un - u0.val())/max(dt, VSMALL))
                              : vector(Zero)
                );
                p.U() += frac*dt*(F + mv*aPrev)/(m + ma + mv);
                vmU0_.set(kk, Un);
                if (!lockRotation_)
                {
                    const scalar c = mv/max(m, VSMALL);
                    const vector Wn(p.omega());
                    const auto w0 = vmW0_.cfind(kk);
                    // dL = I dw; I c (w^n - w^n-1)/dt added on the right
                    const scalar I = 0.1*p.mass()*sqr(p.d());
                    const vector dLexp
                    (
                        w0.good() ? vector(c*I*(Wn - w0.val())) : vector(Zero)
                    );
                    p.angularMomentum() +=
                        (frac*dt*T/p.nParticle() + frac*dLexp)/(1 + c);
                    vmW0_.set(kk, Wn);
                }
                continue;
            }
            else
            {
                p.U() += frac*dt*F/(m + ma);
            }
            if (!lockRotation_)
            {
                p.angularMomentum() += frac*dt*T/p.nParticle();
            }
        }
    };

    // Full hydrodynamic + gravity kick, then the DEM leapfrog (contacts).
    // Keeps the stored particle velocity consistent at rest on a wall.
    if (fixedParticles_)
    {
        // Held in place: forces are still computed and logged. evolve() is
        // still called so that the injection model creates the parcels.
        auto hold = [&]()
        {
            for (auto& p : cloud_)
            {
                p.U() = prescribedU_;
                p.angularMomentum() = Zero;
            }
        };
        hold();
        cloud_.evolve();
        hold();
        return;
    }
    // contactDrag: impulse() stores the drag coefficient and drag-limited
    // velocity of each point parcel; the DEM sub-steps apply the drag
    contactDrag::table().clear();
    impulse(1.0);
    cloud_.evolve();
    contactDrag::table().clear();
    if (crust_)
    {
        for (auto& p : cloud_)
        {
            if (!p.active())
            {
                p.U() = Zero;
                p.angularMomentum() = Zero;
            }
        }
    }
}


void Foam::resolvedCoupling::updateSolidFraction()
{
    gatherParticles();
    computeRegimeWeights();
    updateDynamicAngles();

    const vectorField& C = mesh_.C();
    scalarField& lam = lambda_.primitiveFieldRef();
    vectorField& ns = nSolid_.primitiveFieldRef();

    lam = 0;
    ns = Zero;
    owner_ = -1;

    scalarField bestDist(mesh_.nCells(), GREAT);

    const label n = nSample_;
    const bool useCut = (solidFractionMethod_ == "cutCell");
    scalarField fPts(useCut ? mesh_.nPoints() : 0, -GREAT);
    autoPtr<cutCellIso> cutPtr;
    if (useCut)
    {
        cutPtr.reset(new cutCellIso(mesh_, fPts));
    }
    const labelListList& cellPts = mesh_.cellPoints();
    const pointField& pts = mesh_.points();

    forAll(particles_, k)
    {
        const particleInfo& pk = particles_[k];
        // Surface retraction (fraction of the local cell size): direct
        // forcing on partially covered cells drives their fluid to the
        // rigid velocity within a few steps, so the effective body is larger
        // than the sphere; retracting the solid-fraction sphere compensates
        // (cf. Breugem 2012)
        scalar R = 0.5*pk.d;
        if (retraction_ > 0 && k < hP_.size())
        {
            // Local cell size from computeRegimeWeights (already reduced)
            R = max(R - retraction_*hP_[k], 0.5*R);
        }

        // Point particles carry no immersed boundary; blended ones a scaled
        // solid fraction
        const scalar wR = (k < wResolved_.size()) ? wResolved_[k] : 1.0;
        if (wR <= 0)
        {
            continue;
        }

        DynamicList<label> partCells;
        DynamicList<scalar> partL;
        scalar Vfull = 0;
        forAll(C, celli)
        {
            const vector dr(periodic_.minImage(C[celli] - pk.x));
            const scalar dist = mag(dr);
            const scalar rc = cellRadius_[celli];

            // Band of two cell radii outside the surface is tagged as well,
            // so the normal is known for extrapolation and forcing
            if (dist - 2*rc > R)
            {
                continue;
            }

            scalar l = 0;
            if (dist + rc <= R)
            {
                l = 1;
            }
            else if (dist - rc < R && useCut)
            {
                // Signed distance to the sphere surface (positive inside)
                for (const label pi : cellPts[celli])
                {
                    fPts[pi] = R - mag(periodic_.minImage(pts[pi] - pk.x));
                }
                const label st = cutPtr->calcSubCell(celli, 0.0);
                l = (st == 0) ? cutPtr->VolumeOfFluid()
                  : (fPts[cellPts[celli][0]] > 0 ? 1.0 : 0.0);
            }
            else if (dist - rc < R)
            {
                const boundBox& bb = cellBb_[celli];
                const vector span(bb.span());
                label in = 0;
                for (label a = 0; a < n; ++a)
                {
                    for (label b = 0; b < n; ++b)
                    {
                        for (label c = 0; c < n; ++c)
                        {
                            const point s
                            (
                                bb.min()
                              + cmptMultiply
                                (
                                    span,
                                    vector
                                    (
                                        (a + 0.5)/n,
                                        (b + 0.5)/n,
                                        (c + 0.5)/n
                                    )
                                )
                            );
                            if (magSqr(periodic_.minImage(s - pk.x)) <= R*R)
                            {
                                ++in;
                            }
                        }
                    }
                }
                l = scalar(in)/scalar(n*n*n);
            }

            if (useCut && l > 0 && l < 1)
            {
                partCells.append(celli);
                partL.append(l);
            }
            else
            {
                lam[celli] = min(lam[celli] + wR*l, scalar(1));
                if (l >= 1) Vfull += mesh_.V()[celli];
            }

            const scalar surfDist = mag(dist - R);
            if (surfDist < bestDist[celli])
            {
                bestDist[celli] = surfDist;
                owner_[celli] = k;
                ns[celli] = (dist > SMALL ? dr/dist : vector(0, 0, 1));
            }
        }

        // Cut cells: the linear iso-surface cuts the chord of the sphere,
        // which underestimates the volume by O(h^2/R) per unit area; scale
        // the partial fractions so the particle holds its exact volume
        if (useCut)
        {
            scalar Vpart = 0;
            forAll(partCells, i)
            {
                Vpart += partL[i]*mesh_.V()[partCells[i]];
            }
            reduce(Vpart, sumOp<scalar>());
            reduce(Vfull, sumOp<scalar>());
            const scalar Vt = 4.0/3.0*constant::mathematical::pi*pow3(R);
            const scalar sc =
                (Vpart > VSMALL) ? max((Vt - Vfull)/Vpart, 0.0) : 1.0;
            forAll(partCells, i)
            {
                const label ci = partCells[i];
                lam[ci] = min(lam[ci] + wR*min(sc*partL[i], 1.0), scalar(1));
            }
        }
    }

    {
        static label nReport = 0;
        if (nReport < 3 && particles_.size())
        {
            ++nReport;
            const scalar Vs = gSum(lam*mesh_.V());
            scalar Vp = 0;
            forAll(particles_, k)
            {
                if (k < wResolved_.size() && wResolved_[k] <= 0) continue;
                Vp += constant::mathematical::pi/6*pow3(particles_[k].d);
            }
            Info<< "resolvedCoupling: solid fraction (" << solidFractionMethod_
                << "): sum(lambda V) = " << Vs << ", sphere volume = " << Vp
                << " (ratio " << Vs/max(Vp, VSMALL) << ")" << endl;
        }
    }

    // Rigid-body target velocity
    vectorField& Ut = Ut_.primitiveFieldRef();
    Ut = Zero;
    forAll(C, celli)
    {
        const label k = owner_[celli];
        if (k >= 0 && lam[celli] > 0)
        {
            const vector r(periodic_.minImage(C[celli] - particles_[k].x));
            Ut[celli] = particles_[k].U + (particles_[k].omega ^ r);
        }
    }

    lambda_.correctBoundaryConditions();
    nSolid_.correctBoundaryConditions();
    Ut_.correctBoundaryConditions();
}


Foam::tmp<Foam::volVectorField>
Foam::resolvedCoupling::directForcing
(
    const volVectorField& U,
    const bool accumulate
)
{
    // With accumulate, the returned field is the increment for the
    // re-solved velocity and fIB_ holds the running total
    vectorField fPrev(mesh_.nCells(), Zero);
    if (accumulate)
    {
        fPrev = fIB_.primitiveField();
    }
    const dimensionedScalar rDt
    (
        "rDt", dimless/dimTime, 1.0/mesh_.time().deltaTValue()
    );
    // Forcing weight: the solid fraction, or a sharp (staircase) body when
    // forcingThreshold > 0 (cells with lambda >= threshold fully forced,
    // the rest left free)
    if (forcingReconstruct_)
    {
        // Linear reconstruction (Fadlun et al. 2000): cells whose centre is
        // inside the sphere take the rigid velocity; the first layer of
        // fluid cells outside takes the velocity interpolated between the
        // surface (rigid) and a probe one cell further out along the
        // normal, so the no-slip point sits on the true surface
        const scalar rdt = 1.0/mesh_.time().deltaTValue();
        const vectorField& C = mesh_.C();
        const scalarField& V = mesh_.V();
        interpolationCellPoint<vector> UI(U);
        const scalarField* aCL =
            (contactLineSlip_ && mesh_.foundObject<volScalarField>("alpha.water"))
          ? &mesh_.lookupObject<volScalarField>("alpha.water").primitiveField()
          : nullptr;

        // Slip region: free-surface cells, grown by nSlipLayers face
        // neighbours so the wetted band below the contact line can also
        // flow along the particle and feed the meniscus
        boolList slipCell(mesh_.nCells(), false);
        if (aCL)
        {
            forAll(slipCell, ci)
            {
                const scalar ac = (*aCL)[ci];
                slipCell[ci] = (ac > clSlipTol_ && ac < 1 - clSlipTol_);
            }
            const labelUList& own = mesh_.owner();
            const labelUList& nei = mesh_.neighbour();
            for (label layer = 0; layer < nSlipLayers_; ++layer)
            {
                boolList grown(slipCell);
                forAll(nei, facei)
                {
                    if (slipCell[own[facei]] || slipCell[nei[facei]])
                    {
                        grown[own[facei]] = true;
                        grown[nei[facei]] = true;
                    }
                }
                // Across processor and cyclic faces
                boolList nbrSlip;
                syncTools::swapBoundaryCellList(mesh_, slipCell, nbrSlip);
                const label nInt = mesh_.nInternalFaces();
                forAll(nbrSlip, bfi)
                {
                    if (nbrSlip[bfi])
                    {
                        grown[mesh_.faceOwner()[nInt + bfi]] = true;
                    }
                }
                slipCell.transfer(grown);
            }
        }
        vectorField& f = fIB_.primitiveFieldRef();
        f = Zero;
        tmp<volVectorField> tinc = tmp<volVectorField>::New("fIBsrc", fIB_);

        // Target velocity of a reconstruction cell from its probe value
        auto reconstructed = [&](const label celli, const vector& Uref)
        {
            const particleInfo& pk = particles_[owner_[celli]];
            const scalar R = 0.5*pk.d;
            const vector r(periodic_.minImage(C[celli] - pk.x));
            const scalar dist = mag(r);
            const scalar h = Foam::cbrt(V[celli]);
            const vector n(r/max(dist, VSMALL));
            const vector Us(pk.U + (pk.omega ^ (R*n)));
            vector Utar(Us + (Uref - Us)*(dist - R)/(dist + h - R));

            // Contact-line slip: in free-surface cells next to the
            // particle only the normal velocity is imposed, so the
            // contact line can move along the surface. Full no-slip
            // pins it to the particle (contact-line paradox) and a
            // sphere entering water drags an air column down with it.
            if (aCL && slipCell[celli])
            {
                const vector& Uc = U[celli];
                Utar = (Utar & n)*n + (Uc - (Uc & n)*n);
            }
            return Utar;
        };

        // Probes that lie on another processor (or across a processor-
        // cyclic plane): sampled there, below
        DynamicList<label> pendCell;
        DynamicList<point> pendProbe;

        forAll(C, celli)
        {
            const label k = owner_[celli];
            if (k < 0) continue;
            const particleInfo& pk = particles_[k];
            const scalar R = 0.5*pk.d;
            const vector r(periodic_.minImage(C[celli] - pk.x));
            const scalar dist = mag(r);
            const scalar h = Foam::cbrt(V[celli]);
            vector Utar;
            if (dist <= R)
            {
                Utar = pk.U + (pk.omega ^ r);
            }
            else if (dist < R + reconstructBand_*h)
            {
                const vector n(r/max(dist, VSMALL));
                const point probe(periodic_.wrap(pk.x + (dist + h)*n));
                const label cp = mesh_.findCell(probe);
                if (cp < 0)
                {
                    pendCell.append(celli);
                    pendProbe.append(probe);
                    continue;
                }
                Utar = reconstructed(celli, UI.interpolate(probe, cp));
            }
            else
            {
                continue;
            }
            f[celli] = rho_[celli]*rdt*(Utar - U[celli]);
        }

        if (Pstream::parRun())
        {
            List<pointField> allProbe(Pstream::nProcs());
            allProbe[Pstream::myProcNo()] = pendProbe;
            Pstream::allGatherList(allProbe);
            label nTot = 0, myOff = 0;
            forAll(allProbe, proci)
            {
                if (proci == Pstream::myProcNo()) myOff = nTot;
                nTot += allProbe[proci].size();
            }
            if (nTot)
            {
                List<vector> val(nTot, Zero);
                scalarList cnt(nTot, Zero);
                label j = 0;
                for (const pointField& pl : allProbe)
                {
                    for (const point& p : pl)
                    {
                        const label c = mesh_.findCell(p);
                        if (c >= 0)
                        {
                            val[j] = UI.interpolate(p, c);
                            cnt[j] = 1;
                        }
                        ++j;
                    }
                }
                Pstream::listReduce(val, sumOp<vector>());
                Pstream::listReduce(cnt, sumOp<scalar>());
                forAll(pendCell, i)
                {
                    const label celli = pendCell[i];
                    if (cnt[myOff + i] < 0.5) continue;
                    const vector Utar
                    (
                        reconstructed(celli, val[myOff + i]/cnt[myOff + i])
                    );
                    f[celli] = rho_[celli]*rdt*(Utar - U[celli]);
                }
            }
        }
        tinc.ref().primitiveFieldRef() = f;
        tinc.ref().correctBoundaryConditions();
        f += fPrev;
        fIB_.correctBoundaryConditions();
        return tinc;
    }

    volScalarField lamF("lamF", lambda_);
    if (forcingThreshold_ > 0)
    {
        lamF = pos(lambda_ - forcingThreshold_);
    }
    if (forcingMemory_)
    {
        fIB_ = lamF*(fIB_ + rho_*rDt*(Ut_ - U));
    }
    else
    {
        fIB_ = lamF*rho_*rDt*(Ut_ - U);
    }
    fIB_.correctBoundaryConditions();
    tmp<volVectorField> tinc = tmp<volVectorField>::New("fIBsrc", fIB_);
    if (accumulate)
    {
        fIB_.primitiveFieldRef() += fPrev;
        fIB_.correctBoundaryConditions();
    }
    return tinc;
}


Foam::tmp<Foam::fvVectorMatrix>
Foam::resolvedCoupling::ibSource(volVectorField& U) const
{
    auto tS = tmp<fvVectorMatrix>::New(U, dimForce);
    if (!penalization_)
    {
        return tS;
    }

    const dimensionedScalar rDt
    (
        "rDt", dimless/dimTime, 1.0/mesh_.time().deltaTValue()
    );
    const volScalarField coeff(beta_*lambda_*rho_*rDt);

    tS.ref() += fvm::Sp(coeff, U);
    tS.ref() -= coeff*Ut_;
    return tS;
}


Foam::tmp<Foam::fvVectorMatrix>
Foam::resolvedCoupling::capillaryImplicitSource
(
    volVectorField& U,
    const volScalarField& alpha1
) const
{
    tmp<fvVectorMatrix> tS(new fvVectorMatrix(U, dimForce));
    if (stImplicit_ <= 0)
    {
        return tS;
    }
    // Hysing's term sigma dt int grad_s u : grad_s v dS, with the surface
    // delta |grad alpha| and the full gradient in place of the surface one.
    // It is the implicit part of the capillary force linearised in the
    // interface displacement (x^{n+1} = x^n + dt u): symmetric and
    // dissipative, so it removes the capillary time-step limit and damps the
    // non-gradient (parasitic) part of the explicit force.
    const surfaceScalarField lamf(fvc::interpolate(lambda_));
    const surfaceScalarField deltaf
    (
        mag(fvc::snGrad(alpha1))*pos(0.5 - lamf)
    );
    const dimensionedScalar coeff
    (
        "stCoeff",
        dimMass/dimTime,
        stImplicit_*sigma_*mesh_.time().deltaTValue()
    );
    tS.ref() -= fvm::laplacian(coeff*deltaf, U);
    return tS;
}


void Foam::resolvedCoupling::extrapolateAlpha(volScalarField& alpha1)
{
    extrapolateAlphaImpl(alpha1);

    // Test option: uniform interior alpha in the solid cells
    if (interiorAlpha_ >= 0 && !particles_.empty())
    {
        const scalarField& lam = lambda_.primitiveField();
        scalarField& a = alpha1.primitiveFieldRef();
        forAll(lam, celli)
        {
            if (lam[celli] >= 0.5 && owner_[celli] >= 0)
            {
                a[celli] = interiorAlpha_;
            }
        }
        alpha1.correctBoundaryConditions();
    }

    if (conserveVolume_ && !particles_.empty())
    {
        conserveLiquidVolume(alpha1);
    }

    // The advection (isoAdvector and MULES) updates from alpha1.oldTime(),
    // which was stored at ++runTime, i.e. before this extrapolation. Without
    // this the update alpha^{n+1} = alpha_old - div(dVf) mixes the
    // un-extrapolated old field with fluxes reconstructed from the
    // extrapolated one: the extrapolation and any correction are lost and
    // liquid volume is created or destroyed next to the particles.
    if (syncOldTime_ && !particles_.empty() && alpha1.nOldTimes())
    {
        alpha1.oldTime().primitiveFieldRef() = alpha1.primitiveField();
        alpha1.oldTime().correctBoundaryConditions();
    }
}


void Foam::resolvedCoupling::conserveLiquidVolume(volScalarField& alpha1)
{
    const scalarField& lam = lambda_.primitiveField();
    // Liquid volume per unit alpha: V, or alphac V with point particles
    // (conserveLiquidVolumeFluidFraction): the evaporation sink and the
    // reference volume count liquid as alpha alphac V, so measuring alpha V
    // in crowded cells (alphac ~ 0.5) put back up to (1/alphac - 1) of the
    // evaporated volume every step
    const scalarField V
    (
        (conserveFluidFraction_ && unresolved_)
      ? scalarField(mesh_.V()*alphac_.primitiveField())
      : scalarField(mesh_.V())
    );
    scalarField& a = alpha1.primitiveFieldRef();

    // Liquid leaving through the domain boundary during the previous step
    if (Vliq0_ >= 0 && mesh_.foundObject<surfaceScalarField>("phi"))
    {
        const surfaceScalarField& phi =
            mesh_.lookupObject<surfaceScalarField>("phi");
        scalar out = 0;
        forAll(phi.boundaryField(), patchi)
        {
            const fvsPatchScalarField& pphi = phi.boundaryField()[patchi];
            if (pphi.coupled())
            {
                continue;
            }
            const fvPatchScalarField& pa = alpha1.boundaryField()[patchi];
            out += sum(pphi*pa);
        }
        reduce(out, sumOp<scalar>());
        Vliq0_ -= out*mesh_.time().deltaT0Value();
    }

    scalar Vnow = gSum(a*(1 - lam)*V);
    if (Vliq0_ < 0)
    {
        Vliq0_ = Vnow;
        Info<< "resolvedCoupling: reference liquid volume " << Vliq0_ << endl;
        return;
    }

    // Shift the interface along its normal by a uniform distance c:
    // delta alpha = c |grad alpha| in fluid interface cells. Iterate to
    // recover what clipping to [0,1] removes.
    const scalar dV0 = Vnow - Vliq0_;
    for (label iter = 0; iter < 3; ++iter)
    {
        const scalar dV = Vnow - Vliq0_;
        if (mag(dV) < 1e-6*mag(Vliq0_))
        {
            break;
        }
        alpha1.correctBoundaryConditions();
        const volVectorField gradAlpha(fvc::grad(alpha1));
        scalarField w(a.size(), Zero);
        forAll(a, celli)
        {
            if (lam[celli] < 0.5 && a[celli] > 1e-3 && a[celli] < 1 - 1e-3)
            {
                w[celli] = mag(gradAlpha[celli]);
            }
        }
        const scalar sw = gSum(w*(1 - lam)*V);
        if (sw < VSMALL)
        {
            break;
        }
        const scalar cShift = -dV/sw;
        forAll(a, celli)
        {
            if (w[celli] > 0)
            {
                a[celli] = min(max(a[celli] + cShift*w[celli], 0.0), 1.0);
            }
        }
        Vnow = gSum(a*(1 - lam)*V);
    }
    alpha1.correctBoundaryConditions();

    if (mag(dV0) > 0)
    {
        Info<< "resolvedCoupling: liquid volume correction " << -dV0
            << " (" << -dV0/max(Vliq0_, VSMALL)*100 << " %), residual "
            << Vnow - Vliq0_ << endl;
    }
}


void Foam::resolvedCoupling::extrapolateAlphaImpl(volScalarField& alpha1)
{
    if (particles_.empty())
    {
        return;
    }

    const scalarField& lam = lambda_.primitiveField();
    const vectorField& ns = nSolid_.primitiveField();
    const vectorField& C = mesh_.C();
    const labelUList& own = mesh_.owner();
    const labelUList& nei = mesh_.neighbour();
    const vectorField& Sf = mesh_.Sf().primitiveField();
    const cellList& cells = mesh_.cells();

    // Solid cells ordered from the surface inwards (largest distance from the
    // particle centre first) so one Gauss-Seidel sweep propagates values
    DynamicList<label> solid;
    DynamicList<scalar> key;
    forAll(lam, celli)
    {
        if (lam[celli] >= 0.5 && owner_[celli] >= 0)
        {
            solid.append(celli);
            key.append(-mag(periodic_.minImage(C[celli] - particles_[owner_[celli]].x)));
        }
    }

    if (returnReduceAnd(solid.empty()))
    {
        return;
    }

    // Particles away from the free surface (all fluid next to them dry, or
    // all wet) take a uniform interior value and are left out of the
    // extrapolation. Without this the Fujita source cos(theta)|grad alpha|
    // amplifies round-off in alpha by ~1e5 per time step for theta < 90 deg
    // and fills a particle falling through air with liquid: its extra
    // weight and inertia slowed the resolved sphere before it reached the
    // water.
    {
        const label np = particles_.size();
        scalarField aMin(np, GREAT), aMax(np, -GREAT);
        const scalarField& a0 = alpha1.primitiveField();
        forAll(lam, celli)
        {
            const label k = owner_[celli];
            if (k >= 0 && lam[celli] < 0.5)
            {
                aMin[k] = min(aMin[k], a0[celli]);
                aMax[k] = max(aMax[k], a0[celli]);
            }
        }
        Pstream::listReduce(aMin, minOp<scalar>());
        Pstream::listReduce(aMax, maxOp<scalar>());

        scalarField& a = alpha1.primitiveFieldRef();
        DynamicList<label> solidC(solid.size());
        DynamicList<scalar> keyC(key.size());
        forAll(solid, i)
        {
            const label celli = solid[i];
            const label k = owner_[celli];
            if (aMax[k] < dryWetTol_)
            {
                a[celli] = 0;
            }
            else if (aMin[k] > 1 - dryWetTol_)
            {
                a[celli] = 1;
            }
            else
            {
                solidC.append(celli);
                keyC.append(key[i]);
            }
        }
        solid.transfer(solidC);
        key.transfer(keyC);
        alpha1.correctBoundaryConditions();
    }

    labelList order(sortedOrder(key));

    // Coupled (processor, cyclic) boundary faces: neighbour values of
    // alpha, refreshed before each sweep, so the extrapolation stencil is
    // the same as in serial
    const label nInt = mesh_.nInternalFaces();
    const label nBnd = mesh_.nBoundaryFaces();
    boolList coupledB(nBnd, false);
    vectorField SfB(nBnd, Zero);
    forAll(mesh_.boundary(), patchi)
    {
        const fvPatch& pp = mesh_.boundary()[patchi];
        const label off = pp.start() - nInt;
        forAll(pp, i)
        {
            coupledB[off + i] = pp.coupled();
            SfB[off + i] = pp.Sf()[i];
        }
    }
    scalarField aNbr(nBnd, Zero);
    auto updateNbr = [&]()
    {
        forAll(mesh_.boundary(), patchi)
        {
            const fvPatch& pp = mesh_.boundary()[patchi];
            if (!pp.coupled()) continue;
            const scalarField an
            (
                alpha1.boundaryField()[patchi].patchNeighbourField()
            );
            const label off = pp.start() - nInt;
            forAll(an, i) aNbr[off + i] = an[i];
        }
    };
    // Neighbour value and outward area vector of face facei of celli;
    // false for non-coupled boundary faces
    auto faceNbr = [&]
    (
        const label facei, const label celli, const scalarField& a,
        scalar& aN, vector& s
    )
    {
        if (facei < nInt)
        {
            const bool isOwn = (own[facei] == celli);
            aN = a[isOwn ? nei[facei] : own[facei]];
            s = isOwn ? Sf[facei] : -Sf[facei];
            return true;
        }
        const label bfi = facei - nInt;
        if (!coupledB[bfi]) return false;
        aN = aNbr[bfi];
        s = SfB[bfi];
        return true;
    };


    if (extrapolationModel_ == "fujita")
    {
        // Fujita et al. model B: pseudo-time PDE in the solid
        //   d(alpha)/d(tau) + v . grad(alpha) = cos(theta) |grad(alpha)|,
        //   v = -n (inward), so information flows from the fluid into the
        //   solid. Steady state: n . grad(alpha) = -cos(theta)|grad(alpha)|,
        //   i.e. the virtual interface normal m (towards alpha1 = 1) meets
        //   the outward surface normal at m . n = -cos(theta).
        // Convective term: first-order upwind; |grad(alpha)| lagged per
        // iteration (Gauss linear). Local pseudo-time step at CFL 0.5.
        const scalarField& V = mesh_.V();
        for (label it = 0; it < nPseudo_; ++it)
        {
            const volVectorField gradAlpha(fvc::grad(alpha1));
            updateNbr();
            scalarField& a = alpha1.primitiveFieldRef();

            for (const label oi : order)
            {
                const label celli = solid[oi];
                const vector v(-ns[celli]);

                scalar sIn = 0, conv = 0;
                for (const label facei : cells[celli])
                {
                    scalar aN;
                    vector s;
                    if (!faceNbr(facei, celli, a, aN, s))
                    {
                        continue;
                    }
                    const scalar vs = (v & s);
                    if (vs < 0)
                    {
                        sIn -= vs;
                        conv += vs*(aN - a[celli]);
                    }
                }
                if (sIn < VSMALL)
                {
                    continue;
                }
                const scalar dTau = 0.5*V[celli]/sIn;
                conv /= V[celli];
                a[celli] = min
                (
                    max
                    (
                        a[celli]
                      + dTau*(-conv + Foam::cos(thetaP(owner_[celli]))*mag(gradAlpha[celli])),
                        scalar(0)
                    ),
                    scalar(1)
                );
            }
            alpha1.correctBoundaryConditions();
        }
        return;
    }

    for (label pass = 0; pass < nExtrapolation_; ++pass)
    {
        const volVectorField gradAlpha(fvc::grad(alpha1));
        updateNbr();
        scalarField& a = alpha1.primitiveFieldRef();

        for (const label oi : order)
        {
            const label celli = solid[oi];
            const vector& n = ns[celli];

            // Extrapolation direction: lies in the virtual interface, which
            // meets the surface at theta (through the liquid, alpha1 = 1)
            //   m = -cos(theta) n + sin(theta) t   (unit normal towards liquid)
            //   e =  sin(theta) n + cos(theta) t   (e . m = 0, e . n > 0)
            vector e(n);
            const vector m(gradAlpha[celli]);
            const vector mt(m - (m & n)*n);
            const scalar h = 2*cellRadius_[celli];
            if (mag(mt) > 0.01/h)
            {
                const vector t(mt/mag(mt));
                e = Foam::sin(thetaP(owner_[celli]))*n + Foam::cos(thetaP(owner_[celli]))*t;
            }

            scalar sw = 0, sa = 0;
            for (const label facei : cells[celli])
            {
                scalar aN;
                vector s;
                if (!faceNbr(facei, celli, a, aN, s))
                {
                    continue;
                }
                const scalar w = (e & s);
                if (w > 0)
                {
                    sw += w;
                    sa += w*aN;
                }
            }

            if (sw > VSMALL)
            {
                a[celli] = sa/sw;
            }
        }

        alpha1.correctBoundaryConditions();
    }
}


void Foam::resolvedCoupling::correctVelocity
(
    volVectorField& U,
    surfaceScalarField& phi,
    volScalarField& p_rgh
)
{
    const label np = particles_.size();
    const scalar dt = mesh_.time().deltaTValue();
    const vector g(g_.value());

    List<vector> Fibm(np, Zero), Tibm(np, Zero);
    List<vector> Fb(np, Zero), Tb(np, Zero);
    List<vector> M(np, Zero), L(np, Zero);

    const scalarField& lam = lambda_.primitiveField();
    const scalarField& rho = rho_.primitiveField();
    const scalarField& V = mesh_.V();
    const vectorField& C = mesh_.C();
    vectorField& Uc = U.primitiveFieldRef();

    forAll(lam, celli)
    {
        const scalar l = lam[celli];
        const label k = owner_[celli];
        if (k < 0 || (l <= 0 && !(forcingReconstruct_ && directForcing_)))
        {
            continue;
        }

        const particleInfo& pk = particles_[k];
        const vector r(periodic_.minImage(C[celli] - pk.x));
        const vector Ut(pk.U + (pk.omega ^ r));
        const scalar mc = l*rho[celli]*V[celli];

        // Force exerted by the particle on the fluid is +fIB V; the
        // reaction on the particle is its negative
        vector f;
        if (directForcing_)
        {
            f = -fIB_[celli]*V[celli];
        }
        else
        {
            const scalar fac = penalization_ ? beta_ : 1.0;
            f = fac*mc*(Uc[celli] - Ut)/dt;
        }
        Fibm[k] += f;
        Tibm[k] += (r ^ f);

        Fb[k] -= mc*g;
        Tb[k] -= (r ^ (mc*g));

        // Internal fluid momentum: actual fluid velocity in penalization
        // mode (Kempe & Froehlich 2012), the imposed velocity otherwise
        const vector Ui(penalization_ ? Uc[celli] : Ut);
        if (directForcing_) {}
        M[k] += mc*Ui;
        L[k] += (r ^ (mc*Ui));

        if (mode_ == "explicitPost")
        {
            Uc[celli] = (1 - l)*Uc[celli] + l*Ut;
        }
    }

    U.correctBoundaryConditions();

    if (debugIB_ && np)
    {
        // Symmetry diagnostics for particle 0
        vector cen(Zero), uIn(Zero), fP(Zero), fM(Zero);
        scalar vs = 0;
        forAll(lam, celli)
        {
            if (lam[celli] <= 0 || owner_[celli] != 0) continue;
            const vector r(periodic_.minImage(C[celli] - particles_[0].x));
            cen += lam[celli]*V[celli]*r;
            vs += lam[celli]*V[celli];
            uIn += lam[celli]*V[celli]*Uc[celli];
            const vector f(-fIB_[celli]*V[celli]);
            if (r.x() > 0) fP += f; else fM += f;
        }
        reduce(cen, sumOp<vector>()); reduce(vs, sumOp<scalar>());
        reduce(uIn, sumOp<vector>()); reduce(fP, sumOp<vector>());
        reduce(fM, sumOp<vector>());
        Info<< "IBdebug: lambda centroid offset " << cen/max(vs, VSMALL)
            << " mean inner U " << uIn/max(vs, VSMALL)
            << " Fibm(x>0) " << fP << " Fibm(x<0) " << fM
            << " Up " << particles_[0].U << " xp " << particles_[0].x << endl;
    }

    Pstream::listReduce(Fibm, sumOp<vector>());
    Pstream::listReduce(Tibm, sumOp<vector>());
    Pstream::listReduce(Fb, sumOp<vector>());
    Pstream::listReduce(Tb, sumOp<vector>());
    Pstream::listReduce(M, sumOp<vector>());
    Pstream::listReduce(L, sumOp<vector>());

    // Internal-fluid inertia uses the momentum of the previous step for the
    // same particle (matched by id; zero for new particles)
    List<vector> Fin(np, Zero), Tin(np, Zero);
    if (haveMomInt0_)
    {
        forAll(particles_, k)
        {
            const auto iter =
                forceIndex_.cfind
                (
                    key(particles_[k].procId, particles_[k].id)
                );
            if (iter.good() && iter.val() < momInt0_.size())
            {
                Fin[k] = (M[k] - momInt0_[iter.val()])/dt;
                Tin[k] = (L[k] - angMomInt0_[iter.val()])/dt;
            }
        }
    }

    // Discrete inertia residual of the solved momentum equation over the
    // body cells: sum lambda V [ddt(rho U) + div(rhoPhi U)]. Unlike the
    // moving-volume form it stays consistent when the interior density is
    // reset by extrapolation (water entry: the fixed-frame momentum flux
    // through a body that is water below and air above is rho U^2 A)
    List<vector> Fres(np, Zero), Tres(np, Zero);
    if (mesh_.foundObject<surfaceScalarField>("rhoPhi") && np)
    {
        const surfaceScalarField& rhoPhi =
            mesh_.lookupObject<surfaceScalarField>("rhoPhi");
        const volVectorField& U0 = U.oldTime();
        const volScalarField& rho0 = rho_.oldTime();
        const vectorField conv
        (
            fvc::surfaceIntegrate(rhoPhi*fvc::interpolate(U))().primitiveField()
        );
        forAll(lam, celli)
        {
            const label k = owner_[celli];
            if (k < 0 || lam[celli] <= 0) continue;
            const vector res
            (
                (rho[celli]*Uc[celli] - rho0[celli]*U0[celli])/dt
              + conv[celli]
            );
            const vector fr(lam[celli]*V[celli]*res);
            Fres[k] += fr;
            Tres[k] += (periodic_.minImage(C[celli] - particles_[k].x) ^ fr);
        }
        Pstream::listReduce(Fres, sumOp<vector>());
        Pstream::listReduce(Tres, sumOp<vector>());
        if (debugIB_)
        {
            Info<< "IBinertia: moving " << Fin[0] << " residual " << Fres[0]
                << endl;

            // Body-cell sums of the momentum-equation source terms
            const vectorField fP
            (
                fvc::reconstruct(-fvc::snGrad(p_rgh)*mesh_.magSf())()
               .primitiveField()
            );
            vectorField fG(lam.size(), Zero);
            if (mesh_.foundObject<surfaceScalarField>("ghf"))
            {
                fG = fvc::reconstruct
                (
                    -mesh_.lookupObject<surfaceScalarField>("ghf")
                   *fvc::snGrad(rho_)*mesh_.magSf()
                )().primitiveField();
            }
            vectorField fS(fP.size(), Zero);
            if (alphaPtr_)
            {
                fS = fvc::reconstruct
                (
                    surfaceTensionForce(*alphaPtr_)*mesh_.magSf()
                )().primitiveField();
            }
            vector sP(Zero), sG(Zero), sS(Zero), sW(Zero);
            forAll(lam, celli)
            {
                if (owner_[celli] != 0 || lam[celli] <= 0) continue;
                const scalar w = lam[celli]*V[celli];
                sP += w*fP[celli]; sG += w*fG[celli]; sS += w*fS[celli];
                sW += w*rho[celli]*g;
            }
            reduce(sP, sumOp<vector>()); reduce(sG, sumOp<vector>());
            reduce(sS, sumOp<vector>()); reduce(sW, sumOp<vector>());
            Info<< "IBterms: -gradPrgh " << sP << " -ghGradRho " << sG
                << " surfTens " << sS << " rhoG " << sW
                << " Fibm " << Fibm[0] << endl;
        }
        if (inertiaForce_ == "residual")
        {
            Fin = Fres;
            Tin = Tres;
        }
    }

    List<vector> Fcl(np, Zero), Tcl(np, Zero);
    if (contactLine_ && alphaPtr_)
    {
        if (particleCapForce_ == "energy")
        {
            energyCapillaryForce(*alphaPtr_, Fcl, Tcl);
        }
        else
        {
            contactLineForce(*alphaPtr_, Fcl, Tcl);
        }
    }

    // Diagnostics: pressure integrated over a sphere half a cell outside the
    // surface, and the contact-line force (always computed, for the log)
    List<vector> Fps(np, Zero);
    List<vector> FclD(Fcl), TclD(Tcl);
    if (alphaPtr_)
    {
        if (!contactLine_)
        {
            contactLineForce(*alphaPtr_, FclD, TclD);
        }
        interpolationCellPoint<scalar> pI(p_rgh);
        const scalar pi = constant::mathematical::pi;
        forAll(particles_, k)
        {
            // Diagnostic only; point particles have no resolved surface.
            // The reduce below must still be called on every processor.
            if (k < wResolved_.size() && wResolved_[k] <= 0)
            {
                vector Fk(Zero);
                reduce(Fk, sumOp<vector>());
                continue;
            }
            const particleInfo& pk = particles_[k];
            const label c0 = mesh_.findCell(pk.x);
            scalar h = hMin_;
            if (c0 >= 0) h = 2*cellRadius_[c0]/Foam::sqrt(3.0);
            reduce(h, minOp<scalar>());
            const scalar rS = 0.5*pk.d + 0.5*h;
            vector Fk(Zero);
            for (label i = 0; i < nPhi_; ++i)
            {
                const scalar ph = (i + 0.5)*2*pi/nPhi_;
                for (label j = 0; j < nTheta_; ++j)
                {
                    const scalar th = (j + 0.5)*pi/nTheta_;
                    const vector n
                    (
                        Foam::sin(th)*Foam::cos(ph),
                        Foam::sin(th)*Foam::sin(ph),
                        Foam::cos(th)
                    );
                    const point s(periodic_.wrap(pk.x + rS*n));
                    const label ci = mesh_.findCell(s);
                    if (ci >= 0)
                    {
                        const scalar dA =
                            sqr(rS)*Foam::sin(th)*(pi/nTheta_)*(2*pi/nPhi_);
                        Fk -= pI.interpolate(s, ci)*n*dA;
                    }
                }
            }
            reduce(Fk, sumOp<vector>());
            Fps[k] = Fk;
        }
    }

    List<vector> Fs(np, Zero), Ts(np, Zero), Ms(np, Zero), Ls(np, Zero);
    const bool useSurface =
        (
            (
                forceMethod_ == "surface" || forceMethod_ == "stress"
             || forceMethod_ == "probe" || forceMethod_ == "auto"
            )
         && muIB_.valid()
        );
    // Particle Reynolds number from the probe-averaged fluid velocity
    List<scalar> ReP(np, Zero);
    if (useSurface && (forceMethod_ == "probe" || forceMethod_ == "auto"))
    {
        // Sharp-interface surface force (Balaras 2004; Yang & Balaras
        // 2006): pressure and wall shear on the true sphere surface, taken
        // from the fluid side at probeOffset cells along the normal. The
        // pressure is carried to the surface hydrostatically with the probe
        // density. Uses only physical fluid, so the fictitious interior
        // (air above / water below during entry) and the forcing band do
        // not enter the force.
        const volScalarField& pAct = mesh_.lookupObject<volScalarField>("p");
        const volScalarField& muF = muIB_();
        interpolationCellPoint<scalar> pI(pAct), rI(rho_), mI(muF);
        interpolationCellPoint<vector> UI(U);
        const scalar h0 = Foam::cbrt(gAverage(V));
        const scalar delta = probeOffset_*h0;
        List<vector> Uavg(np, Zero);
        List<scalar> Aw(np, Zero), rAvg(np, Zero), mAvg(np, Zero);
        forAll(particles_, k)
        {
            // Point particles carry no resolved surface: their force comes
            // from the point model (wResolved is the same on all processors,
            // so the collective reduces below stay matched)
            if (k < wResolved_.size() && wResolved_[k] <= 0)
            {
                continue;
            }
            const particleInfo& pk = particles_[k];
            const scalar R = 0.5*pk.d;
            const label N =
                max(label(400), label(16*constant::mathematical::pi*sqr(R/h0)));
            const scalar dA = 4*constant::mathematical::pi*sqr(R)/N;
            const scalar ga = constant::mathematical::pi*(3 - Foam::sqrt(5.0));
            // Probe values sampled on whichever processor holds each probe
            // point (summed over processors), so that a surface point near
            // a processor boundary sees both of its probes; the force is
            // then evaluated once (master) from the complete samples
            scalarList sp(N, Zero), sr(N, Zero), sm(N, Zero), cp(N, Zero);
            scalarList sq(N, Zero), cq(N, Zero);
            List<vector> sU(N, Zero), sUq(N, Zero);
            auto normalI = [&](const label i)
            {
                const scalar nz = 1 - 2*(i + 0.5)/N;
                const scalar nr = Foam::sqrt(max(0.0, 1 - nz*nz));
                const scalar ph = i*ga;
                return vector(nr*Foam::cos(ph), nr*Foam::sin(ph), nz);
            };
            for (label i = 0; i < N; ++i)
            {
                const vector n(normalI(i));
                const point xs(pk.x + R*n);
                const point xp(xs + delta*n);
                const point xpw(periodic_.wrap(xp));
                const label c1 = mesh_.findCell(xpw);
                if (c1 >= 0)
                {
                    sp[i] = pI.interpolate(xpw, c1);
                    sr[i] = rI.interpolate(xpw, c1);
                    sm[i] = mI.interpolate(xpw, c1);
                    sU[i] = UI.interpolate(xpw, c1);
                    cp[i] = 1;
                }
                if (probeExtrapolate_)
                {
                    const point xq(xs + (delta + h0)*n);
                    const point xqw(periodic_.wrap(xq));
                    const label c2 = mesh_.findCell(xqw);
                    if (c2 >= 0)
                    {
                        sq[i] =
                            pI.interpolate(xqw, c2)
                          + rI.interpolate(xqw, c2)*(g & (xs - xq));
                        sUq[i] = UI.interpolate(xqw, c2);
                        cq[i] = 1;
                    }
                }
            }
            Pstream::listReduce(sp, sumOp<scalar>());
            Pstream::listReduce(sr, sumOp<scalar>());
            Pstream::listReduce(sm, sumOp<scalar>());
            Pstream::listReduce(sU, sumOp<vector>());
            Pstream::listReduce(cp, sumOp<scalar>());
            Pstream::listReduce(sq, sumOp<scalar>());
            Pstream::listReduce(sUq, sumOp<vector>());
            Pstream::listReduce(cq, sumOp<scalar>());
            if (!Pstream::master()) continue;
            // Surface pressures first, then the force. With
            // probeGaugePressure the area-weighted mean surface pressure is
            // subtracted: the discrete normals (Fibonacci points, skipped
            // probes) do not sum to zero, so a uniform pressure level
            // (absolute pressure in the compressible solver) would otherwise
            // leave a spurious force |sum n dA| p. The mean does not change
            // the exact closed-surface integral, and hydrostatic buoyancy
            // (pressure varying over the surface) is kept
            scalarList psurf(N, Zero);
            List<vector> tsurf(N, Zero);
            scalar pMeanA = 0, Ap = 0;
            for (label i = 0; i < N; ++i)
            {
                if (cp[i] < 0.5) continue;
                const vector n(normalI(i));
                const point xs(pk.x + R*n);
                const point xp(xs + delta*n);
                const scalar pp = sp[i]/cp[i];
                const scalar rp = sr[i]/cp[i];
                const scalar mp = sm[i]/cp[i];
                const vector Up(sU[i]/cp[i]);
                const vector Us(pk.U + (pk.omega ^ (R*n)));
                Uavg[k] += dA*Up; Aw[k] += dA; rAvg[k] += dA*rp;
                mAvg[k] += dA*mp;
                scalar ps = pp + rp*(g & (xs - xp));
                vector ur(Up - Us);
                ur -= (ur & n)*n;
                vector tau(mp*ur/delta);
                if (probeExtrapolate_ && cq[i] > 0.5)
                {
                    // Linear extrapolation of the hydrostatically shifted
                    // pressure; shear from a quadratic no-slip profile
                    // u = a y + b y^2 through the two probes, du/dy(0) = a
                    const scalar pq = sq[i]/cq[i];
                    ps += (ps - pq)*delta/h0;
                    vector uq(sUq[i]/cq[i] - Us);
                    uq -= (uq & n)*n;
                    const scalar y1 = delta, y2 = delta + h0;
                    const vector a
                    (
                        (ur*sqr(y2) - uq*sqr(y1))/(y1*y2*(y2 - y1))
                    );
                    tau = mp*a;
                }
                psurf[i] = ps;
                tsurf[i] = tau;
                pMeanA += ps*dA;
                Ap += dA;
            }
            const scalar pGauge =
                (probeGaugePressure_ && Ap > 0) ? pMeanA/Ap : 0;
            for (label i = 0; i < N; ++i)
            {
                if (cp[i] < 0.5) continue;
                const vector n(normalI(i));
                const vector t((-(psurf[i] - pGauge)*n + tsurf[i])*dA);
                Fs[k] += t;
                Ts[k] += ((R*n) ^ t);
            }
        }
        Pstream::listReduce(Fs, sumOp<vector>());
        Pstream::listReduce(Ts, sumOp<vector>());
        Pstream::listReduce(Uavg, sumOp<vector>());
        Pstream::listReduce(Aw, sumOp<scalar>());
        Pstream::listReduce(rAvg, sumOp<scalar>());
        Pstream::listReduce(mAvg, sumOp<scalar>());
        forAll(particles_, k)
        {
            if (Aw[k] > 0)
            {
                const vector Uf(Uavg[k]/Aw[k]);
                ReP[k] =
                    (rAvg[k]/Aw[k])*mag(particles_[k].U - Uf)
                   *particles_[k].d/max(mAvg[k]/Aw[k], SMALL);
            }
        }
    }
    else if (useSurface && forceMethod_ == "stress")
    {
        // Volume integral of the fluid stress divergence over the solid
        // fraction (as in CFDEMcoupling's resolved solvers): uses the
        // actual pressure p (hydrostatic part gives the buoyancy), so the
        // interface terms of the p_rgh formulation are not collected
        const volScalarField& pAct = mesh_.lookupObject<volScalarField>("p");
        const volScalarField& muF = muIB_();
        const volVectorField divTau
        (
            fvc::div
            (
                mesh_.Sf() & fvc::interpolate(muF*dev2(T(fvc::grad(U))))
            )
          + fvc::laplacian(muF, U)
        );
        const volVectorField gradP(fvc::grad(pAct));
        forAll(lam, celli)
        {
            const label k = owner_[celli];
            const scalar l = lam[celli];
            if (k < 0 || l <= 0) continue;
            const vector r(periodic_.minImage(C[celli] - particles_[k].x));
            const vector f(l*V[celli]*(-gradP[celli] + divTau[celli]));
            Fs[k] += f;
            Ts[k] += (r ^ f);
        }
        Pstream::listReduce(Fs, sumOp<vector>());
        Pstream::listReduce(Ts, sumOp<vector>());
    }
    else if (useSurface)
    {
        surfaceIntegralForce(U, Fs, Ts, Ms, Ls);
        // Rate of change of the shell momentum (matched by particle id)
        if (false && haveShell0_) // superseded by the transport form in surfaceIntegralForce
        {
            forAll(particles_, k)
            {
                const auto iter =
                    forceIndex_.cfind
                    (
                        key(particles_[k].procId, particles_[k].id)
                    );
                if (iter.good() && iter.val() < shellMom0_.size())
                {
                    Fs[k] -= (Ms[k] - shellMom0_[iter.val()])/dt;
                    Ts[k] -= (Ls[k] - shellAngMom0_[iter.val()])/dt;
                }
            }
        }
    }

    force_.setSize(np);
    torque_.setSize(np);
    forceIndex_.clear();
    forAll(particles_, k)
    {
        if (useSurface && forceMethod_ == "auto")
        {
            // Forcing sum at low Re (accurate on coarse meshes, where the
            // probes sit too far out), surface probe at high Re (the sum
            // over-counts the forcing on a moving body: 1.8x in plain
            // water at Re 1500), log-linear blend in between
            const scalar w =
                min
                (
                    max
                    (
                        Foam::log(max(ReP[k], SMALL)/blendRe_.x())
                       /Foam::log(blendRe_.y()/blendRe_.x()),
                        0.0
                    ),
                    1.0
                );
            force_[k] =
                (1 - w)*(Fibm[k] + Fb[k] + Fin[k]) + w*Fs[k] + Fcl[k];
            torque_[k] =
                (1 - w)*(Tibm[k] + Tb[k] + Tin[k]) + w*Ts[k] + Tcl[k];
            Fps[k] = Fs[k];
            if (debugIB_)
            {
                Info<< "IBforce: Re " << ReP[k] << " w " << w << endl;
            }
        }
        else if (useSurface)
        {
            force_[k] = Fs[k] + Fcl[k];
            torque_[k] = Ts[k] + Tcl[k];
            Fps[k] = Fs[k];
        }
        else
        {
            force_[k] = Fibm[k] + Fb[k] + Fin[k] + Fcl[k];
            torque_[k] = Tibm[k] + Tb[k] + Tin[k] + Tcl[k];
        }
        forceIndex_.set(key(particles_[k].procId, particles_[k].id), k);
    }
    momInt0_ = M;
    angMomInt0_ = L;
    if (useSurface)
    {
        shellMom0_ = Ms;
        shellAngMom0_ = Ls;
        haveShell0_ = true;
    }
    haveMomInt0_ = true;

    // Projection (explicit mode only): restore a divergence-free flux
    if (mode_ == "explicitPost")
    {
        phi = fvc::flux(U);
    }
    if (mode_ == "explicitPost" && project_)
    {
        phiIB_.storePrevIter();
        fvScalarMatrix phiIBEqn
        (
            fvm::laplacian(phiIB_) == fvc::div(phi)
        );
        if (phiIB_.needReference())
        {
            phiIBEqn.setReference(Pstream::master() ? 0 : -1, 0);
        }
        phiIBEqn.solve(mesh_.solver("phiIB"));

        phi -= phiIBEqn.flux();
        U -= fvc::grad(phiIB_);
        U.correctBoundaryConditions();
    }

    // Log
    static autoPtr<OFstream> osPtr;
    if (Pstream::master() && !osPtr)
    {
        mkDir(mesh_.time().globalPath()/"postProcessing"/"resolvedCoupling");
        osPtr.reset
        (
            new OFstream
            (
                mesh_.time().globalPath()/"postProcessing"/"resolvedCoupling"
               /word
                (
                    mesh_.time().startTime().value() > 0
                  ? "particles_" + Time::timeName(mesh_.time().startTime().value()) + ".dat"
                  : "particles.dat"
                )
            )
        );
        osPtr()
            << "# t procId id x y z Ux Uy Uz Fx Fy Fz "
            << "FibmZ FbuoyZ FinertZ Tx Ty Tz wx wy wz FclZ FpSurfZ FclDiagZ"
            << nl;
    }
    if (Pstream::master())
    {
        OFstream& os = osPtr();
        forAll(particles_, k)
        {
            const particleInfo& pk = particles_[k];
            os  << mesh_.time().value() << ' ' << pk.procId << ' ' << pk.id
                << ' ' << pk.x.x() << ' ' << pk.x.y() << ' ' << pk.x.z()
                << ' ' << pk.U.x() << ' ' << pk.U.y() << ' ' << pk.U.z()
                << ' ' << force_[k].x() << ' ' << force_[k].y()
                << ' ' << force_[k].z()
                << ' ' << Fibm[k].z() << ' ' << Fb[k].z() << ' ' << Fin[k].z()
                << ' ' << torque_[k].x() << ' ' << torque_[k].y()
                << ' ' << torque_[k].z()
                << ' ' << pk.omega.x() << ' ' << pk.omega.y()
                << ' ' << pk.omega.z() << ' ' << Fcl[k].z()
                << ' ' << Fps[k].z() << ' ' << FclD[k].z() << nl;
        }
        os.flush();
    }
}



void Foam::resolvedCoupling::paraboloidCurvature
(
    const volScalarField& alpha1
) const
{
    // Curvature from a weighted least-squares paraboloid through the PLIC
    // facet centres of the cell and its point neighbours (Jibben, Velechovsky,
    // Shashkov, Francois 2019; implementation follows TwoPhaseFlow's
    // fitParaboloid, Scheufler & Roenby). The facets inside the particles come
    // from the contact-angle extrapolation of alpha, so the fit near the
    // contact line already carries the wetting condition.
    // Serial: the stencil does not cross processor boundaries.

    const label timeIndex = mesh_.time().timeIndex();
    if (KfPtr_ && KfTimeIndex_ == timeIndex)
    {
        return;
    }
    KfTimeIndex_ = timeIndex;

    reconstructionSchemes& surf =
        const_cast<fvMesh&>(mesh_).lookupObjectRef<reconstructionSchemes>
        (
            "reconstructionScheme"
        );
    surf.reconstruct(true);

    const boolList& isIface = surf.interfaceCell();
    const volVectorField& fc = surf.centre();
    const volVectorField& fn = surf.normal();
    const volVectorField gradAlpha(fvc::grad(alpha1));

    scalarField& K = Kc_.primitiveFieldRef();
    K = 0;
    boolList hasK(mesh_.nCells(), false);

    const scalarField& lam = lambda_.primitiveField();

    // Point-neighbour stencil across processor and cyclic boundaries
    // (zoneDistribute, as plicRDF): facet centres are transformed to the
    // side of the cell being fitted
    zoneDistribute& exchange = zoneDistribute::New(mesh_);
    boolList zone(isIface);
    exchange.setUpCommforZone(zone, true);
    const Map<vector> mapCentre(exchange.getDatafromOtherProc(zone, fc));
    const Map<vector> mapNormal(exchange.getDatafromOtherProc(zone, fn));
    const Map<vector> mapCC(exchange.getDatafromOtherProc(zone, mesh_.C()));
    const Map<scalar> mapLam(exchange.getDatafromOtherProc(zone, lambda_));
    const Map<scalar> mapAlpha(exchange.getDatafromOtherProc(zone, alpha1));
    // Nearly full or empty cells (bulk cells marked by the reconstruction,
    // or wisps) carry facets far from the surface: left out of the fit
    const scalar aTol = paraboloidAlphaTol_;
    const labelListList& gStencil = exchange.getStencil();
    const globalIndex& gNum = exchange.globalNumbering();

    // The stencil also holds boundary faces (zoneDistribute numbers cells
    // and boundary faces). On walls and symmetry planes their values are
    // copies or plane projections of the adjacent facet data: not interface
    // points. They are left out; the wall/symmetry mirror images replace
    // them. Local index ranges of those faces on every processor:
    List<labelPairList> symRanges(Pstream::nProcs());
    {
        DynamicList<labelPair> r;
        for (const polyPatch& pp : mesh_.boundaryMesh())
        {
            if
            (
                isA<symmetryPlanePolyPatch>(pp) || isA<symmetryPolyPatch>(pp)
             || isA<wallPolyPatch>(pp)
            )
            {
                r.append
                (
                    labelPair
                    (
                        mesh_.nCells() + pp.start() - mesh_.nInternalFaces(),
                        pp.size()
                    )
                );
            }
        }
        symRanges[Pstream::myProcNo()] = r;
        Pstream::allGatherList(symRanges);
    }
    auto isSymFace = [&](const label gIdx) -> bool
    {
        const label proci = gNum.whichProcID(gIdx);
        const label l = gIdx - gNum.localStart(proci);
        for (const labelPair& lp : symRanges[proci])
        {
            if (l >= lp.first() && l < lp.first() + lp.second()) return true;
        }
        return false;
    };

    // Periodic images: a stencil cell seen across a cyclic or
    // processorCyclic patch arrives with untransformed coordinates. Shift it
    // by the combination of domain periods (bounding-box spans) that brings
    // its centre next to the fitted cell; for ordinary neighbours the zero
    // shift wins. Covers translationally periodic boxes in serial and
    // parallel (zoneDistribute's cyclic handling misses processorCyclic, and
    // blockMesh cyclics report no separation vector).
    DynamicList<vector> shifts;
    shifts.append(Zero);
    shifts.append(periodic_.shifts());

    // Wall faces per cell, for mirror points (90 degree contact angle on
    // walls: the fit sees the interface continued symmetrically through the
    // wall instead of a one-sided stencil)
    if (wallMirror_ && !wallTree_)
    {
        // Wall faces of all processors (the mirror of a cell next to a
        // processor boundary may come from a neighbour's wall face)
        DynamicList<point> fcL;
        DynamicList<vector> fnL;
        DynamicList<label> fsL;
        for (const polyPatch& pp : mesh_.boundaryMesh())
        {
            // Walls (90 degree mirror) and, with mirrorSymmetryPlanes, symmetry
            // planes (exact mirror; used by the compressible solver's
            // quarter/octant drop cases)
            const bool isSym =
                isA<symmetryPlanePolyPatch>(pp) || isA<symmetryPolyPatch>(pp);
            if (!isA<wallPolyPatch>(pp) && !(isSym && mirrorSymmetry_)) continue;
            forAll(pp, i)
            {
                fcL.append(pp.faceCentres()[i]);
                fnL.append(pp.faceAreas()[i]/mag(pp.faceAreas()[i]));
                fsL.append(isSym ? 1 : 0);
            }
        }
        List<pointField> allC(Pstream::nProcs());
        List<vectorField> allN(Pstream::nProcs());
        allC[Pstream::myProcNo()] = fcL;
        allN[Pstream::myProcNo()] = fnL;
        List<labelList> allS(Pstream::nProcs());
        allS[Pstream::myProcNo()] = fsL;
        Pstream::allGatherList(allC);
        Pstream::allGatherList(allN);
        Pstream::allGatherList(allS);
        DynamicList<point> gC;
        DynamicList<vector> gN;
        DynamicList<label> gS;
        forAll(allC, proci)
        {
            gC.append(allC[proci]);
            gN.append(allN[proci]);
            gS.append(allS[proci]);
        }
        wallFc_ = gC;
        wallFn_ = gN;
        wallSym_ = gS;
        treeBoundBox bb(boundBox(mesh_.points(), true));
        bb.inflate(1e-3);
        wallTree_.reset
        (
            new indexedOctree<treeDataPoint>
            (
                treeDataPoint(wallFc_), bb, 8, 10, 3.0
            )
        );
    }

    forAll(isIface, celli)
    {
        if
        (
            !isIface[celli] || mag(fn[celli]) < VSMALL || lam[celli] >= 0.5
         || alpha1[celli] < aTol || alpha1[celli] > 1 - aTol
        )
        {
            continue;
        }

        // Unit normal pointing into the liquid (alpha1 = 1), so that a
        // liquid drop has K = 2/R > 0 as with K = -div(nHat)
        vector n(fn[celli]/mag(fn[celli]));
        if ((n & gradAlpha[celli]) < 0)
        {
            n = -n;
        }
        // Fit points: facet centres, or the projection of the cell centre
        // onto the PLIC plane (stable for thin slivers, whose facet centre
        // sits in a cell corner far from the local surface)
        const point c0
        (
            projectedFitPoints_
          ? point(mesh_.C()[celli] - ((mesh_.C()[celli] - fc[celli]) & n)*n)
          : point(fc[celli])
        );

        // Local frame (e1, e2, n)
        vector base(1, 0, 0);
        if (mag(n & base) > 0.8) base = vector(0, 1, 0);
        if (mag(n & base) > 0.8) base = vector(0, 0, 1);
        vector e1(base - (base & n)*n);
        e1 /= mag(e1);
        const vector e2(n ^ e1);


        // Normal equations for z = a0 x + a1 y + a2 x^2 + a3 y^2 + a4 x y
        SquareMatrix<scalar> A(5, Zero);
        scalarField b(5, Zero);
        label nPts = 0;
        // Fit points: facet centres of fluid interface cells, plus the
        // contact-angle ghost points near particles
        DynamicList<point> pts;
        DynamicList<scalar> wts;
        // Centre of the cell each fit point comes from (symmetry images)
        DynamicList<point> src;
        const label gSelf = gNum.toGlobal(celli);
        for (const label gIdx : gStencil[celli])
        {
            if (gIdx == gSelf || isSymFace(gIdx))
            {
                continue;
            }
            const vector nj(exchange.getValue(fn, mapNormal, gIdx));
            if
            (
                mag(nj) < VSMALL
             || exchange.getValue(lambda_, mapLam, gIdx) >= 0.5
             || exchange.getValue(alpha1, mapAlpha, gIdx) < aTol
             || exchange.getValue(alpha1, mapAlpha, gIdx) > 1 - aTol
            )
            {
                continue;
            }
            const point Cj(exchange.getValue(mesh_.C(), mapCC, gIdx));
            vector best(Zero);
            scalar dBest = GREAT;
            for (const vector& s : shifts)
            {
                const scalar dd = magSqr(Cj + s - mesh_.C()[celli]);
                if (dd < dBest)
                {
                    dBest = dd;
                    best = s;
                }
            }
            if (projectedFitPoints_)
            {
                const vector njh(nj/mag(nj));
                const point fj(exchange.getValue(fc, mapCentre, gIdx));
                pts.append(Cj + best - ((Cj - fj) & njh)*njh);
            }
            else
            {
                pts.append(exchange.getValue(fc, mapCentre, gIdx) + best);
            }
            src.append(Cj + best);
            wts.append(Foam::pow(mag(nj), 0.25));
        }

        if (contactGhost_)
        {
            const scalar h = Foam::cbrt(mesh_.V()[celli]);
            const scalar w0 = Foam::pow(mag(fn[celli]), 0.25);
            forAll(particles_, k)
            {
                // Image of the particle nearest c0 (periodic boundaries)
                const point xk(c0 - periodic_.minImage(c0 - particles_[k].x));
                const scalar R = 0.5*particles_[k].d;
                if (mag(c0 - xk) > R + 2*h)
                {
                    continue;
                }
                // Contact line of the local plane with the sphere, nearest c0
                const scalar dn = ((c0 - xk) & n);
                if (mag(dn) >= R)
                {
                    continue;
                }
                const point xc(xk + dn*n);
                vector u(c0 - xc);
                if (mag(u) < VSMALL)
                {
                    continue;
                }
                u /= mag(u);
                const point q(xc + Foam::sqrt(sqr(R) - sqr(dn))*u);
                const vector ns((q - xk)/R);
                vector mt(n - (n & ns)*ns);
                if (mag(mt) < 1e-6)
                {
                    continue;
                }
                mt /= mag(mt);
                // Direction in the wetting interface, pointing into the fluid
                const vector e(Foam::sin(thetaP(k))*ns + Foam::cos(thetaP(k))*mt);
                pts.append(q);
                wts.append(w0);
                src.append(q);
                pts.append(q - h*e);
                wts.append(w0);
                src.append(q - h*e);
            }
        }

        if (wallMirror_)
        {
            // Wall faces near the cell (within the reach of its point
            // neighbours), one mirror per distinct wall plane
            DynamicList<label> planes;
            const scalar rW = 2.02*cellRadius_[celli];
            const labelList near
            (
                wallTree_().findSphere(mesh_.C()[celli], sqr(rW))
            );
            for (const label fi : near)
            {
                const vector& nfi = wallFn_[fi];
                bool dup = false;
                for (const label fk : planes)
                {
                    if
                    (
                        (nfi & wallFn_[fk]) > 0.999
                     && mag((wallFc_[fi] - wallFc_[fk]) & wallFn_[fk])
                      < 1e-6*Foam::cbrt(mesh_.V()[celli])
                    )
                    {
                        dup = true;
                        break;
                    }
                }
                if (!dup)
                {
                    planes.append(fi);
                }
            }
            if (planes.size())
            {
                const scalar w0 = Foam::pow(mag(fn[celli]), 0.25);
                // Reach of the cell's own stencil: the mirror images stand
                // for the cells the stencil would contain in the mirrored
                // domain (exact for symmetry planes and 90 deg walls), and
                // only those
                // (images beyond the reach widen the fit and bias K)
                // (reach measured between cell centres)
                scalar rMax = 0;
                for (const point& p : src)
                {
                    rMax = max(rMax, mag(p - mesh_.C()[celli]));
                }
                rMax *= 1 + 1e-6;
                const label n0 = pts.size();
                pts.append(c0);
                wts.append(w0);
                src.append(mesh_.C()[celli]);
                for (const label fi : planes)
                {
                    const vector& nf = wallFn_[fi];
                    const point& xf = wallFc_[fi];
                    const label nP = pts.size();
                    for (label pj = 0; pj < nP; ++pj)
                    {
                        const point img(pts[pj] - 2*((pts[pj] - xf) & nf)*nf);
                        const point imgC(src[pj] - 2*((src[pj] - xf) & nf)*nf);
                        if (mag(imgC - mesh_.C()[celli]) > rMax)
                        {
                            continue;
                        }
                        pts.append(img);
                        wts.append(wts[pj]);
                        src.append(imgC);
                    }
                }
                // c0 itself is the origin of the fit, not a data point
                pts[n0] = c0;
                wts[n0] = 0;
            }
        }

        forAll(pts, pj)
        {
            const vector d(pts[pj] - c0);
            const scalar x = (d & e1);
            const scalar y = (d & e2);
            const scalar z = (d & n);
            const scalar w = wts[pj];
            const scalar phi[5] = {x, y, x*x, y*y, x*y};
            for (label r = 0; r < 5; ++r)
            {
                b[r] += w*phi[r]*z;
                for (label s = 0; s < 5; ++s)
                {
                    A(r, s) += w*phi[r]*phi[s];
                }
            }
            ++nPts;
        }

        if (nPts < 5)
        {
            continue;
        }

        // Solve by Gaussian elimination with partial pivoting
        bool ok = true;
        for (label k = 0; k < 5 && ok; ++k)
        {
            label piv = k;
            for (label r = k + 1; r < 5; ++r)
            {
                if (mag(A(r, k)) > mag(A(piv, k))) piv = r;
            }
            if (mag(A(piv, k)) < SMALL*mag(A(0, 0)) + VSMALL)
            {
                ok = false;
                break;
            }
            if (piv != k)
            {
                for (label s = 0; s < 5; ++s) Swap(A(k, s), A(piv, s));
                Swap(b[k], b[piv]);
            }
            for (label r = k + 1; r < 5; ++r)
            {
                const scalar f = A(r, k)/A(k, k);
                for (label s = k; s < 5; ++s) A(r, s) -= f*A(k, s);
                b[r] -= f*b[k];
            }
        }
        if (!ok)
        {
            continue;
        }
        scalarField a(5, Zero);
        for (label r = 4; r >= 0; --r)
        {
            scalar s = b[r];
            for (label q = r + 1; q < 5; ++q) s -= A(r, q)*a[q];
            a[r] = s/A(r, r);
        }

        // Mean curvature (sum of principal curvatures) at the origin
        K[celli] =
            (
                2*a[2] + 2*a[3] + 2*a[2]*sqr(a[1]) + 2*a[3]*sqr(a[0])
              - 2*a[4]*a[0]*a[1]
            )/Foam::pow(1 + sqr(a[0]) + sqr(a[1]), 1.5);
        hasK[celli] = true;
    }

    // Interface cells inside the particles (virtual interface) take the
    // curvature of the nearest fluid interface cell, so the CSF integrated
    // over the particle carries the capillary pull of the real interface.
    // Searched over the point-neighbour stencil across processor and cyclic
    // boundaries (zoneDistribute, as for the fit)
    volScalarField hasKF
    (
        IOobject("hasK", mesh_.time().timeName(), mesh_),
        mesh_,
        dimensionedScalar(dimless, Zero),
        fvPatchFieldBase::zeroGradientType()
    );
    forAll(hasK, celli) hasKF[celli] = (hasK[celli] ? 1 : 0);
    {
        const Map<scalar> mapK(exchange.getDatafromOtherProc(zone, Kc_));
        const Map<scalar> mapHasK(exchange.getDatafromOtherProc(zone, hasKF));
        scalarField Knew(K);
        forAll(isIface, celli)
        {
            if (!isIface[celli] || lam[celli] < 0.5)
            {
                continue;
            }
            scalar best = GREAT;
            scalar Kbest = 0;
            bool found = false;
            for (const label gIdx : gStencil[celli])
            {
                if
                (
                    exchange.getValue(hasKF, mapHasK, gIdx) < 0.5
                 || exchange.getValue(lambda_, mapLam, gIdx) >= 0.5
                )
                {
                    continue;
                }
                const point Cj(exchange.getValue(mesh_.C(), mapCC, gIdx));
                scalar dist = GREAT;
                for (const vector& sh : shifts)
                {
                    dist = min(dist, magSqr(Cj + sh - mesh_.C()[celli]));
                }
                if (dist < best)
                {
                    best = dist;
                    Kbest = exchange.getValue(Kc_, mapK, gIdx);
                    found = true;
                }
            }
            if (found)
            {
                Knew[celli] = Kbest;
            }
        }
        K = Knew;
    }
    forAll(isIface, celli)
    {
        if (isIface[celli] && lam[celli] >= 0.5 && K[celli] != 0)
        {
            hasK[celli] = true;
        }
    }
    forAll(hasK, celli) hasKF[celli] = (hasK[celli] ? 1 : 0);
    hasKF.correctBoundaryConditions();

    Kc_.correctBoundaryConditions();

    // Face curvature: average of the interface cells on either side, or the
    // one interface cell; else zero (snGrad(alpha) vanishes there anyway)
    KfPtr_.reset
    (
        new surfaceScalarField
        (
            IOobject("Kf", mesh_.time().timeName(), mesh_),
            mesh_,
            dimensionedScalar(dimless/dimLength, Zero)
        )
    );
    scalarField& Kf = KfPtr_->primitiveFieldRef();
    const labelUList& own = mesh_.owner();
    const labelUList& nei = mesh_.neighbour();
    forAll(Kf, facei)
    {
        const label o = own[facei], nb = nei[facei];
        if (hasK[o] && hasK[nb]) Kf[facei] = 0.5*(K[o] + K[nb]);
        else if (hasK[o]) Kf[facei] = K[o];
        else if (hasK[nb]) Kf[facei] = K[nb];
    }
    // Coupled (cyclic, processor) faces: same rule with the neighbour's K
    {
        surfaceScalarField::Boundary& Kfb = KfPtr_->boundaryFieldRef();
        forAll(mesh_.boundary(), patchi)
        {
            const fvPatch& pp = mesh_.boundary()[patchi];
            if (!pp.coupled()) continue;
            const scalarField KN(Kc_.boundaryField()[patchi].patchNeighbourField());
            const scalarField HN(hasKF.boundaryField()[patchi].patchNeighbourField());
            const labelUList& fcl = pp.faceCells();
            forAll(fcl, i)
            {
                const scalar Ko = K[fcl[i]];
                const bool ho = hasK[fcl[i]], hn = (HN[i] > 0.5);
                Kfb[patchi][i] =
                    (ho && hn) ? 0.5*(Ko + KN[i]) : (ho ? Ko : (hn ? KN[i] : 0));
            }
        }
    }
}

Foam::tmp<Foam::surfaceScalarField>
Foam::resolvedCoupling::surfaceTensionForce
(
    const volScalarField& alpha1
) const
{
    const surfaceVectorField& Sf = mesh_.Sf();
    const dimensionedScalar deltaN
    (
        "deltaN",
        dimless/dimLength,
        1e-8/Foam::cbrt(gAverage(mesh_.V().field()))
    );

    const volVectorField gradAlpha(fvc::grad(alpha1, "nHat"));
    const surfaceVectorField gradAlphaf(fvc::interpolate(gradAlpha));
    surfaceVectorField nHatfv(gradAlphaf/(mag(gradAlphaf) + deltaN));

    // Variable surface tension (constant/surfaceTensionProperties): local
    // sigma in the normal force, Marangoni stress added below
    if (stModel_)
    {
        stModel_->correct(alpha1);
    }
    const bool varSigma = stModel_ && stModel_->variableNormal();
    const scalarField* sigC =
        varSigma ? &stModel_->sigmaField().primitiveField() : nullptr;
    auto sigmaAt = [&](const label celli) -> scalar
    {
        return sigC ? (*sigC)[celli] : sigma_;
    };

    if (correctNormal_ && particles_.size())
    {
        // Contact angle through the liquid (alpha1 = 1):
        //   m = -cos(theta) n_s + sin(theta) t,
        // n_s the outward particle normal, t the unit tangential part of the
        // current interface normal (pointing towards the liquid)
        // One face: centre xf, |grad alpha|_f, owner cell size h, solid
        // fractions on either side (lo, ln), interface normal m (in/out)
        auto correctFace = [&]
        (
            const point& xf, const scalar mg, const scalar h,
            const scalar lo, const scalar ln, vector& m
        )
        {
            // Nearest particle surface
            scalar best = GREAT;
            label kBest = -1;
            forAll(particles_, k)
            {
                const scalar s =
                    mag
                    (
                        mag(periodic_.minImage(xf - particles_[k].x))
                      - 0.5*particles_[k].d
                    );
                if (s < best)
                {
                    best = s;
                    kBest = k;
                }
            }
            if (kBest < 0 || best > bandWidth_*h || mg < 0.01/h)
            {
                return;
            }
            if (surfaceFacesOnly_ && ((lo >= 0.5) == (ln >= 0.5)))
            {
                return;
            }
            const vector dr(periodic_.minImage(xf - particles_[kBest].x));

            // Wetting condition on the fluid side only
            if (contactLine_ && mag(dr) < 0.5*particles_[kBest].d)
            {
                return;
            }
            const vector n(dr/(mag(dr) + VSMALL));
            const vector mt(m - (m & n)*n);
            if (mag(mt) < 1e-6)
            {
                return;
            }
            m = -Foam::cos(thetaP(kBest))*n
              + Foam::sin(thetaP(kBest))*mt/mag(mt);
        };

        const vectorField& Cf = mesh_.Cf().primitiveField();
        vectorField& nf = nHatfv.primitiveFieldRef();
        const surfaceScalarField magGradf(mag(gradAlphaf));
        const scalarField& magGrad = magGradf.primitiveField();
        forAll(Cf, facei)
        {
            const label own = mesh_.owner()[facei];
            correctFace
            (
                Cf[facei], magGrad[facei],
                2*cellRadius_[own]/Foam::sqrt(3.0),
                lambda_[own], lambda_[mesh_.neighbour()[facei]], nf[facei]
            );
        }
        // Coupled (processor, cyclic) faces: the same rule from either side
        forAll(mesh_.boundary(), patchi)
        {
            const fvPatch& pp = mesh_.boundary()[patchi];
            if (!pp.coupled()) continue;
            const scalarField lN
            (
                lambda_.boundaryField()[patchi].patchNeighbourField()
            );
            const labelUList& fcl = pp.faceCells();
            vectorField& nfb = nHatfv.boundaryFieldRef()[patchi];
            forAll(fcl, i)
            {
                correctFace
                (
                    pp.Cf()[i], magGradf.boundaryField()[patchi][i],
                    2*cellRadius_[fcl[i]]/Foam::sqrt(3.0),
                    lambda_[fcl[i]], lN[i], nfb[i]
                );
            }
        }
    }

    tmp<surfaceScalarField> tF;
    if (forceForm_ == "potential")
    {
        // Discrete capillary energy formulation, step 2:
        //   F_f = -alpha_f snGrad(mu),  mu = sigma K,
        // alpha_f the face volume fraction of the advection step
        // (alphaPhi/phi), so the capillary energy released equals the work
        // done on the fluid face by face. Equals mu grad(alpha) up to the
        // gradient -grad(alpha mu), which the pressure absorbs (p_rgh here
        // is the physical one minus alpha mu).
        paraboloidCurvature(alpha1);
        const scalarField& K = Kc_.primitiveField();
        scalarField& mu = muCap_.primitiveFieldRef();
        boolList known(mesh_.nCells(), false);
        const boolList& isIface =
            mesh_.lookupObject<reconstructionSchemes>("reconstructionScheme")
           .interfaceCell();
        forAll(mu, celli)
        {
            if (isIface[celli] && K[celli] != 0)
            {
                mu[celli] = sigmaAt(celli)*K[celli];
                known[celli] = true;
            }
            else
            {
                mu[celli] = 0;
            }
        }
        // Optional smoothing of mu along the interface (area-weighted mean
        // over interface point neighbours). Keeps a uniform mu uniform, so
        // the discrete equilibrium is unchanged; removes cell-scale noise
        // that a moving interface keeps re-exciting.
        if (nMuSmooth_ > 0)
        {
            // Point-neighbour stencil across processor and cyclic
            // boundaries (zoneDistribute): identical in serial and parallel
            const volVectorField& fnS =
                mesh_.lookupObject<reconstructionSchemes>
                (
                    "reconstructionScheme"
                ).normal();
            volScalarField flag
            (
                IOobject("muFlag", mesh_.time().timeName(), mesh_),
                mesh_,
                dimensionedScalar(dimless, Zero),
                fvPatchFieldBase::zeroGradientType()
            );
            volScalarField wS
            (
                IOobject("muW", mesh_.time().timeName(), mesh_),
                mesh_,
                dimensionedScalar(dimless, Zero),
                fvPatchFieldBase::zeroGradientType()
            );
            forAll(mu, celli)
            {
                // Not near particles: the contact-angle information in mu
                // there must stay local (smoothing it pins the contact line)
                flag[celli] = (known[celli] && owner_[celli] < 0) ? 1 : 0;
                wS[celli] = mag(fnS[celli]);
            }
            boolList zoneS(mesh_.nCells(), false);
            forAll(zoneS, celli) zoneS[celli] = (flag[celli] > 0.5);
            zoneDistribute& exchange = zoneDistribute::New(mesh_);
            exchange.setUpCommforZone(zoneS, true);
            const labelListList& gSt = exchange.getStencil();
            const Map<scalar> mapF(exchange.getDatafromOtherProc(zoneS, flag));
            const Map<scalar> mapW(exchange.getDatafromOtherProc(zoneS, wS));
            for (label it = 0; it < nMuSmooth_; ++it)
            {
                const Map<scalar> mapMu
                (
                    exchange.getDatafromOtherProc(zoneS, muCap_)
                );
                scalarField muNew(mu);
                forAll(mu, celli)
                {
                    if (!zoneS[celli]) continue;
                    scalar sw = 0, sm = 0;
                    for (const label gIdx : gSt[celli])
                    {
                        if (exchange.getValue(flag, mapF, gIdx) > 0.5)
                        {
                            const scalar w = exchange.getValue(wS, mapW, gIdx);
                            sw += w;
                            sm += w*exchange.getValue(muCap_, mapMu, gIdx);
                        }
                    }
                    if (sw > VSMALL) muNew[celli] = sm/sw;
                }
                mu = muNew;
            }
        }

        if (muForm_ == "compact")
        {
            // Step 3 (compact): A_h = sum_c V_c sqrt(g2_c + eps^2), with
            //   g2_c = (1/(2 V_c)) sum_f |S_f|/d_f (alpha_N - alpha_c)^2,
            // the compact (face-difference) squared gradient, exact for a
            // linear field on orthogonal meshes and with no odd-even null
            // space. mu_i = sigma dA_h/dalpha_i / V_i is then a weighted
            // face Laplacian:
            //   dA/dalpha_N += k_f, dA/dalpha_P -= k_f,
            //   k_f = |S_f|/d_f (alpha_N - alpha_P) (1/(2 r_P) + 1/(2 r_N)).
            const scalar hAvg = Foam::cbrt(gAverage(mesh_.V().field()));
            const scalar eps2 = sqr(1e-6/hAvg);
            const labelUList& ow = mesh_.owner();
            const labelUList& ne = mesh_.neighbour();
            const scalarField& dc = mesh_.deltaCoeffs().primitiveField();
            const scalarField& mSf = mesh_.magSf().primitiveField();
            const scalarField& a = alpha1.primitiveField();
            volScalarField rr
            (
                IOobject("rCompact", mesh_.time().timeName(), mesh_),
                mesh_,
                dimensionedScalar(dimless, Zero),
                fvPatchFieldBase::calculatedType()
            );
            scalarField& r = rr.primitiveFieldRef();
            forAll(ow, facei)
            {
                const scalar q = mSf[facei]*dc[facei]
                   *sqr(a[ne[facei]] - a[ow[facei]]);
                r[ow[facei]] += q;
                r[ne[facei]] += q;
            }
            const volScalarField::Boundary& ab = alpha1.boundaryField();
            forAll(mesh_.boundary(), patchi)
            {
                const fvPatch& pp = mesh_.boundary()[patchi];
                if (!pp.coupled()) continue;
                const scalarField aN(ab[patchi].patchNeighbourField());
                const labelUList& fc = pp.faceCells();
                const scalarField& dcb = pp.deltaCoeffs();
                const scalarField& mSb = pp.magSf();
                forAll(fc, i)
                {
                    r[fc[i]] += mSb[i]*dcb[i]*sqr(aN[i] - a[fc[i]]);
                }
            }
            const scalarField& V = mesh_.V().field();
            forAll(r, celli)
            {
                r[celli] = Foam::sqrt(0.5*r[celli]/V[celli] + eps2);
            }
            rr.correctBoundaryConditions();
            mu = 0;
            forAll(ow, facei)
            {
                const label o = ow[facei], nb = ne[facei];
                const scalar k = mSf[facei]*dc[facei]*(a[nb] - a[o])
                   *(0.5/r[o] + 0.5/r[nb]);
                mu[nb] += k;
                mu[o] -= k;
            }
            forAll(mesh_.boundary(), patchi)
            {
                const fvPatch& pp = mesh_.boundary()[patchi];
                if (!pp.coupled()) continue;
                const scalarField aN(ab[patchi].patchNeighbourField());
                const scalarField rN(rr.boundaryField()[patchi].patchNeighbourField());
                const labelUList& fc = pp.faceCells();
                const scalarField& dcb = pp.deltaCoeffs();
                const scalarField& mSb = pp.magSf();
                forAll(fc, i)
                {
                    const label o = fc[i];
                    mu[o] -= mSb[i]*dcb[i]*(aN[i] - a[o])
                       *(0.5/r[o] + 0.5/rN[i]);
                }
            }
            if (sigC) { mu *= (*sigC)/V; } else { mu *= sigma_/V; }
            known = true;
        }

        if (muForm_ == "variational")
        {
            // Step 3: mu = sigma dA_h/dalpha_i, the exact derivative of the
            // discrete area A_h = sum_c V_c |g_c| with g_c the Gauss-linear
            // gradient of alpha. Its transpose gives
            //   mu_i = sigma sum_f (d alpha_f/d alpha_i) (nHat_P - nHat_N).S_f
            // i.e. the adjoint of the discrete gradient applied to the unit
            // normal. With the face pairing of step 2 the capillary work
            // equals -dE_h/dt term by term, so E_h is a Lyapunov function of
            // the semi-discrete system and parasitic currents must decay.
            const scalar hAvg = Foam::cbrt(gAverage(mesh_.V().field()));
            const scalar eps2 = sqr(1e-6/hAvg);
            const volVectorField g
            (
                fvc::surfaceIntegrate(mesh_.Sf()*linearInterpolate(alpha1))
            );
            vectorField nh(g.primitiveField());
            forAll(nh, celli)
            {
                nh[celli] /= Foam::sqrt(magSqr(nh[celli]) + eps2);
            }
            const labelUList& ow = mesh_.owner();
            const labelUList& ne = mesh_.neighbour();
            const scalarField& wf = mesh_.weights().primitiveField();
            const vectorField& Sfi = mesh_.Sf().primitiveField();
            mu = 0;
            forAll(ow, facei)
            {
                const label o = ow[facei], nb = ne[facei];
                const scalar dn = ((nh[o] - nh[nb]) & Sfi[facei]);
                mu[o] += wf[facei]*dn;
                mu[nb] += (1 - wf[facei])*dn;
            }
            const volVectorField::Boundary& gb = g.boundaryField();
            forAll(mesh_.boundary(), patchi)
            {
                const fvPatch& pp = mesh_.boundary()[patchi];
                const labelUList& fc = pp.faceCells();
                const vectorField& Sb = pp.Sf();
                if (pp.coupled())
                {
                    const vectorField gN(gb[patchi].patchNeighbourField());
                    const scalarField& wb = pp.weights();
                    forAll(fc, i)
                    {
                        const vector nN
                        (
                            gN[i]/Foam::sqrt(magSqr(gN[i]) + eps2)
                        );
                        mu[fc[i]] += wb[i]*((nh[fc[i]] - nN) & Sb[i]);
                    }
                }
                else
                {
                    forAll(fc, i)
                    {
                        mu[fc[i]] += (nh[fc[i]] & Sb[i]);
                    }
                }
            }
            // mu_i = sigma (dA_h/dalpha_i) / V_i: per unit volume of alpha
            if (sigC)
            {
                mu *= (*sigC)/mesh_.V().field();
            }
            else
            {
                mu *= sigma_/mesh_.V().field();
            }
            // Sign: K = -div(nHat) for nHat towards the liquid; the adjoint
            // sum above is +sum (nP - nN).S = -div_h^T nHat
            known = true;
        }

        // Extend mu off the interface: each layer takes the mean of its
        // known point neighbours (constant along interface normals to first
        // order). Beyond the band alpha_f is 0 or 1, where the force is zero
        // or a pure gradient.
        // Same weighting as a point-neighbour loop (a neighbour counts once
        // per shared point), with the point sums synchronised over
        // processor and cyclic points
        const labelListList& cellPoints = mesh_.cellPoints();
        const labelListList& pointCells = mesh_.pointCells();
        for (label layer = 0; layer < nMuLayers_; ++layer)
        {
            scalarField pS(mesh_.nPoints(), Zero), pN(mesh_.nPoints(), Zero);
            forAll(pointCells, pi)
            {
                for (const label cj : pointCells[pi])
                {
                    if (known[cj])
                    {
                        pS[pi] += mu[cj];
                        pN[pi] += 1;
                    }
                }
            }
            syncTools::syncPointList(mesh_, pS, plusEqOp<scalar>(), scalar(0));
            syncTools::syncPointList(mesh_, pN, plusEqOp<scalar>(), scalar(0));
            boolList newKnown(known);
            scalarField newMu(mu);
            forAll(mu, celli)
            {
                if (known[celli]) continue;
                scalar s = 0, n = 0;
                for (const label pi : cellPoints[celli])
                {
                    s += pS[pi];
                    n += pN[pi];
                }
                if (n > 0.5)
                {
                    newMu[celli] = s/n;
                    newKnown[celli] = true;
                }
            }
            mu = newMu;
            known = newKnown;
        }
        muCap_.correctBoundaryConditions();

        tmp<surfaceScalarField> tAf(fvc::interpolate(alpha1));
        scalarField& af = tAf.ref().primitiveFieldRef();
        const scalarField& magSf = mesh_.magSf().primitiveField();
        if (faceFraction_ == "advective" && alphaPhiPtr_ && phiPtr_)
        {
            // alphaPhi/phi of the advection step (ill-conditioned as phi -> 0)
            const scalarField& ap = alphaPhiPtr_->primitiveField();
            const scalarField& ph = phiPtr_->primitiveField();
            forAll(af, facei)
            {
                if (mag(ph[facei]) > 1e-9*magSf[facei])
                {
                    af[facei] = min(max(ap[facei]/ph[facei], 0.0), 1.0);
                }
            }
            // Coupled faces (the flux values agree on both sides)
            forAll(mesh_.boundary(), patchi)
            {
                const fvPatch& pp = mesh_.boundary()[patchi];
                if (!pp.coupled()) continue;
                const scalarField& apb = alphaPhiPtr_->boundaryField()[patchi];
                const scalarField& phb = phiPtr_->boundaryField()[patchi];
                scalarField& afb = tAf.ref().boundaryFieldRef()[patchi];
                forAll(afb, i)
                {
                    if (mag(phb[i]) > 1e-9*pp.magSf()[i])
                    {
                        afb[i] = min(max(apb[i]/phb[i], 0.0), 1.0);
                    }
                }
            }
        }
        if (faceFraction_ == "geometric" || faceFraction_ == "hybrid")
        {
            // Wetted fraction of the face cut by the PLIC planes of the
            // adjacent interface cells: the instantaneous rate at which
            // isoAdvector moves liquid through the face (its dt -> 0 limit),
            // so the energy pairing holds without dividing by small fluxes
            const reconstructionSchemes& surf =
                mesh_.lookupObject<reconstructionSchemes>
                (
                    "reconstructionScheme"
                );
            const boolList& isI = surf.interfaceCell();
            const volVectorField& fn = surf.normal();
            const volVectorField& fc = surf.centre();
            cutFacePLIC cutFace(mesh_);
            const vectorField* Uc =
                mesh_.foundObject<volVectorField>("U")
              ? &mesh_.lookupObject<volVectorField>("U").primitiveField()
              : nullptr;
            const labelUList& own = mesh_.owner();
            const labelUList& nei = mesh_.neighbour();
            forAll(af, facei)
            {
                scalar s = 0;
                label n = 0;
                for (const label ci : {own[facei], nei[facei]})
                {
                    if (isI[ci] && mag(fn[ci]) > VSMALL)
                    {
                        // Optional: plane at mid-step position (isoAdvector
                        // integrates the face flux over the step while the
                        // plane moves with the local velocity)
                        point pc(fc[ci]);
                        if (shiftFaceFraction_ && Uc)
                        {
                            pc += 0.5*mesh_.time().deltaTValue()*(*Uc)[ci];
                        }
                        cutFace.calcSubFace(facei, fn[ci]/mag(fn[ci]), pc);
                        s += mag(cutFace.subFaceArea())/magSf[facei];
                        ++n;
                    }
                }
                if (n)
                {
                    af[facei] = min(max(s/n, 0.0), 1.0);
                }
            }

            // Coupled faces: the neighbour plane comes through
            // patchNeighbourField (transformed), placed relative to the
            // neighbour cell centre C_P + delta
            // Local copies with coupled boundary values exchanged
            // (processor patchNeighbourField returns the stored values)
            volVectorField relC("relC", fc - mesh_.C());
            relC.correctBoundaryConditions();
            volVectorField fnC("fnC", fn);
            fnC.correctBoundaryConditions();
            const volScalarField isIf
            (
                IOobject("isIf", mesh_.time().timeName(), mesh_),
                mesh_,
                dimensionedScalar(dimless, Zero),
                fvPatchFieldBase::calculatedType()
            );
            {
                volScalarField& isIfRef = const_cast<volScalarField&>(isIf);
                forAll(isI, ci) isIfRef[ci] = isI[ci] ? 1 : 0;
                isIfRef.correctBoundaryConditions();
            }
            surfaceScalarField::Boundary& afb = tAf.ref().boundaryFieldRef();
            forAll(mesh_.boundary(), patchi)
            {
                const fvPatch& pp = mesh_.boundary()[patchi];
                if (!pp.coupled()) continue;
                const vectorField nN(fnC.boundaryField()[patchi].patchNeighbourField());
                const vectorField rN(relC.boundaryField()[patchi].patchNeighbourField());
                const scalarField iN(isIf.boundaryField()[patchi].patchNeighbourField());
                const vectorField dlt(pp.delta());
                const labelUList& fcl = pp.faceCells();
                const scalarField& mSb = pp.magSf();
                forAll(fcl, i)
                {
                    const label facei = pp.start() + i;
                    const label ci = fcl[i];
                    scalar s = 0;
                    label n = 0;
                    if (isI[ci] && mag(fn[ci]) > VSMALL)
                    {
                        point pc(fc[ci]);
                        if (shiftFaceFraction_ && Uc)
                        {
                            pc += 0.5*mesh_.time().deltaTValue()*(*Uc)[ci];
                        }
                        cutFace.calcSubFace(facei, fn[ci]/mag(fn[ci]), pc);
                        s += mag(cutFace.subFaceArea())/mSb[i];
                        ++n;
                    }
                    if (iN[i] > 0.5 && mag(nN[i]) > VSMALL)
                    {
                        const point pc(mesh_.C()[ci] + dlt[i] + rN[i]);
                        cutFace.calcSubFace(facei, nN[i]/mag(nN[i]), pc);
                        s += mag(cutFace.subFaceArea())/mSb[i];
                        ++n;
                    }
                    if (n)
                    {
                        afb[patchi][i] = min(max(s/n, 0.0), 1.0);
                    }
                }
            }
        }
        if (faceFraction_ == "hybrid" && alphaPhiPtr_ && phiPtr_)
        {
            // Blend towards the exact advective fraction where the flux is
            // well-conditioned: w = phi^2/(phi^2 + phiRef^2),
            // phiRef = uRef |Sf| (uRef: hybridVelocity, default 1e-3 m/s)
            const scalarField& ap = alphaPhiPtr_->primitiveField();
            const scalarField& ph = phiPtr_->primitiveField();
            auto blend = [&]
            (
                const scalar a, const scalar p, const scalar mS, scalar& f
            )
            {
                const scalar pr = hybridU_*mS;
                const scalar w = sqr(p)/(sqr(p) + sqr(pr));
                if (w > 1e-6)
                {
                    f = w*min(max(a/p, 0.0), 1.0) + (1 - w)*f;
                }
            };
            forAll(af, facei)
            {
                blend(ap[facei], ph[facei], magSf[facei], af[facei]);
            }
            forAll(mesh_.boundary(), patchi)
            {
                const fvPatch& pp = mesh_.boundary()[patchi];
                if (!pp.coupled()) continue;
                const scalarField& apb = alphaPhiPtr_->boundaryField()[patchi];
                const scalarField& phb = phiPtr_->boundaryField()[patchi];
                scalarField& afb = tAf.ref().boundaryFieldRef()[patchi];
                forAll(afb, i)
                {
                    blend(apb[i], phb[i], pp.magSf()[i], afb[i]);
                }
            }
        }
        tF = -tAf()*fvc::snGrad(muCap_);
    }
    else if (curvatureModel_ == "paraboloid")
    {
        paraboloidCurvature(alpha1);
        if (varSigma)
        {
            tF = fvc::interpolate(stModel_->sigmaField())
               *KfPtr_()*fvc::snGrad(alpha1);
        }
        else
        {
            tF = dimensionedScalar("sigma", dimMass/sqr(dimTime), sigma_)
               *KfPtr_()*fvc::snGrad(alpha1);
        }
    }
    else
    {
        const surfaceScalarField nHatf(nHatfv & Sf);
        const volScalarField K(-fvc::div(nHatf));
        if (varSigma)
        {
            tF = fvc::interpolate(stModel_->sigmaField()*K)
               *fvc::snGrad(alpha1);
        }
        else
        {
            tF = dimensionedScalar("sigma", dimMass/sqr(dimTime), sigma_)
               *fvc::interpolate(K)*fvc::snGrad(alpha1);
        }
    }

    // Removes the net force of a face force field (as the momentum
    // equation sees it) with a uniform force along the interface band
    auto removeNet = [&](surfaceScalarField& Fin) -> vector
    {
        vector removed(Zero);
        // Net force of a face force field as the momentum equation sees it
        const scalarField& Vc = mesh_.V().field();
        auto netForce = [&](const surfaceScalarField& f) -> vector
        {
            return gSum
            (
                fvc::reconstruct(f*mesh_.magSf())().primitiveField()*Vc
            );
        };
        // Correction basis: G_k = (e_k . n_f) w_f, w_f = h|snGrad(alpha)|
        // (one across the interface, zero elsewhere)
        const surfaceScalarField wf
        (
            mag(fvc::snGrad(alpha1))/mesh_.deltaCoeffs()
        );
        const surfaceVectorField nf(mesh_.Sf()/mesh_.magSf());
        // Constrained directions: normals of symmetry/wedge patches, and
        // the empty direction(s)
        boolList freeDir(3, true);
        const Vector<label>& solD = mesh_.solutionD();
        for (direction k = 0; k < 3; ++k)
        {
            if (solD[k] < 0) freeDir[k] = false;
        }
        forAll(mesh_.boundaryMesh(), patchi)
        {
            const polyPatch& pp = mesh_.boundaryMesh()[patchi];
            const bool sym =
                isA<symmetryPlanePolyPatch>(pp) || isA<symmetryPolyPatch>(pp)
             || pp.type() == "wedge";
            if (!sym) continue;
            vector nSum(Zero);
            if (pp.size())
            {
                nSum = cmptMag(sum(pp.faceNormals())/pp.size());
            }
            // patches can be empty on this processor
            reduce(nSum, maxOp<vector>());
            for (direction k = 0; k < 3; ++k)
            {
                if (nSum[k] > 0.5) freeDir[k] = false;
            }
        }
        const vector Fnet(netForce(Fin));
        // M_jk = net_j(G_k): solve M c = Fnet over the free directions
        List<label> dirs;
        for (direction k = 0; k < 3; ++k)
        {
            if (freeDir[k]) dirs.append(k);
        }
        const label nd = dirs.size();
        if (nd)
        {
            PtrList<surfaceScalarField> G(nd);
            SquareMatrix<scalar> M(nd, Zero);
            scalarField rhs(nd);
            forAll(dirs, a)
            {
                vector e(Zero);
                e[dirs[a]] = 1;
                G.set(a, new surfaceScalarField("Gk", (nf & e)*wf));
                G[a].oriented() = Fin.oriented();
                const vector Na(netForce(G[a]));
                forAll(dirs, b)
                {
                    M(b, a) = Na[dirs[b]];
                }
                rhs[a] = Fnet[dirs[a]];
            }
            // Small dense solve (Gauss elimination with partial pivoting)
            scalarField cf(rhs);
            SquareMatrix<scalar> A(M);
            for (label i = 0; i < nd; ++i)
            {
                label p = i;
                for (label r = i + 1; r < nd; ++r)
                {
                    if (mag(A(r, i)) > mag(A(p, i))) p = r;
                }
                if (mag(A(p, i)) < VSMALL) { cf = 0; break; }
                if (p != i)
                {
                    for (label cI = 0; cI < nd; ++cI) Swap(A(i, cI), A(p, cI));
                    Swap(cf[i], cf[p]);
                }
                for (label r = i + 1; r < nd; ++r)
                {
                    const scalar fct = A(r, i)/A(i, i);
                    for (label cI = i; cI < nd; ++cI) A(r, cI) -= fct*A(i, cI);
                    cf[r] -= fct*cf[i];
                }
            }
            for (label i = nd - 1; i >= 0; --i)
            {
                for (label cI = i + 1; cI < nd; ++cI) cf[i] -= A(i, cI)*cf[cI];
                cf[i] = mag(A(i, i)) > VSMALL ? cf[i]/A(i, i) : 0;
            }
            surfaceScalarField& F = Fin;
            forAll(dirs, a)
            {
                F -= dimensionedScalar(F.dimensions(), cf[a])*G[a];
            }
            removed = Fnet;
        }
        return removed;
    };

    // Marangoni (tangential) stress grad_s(sigma) |grad(alpha)|
    if (stModel_ && stModel_->marangoni())
    {
        surfaceScalarField FM
        (
            stModel_->marangoniForce(alpha1, nHatfv, gradAlphaf)
        );
        if (stModel_->removeNetForce())
        {
            // Net Marangoni force taken out (F-scaled drops: the stress is
            // scaled to keep the surface flow, but the migration force
            // would then be ~F times too large relative to drag)
            const vector Fm(removeNet(FM));
            Info<< "Marangoni net force removed: " << Fm << " N" << endl;
        }
        tF.ref() += FM;
    }

    alphaPtr_ = &alpha1;

    if (zeroNetForce_)
    {
        netForceRemoved_ = removeNet(tF.ref());
    }

    if (contactLine_ || zeroCSFInSolid_)
    {
        // No surface tension on the fictitious fluid inside the particles:
        // the capillary force is applied through the contact line instead
        const surfaceScalarField lamf(fvc::interpolate(lambda_));
        if (forceForm_ == "potential")
        {
            // Potential form: -alpha grad(mu) = mu grad(alpha) - grad(alpha mu).
            // Inside the particle drop only mu grad(alpha), keeping the
            // gradient part so that p_rgh + alpha mu stays the physical
            // pressure there (the immersed-boundary force integrates it)
            const surfaceScalarField inFluid(pos(0.5 - lamf));
            const volScalarField amu(alpha1*muCap_);
            tF = inFluid*tF() - (1 - inFluid)*fvc::snGrad(amu);
        }
        else
        {
            tF.ref() *= pos(0.5 - lamf);
        }
    }

    // Kept for the unresolved particles' physical pressure gradient
    lastSTF_.reset(new surfaceScalarField("lastSTF", tF()));

    return tF;
}


void Foam::resolvedCoupling::contactLineForce
(
    const volScalarField& alpha1,
    List<vector>& F,
    List<vector>& T
) const
{
    const label np = particles_.size();
    F.setSize(np, Zero);
    T.setSize(np, Zero);
    F = Zero;
    T = Zero;

    if (!np)
    {
        return;
    }

    const volVectorField gradAlpha(fvc::grad(alpha1));
    interpolationCellPoint<scalar> aI(alpha1);
    interpolationCellPoint<vector> gI(gradAlpha);

    const scalar pi = constant::mathematical::pi;
    const scalar dPhi = 2*pi/nPhi_;
    const scalar dTh = pi/nTheta_;

    forAll(particles_, k)
    {
        if (k < wResolved_.size() && wResolved_[k] <= 0)
        {
            continue;
        }
        const particleInfo& pk = particles_[k];
        const scalar R = 0.5*pk.d;

        // Surface normals at the sample points (polar axis = z)
        auto normal = [](scalar th, scalar ph)
        {
            return vector
            (
                Foam::sin(th)*Foam::cos(ph),
                Foam::sin(th)*Foam::sin(ph),
                Foam::cos(th)
            );
        };

        // Sample alpha just outside the surface (half a cell)
        const label cNear = mesh_.findCell(pk.x);
        scalar h = hMin_;
        if (cNear >= 0)
        {
            h = 2*cellRadius_[cNear]/Foam::sqrt(3.0);
        }
        reduce(h, minOp<scalar>());
        const scalar rS = R + clSampleOffset_*h;

        const label nS = nPhi_*(nTheta_ + 1);
        scalarField aS(nS, -GREAT);
        List<vector> gS(nS, vector(-GREAT, -GREAT, -GREAT));

        for (label i = 0; i < nPhi_; ++i)
        {
            const scalar ph = (i + 0.5)*dPhi;
            for (label j = 0; j <= nTheta_; ++j)
            {
                const scalar th = j*dTh;
                const point s(periodic_.wrap(pk.x + rS*normal(th, ph)));
                const label celli = mesh_.findCell(s);
                if (celli >= 0)
                {
                    const label idx = i*(nTheta_ + 1) + j;
                    aS[idx] = aI.interpolate(s, celli);
                    gS[idx] = gI.interpolate(s, celli);
                }
            }
        }

        Pstream::listReduce(aS, maxOp<scalar>());
        Pstream::listReduce(gS, maxOp<vector>());

        vector Fk(Zero), Tk(Zero);

        for (label i = 0; i < nPhi_; ++i)
        {
            const scalar ph = (i + 0.5)*dPhi;
            for (label j = 0; j < nTheta_; ++j)
            {
                const label i0 = i*(nTheta_ + 1) + j;
                const label i1 = i0 + 1;
                const scalar a0 = aS[i0], a1 = aS[i1];
                if (a0 < -1 || a1 < -1)
                {
                    continue;   // outside the domain
                }
                if ((a0 - 0.5)*(a1 - 0.5) >= 0)
                {
                    continue;
                }

                const scalar f = (0.5 - a0)/(a1 - a0);
                const scalar thS = (j + f)*dTh;

                // The crossing is found on the sampling sphere rS = R + off*h.
                // Walk back along the wetting interface to the surface:
                // s = c + L nu, L = (rS - R)/sin(theta), which shifts the polar
                // angle by L cos(theta)/Rm towards the liquid side.
                const scalar sgn = (a1 > a0 ? 1.0 : -1.0);
                const scalar L =
                    (rS - R)/max(Foam::sin(thetaP(k)), scalar(0.2));
                const scalar th = min
                (
                    max
                    (
                        thS - sgn*L*Foam::cos(thetaP(k))/(0.5*(R + rS)),
                        scalar(0)
                    ),
                    pi
                );
                const vector n(normal(th, ph));

                // nu: in the liquid-gas interface, normal to the contact line,
                // pointing away from the particle. The wetting condition is
                // imposed on the fluid interface (ghost points), so nu is
                // taken at the prescribed angle: nu = sin(theta) n + cos(theta) t,
                // t the surface tangent normal to the contact line, pointing
                // towards the liquid. (The alpha gradient sampled near the
                // surface mixes in the virtual interface inside the solid.)
                const vector eTh
                (
                    Foam::cos(th)*Foam::cos(ph),
                    Foam::cos(th)*Foam::sin(ph),
                    -Foam::sin(th)
                );
                const vector t(sgn*eTh);
                const vector nu
                (
                    Foam::sin(thetaP(k))*n + Foam::cos(thetaP(k))*t
                );

                const scalar dl = R*Foam::sin(th)*dPhi;
                const vector dF(sigma_*nu*dl);
                Fk += dF;
                Tk += ((R*n) ^ dF);
            }
        }

        F[k] = Fk;
        T[k] = Tk;
    }
}


void Foam::resolvedCoupling::energyCapillaryForce
(
    const volScalarField& alpha1,
    List<vector>& F,
    List<vector>& T
) const
{
    // Discrete capillary energy formulation, step 5: the capillary force on
    // a particle is minus the derivative of
    //   E_h = sigma (A_lg - cos(theta) A_sl)
    // with respect to its position, at frozen volume fractions.
    //  - A_lg: PLIC facet areas weighted by 1 - S((R - r)/h), S a smooth
    //    step over one cell, so the part of the interface swallowed by the
    //    particle is removed smoothly;
    //  - A_sl: wetted area, sum of dA alpha on a shell at R + 0.5 h.
    // For a flat interface at height d above the centre this gives
    //   F_z = 2 pi sigma (d - R cos(theta)),
    // zero at the Young equilibrium d = R cos(theta).
    const label np = particles_.size();
    F.setSize(np);
    T.setSize(np);
    F = Zero;
    T = Zero;
    if (!np) return;

    const reconstructionSchemes& surf =
        mesh_.lookupObject<reconstructionSchemes>("reconstructionScheme");
    const boolList& isI = surf.interfaceCell();
    const volVectorField& fn = surf.normal();
    const volVectorField& fc = surf.centre();

    const volVectorField gradAlpha(fvc::grad(alpha1));
    interpolationCellPoint<vector> gI(gradAlpha);

    const scalar pi = constant::mathematical::pi;

    forAll(particles_, k)
    {
        const particleInfo& pk = particles_[k];
        const scalar R = 0.5*pk.d;
        const label c0 = mesh_.findCell(pk.x);
        scalar h = hMin_;
        if (c0 >= 0) h = 2*cellRadius_[c0]/Foam::sqrt(3.0);
        reduce(h, minOp<scalar>());

        // dA_lg/dX = -sum A_i S'(x)/h rhat_i, x = (R - r_i)/h,
        // S' = 0.5 (1 + cos(pi x)) on |x| < 1 (unit integral)
        vector dAlg(Zero);
        forAll(isI, celli)
        {
            if (!isI[celli]) continue;
            const scalar Ai = mag(fn[celli]);
            if (Ai < VSMALL) continue;
            const vector dr(periodic_.minImage(fc[celli] - pk.x));
            const scalar r = mag(dr);
            // Only the real interface outside the particle: kernel on
            // -1 < x <= 0 (unit integral), so virtual facets inside the
            // particle (the contact-angle extrapolation) are not counted
            const scalar x = (R - r)/h;
            const scalar wK = capKernelWidth_;
            if (x <= -wK || x > 0 || r < VSMALL) continue;
            const scalar Sp = (1 + Foam::cos(pi*x/wK))/wK;
            dAlg -= Ai*Sp/h*(dr/r);
        }
        reduce(dAlg, sumOp<vector>());

        // dA_sl/dX = sum dA grad(alpha) on the shell
        const scalar rS = R + 0.5*h;
        const scalar dPh = 2*pi/nPhi_;
        const scalar dTh = pi/nTheta_;
        vector dAsl(Zero);
        for (label i = 0; i < nPhi_; ++i)
        {
            const scalar ph = (i + 0.5)*dPh;
            for (label j = 0; j < nTheta_; ++j)
            {
                const scalar th = (j + 0.5)*dTh;
                const vector n
                (
                    Foam::sin(th)*Foam::cos(ph),
                    Foam::sin(th)*Foam::sin(ph),
                    Foam::cos(th)
                );
                const point s(periodic_.wrap(pk.x + rS*n));
                const label ci = mesh_.findCell(s);
                if (ci >= 0)
                {
                    // R rS weighting: the shell band of height dz carries
                    // the wetted area 2 pi R dz of the true surface
                    const scalar dA = R*rS*Foam::sin(th)*dTh*dPh;
                    dAsl += dA*gI.interpolate(s, ci);
                }
            }
        }
        reduce(dAsl, sumOp<vector>());

        F[k] = -sigma_*(dAlg - Foam::cos(thetaP(k))*dAsl);
        Info<< "energyCapillaryForce: particle " << k
            << " dAlg = " << dAlg << " dAsl = " << dAsl
            << " F = " << F[k] << endl;
    }
}



Foam::scalar Foam::resolvedCoupling::maxDeltaT() const
{
    scalar Umax = SMALL;
    for (const auto& p : cloud_)
    {
        Umax = max(Umax, mag(p.U()));
    }
    reduce(Umax, maxOp<scalar>());
    return maxParticleCo_*hMin_/Umax;
}


void Foam::resolvedCoupling::logEnergy(const volVectorField& U) const
{
    const scalarField& rho = rho_.primitiveField();
    const scalarField& V = mesh_.V();
    const vectorField& Uc = U.primitiveField();
    const scalarField& lam = lambda_.primitiveField();
    scalar EK = 0, Umax = 0, UmaxFluid = 0;
    forAll(Uc, celli)
    {
        EK += 0.5*rho[celli]*magSqr(Uc[celli])*V[celli];
        Umax = max(Umax, mag(Uc[celli]));
        if (lam[celli] <= 0) UmaxFluid = max(UmaxFluid, mag(Uc[celli]));
    }
    scalar A = 0;
    if (mesh_.foundObject<reconstructionSchemes>("reconstructionScheme"))
    {
        const volVectorField& fn =
            mesh_.lookupObject<reconstructionSchemes>("reconstructionScheme")
           .normal();
        forAll(fn, celli)
        {
            if (lam[celli] < 0.5) A += mag(fn[celli]);
        }
    }
    scalar Vliq = 0;
    if (mesh_.foundObject<volScalarField>("alpha.water"))
    {
        const scalarField& al =
            mesh_.lookupObject<volScalarField>("alpha.water").primitiveField();
        Vliq = sum(al*(1 - lam)*V);
    }
    reduce(Vliq, sumOp<scalar>());
    reduce(EK, sumOp<scalar>());
    reduce(A, sumOp<scalar>());
    reduce(Umax, maxOp<scalar>());
    reduce(UmaxFluid, maxOp<scalar>());

    static autoPtr<OFstream> osPtr;
    if (Pstream::master())
    {
        if (!osPtr)
        {
            mkDir(mesh_.time().globalPath()/"postProcessing"/"resolvedCoupling");
            osPtr.reset
            (
                new OFstream
                (
                    mesh_.time().globalPath()/"postProcessing"
                   /"resolvedCoupling"/word
                (
                    mesh_.time().startTime().value() > 0
                  ? "energy_" + Time::timeName(mesh_.time().startTime().value()) + ".dat"
                  : "energy.dat"
                )
                )
            );
            osPtr() << "# t EK Esurf(sigma*A) Etot maxU maxUfluid VliqFluid" << nl;
        }
        osPtr() << mesh_.time().value() << ' ' << EK << ' ' << sigma_*A
            << ' ' << EK + sigma_*A << ' ' << Umax << ' ' << UmaxFluid << ' ' << Vliq << nl;
        osPtr().flush();
    }
}


void Foam::resolvedCoupling::info() const
{
    // infoParticles: how many particles to list each step (-1 = all)
    const label nInfo = dict_.getOrDefault<label>("infoParticles", -1);
    forAll(particles_, k)
    {
        if (nInfo >= 0 && k >= nInfo) break;
        Info<< "resolvedCoupling: particle " << k
            << " x = " << particles_[k].x
            << " U = " << particles_[k].U
            << " F = " << (k < force_.size() ? force_[k] : vector::zero)
            << nl;
    }
}


// ************************************************************************* //


void Foam::resolvedCoupling::surfaceIntegralForce
(
    const volVectorField& U,
    List<vector>& F,
    List<vector>& T,
    List<vector>& Mshell,
    List<vector>& Lshell
)
{
    const label np = particles_.size();
    const vector g(g_.value());
    const volScalarField& p = mesh_.lookupObject<volScalarField>("p");
    const volScalarField& mu = muIB_();
    const scalarField& lam = lambda_.primitiveField();
    const scalarField& rho = rho_.primitiveField();
    const scalarField& V = mesh_.V();
    const vectorField& C = mesh_.C();
    const scalar pi = constant::mathematical::pi;

    const volTensorField gradU(fvc::grad(U));
    interpolationCellPoint<scalar> pI(p);
    interpolationCellPoint<vector> UI(U);
    interpolationCellPoint<tensor> gUI(gradU);
    interpolationCellPoint<scalar> rhoI(rho_);
    interpolationCellPoint<scalar> muI(mu);

    // Surface-tension force density in the cells (same face force the
    // momentum equation uses)
    volVectorField fST
    (
        IOobject("fSTib", mesh_.time().timeName(), mesh_),
        mesh_,
        dimensionedVector(dimForce/dimVolume, Zero)
    );
    if (alphaPtr_)
    {
        fST = fvc::reconstruct(surfaceTensionForce(*alphaPtr_)*mesh_.magSf());
    }

    List<scalar> rS(np, Zero);
    forAll(particles_, k)
    {
        const particleInfo& pk = particles_[k];
        const label c0 = mesh_.findCell(pk.x);
        scalar h = GREAT;
        if (c0 >= 0) h = Foam::cbrt(V[c0]);
        reduce(h, minOp<scalar>());
        if (h > 0.5*GREAT) h = hMin_;
        rS[k] = 0.5*pk.d + surfaceOffset_*h;
    }

    vector dW(Zero), dST(Zero), dTr(Zero);
    const scalar dtS = mesh_.time().deltaTValue();
    const scalarField& rho0 = rho_.oldTime().primitiveField();
    const vectorField& U0 = U.oldTime().primitiveField();
    // Fluid shell between the particle and the integration sphere: weight,
    // surface tension and momentum
    forAll(C, celli)
    {
        forAll(particles_, k)
        {
            const particleInfo& pk = particles_[k];
            const vector r(periodic_.minImage(C[celli] - pk.x));
            if (magSqr(r) >= sqr(rS[k]))
            {
                continue;
            }
            const scalar mf = (1 - lam[celli])*V[celli];
            if (mf <= 0)
            {
                continue;
            }
            const vector fk(mf*(rho[celli]*g + (shellST_ ? fST[celli] : vector::zero)));
            F[k] += fk;
            if (k == 0) { dW += mf*rho[celli]*g; dST += mf*fST[celli]; }
            T[k] += (r ^ fk);
            // Local rate of change of the shell momentum (Reynolds
            // transport: the moving boundary is handled by the flux term
            // below, so cells entering or leaving the sphere do not count)
            const vector dmom
            (
                mf*(rho[celli]*U[celli] - rho0[celli]*U0[celli])/dtS
            );
            F[k] -= dmom;
            T[k] -= (r ^ dmom);
        }
    }

    // Traction and momentum flux through the integration sphere
    forAll(particles_, k)
    {
        const particleInfo& pk = particles_[k];
        const scalar R = rS[k];
        vector Fk(Zero), Tk(Zero);
        for (label i = 0; i < nPhi_; ++i)
        {
            const scalar ph = (i + 0.5)*2*pi/nPhi_;
            for (label j = 0; j < nTheta_; ++j)
            {
                const scalar th = (j + 0.5)*pi/nTheta_;
                const vector n
                (
                    Foam::sin(th)*Foam::cos(ph),
                    Foam::sin(th)*Foam::sin(ph),
                    Foam::cos(th)
                );
                const point s(periodic_.wrap(pk.x + R*n));
                const label ci = mesh_.findCell(s);
                if (ci < 0)
                {
                    continue;
                }
                const scalar dA = sqr(R)*Foam::sin(th)*(pi/nTheta_)*(2*pi/nPhi_);
                const scalar ps = pI.interpolate(s, ci);
                const vector us = UI.interpolate(s, ci);
                const tensor gu = gUI.interpolate(s, ci);
                const scalar rs = rhoI.interpolate(s, ci);
                const scalar ms = muI.interpolate(s, ci);
                const vector uSurf(pk.U + (pk.omega ^ (R*n)));
                const vector tr
                (
                    -ps*n + ms*((gu + gu.T()) & n)
                  - rs*us*(us & n)
                );
                Fk += tr*dA;
                Tk += ((R*n) ^ tr)*dA;
            }
        }
        F[k] += Fk;
        T[k] += Tk;
        if (k == 0) dTr = Fk;
    }

    if (debugIB_)
    {
        reduce(dW, sumOp<vector>()); reduce(dST, sumOp<vector>()); reduce(dTr, sumOp<vector>());
        Info<< "IBsurface: traction+flux " << dTr.z() << " shellWeight " << dW.z()
            << " shellST " << dST.z() << endl;
    }

    Pstream::listReduce(F, sumOp<vector>());
    Pstream::listReduce(T, sumOp<vector>());
    Pstream::listReduce(Mshell, sumOp<vector>());
    Pstream::listReduce(Lshell, sumOp<vector>());
}


void Foam::resolvedCoupling::correctSolidFaceTransport(volScalarField& alpha1)
{
    if (!solidFaceTransport_ || particles_.empty() || !phiPtr_ || !alphaPhiPtr_)
    {
        return;
    }
    const scalarField& lam = lambda_.primitiveField();
    const surfaceScalarField& phi = *phiPtr_;
    surfaceScalarField& alphaPhi = const_cast<surfaceScalarField&>(*alphaPhiPtr_);
    const scalarField& a0 = alpha1.oldTime().primitiveField();
    scalarField& a = alpha1.primitiveFieldRef();
    const labelUList& own = mesh_.owner();
    const labelUList& nei = mesh_.neighbour();
    const scalarField& V = mesh_.V();
    const scalar dt = mesh_.time().deltaTValue();

    auto solid = [&](const label c)
    {
        return lam[c] >= 0.5 && owner_[c] >= 0;
    };

    scalar dLiq = 0;
    forAll(nei, facei)
    {
        const label o = own[facei], n = nei[facei];
        const bool so = solid(o), sn = solid(n);
        if (so == sn) continue;
        const scalar F = phi[facei];
        // Flux leaving the solid cell into the fluid cell
        label fc = -1;
        if (so && F > 0) fc = n;
        else if (sn && F < 0) fc = o;
        if (fc < 0) continue;
        const scalar newAP = F*a0[fc];
        const scalar dAP = newAP - alphaPhi[facei];
        // Inflow to the fluid cell: +|F| for owner->neighbour when fc = n
        const scalar sgn = (fc == n) ? 1.0 : -1.0;
        a[fc] += sgn*dAP*dt/V[fc];
        dLiq += sgn*dAP*dt;
        alphaPhi[facei] = newAP;
    }
    // Coupled (processor, cyclic) faces: each side updates its own cell and
    // its own copy of the face flux, with the neighbour's solid flag and
    // old alpha
    {
        volScalarField solidF
        (
            IOobject("solidF", mesh_.time().timeName(), mesh_),
            mesh_,
            dimensionedScalar(dimless, Zero),
            fvPatchFieldBase::zeroGradientType()
        );
        forAll(lam, c) solidF[c] = solid(c) ? 1 : 0;
        solidF.correctBoundaryConditions();
        surfaceScalarField::Boundary& apB = alphaPhi.boundaryFieldRef();
        forAll(mesh_.boundary(), patchi)
        {
            const fvPatch& pp = mesh_.boundary()[patchi];
            if (!pp.coupled()) continue;
            const scalarField sN
            (
                solidF.boundaryField()[patchi].patchNeighbourField()
            );
            const scalarField a0N
            (
                alpha1.oldTime().boundaryField()[patchi].patchNeighbourField()
            );
            const scalarField& phb = phi.boundaryField()[patchi];
            const labelUList& fcl = pp.faceCells();
            forAll(fcl, i)
            {
                const label o = fcl[i];
                const bool so = solid(o), sn = (sN[i] > 0.5);
                if (so == sn) continue;
                const scalar F = phb[i];
                if (so && F > 0)
                {
                    // Into the neighbour (it updates its cell)
                    apB[patchi][i] = F*a0N[i];
                }
                else if (sn && F < 0)
                {
                    const scalar newAP = F*a0[o];
                    const scalar dAP = newAP - apB[patchi][i];
                    a[o] -= dAP*dt/V[o];
                    dLiq -= dAP*dt;
                    apB[patchi][i] = newAP;
                }
            }
        }
    }
    a = min(max(a, scalar(0)), scalar(1));
    alpha1.correctBoundaryConditions();
    reduce(dLiq, sumOp<scalar>());
    if (debugIB_)
    {
        Info<< "solidFaceTransport: liquid volume change " << dLiq << endl;
    }
}
