/*---------------------------------------------------------------------------*\
    demInterFoam - restart state of the particle coupling

    A restart rebuilds the solid fraction, kernels and regime weights from the
    particle positions, but some coupling state is carried from one step to
    the next and is neither a field nor a particle property:

      - the hydrodynamic force and torque of the last step (the first half
        impulse of the next step uses them),
      - the interior (and shell) momentum of each resolved particle (the
        internal-fluid inertia is its change over the step),
      - the reference liquid volume of conserveLiquidVolume,
      - the lagged point-particle terms (previous velocity and fluid density
        for added mass and the entry impulse, the relaxed pressure gradient,
        the non-drag force, the implicit drag and added-mass coefficients),
      - the number of particles of the last fluid-fraction update (the
        alphacTimeScale relaxation restarts when it changes) and the fluid
        fraction itself (read from the written alphac field: it is the old
        time level of d(alphac)/dt in the continuity source),
      - with forcingMemory, the stored IB force density fIB,
      - with virtualMassCoeff, the previous particle velocities.

    Without them a restart changed resolved results slightly (DESIGN.md).
    They are written to <time>/uniform/resolvedCouplingState at every write
    time (per processor in parallel; all lists are global, so every
    processor holds the same copy) and read back by the constructor.
    Per-particle lists are keyed by (origProc, origId) and remapped on the
    first gather after the restart, so a different parcel order is harmless.

    writeRestartState (default true) switches the writing off.
\*---------------------------------------------------------------------------*/

#include "resolvedCoupling.H"
#include "IOdictionary.H"

// * * * * * * * * * * * * * * * Local Functions * * * * * * * * * * * * * //

namespace
{

template<class Type>
void permuteList
(
    Foam::List<Type>& l,
    const Foam::labelList& oldOf,
    const Type& init
)
{
    if (l.size() == 0)
    {
        return;
    }
    Foam::List<Type> nl(oldOf.size(), init);
    forAll(oldOf, k)
    {
        if (oldOf[k] >= 0 && oldOf[k] < l.size())
        {
            nl[k] = l[oldOf[k]];
        }
    }
    l.transfer(nl);
}

} // End anonymous namespace


// * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * * //

void Foam::resolvedCoupling::writeState() const
{
    const Time& runTime = mesh_.time();
    if (!runTime.writeTime())
    {
        return;
    }
    if (!dict_.getOrDefault<bool>("writeRestartState", true))
    {
        return;
    }

    IOdictionary state
    (
        IOobject
        (
            "resolvedCouplingState",
            runTime.timeName(),
            "uniform",
            mesh_,
            IOobject::NO_READ,
            IOobject::NO_WRITE,
            IOobject::NO_REGISTER
        )
    );

    labelList procIds(particles_.size()), ids(particles_.size());
    forAll(particles_, k)
    {
        procIds[k] = particles_[k].procId;
        ids[k] = particles_[k].id;
    }

    // Order of the stored force lists (forceIndex_ -> key)
    labelList fProc(force_.size(), -1), fId(force_.size(), -1);
    forAllConstIters(forceIndex_, iter)
    {
        const label k = iter.val();
        if (k >= 0 && k < fProc.size())
        {
            fProc[k] = iter.key().first();
            fId[k] = iter.key().second();
        }
    }

    state.add("Vliq0", Vliq0_);
    state.add("npPrev", npPrev_);
    state.add("haveMomInt0", haveMomInt0_);
    state.add("haveShell0", haveShell0_);

    // Lists in the order of the stored forces
    state.add("forceProcId", fProc);
    state.add("forceId", fId);
    state.add("force", force_);
    state.add("torque", torque_);
    state.add("addedMass", addedMass_);
    state.add("dragCoeff", dragCoeff_);
    state.add("momInt0", momInt0_);
    state.add("angMomInt0", angMomInt0_);
    state.add("shellMom0", shellMom0_);
    state.add("shellAngMom0", shellAngMom0_);

    // Lists in the order of the current particle list
    state.add("procId", procIds);
    state.add("id", ids);
    state.add("Uprev", Uprev_);
    state.add("rhoPrev", rhoPrev_);
    state.add("gPprev", gPprev_);
    state.add("gPdynPrev", gPdynPrev_);
    state.add("Fother", Fother_);

    // Virtual-mass stabilisation: previous velocities, keyed
    {
        labelList vp(vmU0_.size()), vi(vmU0_.size());
        List<vector> vu(vmU0_.size()), vw(vmU0_.size(), Zero);
        label i = 0;
        forAllConstIters(vmU0_, iter)
        {
            vp[i] = iter.key().first();
            vi[i] = iter.key().second();
            vu[i] = iter.val();
            const auto w = vmW0_.cfind(iter.key());
            if (w.good()) vw[i] = w.val();
            ++i;
        }
        state.add("vmProcId", vp);
        state.add("vmId", vi);
        state.add("vmU0", vu);
        state.add("vmW0", vw);
    }

    state.regIOobject::writeObject
    (
        IOstreamOption(IOstreamOption::ASCII),
        true
    );

    if (forcingMemory_)
    {
        volVectorField fIBw
        (
            IOobject
            (
                "fIB",
                runTime.timeName(),
                mesh_,
                IOobject::NO_READ,
                IOobject::NO_WRITE,
                IOobject::NO_REGISTER
            ),
            fIB_
        );
        fIBw.write();
    }
}


void Foam::resolvedCoupling::readState()
{
    const Time& runTime = mesh_.time();

    IOobject io
    (
        "resolvedCouplingState",
        runTime.timeName(),
        "uniform",
        mesh_,
        IOobject::MUST_READ,
        IOobject::NO_WRITE,
        IOobject::NO_REGISTER
    );

    if (!io.typeHeaderOk<IOdictionary>(true))
    {
        return;
    }

    const IOdictionary state(io);

    Vliq0_ = state.get<scalar>("Vliq0");
    npPrev_ = state.get<label>("npPrev");
    haveMomInt0_ = state.get<bool>("haveMomInt0");
    haveShell0_ = state.get<bool>("haveShell0");

    const labelList fProc(state.get<labelList>("forceProcId"));
    const labelList fId(state.get<labelList>("forceId"));
    force_ = state.get<List<vector>>("force");
    torque_ = state.get<List<vector>>("torque");
    addedMass_ = state.get<scalarList>("addedMass");
    dragCoeff_ = state.get<scalarList>("dragCoeff");
    momInt0_ = state.get<List<vector>>("momInt0");
    angMomInt0_ = state.get<List<vector>>("angMomInt0");
    shellMom0_ = state.get<List<vector>>("shellMom0");
    shellAngMom0_ = state.get<List<vector>>("shellAngMom0");

    forceIndex_.clear();
    forAll(fProc, k)
    {
        if (fProc[k] >= 0)
        {
            forceIndex_.set(key(fProc[k], fId[k]), k);
        }
    }

    const labelList procIds(state.get<labelList>("procId"));
    const labelList ids(state.get<labelList>("id"));
    restartKeys_.setSize(procIds.size());
    forAll(procIds, k)
    {
        restartKeys_[k] = key(procIds[k], ids[k]);
    }
    Uprev_ = state.get<List<vector>>("Uprev");
    rhoPrev_ = state.get<scalarList>("rhoPrev");
    gPprev_ = state.get<List<vector>>("gPprev");
    gPdynPrev_ = state.get<List<vector>>("gPdynPrev");
    Fother_ = state.get<List<vector>>("Fother");

    if (state.found("vmU0"))
    {
        const labelList vp(state.get<labelList>("vmProcId"));
        const labelList vi(state.get<labelList>("vmId"));
        const List<vector> vu(state.get<List<vector>>("vmU0"));
        const List<vector> vw(state.get<List<vector>>("vmW0"));
        forAll(vp, i)
        {
            vmU0_.set(key(vp[i], vi[i]), vu[i]);
            vmW0_.set(key(vp[i], vi[i]), vw[i]);
        }
    }

    // Fluid fraction: continue from the written field. It is the old-time
    // value of the first step after the restart (continuity source
    // d(alphac)/dt and the alphacTimeScale relaxation); without it the
    // first step saw d(alphac)/dt = 0
    {
        IOobject aio
        (
            "alphac",
            runTime.timeName(),
            mesh_,
            IOobject::MUST_READ,
            IOobject::NO_WRITE,
            IOobject::NO_REGISTER
        );
        if (aio.typeHeaderOk<volScalarField>(true))
        {
            const volScalarField a(aio, mesh_);
            alphac_.primitiveFieldRef() = a.primitiveField();
            alphac_.correctBoundaryConditions();
            alphac_.oldTime().primitiveFieldRef() = a.primitiveField();
            alphac_.oldTime().correctBoundaryConditions();
        }
    }

    if (forcingMemory_)
    {
        IOobject fio
        (
            "fIB",
            runTime.timeName(),
            mesh_,
            IOobject::MUST_READ,
            IOobject::NO_WRITE,
            IOobject::NO_REGISTER
        );
        if (fio.typeHeaderOk<volVectorField>(true))
        {
            const volVectorField f(fio, mesh_);
            fIB_.primitiveFieldRef() = f.primitiveField();
            fIB_.correctBoundaryConditions();
        }
    }

    Info<< "resolvedCoupling: restart state read from "
        << runTime.timeName()/"uniform"/"resolvedCouplingState"
        << " (" << force_.size() << " stored forces, Vliq0 " << Vliq0_
        << ")" << endl;
}


void Foam::resolvedCoupling::remapRestartLists()
{
    if (restartKeys_.empty())
    {
        return;
    }

    HashTable<label, labelPair, labelPair::hasher> oldIndex;
    forAll(restartKeys_, k)
    {
        oldIndex.set(restartKeys_[k], k);
    }

    labelList oldOf(particles_.size(), -1);
    bool same = (particles_.size() == restartKeys_.size());
    forAll(particles_, k)
    {
        const auto iter =
            oldIndex.cfind(key(particles_[k].procId, particles_[k].id));
        if (iter.good())
        {
            oldOf[k] = iter.val();
        }
        same = same && (oldOf[k] == k);
    }

    if (!same)
    {
        // New particles get the values the lists start from
        List<vector> Unew(particles_.size());
        forAll(particles_, k)
        {
            Unew[k] = particles_[k].U;
        }
        if (Uprev_.size())
        {
            permuteList(Uprev_, oldOf, vector(Zero));
            forAll(oldOf, k)
            {
                if (oldOf[k] < 0) Uprev_[k] = Unew[k];
            }
        }
        permuteList(rhoPrev_, oldOf, scalar(-1));
        permuteList(gPprev_, oldOf, vector(Zero));
        permuteList(gPdynPrev_, oldOf, vector(Zero));
        permuteList(Fother_, oldOf, vector(Zero));
    }

    restartKeys_.clear();
}


// ************************************************************************* //
