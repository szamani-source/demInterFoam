#include "particleHeat.H"
#include "IFstream.H"

namespace Foam
{
    defineTypeNameAndDebug(particleHeat, 0);
}


Foam::particleHeat::particleHeat(const fvMesh& mesh, const dictionary& dict)
:
    regIOobject
    (
        IOobject
        (
            "particleTemperature",
            mesh.time().timeName(),
            "uniform",
            mesh,
            IOobject::NO_READ,
            IOobject::AUTO_WRITE
        )
    ),
    mesh_(mesh),
    cp_(dict.get<scalar>("cpParticle")),
    k_(dict.get<scalar>("kParticle")),
    T0_(dict.getOrDefault<scalar>("T0", -1)),
    nusselt_(dict.getOrDefault<word>("nusselt", "ranzMarshall")),
    stencil_(dict.getOrDefault<word>("stencil", "auto")),
    resolvedSolid_(dict.getOrDefault<bool>("resolvedSolid", true)),
    history_(dict.getOrDefault<bool>("history", true)),
    historyWindow_(dict.getOrDefault<label>("historyWindow", 1000)),
    timeIndex0_(-1)
{
    if (nusselt_ != "ranzMarshall" && nusselt_ != "conduction")
    {
        FatalIOErrorInFunction(dict)
            << "nusselt " << nusselt_ << ": use ranzMarshall or conduction"
            << exit(FatalIOError);
    }
    if (stencil_ != "auto" && stencil_ != "cell" && stencil_ != "kernel")
    {
        FatalIOErrorInFunction(dict)
            << "stencil " << stencil_ << ": use auto, cell or kernel"
            << exit(FatalIOError);
    }

    // Restart: read the stored temperatures of the start time
    const fileName f(objectPath());
    if (isFile(f))
    {
        IFstream is(f);
        if (is.good())
        {
            readHeader(is);
            readData(is);
            Info<< "particleHeat: read " << Tp_.size()
                << " particle temperatures from " << f << endl;
        }
    }

    Info<< "particleHeat: cp " << cp_ << " k " << k_ << " Nu " << nusselt_
        << " stencil " << stencil_
        << " T0 " << (T0_ < 0 ? word("fluid") : Foam::name(T0_))
        << " resolvedSolid " << resolvedSolid_
        << " history " << history_ << " (window " << historyWindow_ << ")"
        << endl;
}


Foam::autoPtr<Foam::particleHeat> Foam::particleHeat::New(const fvMesh& mesh)
{
    IOdictionary d
    (
        IOobject
        (
            "particleHeatProperties",
            mesh.time().constant(),
            mesh,
            IOobject::READ_IF_PRESENT,
            IOobject::NO_WRITE,
            IOobject::NO_REGISTER
        ),
        dictionary()
    );
    if (!d.headerOk() || !d.getOrDefault<bool>("active", true))
    {
        return nullptr;
    }
    return autoPtr<particleHeat>(new particleHeat(mesh, d));
}


Foam::scalar Foam::particleHeat::Nu(const scalar Re, const scalar Pr) const
{
    if (nusselt_ == "conduction")
    {
        return 2;
    }
    return 2 + 0.6*Foam::sqrt(max(Re, scalar(0)))*Foam::cbrt(max(Pr, scalar(0)));
}


Foam::scalar Foam::particleHeat::historyIntegral
(
    const labelPair& key,
    const scalar tNew,
    const scalar tStart,
    const scalar dTstart,
    scalar& dTn
)
{
    auto it = hist_.find(key);
    if (!it.good())
    {
        history h;
        h.t0 = tStart;
        h.J0 = dTstart;
        h.t.append(tStart);
        h.dT.append(dTstart);
        hist_.set(key, h);
        it = hist_.find(key);
    }
    const history& h = it.val();
    // Points at or after tNew belong to an earlier outer iteration of this
    // step: ignore them
    label n = h.t.size();
    while (n > 1 && h.t[n-1] >= tNew*(1 - 1e-12)) --n;
    dTn = h.dT[n-1];
    scalar I = 0;
    if (tNew > h.t0)
    {
        I += h.J0/Foam::sqrt(tNew - h.t0);
    }
    for (label j = 0; j + 1 < n; ++j)
    {
        const scalar dtj = h.t[j+1] - h.t[j];
        if (dtj <= 0) continue;
        I +=
            (h.dT[j+1] - h.dT[j])/dtj
           *2*(Foam::sqrt(tNew - h.t[j]) - Foam::sqrt(tNew - h.t[j+1]));
    }
    return I;
}


void Foam::particleHeat::recordHistory
(
    const labelPair& key,
    const scalar t,
    const scalar dT
)
{
    auto it = hist_.find(key);
    if (!it.good()) return;
    history& h = it.val();
    while (h.t.size() > 1 && h.t.last() >= t*(1 - 1e-12))
    {
        h.t.remove();
        h.dT.remove();
    }
    h.t.append(t);
    h.dT.append(dT);
    if (h.t.size() > historyWindow_ + 1)
    {
        // Drop the oldest interval (its weight decays as 1/sqrt(age))
        const label nDrop = h.t.size() - historyWindow_ - 1;
        const scalarList tt(SubList<scalar>(h.t, h.t.size() - nDrop, nDrop));
        const scalarList dd(SubList<scalar>(h.dT, h.dT.size() - nDrop, nDrop));
        h.t = tt;
        h.dT = dd;
    }
}


void Foam::particleHeat::beginStep()
{
    const label ti = mesh_.time().timeIndex();
    if (ti != timeIndex0_)
    {
        Tp0_ = Tp_;
        timeIndex0_ = ti;
    }
}


Foam::scalar Foam::particleHeat::Tp0
(
    const labelPair& key,
    const scalar Tfluid
) const
{
    const auto it = Tp0_.cfind(key);
    if (it.good()) return it.val();
    const auto it2 = Tp_.cfind(key);
    if (it2.good()) return it2.val();
    return (T0_ < 0) ? Tfluid : T0_;
}


Foam::scalar Foam::particleHeat::Tp
(
    const labelPair& key,
    const scalar Tfluid
) const
{
    const auto it = Tp_.cfind(key);
    if (it.good()) return it.val();
    return (T0_ < 0) ? Tfluid : T0_;
}


void Foam::particleHeat::retain(const List<labelPair>& keys)
{
    if (Tp_.size() <= keys.size()) return;
    tableType keep(2*keys.size());
    for (const labelPair& k : keys)
    {
        const auto it = Tp_.cfind(k);
        if (it.good()) keep.set(k, it.val());
    }
    Tp_.transfer(keep);
    HashTable<history, labelPair, labelPair::hasher> hk(2*keys.size());
    for (const labelPair& k : keys)
    {
        const auto it = hist_.cfind(k);
        if (it.good()) hk.set(k, it.val());
    }
    hist_.transfer(hk);
}


bool Foam::particleHeat::writeData(Ostream& os) const
{
    // Sorted (origProc origId T) triples: identical files on every processor
    List<labelPair> keys(Tp_.sortedToc());
    os << keys.size() << nl << token::BEGIN_LIST << nl;
    for (const labelPair& k : keys)
    {
        os << token::BEGIN_LIST << k.first() << token::SPACE << k.second()
           << token::SPACE << Tp_[k] << token::END_LIST << nl;
    }
    os << token::END_LIST << nl;
    return os.good();
}


bool Foam::particleHeat::readData(Istream& is)
{
    const label n = readLabel(is);
    is.readBegin("particleTemperature");
    Tp_.clear();
    for (label i = 0; i < n; ++i)
    {
        is.readBegin("entry");
        const label a = readLabel(is);
        const label b = readLabel(is);
        const scalar T = readScalar(is);
        is.readEnd("entry");
        Tp_.set(labelPair(a, b), T);
    }
    is.readEnd("particleTemperature");
    Tp0_ = Tp_;
    return is.good();
}
