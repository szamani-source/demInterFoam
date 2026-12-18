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
    resolvedSolid_(dict.getOrDefault<bool>("resolvedSolid", true)),
    timeIndex0_(-1)
{
    if (nusselt_ != "ranzMarshall" && nusselt_ != "conduction")
    {
        FatalIOErrorInFunction(dict)
            << "nusselt " << nusselt_ << ": use ranzMarshall or conduction"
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
        << " T0 " << (T0_ < 0 ? word("fluid") : Foam::name(T0_))
        << " resolvedSolid " << resolvedSolid_ << endl;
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
