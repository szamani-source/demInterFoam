#include "dropFrame.H"

Foam::dropFrame::dropFrame
(
    const fvMesh& mesh,
    const dictionary& dict,
    const vector& gBase
)
:
    mesh_(mesh),
    active_(dict.getOrDefault<bool>("active", false)),
    dir_(normalised(dict.getOrDefault<vector>("direction", vector(1, 0, 0)))),
    origin_(dict.getOrDefault<vector>("origin", Zero)),
    tau_(dict.getOrDefault<scalar>("tau", 1e-4)),
    gI_(dict.getOrDefault<scalar>("g0", 0)),
    g_(gI_),
    xOld_(-GREAT),
    u_(0),
    gBase_(gBase),
    frame_(dict.getOrDefault<word>("mode", "force") == "frame"),
    Uair_(dict.getOrDefault<scalar>("Uair", 0)),
    Vf_(dict.getOrDefault<scalar>("Vf0", 0)),
    inlet_(-1)
{
    if (active_ && frame_)
    {
        inlet_ = mesh.boundaryMesh().findPatchID(dict.get<word>("inletPatch"));
        if (inlet_ < 0)
        {
            FatalIOErrorInFunction(dict)
                << "holdDrop: inletPatch not found" << exit(FatalIOError);
        }
    }
}


Foam::scalar Foam::dropFrame::correct
(
    const volScalarField& alpha1,
    const scalarField& rhoL,
    volVectorField& U,
    const meshObjects::gravity& g,
    volScalarField& gh,
    surfaceScalarField& ghf,
    const dimensionedScalar& ghRef
)
{
    if (!active_) return 0;

    const scalarField& V = mesh_.V();
    const scalarField w(alpha1.primitiveField()*rhoL*V);
    const scalar M = gSum(w);
    if (M <= VSMALL) return M;

    const vector xc = gSum(w*mesh_.C().primitiveField())/M;
    const scalar dt = mesh_.time().deltaTValue();
    const scalar xd = (xc - origin_) & dir_;
    // Drop velocity from the centroid motion (the mass-weighted cell velocity
    // is biased by interface cells carrying gas velocity), low-pass filtered
    // over tau/4
    if (xOld_ > -GREAT)
    {
        const scalar raw = (xd - xOld_)/dt;
        u_ += min(dt/(0.25*tau_), 1.0)*(raw - u_);
    }
    xOld_ = xd;
    // Critically damped PD with natural frequency 1/tau plus a slow integral
    // term that carries the steady drag
    gI_ -= dt*xd/(4*pow3(tau_));
    g_ = gI_ - 2*u_/tau_ - xd/sqr(tau_);
    const_cast<meshObjects::gravity&>(g).value() = gBase_ + g_*dir_;
    gh = (g & mesh_.C()) - ghRef;
    ghf = (g & mesh_.Cf()) - ghRef;

    if (frame_)
    {
        Vf_ -= g_*dt;
        fvPatchVectorField& Up = U.boundaryFieldRef()[inlet_];
        const vectorField Ut(Up - (Up & dir_)*dir_);
        Up == (Uair_ - Vf_)*dir_ + Ut;
        Info<< "dropFrame: x = " << xd << " u = " << u_ << " af = " << -g_
            << " Vframe = " << Vf_ << " Vdrop = " << Vf_ + u_
            << " Urel = " << Uair_ - Vf_ - u_
            << " liquidMass = " << M << endl;
    }
    else
    {
        Info<< "holdDrop: x = " << xd << " u = " << u_ << " g = " << g_
            << " liquidMass = " << M << endl;
    }
    return M;
}
