// Hold the drop in place in a uniform stream: a uniform body acceleration
// (applied through g) is adjusted by a PD law on the liquid centroid
// position and velocity, so at steady state m*g balances the drag. This is
// the frame of a drop falling at its terminal velocity; the same force acts
// on the gas, where its hydrostatic and buoyancy effects are negligible
// (g*R/U^2 * drho/rho << 1).
if (holdDropActive)
{
    const scalarField& V = mesh.V();
    const scalarField w(alpha1.primitiveField()*rho1.primitiveField()*V);
    const scalar M = gSum(w);
    if (M > VSMALL)
    {
        const vector xc = gSum(w*mesh.C().primitiveField())/M;
        const vector uc = gSum(w*U.primitiveField())/M;
        const scalar dt = runTime.deltaTValue();
        const scalar xd = (xc - holdOrigin) & holdDir;
        // Drop velocity from the centroid motion (the mass-weighted cell
        // velocity is biased by interface cells that carry gas velocity),
        // low-pass filtered over tau/4
        scalar ud = 0;
        if (holdXold > -GREAT)
        {
            const scalar raw = (xd - holdXold)/dt;
            holdU += min(dt/(0.25*holdTau), 1.0)*(raw - holdU);
            ud = holdU;
        }
        holdXold = xd;
        (void)uc;
        // PID: critically damped PD with natural frequency 1/tau plus a slow
        // integral term that carries the steady drag
        holdGI -= dt*xd/(4*pow3(holdTau));
        holdG = holdGI - 2*ud/holdTau - xd/sqr(holdTau);
        const_cast<meshObjects::gravity&>(g).value() = gBase + holdG*holdDir;
        gh = (g & mesh.C()) - ghRef;
        ghf = (g & mesh.Cf()) - ghRef;
        if (holdFrame)
        {
            // frame acceleration af = -holdG; drop lab velocity = Vf + ud
            holdVf -= holdG*dt;
            U.boundaryFieldRef()[holdInlet] ==
                (holdUair - holdVf)*holdDir
              + (U.boundaryField()[holdInlet] - (U.boundaryField()[holdInlet] & holdDir)*holdDir);
            Info<< "dropFrame: x = " << xd << " u = " << ud << " af = " << -holdG
                << " Vframe = " << holdVf << " Vdrop = " << holdVf + ud
                << " Urel = " << holdUair - holdVf - ud
                << " liquidMass = " << M << endl;
            // diagnostic: net capillary force on the whole domain per liquid
            // mass (zero for an exactly momentum-conserving surface force)
            const vector Fst =
                gSum
                (
                    fvc::reconstruct(surfaceTensionForce()*mesh.magSf())
                    ().primitiveField()*V
                );
            Info<< "dropFrame: capillaryNetAccel = " << Fst/M
                << " removed = " << coupling.netCapillaryForceRemoved()/M << endl;
        }
        else
        {
            Info<< "holdDrop: x = " << xd << " u = " << ud << " g = " << holdG
                << " liquidMass = " << M << endl;
        }
    }
}
