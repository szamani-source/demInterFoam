// Moving frame / drop holding (libdemModules dropFrame)
if (holdFrame.active())
{
    const scalar M = holdFrame.correct
    (
        alpha1, rho1.primitiveField(), U, g, gh, ghf, ghRef
    );
    if (debugCapillaryNetForce && M > VSMALL)
    {
        // Net capillary force on the domain per liquid mass (zero for an
        // exactly momentum-conserving surface force)
        const vector Fst =
            gSum
            (
                fvc::reconstruct(surfaceTensionForce()*mesh.magSf())
                ().primitiveField()*mesh.V()
            );
        Info<< "dropFrame: capillaryNetAccel = " << Fst/M
            << " removed = " << coupling.netCapillaryForceRemoved()/M << endl;
    }
}
