/*---------------------------------------------------------------------------*\
  =========                 |
  \\      /  F ield         | OpenFOAM: The Open Source CFD Toolbox
   \\    /   O peration     |
    \\  /    A nd           | www.openfoam.com
     \\/     M anipulation  |
-------------------------------------------------------------------------------
    Copyright (C) 2011-2017 OpenFOAM Foundation
    Copyright (C) 2020 OpenCFD Ltd.
-------------------------------------------------------------------------------
License
    This file is part of OpenFOAM.

    OpenFOAM is free software: you can redistribute it and/or modify it
    under the terms of the GNU General Public License as published by
    the Free Software Foundation, either version 3 of the License, or
    (at your option) any later version.

    OpenFOAM is distributed in the hope that it will be useful, but WITHOUT
    ANY WARRANTY; without even the implied warranty of MERCHANTABILITY or
    FITNESS FOR A PARTICULAR PURPOSE.  See the GNU General Public License
    for more details.

    You should have received a copy of the GNU General Public License
    along with OpenFOAM.  If not, see <http://www.gnu.org/licenses/>.

Application
    interFoam

Group
    grpMultiphaseSolvers

Description
    Resolved CFD-DEM (fictitious domain IBM + OpenFOAM colliding cloud) for two incompressible, isothermal immiscible fluids using a VOF
    (volume of fluid) phase-fraction based interface capturing approach,
    with optional mesh motion and mesh topology changes including adaptive
    re-meshing.

\*---------------------------------------------------------------------------*/

#include "fvCFD.H"
#include "dynamicFvMesh.H"
#include "CMULES.H"
#include "EulerDdtScheme.H"
#include "localEulerDdtScheme.H"
#include "CrankNicolsonDdtScheme.H"
#include "subCycle.H"
#include "immiscibleIncompressibleTwoPhaseMixture.H"
#include "incompressibleInterPhaseTransportModel.H"
#include "turbulentTransportModel.H"
#include "pimpleControl.H"
#include "fvOptions.H"
#include "basicKinematicCollidingCloud.H"
#include "resolvedCoupling.H"
#include "interfaceEvaporation.H"
#include "surfaceRadiation.H"
#include "bulkBoiling.H"
#include "suspensionModel.H"
#include "soluteModel.H"
#include "dropFrame.H"
#include "capillaryTimeStep.H"
#include "isoAdvection.H"
#include "CorrectPhi.H"
#include "fvcSmooth.H"
#include "cyclicPolyPatch.H"
#include "processorCyclicPolyPatch.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

int main(int argc, char *argv[])
{
    argList::addNote
    (
        "Resolved CFD-DEM (fictitious domain IBM + OpenFOAM colliding cloud) for two incompressible, isothermal immiscible fluids"
        " using VOF phase-fraction based interface capturing.\n"
        "With optional mesh motion and mesh topology changes including"
        " adaptive re-meshing."
    );

    #include "postProcess.H"

    #include "addCheckCaseOptions.H"
    #include "setRootCaseLists.H"
    #include "createTime.H"
    #include "createDynamicFvMesh.H"
    #include "initContinuityErrs.H"
    #include "createDyMControls.H"
    #include "createFields.H"
    #include "createHeatEvap.H"
    #include "createSuspension.H"
    #include "createSolute.H"
    #include "refreshCoupledPatches.H"
    #include "createAlphaFluxes.H"
    #include "initCorrectPhi.H"
    #include "createUfIfPresent.H"

    if (!LTS)
    {
        #include "CourantNo.H"
        #include "setInitialDeltaT.H"
    }

    // * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //
    Info<< "\nStarting time loop\n" << endl;

    while (runTime.run())
    {
        #include "readDyMControls.H"

        if (LTS)
        {
            #include "setRDeltaT.H"
        }
        else
        {
            #include "CourantNo.H"
            #include "alphaCourantNo.H"
            #include "setDeltaT.H"

            // Particle Courant limit
            const scalar dtP = coupling.maxDeltaT();
            if (runTime.deltaTValue() > dtP)
            {
                runTime.setDeltaT(dtP);
            }

            // Capillary time-step limit (optional, capillaryDtCoeff > 0)
            if (adjustTimeStep && capillaryDtCoeff > 0)
            {
                capillaryDt.limit
                (
                    runTime,
                    alpha1,
                    scalarField
                    (
                        mesh.nCells(),
                        0.5*(mixture.rho1().value() + mixture.rho2().value())
                    )
                );
            }
        }

        ++runTime;

        Info<< "Time = " << runTime.timeName() << nl << endl;

        // --- DEM step (contacts + stored hydrodynamic force), solid fraction,
        //     contact-angle extrapolation of alpha into the particles
        scalar tc0 = runTime.elapsedCpuTime();
        coupling.moveParticles();
        scalar tc1 = runTime.elapsedCpuTime();
        coupling.updateSolidFraction();
        coupling.updateFluidFraction(U, mixture.mu()());
        alphacf = fvc::interpolate(coupling.alphac());
        scalar tc2 = runTime.elapsedCpuTime();
        coupling.extrapolateAlpha(alpha1);
        scalar tc3 = runTime.elapsedCpuTime();
        alpha2 = 1.0 - alpha1;
        rho == alpha1*rho1 + alpha2*rho2;

        // The extrapolation into the particles (and the liquid-volume
        // correction) rewrites alpha, and so rho, without any mass flux.
        // Re-base the old-time density so ddt(rho, U) does not read that
        // as a momentum change (rho - rho0) U0/dt, which the forcing then
        // cancels and reports as a force on the particle (about rho U^2 A
        // for a particle crossing the free surface)
        if (coupling.syncRhoOld())
        {
            rho.oldTime() == rho;
        }

        #include "heatEvapPhaseChange.H"

        // --- Pressure-velocity PIMPLE corrector loop
        while (pimple.loop())
        {
            if (pimple.firstIter() || moveMeshOuterCorrectors)
            {
                mesh.update();

                if (mesh.changing())
                {
                    // Do not apply previous time-step mesh compression flux
                    // if the mesh topology changed
                    if (mesh.topoChanging())
                    {
                        talphaPhi1Corr0.clear();
                    }

                    gh = (g & mesh.C()) - ghRef;
                    ghf = (g & mesh.Cf()) - ghRef;

                    MRF.update();

                    if (correctPhi)
                    {
                        // Calculate absolute flux
                        // from the mapped surface velocity
                        phi = mesh.Sf() & Uf();

                        #include "correctPhi.H"

                        // Make the flux relative to the mesh motion
                        fvc::makeRelative(phi, U);

                        mixture.correct();
                    }

                    if (checkMeshCourantNo)
                    {
                        #include "meshCourantNo.H"
                    }
                }
            }

            #include "alphaControls.H"
            if (useIsoAdvector)
            {
                // Geometric VoF (isoAdvector + plicRDF/isoAlpha reconstruction)
                #include "alphaEqnSubCycleIso.H"
            }
            else
            {
                #include "alphaEqnSubCycle.H"
            }

            mixture.correct();

            if (pimple.frozenFlow())
            {
                continue;
            }

            if (coupling.unresolvedEnabled())
            {
                // Volume-averaged (model A) equations, MPPICInterFoam form
                #include "UEqnUnresolved.H"
                #include "TEqn.H"
                #include "YEqn.H"
                while (pimple.correct())
                {
                    #include "pEqnUnresolved.H"
                }
            }
            else
            {
                #include "UEqn.H"
                #include "TEqn.H"
                #include "YEqn.H"

                // --- Pressure corrector loop
                while (pimple.correct())
                {
                    #include "pEqn.H"
                }
            }

            if (pimple.turbCorr())
            {
                turbulence->correct();
            }
        }

        if (suspPtr)
        {
            suspPtr->correct(alpha1, advector.alphaPhi(), muLSusp);
        }
        if (solutePtr)
        {
            solutePtr->correct
            (
                alpha1, advector.alphaPhi(),
                evapActive ? phaseChangePtr.get() : nullptr
            );
        }
        #include "suctionBoiling.H"

        // --- Rigid-body forcing, particle force/torque, projection
        scalar tc4 = runTime.elapsedCpuTime();
        coupling.correctVelocity(U, phi, p_rgh);
        coupling.addUnresolvedForces(U, p);
        scalar tc5 = runTime.elapsedCpuTime();
        Info<< "CPU: DEM " << tc1-tc0 << " lambda " << tc2-tc1
            << " extrap " << tc3-tc2 << " fluid " << tc4-tc3
            << " forcing " << tc5-tc4 << endl;
        mu = mixture.mu();
        coupling.info();
        coupling.logEnergy(U);

        coupling.writeState();
        runTime.write();

        runTime.printExecutionTime(Info);
    }

    Info<< "End\n" << endl;

    return 0;
}


// ************************************************************************* //
