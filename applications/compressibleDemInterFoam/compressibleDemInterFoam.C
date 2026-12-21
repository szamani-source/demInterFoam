/*---------------------------------------------------------------------------*\
  =========                 |
  \\      /  F ield         | OpenFOAM: The Open Source CFD Toolbox
   \\    /   O peration     |
    \\  /    A nd           | www.openfoam.com
     \\/     M anipulation  |
-------------------------------------------------------------------------------
    Copyright (C) 2020 OpenCFD Ltd.
    Copyright (C) 2020 Johan Roenby
    Copyright (C) 2020 DLR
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
    compressibleInterFlow

Description
    Solver derived from interFoam for two compressible, immiscible
    fluids using the isoAdvector phase-fraction based interface capturing
    approach, with optional mesh motion and mesh topology changes including
    adaptive re-meshing.

    Reference:
    \verbatim
        Roenby, J., Bredmose, H. and Jasak, H. (2016).
        A computational method for sharp interface advection
        Royal Society Open Science, 3
        doi 10.1098/rsos.160405
    \endverbatim

\*---------------------------------------------------------------------------*/

#include "fvCFD.H"
#include "dynamicFvMesh.H"
#include "CMULES.H"
#include "EulerDdtScheme.H"
#include "localEulerDdtScheme.H"
#include "CrankNicolsonDdtScheme.H"
#include "subCycle.H"
#include "compressibleInterPhaseTransportModel.H"
#include "pimpleControl.H"
#include "fvOptions.H"
#include "CorrectPhi.H"
#include "fvcSmooth.H"
#include "dynamicRefineFvMesh.H"
#include "isoAdvection.H"
#include "soluteModel.H"
#include "twoPhaseMixtureThermo.H"
#include "harmonic.H"
#include "rhoReactionThermo.H"
#include "basicSpecieMixture.H"
#include "interfaceEvaporation.H"
#include "surfaceRadiation.H"
#include "bulkBoiling.H"
#include "basicKinematicCollidingCloud.H"
#include "resolvedCoupling.H"
#include "dropFrame.H"
#include "capillaryTimeStep.H"
#include "cyclicPolyPatch.H"
#include "processorCyclicPolyPatch.H"


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

int main(int argc, char *argv[])
{
    argList::addNote
    (
        "Solver for two compressible, non-isothermal immiscible fluids"
        " using VOF phase-fraction based interface capturing.\n"
        "With optional mesh motion and mesh topology changes including"
        " adaptive re-meshing."
    );

    #include "postProcess.H"

    #include "setRootCaseLists.H"
    #include "createTime.H"
    #include "createDynamicFvMesh.H"
    #include "initContinuityErrs.H"
    #include "createDyMControls.H"
    #include "createFields.H"
    #include "createSolute.H"
    #include "refreshCoupledPatches.H"
    #include "createUf.H"
    #include "CourantNo.H"
    #include "setInitialDeltaT.H"

    volScalarField& p = mixture.p();
    volScalarField& T = mixture.T();
    const volScalarField& psi1 = mixture.thermo1().psi();
    const volScalarField& psi2 = mixture.thermo2().psi();

    // * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //
    Info<< "\nStarting time loop\n" << endl;

    while (runTime.run())
    {
        #include "readDyMControls.H"

        // Store divU and divUp from the previous mesh so that it can be mapped
        // and used in correctPhi to ensure the corrected phi has the
        // same divergence
        volScalarField divU("divU0", fvc::div(fvc::absolute(phi, U)));

        #include "CourantNo.H"
        #include "alphaCourantNo.H"
        #include "setDeltaT.H"
        #include "capillaryDeltaT.H"

        // Particle Courant limit (resolved particles)
        {
            const scalar dtP = coupling.maxDeltaT();
            if (runTime.deltaTValue() > dtP)
            {
                runTime.setDeltaT(dtP);
            }
        }


        ++runTime;

        Info<< "Time = " << runTime.timeName() << nl << endl;

        // --- Particles module (libdemModules resolvedCoupling, as in
        //     demInterFoam): DEM step, solid fraction, contact-angle
        //     extrapolation of alpha into the particles
        coupling.moveParticles();
        coupling.updateSolidFraction();
        coupling.updateFluidFraction(U, mixture.mu()());
        alphacf = fvc::interpolate(coupling.alphac());
        if (coupling.unresolvedActive() && (solveEnergy || evapActive))
        {
            FatalErrorInFunction
                << "heat transfer and evaporation are not yet available with"
                << " unresolved (point) particles: set solveEnergy false and"
                << " evaporation false" << exit(FatalError);
        }
        if (coupling.particleHeatActive() && !solveEnergy)
        {
            FatalErrorInFunction
                << "constant/particleHeatProperties needs solveEnergy true"
                << exit(FatalError);
        }
        coupling.extrapolateAlpha(alpha1);
        if (coupling.nParticles())
        {
            alpha2 = 1.0 - alpha1;
            rho == alpha1*rho1 + alpha2*rho2;
            // Extrapolation rewrites alpha (and rho) without a mass flux:
            // re-base the old-time density (see demInterFoam)
            if (coupling.syncRhoOld())
            {
                rho.oldTime() == rho;
            }
        }

        #include "phaseChange.H"
        #include "holdDrop.H"

        // --- Pressure-velocity PIMPLE corrector loop
        while (pimple.loop())
        {
            if (pimple.firstIter() || moveMeshOuterCorrectors)
            {
                scalar timeBeforeMeshUpdate = runTime.elapsedCpuTime();

                if (isA<dynamicRefineFvMesh>(mesh))
                {
                    advector.surf().reconstruct();
                }

                mesh.update();

                if (mesh.changing())
                {
                    gh = (g & mesh.C()) - ghRef;
                    ghf = (g & mesh.Cf()) - ghRef;

                    if (isA<dynamicRefineFvMesh>(mesh))
                    {
                        advector.surf().mapAlphaField();
                        alpha2 = 1.0 - alpha1;
                        alpha2.correctBoundaryConditions();
                        rho == alpha1*rho1 + alpha2*rho2;
                        rho.correctBoundaryConditions();
                        rho.oldTime() = rho;
                        alpha2.oldTime() = alpha2;
                    }

                    MRF.update();

                    Info<< "Execution time for mesh.update() = "
                        << runTime.elapsedCpuTime() - timeBeforeMeshUpdate
                        << " s" << endl;

                }

                if ((mesh.changing() && correctPhi))
                {
                    // Calculate absolute flux from the mapped surface velocity
                    phi = mesh.Sf() & Uf;

                    #include "correctPhi.H"

                    // Make the fluxes relative to the mesh motion
                    fvc::makeRelative(phi, U);

                    mixture.correct();
                }

                if (mesh.changing() && checkMeshCourantNo)
                {
                    #include "meshCourantNo.H"
                }
            }

            #include "alphaControls.H"
            #include "compressibleAlphaEqnSubCycle.H"

            // Solute module: transport with the liquid flux of the final
            // alpha advection of the step
            if (solutePtr && pimple.finalIter())
            {
                solutePtr->correct(alpha1, alphaPhi1, &phaseChangeModel);
            }

            turbulence.correctPhasePhi();

            if (coupling.unresolvedEnabled())
            {
                // Unresolved (point) particles: fluid-fraction weighted
                // momentum and volume balance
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
                turbulence.correct();
            }
        }

        // Bulk boiling (optional): superheated liquid boils off in place,
        // once per step; the vapour is vented through the gas side in the
        // next step's evaporation source
        if (boiling.active())
        {
            const volScalarField cp1B(mixture.thermo1().Cp());
            const volScalarField cp2B(mixture.thermo2().Cp());
            boiling.correct
            (
                alpha1, T,
                scalarField(rho1.primitiveField()*cp1B.primitiveField()),
                scalarField(rho2.primitiveField()*cp2B.primitiveField()),
                rho1.primitiveField(), evap
            );
            phaseChangeModel.ventMass = boiling.mDot();
            phaseChangeModel.ventT = boiling.Tboil();
            coupling.addReferenceLiquidVolume(-boiling.dVliquid());
            alpha2 = 1.0 - alpha1;
            mixture.correctThermo();
            mixture.correct();
            rho == alpha1*rho1 + alpha2*rho2;
        }

        // --- Rigid-body forcing, particle force/torque
        coupling.correctVelocity(U, phi, p_rgh);
        // Particle pressure force: demInterFoam's p convention (p_rgh + rho gh,
        // without the capillary potential, which the module subtracts itself)
        coupling.addUnresolvedForces(U, volScalarField("pDem", p_rgh + rho*gh));
        K = 0.5*magSqr(U);
        if (coupling.nParticles())
        {
            // The rigid-body correction/projection changes U and phi after
            // pEqn set the face velocity: refresh Uf so next step's ddtCorr
            // (Rhie-Chow) term sees the corrected fluxes
            Uf = fvc::interpolate(U);
            surfaceVectorField n(mesh.Sf()/mesh.magSf());
            Uf += n*(fvc::absolute(phi, U)/mesh.magSf() - (n & Uf));
        }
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
