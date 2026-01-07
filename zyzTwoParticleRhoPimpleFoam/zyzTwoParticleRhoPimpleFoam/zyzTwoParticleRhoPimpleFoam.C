/*---------------------------------------------------------------------------*\
  =========                 |
  \\      /  F ield         | OpenFOAM: The Open Source CFD Toolbox
   \\    /   O peration     | Website:  https://openfoam.org
    \\  /    A nd           | Copyright (C) 2011-2022 OpenFOAM Foundation
     \\/     M anipulation  |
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
    rhoPimpleFoam

Description
    Transient solver for turbulent flow of compressible fluids for HVAC and
    similar applications, with optional mesh motion and mesh topology changes.

    Uses the flexible PIMPLE (PISO-SIMPLE) solution for time-resolved and
    pseudo-transient simulations.

\*---------------------------------------------------------------------------*/
#include "NamedEnum.H"

namespace Foam
{
    enum class cloudForceSplit
    {
        faceExplicitCellImplicit, // Implicit part of the cloud force added to
                                  // the cell momentum equation. Explicit part
                                  // to the face momentum equation. This is the
                                  // least likely to create staggering patterns
                                  // in the velocity field, but it can create
                                  // unphysical perturbations in cell
                                  // velocities even when particles and flow
                                  // have the similar velocities.

        faceExplicitCellLagged,   // Entire cloud force evaluated explicitly
                                  // and added to the face momentum equation.
                                  // Lagged correction (i.e.,
                                  // fvm::Sp(cloudSU.diag(), Uc) -
                                  // cloudSU.diag()*Uc) added to the cell
                                  // momentum equation. This creates physical
                                  // cell velocities when particles and flow
                                  // have the same velocity, but can also
                                  // result in staggering patterns in packed
                                  // beds. Unsuitable for MPPIC.

        faceImplicit              // Implicit and explicit parts of the force
                                  // both added to the face momentum equation.
                                  // Behaves somewhere between the other two.
    };

    template<>
    const char* NamedEnum<cloudForceSplit, 3>::names[] =
    {
        "faceExplicitCellImplicit",
        "faceExplicitCellLagged",
        "faceImplicit"
    };

    const NamedEnum<cloudForceSplit, 3> cloudForceSplitNames;
}
// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#include "fvCFD.H"
#include "fluidThermo.H"
#include "compressibleMomentumTransportModels.H"
#include "fluidThermophysicalTransportModel.H"
#include "pimpleControl.H"
#include "pressureReference.H"
#include "CorrectPhi.H"
#include "fvModels.H"
#include "fvConstraints.H"
#include "localEulerDdtScheme.H"
#include "fvcSmooth.H"
#include "parcelCloudList.H"
// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

int main(int argc, char *argv[])
{
    #include "postProcess.H"

    #include "setRootCaseLists.H"
    #include "createTime.H"
    #include "createMesh.H"
    #include "createDyMControls.H"
    #include "initContinuityErrs.H"
    #include "createFields.H"
    #include "createFieldRefs.H"
    #include "createRhoUfIfPresent.H"

    turbulence->validate();

    if (!LTS)
    {
        #include "compressibleCourantNo.H"
        #include "setInitialDeltaT.H"
    }

    // * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

    Info<< "\nStarting time loop\n" << endl;

    while (pimple.run(runTime))
    {
        #include "readDyMControls.H"

        // Store divrhoU from the previous mesh so that it can be mapped
        // and used in correctPhi to ensure the corrected phi has the
        // same divergence
        autoPtr<volScalarField> divrhoU;
        if (correctPhi)
        {
            divrhoU = new volScalarField
            (
                "divrhoU",
                fvc::div(fvc::absolute(phi, rho, U))
            );
        }

        if (LTS)
        {
            #include "setRDeltaT.H"
        }
        else
        {
            #include "compressibleCourantNo.H"
            #include "setDeltaT.H"
        }

        fvModels.preUpdateMesh();

        // Store momentum to set rhoUf for introduced faces.
        autoPtr<volVectorField> rhoU;
        if (rhoUf.valid())
        {
            rhoU = new volVectorField("rhoU", rho*U);
        }

        // Update the mesh for topology change, mesh to mesh mapping
        mesh.update();

                clouds.storeGlobalPositions();

        runTime++;

        Info<< "Time = " << runTime.userTimeName() << nl << endl;
 mesh.move();

        if (mesh.changing())
        {
            U.correctBoundaryConditions();
        }

        clouds.evolve();

        

// Cloud forces
        fvVectorMatrix cloudSU(clouds.SU(U));
        volVectorField cloudSUu
        (
            IOobject
            (
                "cloudSUu",
                runTime.timeName(),
                mesh
            ),
            mesh,
            dimensionedVector(dimForce/dimVolume, Zero),
            zeroGradientFvPatchVectorField::typeName
        );
        volScalarField cloudSUp
        (
            IOobject
            (
                "cloudSUp",
                runTime.timeName(),
                mesh
            ),
            mesh,
            dimensionedScalar(dimForce/dimVelocity/dimVolume, Zero),
            zeroGradientFvPatchVectorField::typeName
        );

        const cloudForceSplit cloudSUSplit =
            pimple.dict().found("cloudForceSplit")
          ? cloudForceSplitNames.read(pimple.dict().lookup("cloudForceSplit"))
          : cloudForceSplit::faceExplicitCellImplicit;
switch (cloudSUSplit)
        {
            case cloudForceSplit::faceExplicitCellImplicit:
                cloudSUu.primitiveFieldRef() = -cloudSU.source()/mesh.V();
                cloudSUu.correctBoundaryConditions();
                cloudSUp.primitiveFieldRef() = Zero;
                cloudSUp.correctBoundaryConditions();
                //cloudSU.diag() = cloudSU.diag();
                cloudSU.source() = Zero;
                break;

            case cloudForceSplit::faceExplicitCellLagged:
                cloudSUu.primitiveFieldRef() =
                    (cloudSU.diag()*U() - cloudSU.source())/mesh.V();
                cloudSUu.correctBoundaryConditions();
                cloudSUp.primitiveFieldRef() = Zero;
                cloudSUp.correctBoundaryConditions();
                //cloudSU.diag() = cloudSU.diag();
                cloudSU.source() = cloudSU.diag()*U();
                break;

            case cloudForceSplit::faceImplicit:
                cloudSUu.primitiveFieldRef() = -cloudSU.source()/mesh.V();
                cloudSUu.correctBoundaryConditions();
                cloudSUp.primitiveFieldRef() = cloudSU.diag()/mesh.V();
                cloudSUp.correctBoundaryConditions();
                cloudSU.diag() = Zero;
                cloudSU.source() = Zero;
                break;
        }


runTime.write();

 Info<< "ExecutionTime = " << runTime.elapsedCpuTime() << " s"
            << "  ClockTime = " << runTime.elapsedClockTime() << " s"
            << nl << endl;

        // --- Pressure-velocity PIMPLE corrector loop
        while (pimple.loop())
        {
            if (pimple.firstPimpleIter() || moveMeshOuterCorrectors)
            {
                // Move the mesh
                mesh.move();

                if (mesh.changing())
                {
                    MRF.update();

                    if (correctPhi)
                    {
                        #include "correctPhi.H"
                    }

                    if (checkMeshCourantNo)
                    {
                        #include "meshCourantNo.H"
                    }
                }
            }

            if
            (
                !mesh.schemes().steady()
             && !pimple.simpleRho()
             && pimple.firstPimpleIter()
            )
            {
                #include "rhoEqn.H"
            }

            fvModels.correct();

            #include "UEqn.H"
            #include "EEqn.H"

            // --- Pressure corrector loop
            while (pimple.correct())
            {
                #include "pEqn.H"
            }

            if (pimple.turbCorr())
            {
                turbulence->correct();
                thermophysicalTransport->correct();
            }
        }

        if (!mesh.schemes().steady())
        {
            rho = thermo.rho();
        }

        runTime.write();

        Info<< "ExecutionTime = " << runTime.elapsedCpuTime() << " s"
            << "  ClockTime = " << runTime.elapsedClockTime() << " s"
            << nl << endl;
    }

    Info<< "End\n" << endl;

    return 0;
}


// ************************************************************************* //
