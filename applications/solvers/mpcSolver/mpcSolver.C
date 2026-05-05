/*---------------------------------------------------------------------------*\
Author
    Jeroen Hofman

Application
    mpcSolver

Description
    Multiphase incompressible flow solver with Lagrangian particle tracking.
\*---------------------------------------------------------------------------*/

//---------------------------------------------------------------------------//
// Project headers
//---------------------------------------------------------------------------//

#include "pointParticle.H"
#include "particleCloud.H"
#include "extractedMeshData.H"
#include "lagrangianio.H"
#include "alphaField.H"
#include "momentumExchangeField.H"
#include "particleVelocityFields.H"

//---------------------------------------------------------------------------//
// OpenFOAM headers
//---------------------------------------------------------------------------//

#include "fvCFD.H"
#include "singlePhaseTransportModel.H"
#include "PhaseIncompressibleTurbulenceModel.H"
#include "pimpleControl.H"
#include "fixedFluxPressureFvPatchScalarField.H"

using namespace MPC;

//---------------------------------------------------------------------------//
// Main
//---------------------------------------------------------------------------//

int main(int argc, char *argv[])
{
    #include "setRootCase.H"
    #include "createTime.H"
    #include "createMesh.H"
    #include "readGravitationalAcceleration.H"
    #include "createFields.H"
    #include "initContinuityErrs.H"

    //---------------------------------------------------------------------------//
    // PIMPLE control
    //---------------------------------------------------------------------------//

    pimpleControl pimple(mesh);

    //---------------------------------------------------------------------------//
    // Mesh and fluid properties
    //---------------------------------------------------------------------------//

    Info<< "LAGRANGIAN: Reconstructing mesh data\n" << endl;

    auto exMeshData      = std::make_shared<ExtractedMeshData>(mesh);
    auto fluidProperties = std::make_shared<FluidProperties>();

    fluidProperties->density   = rhoc.internalField().data()[0];
    fluidProperties->viscosity = muc.internalField().data()[0];

    Info<< "Fluid density    : " << fluidProperties->density   << endl;
    Info<< "Fluid viscosity  : " << fluidProperties->viscosity << endl;

    //---------------------------------------------------------------------------//
    // Alpha (volume fraction) field
    //---------------------------------------------------------------------------//

    Info<< "LAGRANGIAN: Creating alpha field\n" << endl;

    auto alphaField = std::make_shared<AlphaField>
    (
        exMeshData,
        readScalar(particlePropertiesDict.lookup("alphaMin")),
        word(particlePropertiesDict.lookup("alphaFieldWeighting")),
        alphac,
        alphacf,
        alphaPhic,
        phic,
        alphaNN
    );

    //---------------------------------------------------------------------------//
    // Momentum exchange field
    //---------------------------------------------------------------------------//

    Info<< "LAGRANGIAN: Creating momentum exchange field\n" << endl;

    auto momExchField = std::make_shared<MomentumExchangeField>
    (
        exMeshData,
        Uc,
        word(particlePropertiesDict.lookup("momentumExchangeFieldWeighting")),
        explMomExchField,
        implMomExchField
    );

    //---------------------------------------------------------------------------//
    // Particle velocity field
    //---------------------------------------------------------------------------//

    Info<< "LAGRANGIAN: Creating particle velocity field\n" << endl;

    auto partVelField = std::make_shared<ParticleVelocityField>
    (
        mesh,
        exMeshData,
        word(particlePropertiesDict.lookup("particleVelocityFieldWeighting")),
        Up,
        particlePropertiesDict.found("fixGranularTemperature")
    );

    //---------------------------------------------------------------------------//
    // Particle cloud
    //---------------------------------------------------------------------------//

    Info<< "LAGRANGIAN: Creating particle cloud\n" << endl;

    auto wallInteraction =
        particlePropertiesDict.subOrEmptyDict("wallInteraction");

    auto particleCloud = std::make_shared<ParticleCloud>
    (
        mesh,
        particlePropertiesDict,
        runTime,
        exMeshData,
        alphac,
        alphaNN,
        Uc,
        p,
        partP,
        gradPartP,
        Up,
        partVelField->GetGranularTemperature(),
        fluidProperties,
        momExchField
    );

    particleCloud->InjectParticles(alphaField, wallInteraction);

    //---------------------------------------------------------------------------//
    // Lagrangian I/O
    //---------------------------------------------------------------------------//

    size_t writeInterval =
        readScalar(runTime.controlDict().lookup("writeInterval"));

    auto partIO = std::make_shared<LagrangianIO>
    (
        writeInterval,
        runTime.deltaTValue(),
        particleCloud,
        alphaField,
        runTime.rootPath() + "/" + runTime.globalCaseName(),
        exMeshData
    );

    partIO->write(0, std::string(runTime.timeName()));
    alphac.write();
    alphaNN.write();

    //---------------------------------------------------------------------------//
    // Time loop
    //---------------------------------------------------------------------------//

    Info<< "\nStarting time loop\n" << endl;

    size_t timeStep = 0;

    while (runTime.run())
    {
        #include "readTimeControls.H"
        #include "CourantNo.H"
        #include "setDeltaT.H"

        runTime++;
        timeStep++;

        Info<< "Time = " << runTime.timeName() << nl << endl;

        continuousPhaseTransport.correct();

        // Lagrangian update
        particleCloud->Advance
        (
            runTime.deltaTValue(),
            alphaField,
            partVelField
        );

        momExchField->Correct();

        //---------------------------------------------------------------------------//
        // PIMPLE loop
        //---------------------------------------------------------------------------//

        while (pimple.loop())
        {
            #include "UcEqn.H"

            while (pimple.correct())
            {
                #include "pEqn.H"
            }

            if (pimple.turbCorr())
            {
                continuousPhaseTurbulence->correct();
            }
        }

        //---------------------------------------------------------------------------//
        // Write results
        //---------------------------------------------------------------------------//

        runTime.write();
        partIO->write(timeStep, runTime.timeName());

        momExchField->Reset();

        Info<< "ExecutionTime = " << runTime.elapsedCpuTime() << " s"
            << "  ClockTime = " << runTime.elapsedClockTime() << " s"
            << nl << endl;
    }

    Info<< "End\n" << endl;

    return 0;
}

// ************************************************************************* //