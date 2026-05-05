/*---------------------------------------------------------------------------*\
Author
    Jeroen Hofman

Application
    SinglePhaseSolver

Description
    Single-phase incompressible flow solver adapted from DPMFoam,
    with the Lagrangian phase removed. Includes a volume fraction
    field (alphac) initialized to unity.
\*---------------------------------------------------------------------------*/

//---------------------------------------------------------------------------//
// Includes
//---------------------------------------------------------------------------//

#include "fvCFD.H"
#include "singlePhaseTransportModel.H"
#include "PhaseIncompressibleTurbulenceModel.H"
#include "pimpleControl.H"
#include "fixedFluxPressureFvPatchScalarField.H"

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
    // Time loop
    //---------------------------------------------------------------------------//

    Info<< "\nStarting time loop\n" << endl;

    while (runTime.run())
    {
        #include "readTimeControls.H"
        #include "CourantNo.H"
        #include "setDeltaT.H"

        runTime++;

        Info<< "Time = " << runTime.timeName() << nl << endl;

        // Update transport properties
        continuousPhaseTransport.correct();

        //---------------------------------------------------------------------------//
        // Volume fraction update (single-phase → alphac = 1)
        //---------------------------------------------------------------------------//

        alphac.correctBoundaryConditions();
        alphacf   = fvc::interpolate(alphac);
        alphaPhic = alphacf * phic;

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

        Info<< "ExecutionTime = " << runTime.elapsedCpuTime() << " s"
            << "  ClockTime   = " << runTime.elapsedClockTime() << " s"
            << nl << endl;
    }

    Info<< "End\n" << endl;

    return 0;
}

// ************************************************************************* //