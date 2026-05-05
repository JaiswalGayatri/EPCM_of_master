/*---------------------------------------------------------------------------*\
  =========                 |
  \\      /  Field          | OpenFOAM: The Open Source CFD Toolbox
   \\    /   Operation      |
    \\  /    And            |
     \\/     Manipulation   |
-------------------------------------------------------------------------------
Global
    continuityErrs

Description
    Calculates and prints the continuity errors.
\*---------------------------------------------------------------------------*/

{
    // Continuity error field
    volScalarField contErr
    (
        fvc::ddt(alphac) + fvc::div(alphacf * phic)
    );

    // Local (magnitude-based) continuity error
    scalar sumLocalContErr =
        runTime.deltaTValue()
      * mag(contErr)().weightedAverage(mesh.V()).value();

    // Global continuity error
    scalar globalContErr =
        runTime.deltaTValue()
      * contErr.weightedAverage(mesh.V()).value();

    // Accumulate error over time
    cumulativeContErr += globalContErr;

    // Output results
    Info<< "Time-step continuity errors: "
        << "sum local = " << sumLocalContErr
        << ", global = " << globalContErr
        << ", cumulative = " << cumulativeContErr
        << endl;
}

// ************************************************************************* //