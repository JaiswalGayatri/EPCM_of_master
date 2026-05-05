/*---------------------------------------------------------------------------*\
  =========                 |
  \\      /  Field          | OpenFOAM: The Open Source CFD Toolbox
   \\    /   Operation      |
    \\  /    And            |
     \\/     Manipulation   |
-------------------------------------------------------------------------------
Global
    CourantNo

Description
    Calculates and outputs the mean and maximum Courant numbers.
\*---------------------------------------------------------------------------*/

scalar CoNum     = 0.0;
scalar meanCoNum = 0.0;

if (mesh.nInternalFaces())
{
    // Sum of face flux magnitudes per cell
    scalarField sumPhi
    (
        fvc::surfaceSum(mag(phic))().internalField()
    );

    // Maximum Courant number
    CoNum =
        0.5
      * gMax(sumPhi / mesh.V().field())
      * runTime.deltaTValue();

    // Mean Courant number
    meanCoNum =
        0.5
      * (gSum(sumPhi) / gSum(mesh.V().field()))
      * runTime.deltaTValue();
}

// Output results
Info<< "Courant Number -> mean: " << meanCoNum
    << ", max: " << CoNum
    << endl;

// ************************************************************************* //