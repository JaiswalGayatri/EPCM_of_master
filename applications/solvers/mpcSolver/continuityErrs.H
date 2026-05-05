/*---------------------------------------------------------------------------*\
  =========                 |
  \\      /  Field          | OpenFOAM: The Open Source CFD Toolbox
   \\    /   Operation      |
    \\  /    And            | Copyright (C) 2013 OpenFOAM Foundation
     \\/     Manipulation   |
-------------------------------------------------------------------------------
License
    This file is part of OpenFOAM.

    OpenFOAM is free software: you can redistribute it and/or modify it
    under the terms of the GNU General Public License as published by
    the Free Software Foundation, either version 3 of the License, or
    (at your option) any later version.

    OpenFOAM is distributed in the hope that it will be useful, but WITHOUT
    ANY WARRANTY; without even the implied warranty of MERCHANTABILITY or
    FITNESS FOR A PARTICULAR PURPOSE.

    See the GNU General Public License for more details.

    You should have received a copy of the GNU General Public License
    along with OpenFOAM. If not, see <http://www.gnu.org/licenses/>.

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

    // Local continuity error (magnitude-based)
    scalar sumLocalContErr =
        runTime.deltaTValue()
      * mag(contErr)().weightedAverage(mesh.V()).value();

    // Global continuity error
    scalar globalContErr =
        runTime.deltaTValue()
      * contErr.weightedAverage(mesh.V()).value();

    // Accumulate error over time
    cumulativeContErr += globalContErr;

    // Print results
    Info<< "Time-step continuity errors: "
        << "sum local = " << sumLocalContErr
        << ", global = " << globalContErr
        << ", cumulative = " << cumulativeContErr
        << endl;
}

// ************************************************************************* //