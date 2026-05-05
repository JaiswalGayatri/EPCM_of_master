//---------------------------------------------------------------------------//
// Field and dictionary initialization
//---------------------------------------------------------------------------//

Info<< "\nLAGRANGIAN: Reading particle properties\n" << endl;

IOdictionary particlePropertiesDict
(
    IOobject
    (
        "particleProperties",
        runTime.constant(),
        mesh,
        IOobject::MUST_READ_IF_MODIFIED,
        IOobject::NO_WRITE,
        false
    )
);

//---------------------------------------------------------------------------//
// Transport properties
//---------------------------------------------------------------------------//

Info<< "\nReading transportProperties\n" << endl;

IOdictionary transportProperties
(
    IOobject
    (
        "transportProperties",
        runTime.constant(),
        mesh,
        IOobject::MUST_READ_IF_MODIFIED,
        IOobject::NO_WRITE,
        false
    )
);

word continuousPhaseName
(
    transportProperties.lookup("continuousPhaseName")
);

//---------------------------------------------------------------------------//
// Continuous phase properties
//---------------------------------------------------------------------------//

dimensionedScalar rhocValue
(
    IOobject::groupName("rho", continuousPhaseName),
    dimDensity,
    transportProperties.lookup
    (
        IOobject::groupName("rho", continuousPhaseName)
    )
);

volScalarField rhoc
(
    IOobject
    (
        rhocValue.name(),
        runTime.timeName(),
        mesh,
        IOobject::NO_READ,
        IOobject::NO_WRITE
    ),
    mesh,
    rhocValue
);

//---------------------------------------------------------------------------//
// Primary fields
//---------------------------------------------------------------------------//

Info<< "\nReading field U\n" << endl;

volVectorField Uc
(
    IOobject
    (
        IOobject::groupName("U", continuousPhaseName),
        runTime.timeName(),
        mesh,
        IOobject::MUST_READ,
        IOobject::AUTO_WRITE
    ),
    mesh
);

Info<< "\nReading field p\n" << endl;

volScalarField p
(
    IOobject
    (
        "p",
        runTime.timeName(),
        mesh,
        IOobject::MUST_READ,
        IOobject::AUTO_WRITE
    ),
    mesh
);

//---------------------------------------------------------------------------//
// Flux field
//---------------------------------------------------------------------------//

Info<< "\nReading/calculating face flux field phic\n" << endl;

surfaceScalarField phic
(
    IOobject
    (
        IOobject::groupName("phi", continuousPhaseName),
        runTime.timeName(),
        mesh,
        IOobject::READ_IF_PRESENT,
        IOobject::AUTO_WRITE
    ),
    linearInterpolate(Uc) & mesh.Sf()
);

//---------------------------------------------------------------------------//
// Pressure reference
//---------------------------------------------------------------------------//

label  pRefCell  = 0;
scalar pRefValue = 0.0;

setRefCell
(
    p,
    mesh.solutionDict().subDict("PIMPLE"),
    pRefCell,
    pRefValue
);

//---------------------------------------------------------------------------//
// Transport and viscosity
//---------------------------------------------------------------------------//

Info<< "\nCreating turbulence model\n" << endl;

singlePhaseTransportModel continuousPhaseTransport(Uc, phic);

volScalarField muc
(
    IOobject
    (
        IOobject::groupName("mu", continuousPhaseName),
        runTime.timeName(),
        mesh,
        IOobject::NO_READ,
        IOobject::NO_WRITE
    ),
    rhoc * continuousPhaseTransport.nu()
);

//---------------------------------------------------------------------------//
// Volume fraction fields
//---------------------------------------------------------------------------//

Info<< "\nCreating field alphac\n" << endl;

volScalarField alphac
(
    IOobject
    (
        IOobject::groupName("alpha", continuousPhaseName),
        runTime.timeName(),
        mesh,
        IOobject::READ_IF_PRESENT,
        IOobject::AUTO_WRITE
    ),
    mesh,
    dimensionedScalar("0", dimless, 0),
    zeroGradientFvPatchScalarField::typeName
);

alphac.correctBoundaryConditions();

Info<< "Creating field alphaNN\n" << endl;

volScalarField alphaNN
(
    IOobject
    (
        IOobject::groupName("alphaNN", continuousPhaseName),
        runTime.timeName(),
        mesh,
        IOobject::NO_READ,
        IOobject::NO_WRITE
    ),
    mesh,
    dimensionedScalar("0", dimless, 0),
    zeroGradientFvPatchScalarField::typeName
);

alphaNN.correctBoundaryConditions();

//---------------------------------------------------------------------------//
// Surface fields
//---------------------------------------------------------------------------//

surfaceScalarField alphacf("alphacf", fvc::interpolate(alphac));
surfaceScalarField alphaPhic("alphaPhic", alphacf * phic);

//---------------------------------------------------------------------------//
// Turbulence model
//---------------------------------------------------------------------------//

autoPtr<PhaseIncompressibleTurbulenceModel<singlePhaseTransportModel>>
continuousPhaseTurbulence
(
    PhaseIncompressibleTurbulenceModel<singlePhaseTransportModel>::New
    (
        alphac,
        Uc,
        alphaPhic,
        phic,
        continuousPhaseTransport
    )
);

//---------------------------------------------------------------------------//
// Lagrangian coupling fields
//---------------------------------------------------------------------------//

Info<< "\nLAGRANGIAN: Explicit momentum exchange field\n" << endl;

volVectorField explMomExchField
(
    IOobject
    (
        "explicitMomentumExchangeField",
        runTime.timeName(),
        mesh,
        IOobject::NO_READ,
        IOobject::NO_WRITE
    ),
    mesh,
    dimensionedVector
    (
        "0",
        dimensionSet(1,-2,-2,0,0),
        Foam::vector::zero
    ),
    zeroGradientFvPatchVectorField::typeName
);

Info<< "\nLAGRANGIAN: Implicit momentum exchange field\n" << endl;

volScalarField implMomExchField
(
    IOobject
    (
        "implicitMomentumExchangeField",
        runTime.timeName(),
        mesh,
        IOobject::NO_READ,
        IOobject::AUTO_WRITE
    ),
    mesh,
    dimensionedScalar
    (
        "0",
        dimensionSet(1,-3,-1,0,0),
        0
    ),
    zeroGradientFvPatchScalarField::typeName
);

//---------------------------------------------------------------------------//
// Particle-related fields
//---------------------------------------------------------------------------//

Info<< "\nLAGRANGIAN: Particle pressure field\n" << endl;

volScalarField partP
(
    IOobject
    (
        "partP",
        runTime.timeName(),
        mesh,
        IOobject::NO_READ,
        IOobject::AUTO_WRITE
    ),
    mesh,
    dimensionedScalar("0", dimensionSet(1,-1,-2,0,0), 0),
    zeroGradientFvPatchScalarField::typeName
);

Info<< "\nLAGRANGIAN: Gradient of particle pressure\n" << endl;

volVectorField gradPartP
(
    IOobject
    (
        "gradPartP",
        runTime.timeName(),
        mesh,
        IOobject::NO_READ,
        IOobject::NO_WRITE
    ),
    mesh,
    dimensionedVector
    (
        "0",
        dimensionSet(1,-2,-2,0,0),
        Foam::vector::zero
    )
);

Info<< "\nLAGRANGIAN: Average particle velocity field\n" << endl;

volVectorField Up
(
    IOobject
    (
        "Up",
        runTime.timeName(),
        mesh,
        IOobject::NO_READ,
        IOobject::AUTO_WRITE
    ),
    mesh,
    dimensionedVector
    (
        "0",
        dimensionSet(0,1,-1,0,0),
        Foam::vector::zero
    ),
    zeroGradientFvPatchVectorField::typeName
);

//---------------------------------------------------------------------------//