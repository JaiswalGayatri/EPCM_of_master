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
// Continuous phase density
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
        IOobject::AUTO_WRITE
    ),
    mesh,
    rhocValue
);

//---------------------------------------------------------------------------//
// Primary fields
//---------------------------------------------------------------------------//

Info<< "Reading field U\n" << endl;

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

Info<< "Reading field p\n" << endl;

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

Info<< "Reading/calculating face flux field phic\n" << endl;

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
// Transport model and viscosity
//---------------------------------------------------------------------------//

Info<< "Creating transport model\n" << endl;

singlePhaseTransportModel continuousPhaseTransport(Uc, phic);

volScalarField muc
(
    IOobject
    (
        IOobject::groupName("mu", continuousPhaseName),
        runTime.timeName(),
        mesh,
        IOobject::NO_READ,
        IOobject::AUTO_WRITE
    ),
    rhoc * continuousPhaseTransport.nu()
);

//---------------------------------------------------------------------------//
// Volume fraction field
//---------------------------------------------------------------------------//

Info<< "Creating field alphac\n" << endl;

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
    dimensionedScalar("1", dimless, 1.0)
);

alphac.correctBoundaryConditions();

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