//---------------------------------------------------------------------------//
// Momentum equation (adapted from DPMFoam)
//---------------------------------------------------------------------------//

fvVectorMatrix UcEqn
(
    // Transient and convection terms
    fvm::ddt(alphac, Uc)
  + fvm::div(alphaPhic, Uc)
  - fvm::Sp(fvc::ddt(alphac) + fvc::div(alphaPhic), Uc)

    // Turbulent stress divergence
  + continuousPhaseTurbulence->divDevRhoReff(Uc)

 ==
    // Implicit momentum exchange (drag)
  - fvm::Sp(implMomExchField / rhoc, Uc)

    // Alternative formulation:
    // - fvm::Sp(implMomExchField / (rhoc * alphac), Uc)
);

// Relaxation
UcEqn.relax();

//---------------------------------------------------------------------------//
// Auxiliary fields
//---------------------------------------------------------------------------//

volScalarField rAUc(1.0 / UcEqn.A());
surfaceScalarField rAUcf("rAUcf", fvc::interpolate(rAUc));

//---------------------------------------------------------------------------//
// External forces (gravity + explicit coupling)
//---------------------------------------------------------------------------//

surfaceScalarField phicForces
(
    (fvc::interpolate(rAUc * explMomExchField / rhoc) & mesh.Sf())
  + rAUcf * (g & mesh.Sf())

    // Alternative (Ishii model):
    // + alphacf * rAUcf * (g & mesh.Sf())
);

//---------------------------------------------------------------------------//
// Momentum predictor
//---------------------------------------------------------------------------//

if (pimple.momentumPredictor())
{
    solve
    (
        UcEqn
     ==
        fvc::reconstruct
        (
            phicForces / rAUcf
          - fvc::snGrad(p) * mesh.magSf()

            // Alternative (Ishii model):
            // phicForces / rAUcf
            // - alphacf * fvc::snGrad(p) * mesh.magSf()
        )
    );
}