//---------------------------------------------------------------------------//
// Momentum equation
//---------------------------------------------------------------------------//

fvVectorMatrix UcEqn
(
    // Transient and convection terms
    fvm::ddt(alphac, Uc)
  + fvm::div(alphaPhic, Uc)
  - fvm::Sp(fvc::ddt(alphac) + fvc::div(alphaPhic), Uc)

    // Turbulent stress divergence
  + continuousPhaseTurbulence->divDevRhoReff(Uc)
);

// Relaxation
UcEqn.relax();

//---------------------------------------------------------------------------//
// Auxiliary fields
//---------------------------------------------------------------------------//

volScalarField rAUc(1.0 / UcEqn.A());
surfaceScalarField rAUcf("rAUcf", fvc::interpolate(rAUc));

//---------------------------------------------------------------------------//
// External forces (gravity)
//---------------------------------------------------------------------------//

surfaceScalarField phicForces
(
    alphacf * rAUcf * (g & mesh.Sf())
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
          - alphacf * fvc::snGrad(p) * mesh.magSf()
        )
    );
}