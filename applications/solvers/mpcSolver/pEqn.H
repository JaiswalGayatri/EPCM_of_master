//---------------------------------------------------------------------------//
// Pressure equation (adapted from DPMFoam)
//---------------------------------------------------------------------------//

{
    // Momentum predictor contribution
    volVectorField HbyA("HbyA", rAUc * UcEqn.H());

    // Face flux without pressure contribution
    surfaceScalarField phiHbyA
    (
        "phiHbyA",
        (
            (fvc::interpolate(HbyA) & mesh.Sf())
          + alphacf * rAUcf * fvc::ddtCorr(Uc, phic)
          + phicForces
        )
    );

    // Update pressure boundary conditions for flux consistency
    setSnGrad<fixedFluxPressureFvPatchScalarField>
    (
        p.boundaryField(),
        (
            phiHbyA.boundaryField()
          - (mesh.Sf().boundaryField() & Uc.boundaryField())
        )
       /(mesh.magSf().boundaryField() * rAUcf.boundaryField())

        // Alternative (Ishii model):
        // /(mesh.magSf().boundaryField()
        //   * rAUcf.boundaryField()
        //   * alphac.boundaryField())
    );

    //---------------------------------------------------------------------------//
    // Non-orthogonal pressure correction loop
    //---------------------------------------------------------------------------//

    while (pimple.correctNonOrthogonal())
    {
        fvScalarMatrix pEqn
        (
            // Jackson model
            fvm::laplacian(alphacf * rAUcf, p)

            // Alternative (Ishii model):
            // fvm::laplacian(alphacf * alphacf * rAUcf, p)

         ==
            fvc::ddt(alphac)
          + fvc::div(alphacf * phiHbyA)
        );

        // Reference pressure
        pEqn.setReference(pRefCell, pRefValue);

        // Solve pressure equation
        pEqn.solve(mesh.solver(p.select(pimple.finalInnerIter())));

        // Final correction
        if (pimple.finalNonOrthogonalIter())
        {
            // Update flux
            phic = phiHbyA - pEqn.flux() / alphacf;

            // Relax pressure
            p.relax();

            // Velocity correction
            Uc =
                HbyA
              + rAUc * fvc::reconstruct
                (
                    (phicForces - pEqn.flux() / alphacf) / rAUcf
                );

            Uc.correctBoundaryConditions();
        }
    }
}

//---------------------------------------------------------------------------//
// Continuity errors
//---------------------------------------------------------------------------//

#include "continuityErrs.H"