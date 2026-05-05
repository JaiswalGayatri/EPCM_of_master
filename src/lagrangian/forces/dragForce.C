#include "dragForce.H"

#include "alphaField.H"
#include "vectorUtils.H"
#include "pointParticle.H"
#include "momentumExchangeField.H"

namespace MPC
{

//---------------------------------------------------------------------------//
// Constructor
//---------------------------------------------------------------------------//

DragForce::DragForce(
    volScalarField& alphaField,
    volVectorField& ucField,
    std::shared_ptr<ParticleProperties> particleProperties,
    std::shared_ptr<FluidProperties> fluidProperties,
    std::shared_ptr<MomentumExchangeField> momentumExchangeField,
    bool fluid2ParticleCoupling,
    std::string interpolationTechnique,
    std::shared_ptr<ExtractedMeshData> mesh)
:
    Force("drag"),
    m_ucField(ucField),
    m_alphaField(alphaField),
    m_particleProperties(std::move(particleProperties)),
    m_fluidProperties(std::move(fluidProperties)),
    m_momentumExchangeField(std::move(momentumExchangeField)),
    m_fluid2ParticleCoupling(fluid2ParticleCoupling),
    m_interpolationTechnique(std::move(interpolationTechnique))
{
    Info << "LAGRANGIAN: Adding drag force with interpolation: "
         << m_interpolationTechnique << endl;

    if (m_interpolationTechnique == "nearestNeighbour")
    {
        m_ucInterp    = std::make_shared<NearestNeighbourInterpolation<Foam::vector>>(mesh, ucField, true);
        m_alphaInterp = std::make_shared<NearestNeighbourInterpolation<scalar>>(mesh, alphaField, false);
    }
    else if (m_interpolationTechnique == "trilinear")
    {
        m_ucInterp    = std::make_shared<TriLinearInterpolation<Foam::vector>>(mesh, ucField, true);
        m_alphaInterp = std::make_shared<TriLinearInterpolation<scalar>>(mesh, alphaField, false);
    }
    else if (m_interpolationTechnique == "cellPoint")
    {
        m_ucInterp    = std::make_shared<CellPointInterpolation<Foam::vector>>(mesh, ucField, true);
        m_alphaInterp = std::make_shared<CellPointInterpolation<scalar>>(mesh, alphaField, false);
    }
    else
    {
        FatalErrorInFunction
            << "Unknown interpolation technique: " << m_interpolationTechnique
            << exit(FatalError);
    }

    UpdateFields();
}

//---------------------------------------------------------------------------//
// Update interpolators
//---------------------------------------------------------------------------//

void DragForce::UpdateFields()
{
    m_ucInterp->updateField();
    m_alphaInterp->updateField();
}

//---------------------------------------------------------------------------//
// Drag Force Calculation
//---------------------------------------------------------------------------//

Foam::vector DragForce::GetForce(Particle& particle) const
{
    const label cellIdx = particle.GetFluidCellIndex();
    const auto& vel = particle.GetVelocity();
    const auto& pos = particle.GetPosition();

    const Foam::vector uCellFluid = m_ucField.internalField()[cellIdx];
    const Foam::vector uLocalFluid = m_ucInterp->interpolate(pos);

    const scalar relVelNorm = mag(uLocalFluid - vel);
    const scalar voidFraction = m_alphaInterp->interpolate(pos);
    const scalar solidFraction = 1.0 - voidFraction;

    const scalar Re =
        voidFraction *
        m_particleProperties->diameter *
        relVelNorm *
        m_fluidProperties->density /
        m_fluidProperties->viscosity;

    scalar beta = 0.0;

    if (Re > 0.0)
    {
        beta = ComputeDragCoefficient(voidFraction, Re);
    }

    // Jackson formulation (no pressure gradient contribution)
    scalar betaForce =
        m_particleProperties->volume /
        (solidFraction * voidFraction) * beta;

    // Momentum exchange (fluid coupling)
    m_momentumExchangeField->AddExchangeTerm(
        particle, betaForce, vel, uCellFluid, uLocalFluid
    );

    if (!m_fluid2ParticleCoupling)
    {
        betaForce = 0.0;
    }

    particle.SetDragCoefficient(betaForce);

    return betaForce * uLocalFluid;
}

//---------------------------------------------------------------------------//
// Ergun-Wen-Yu Drag Model
//---------------------------------------------------------------------------//

double ErgunWenYuDragForce::ComputeDragCoefficient(
    double voidFraction,
    double Re) const
{
    const double solidFraction = 1.0 - voidFraction;

    double F = 0.0;

    if (voidFraction >= 0.8)
    {
        double Cd = (Re < 1000.0)
            ? 24.0 * (1.0 + 0.15 * std::pow(Re, 0.687)) / Re
            : 0.44;

        F = 0.75 * Cd * Re * solidFraction * std::pow(voidFraction, -2.65);
    }
    else
    {
        F =
            150.0 * solidFraction * solidFraction / voidFraction +
            1.75 * solidFraction * Re / voidFraction;
    }

    return F * m_fluidProperties->viscosity /
           (m_particleProperties->diameter * m_particleProperties->diameter);
}

//---------------------------------------------------------------------------//
// Beetstra Drag Model
//---------------------------------------------------------------------------//

double BeetstraDragForce::ComputeDragCoefficient(
    double voidFraction,
    double Re) const
{
    const double solidFraction = 1.0 - voidFraction;

    const double G =
        10.0 * solidFraction / std::pow(voidFraction, 3) +
        voidFraction * (1.0 + 1.5 * std::sqrt(solidFraction)) +
        0.413 * Re / (24.0 * std::pow(voidFraction, 3)) *
        (
            1.0 / voidFraction +
            3.0 * voidFraction * solidFraction +
            8.4 * std::pow(Re, -0.343)
        ) /
        (
            1.0 + std::pow(10.0, 3.0 * solidFraction) *
            std::pow(Re, 2.0 * voidFraction - 2.5)
        );

    return
        G * 18.0 * voidFraction * solidFraction *
        m_fluidProperties->viscosity /
        (m_particleProperties->diameter * m_particleProperties->diameter);
}

//---------------------------------------------------------------------------//
// Rod DPM Drag Model (placeholder)
//---------------------------------------------------------------------------//

double rodDPMDragForce::ComputeDragCoefficient(
    double /*voidFraction*/,
    double /*Re*/) const
{
    return 0.0;
}

//---------------------------------------------------------------------------//

} // namespace MPC