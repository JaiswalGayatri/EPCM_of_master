#include "particleTensorFields.H"

namespace MPC
{

//---------------------------------------------------------------------------//
// Constructor
//---------------------------------------------------------------------------//

ParticleTensorFields::ParticleTensorFields(Foam::fvMesh& mesh)
{
    m_cellCount = std::make_shared<volScalarField>
    (
        IOobject
        (
            "particlesInCellCount",
            mesh.time().timeName(),
            mesh,
            IOobject::NO_READ,
            IOobject::AUTO_WRITE
        ),
        mesh,
        0.0
    );

    m_comPos = std::make_shared<volVectorField>
    (
        IOobject
        (
            "centerOfMassPosition",
            mesh.time().timeName(),
            mesh,
            IOobject::NO_READ,
            IOobject::AUTO_WRITE
        ),
        mesh,
        dimensionedVector("zero", dimensionSet(0,1,0,0,0), Foam::vector::zero)
    );

    m_comVel = std::make_shared<volVectorField>
    (
        IOobject
        (
            "centerOfMassVelocity",
            mesh.time().timeName(),
            mesh,
            IOobject::NO_READ,
            IOobject::AUTO_WRITE
        ),
        mesh,
        dimensionedVector("zero", dimensionSet(0,1,-1,0,0), Foam::vector::zero)
    );

    m_G = std::make_shared<volTensorField>
    (
        IOobject("G", mesh.time().timeName(), mesh, IOobject::NO_READ, IOobject::AUTO_WRITE),
        mesh,
        dimensionedTensor("zero", dimensionSet(0,2,0,0,0), pTraits<tensor>::zero),
        zeroGradientFvPatchTensorField::typeName
    );

    m_C = std::make_shared<volTensorField>
    (
        IOobject("C", mesh.time().timeName(), mesh, IOobject::NO_READ, IOobject::AUTO_WRITE),
        mesh,
        dimensionedTensor("zero", dimensionSet(0,2,-1,0,0), pTraits<tensor>::zero),
        zeroGradientFvPatchTensorField::typeName
    );

    m_gradPartVel = std::make_shared<volTensorField>
    (
        IOobject("gradPartVel", mesh.time().timeName(), mesh, IOobject::NO_READ, IOobject::AUTO_WRITE),
        mesh,
        dimensionedTensor("zero", dimensionSet(0,0,-1,0,0), pTraits<tensor>::zero)
    );

    m_D = std::make_shared<volTensorField>
    (
        IOobject("D", mesh.time().timeName(), mesh, IOobject::NO_READ, IOobject::AUTO_WRITE),
        mesh,
        dimensionedTensor("zero", dimensionSet(0,0,-1,0,0), pTraits<tensor>::zero)
    );
}

//---------------------------------------------------------------------------//
// Reset Fields
//---------------------------------------------------------------------------//

void ParticleTensorFields::Reset()
{
    *m_cellCount = 0.0;

    *m_comPos = dimensionedVector("zero", dimensionSet(0,1,0,0,0), Foam::vector::zero);
    *m_comVel = dimensionedVector("zero", dimensionSet(0,1,-1,0,0), Foam::vector::zero);

    *m_G = dimensionedTensor("zero", dimensionSet(0,2,0,0,0), pTraits<tensor>::zero);
    *m_C = dimensionedTensor("zero", dimensionSet(0,2,-1,0,0), pTraits<tensor>::zero);

    *m_gradPartVel = dimensionedTensor("zero", dimensionSet(0,0,-1,0,0), pTraits<tensor>::zero);
    *m_D = dimensionedTensor("zero", dimensionSet(0,0,-1,0,0), pTraits<tensor>::zero);
}

//---------------------------------------------------------------------------//
// Center of Mass Calculation
//---------------------------------------------------------------------------//

void ParticleTensorFields::CalculateCenterOfMassFields(const ParticleList& particleList)
{
    *m_cellCount = 0.0;

    // Accumulate sums
    for (const auto& particle : particleList)
    {
        const size_t idx = particle->GetFluidCellIndex();

        (*m_cellCount)[idx]++;
        (*m_comPos)[idx] += particle->GetPosition();
        (*m_comVel)[idx] += particle->GetVelocity();
    }

    // Compute averages
    for (const auto& particle : particleList)
    {
        const size_t idx = particle->GetFluidCellIndex();

        if ((*m_cellCount)[idx] > 0)
        {
            (*m_comPos)[idx] /= (*m_cellCount)[idx];
            (*m_comVel)[idx] /= (*m_cellCount)[idx];
        }
    }
}

//---------------------------------------------------------------------------//
// Tensor Fields Calculation
//---------------------------------------------------------------------------//

void ParticleTensorFields::CalculateTensorFields(const ParticleList& particleList)
{
    for (const auto& particle : particleList)
    {
        const size_t idx = particle->GetFluidCellIndex();

        const Foam::vector deltaPos = particle->GetPosition() - (*m_comPos)[idx];
        const Foam::vector deltaVel = particle->GetVelocity() - (*m_comVel)[idx];

        (*m_G)[idx] += Foam::tensor::I * 1e-19 + deltaPos * deltaPos;
        (*m_C)[idx] += deltaPos * deltaVel;
    }

    for (label idx = 0; idx < m_C->size(); ++idx)
    {
        if ((*m_cellCount)[idx] >= 15)
        {
            (*m_G)[idx] /= (*m_cellCount)[idx];
            (*m_C)[idx] /= (*m_cellCount)[idx];
        }
        else
        {
            (*m_G)[idx] = Foam::tensor::I;      // Ensure invertibility
            (*m_C)[idx] = Foam::tensor::zero;
        }
    }

    m_G->correctBoundaryConditions();
    m_C->correctBoundaryConditions();
}

//---------------------------------------------------------------------------//
// Velocity Gradient Estimation
//---------------------------------------------------------------------------//

void ParticleTensorFields::EstimateParticleVelocityGradient()
{
    for (label idx = 0; idx < m_G->size(); ++idx)
    {
        if ((*m_cellCount)[idx] > 15 && det((*m_G)[idx]) > 1e-20)
        {
            (*m_gradPartVel)[idx] = inv((*m_G)[idx]) & (*m_C)[idx];
        }
        else
        {
            (*m_gradPartVel)[idx] =
                (0.0 * (*m_G)[idx]) & (*m_C)[idx];
        }
    }

    m_gradPartVel->correctBoundaryConditions();

    *m_D = 0.5 * ((*m_gradPartVel) + m_gradPartVel->T());
}

//---------------------------------------------------------------------------//
// Full Update Pipeline
//---------------------------------------------------------------------------//

void ParticleTensorFields::UpdateFields(const ParticleList& particleList)
{
    Reset();
    CalculateCenterOfMassFields(particleList);
    CalculateTensorFields(particleList);
    EstimateParticleVelocityGradient();
}

//---------------------------------------------------------------------------//

} // namespace MPC