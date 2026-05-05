#include "particleVelocityFields.H"
#include "vectorUtils.H"

namespace MPC
{

//---------------------------------------------------------------------------//
// Constructor
//---------------------------------------------------------------------------//

ParticleVelocityField::ParticleVelocityField(
    Foam::fvMesh& ofMesh,
    std::shared_ptr<ExtractedMeshData> mesh,
    std::string weightingTechnique,
    volVectorField& Up,
    bool fixGranT)
:
    m_fixGranT(fixGranT),
    m_weightingTechnique(std::move(weightingTechnique)),
    m_UpField(Up),
    m_UppField(Up)
{
    // Weighting field
    m_UpWeightingField = std::make_shared<volScalarField>
    (
        IOobject("UpWeights", "0", ofMesh, IOobject::NO_READ, IOobject::NO_WRITE),
        ofMesh,
        0
    );

    // Velocity squared field
    m_UpSquaredField = std::make_shared<volScalarField>
    (
        IOobject("UpSquared", "0", ofMesh, IOobject::NO_READ, IOobject::NO_WRITE),
        ofMesh,
        dimensionedScalar("zero", dimensionSet(0,2,-2,0,0), 0)
    );

    // Granular temperature
    m_granularTemperature = std::make_shared<volScalarField>
    (
        IOobject("granularTemperature", "0", ofMesh, IOobject::NO_READ, IOobject::AUTO_WRITE),
        ofMesh,
        dimensionedScalar("zero", dimensionSet(0,2,-2,0,0), 0),
        zeroGradientFvPatchScalarField::typeName
    );

    // Mapping algorithm selection
    if (m_weightingTechnique == "nearestNeighbour")
    {
        Info << "LAGRANGIAN: Using nearest neighbor mapping\n";
        m_UpMappingAlgorithm           = std::make_shared<NearestNeighborMapping<Foam::vector>>(mesh);
        m_UpSquaredMappingAlgorithm    = std::make_shared<NearestNeighborMapping<scalar>>(mesh);
        m_UpWeightingMappingAlgorithm  = std::make_shared<NearestNeighborMapping<scalar>>(mesh);
    }
    else if (m_weightingTechnique == "inverseTrilinear")
    {
        Info << "LAGRANGIAN: Using inverse trilinear mapping\n";
        m_UpMappingAlgorithm           = std::make_shared<InverseTrilinearMapping<Foam::vector>>(mesh);
        m_UpSquaredMappingAlgorithm    = std::make_shared<InverseTrilinearMapping<scalar>>(mesh);
        m_UpWeightingMappingAlgorithm  = std::make_shared<InverseTrilinearMapping<scalar>>(mesh);
    }
    else
    {
        FatalErrorInFunction
            << "Unknown weighting technique: " << m_weightingTechnique << exit(FatalError);
    }

    if (m_fixGranT)
        Info << "LAGRANGIAN: Granular temperature fixed to 0.01\n";

    Reset();
}

//---------------------------------------------------------------------------//
// Update Field
//---------------------------------------------------------------------------//

void ParticleVelocityField::UpdateField(ParticleList& particleList)
{
    // Map particle data to fields
    for (const auto& particle : particleList)
    {
        const auto& vel = particle->GetVelocity();

        m_UpMappingAlgorithm->Map(*particle, m_UpField, vel);

        const scalar velSq = vel & vel;
        m_UpSquaredMappingAlgorithm->Map(*particle, *m_UpSquaredField, velSq);

        m_UpWeightingMappingAlgorithm->Map(*particle, *m_UpWeightingField, 1.0);
    }

    // Normalize velocity and squared velocity
    for (label idx = 0; idx < m_UpField.internalField().size(); ++idx)
    {
        const scalar w = (*m_UpWeightingField)[idx];

        if (w >= 2.0)
        {
            m_UpField[idx] /= w;
            (*m_UpSquaredField)[idx] /= (w - 1.0);
        }
    }

    // Fluctuating velocity (U')
    for (const auto& particle : particleList)
    {
        const size_t idx = particle->GetFluidCellIndex();
        const Foam::vector fluct = particle->GetVelocity() - m_UpField[idx];

        m_UpMappingAlgorithm->Map(*particle, m_UppField, fluct);
    }

    for (label idx = 0; idx < m_UppField.internalField().size(); ++idx)
    {
        const scalar w = (*m_UpWeightingField)[idx];

        if (w > 0.0)
        {
            m_UppField[idx] /= w;
        }
    }

    // Boundary corrections
    m_UpField.correctBoundaryConditions();
    m_UpSquaredField->correctBoundaryConditions();

    // Granular temperature
    if (!m_fixGranT)
    {
        *m_granularTemperature = (1.0 / 3.0) * (m_UppField & m_UppField);
    }
    else
    {
        *m_granularTemperature =
            dimensionedScalar("zero", dimensionSet(0,2,-2,0,0), 0.01);
    }

    // Numerical stability fixes
    for (label idx = 0; idx < m_granularTemperature->internalField().size(); ++idx)
    {
        scalar& gt = (*m_granularTemperature)[idx];

        if (gt < 0.0)
            gt = 0.0;

        if (gt == 0.0)
            gt = 1e-11;
    }

    m_granularTemperature->correctBoundaryConditions();
}

//---------------------------------------------------------------------------//
// Reset
//---------------------------------------------------------------------------//

void ParticleVelocityField::Reset()
{
    m_UpField = dimensionedVector
    (
        "zero",
        dimensionSet(0,1,-1,0,0),
        Foam::vector::zero
    );

    *m_UpWeightingField   = dimensionedScalar("zero", dimless, 0);
    *m_UpSquaredField     = dimensionedScalar("zero", dimensionSet(0,2,-2,0,0), 0);
    *m_granularTemperature = dimensionedScalar("zero", dimensionSet(0,2,-2,0,0), 0);
}

//---------------------------------------------------------------------------//

} // namespace MPC