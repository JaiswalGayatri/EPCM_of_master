#include "alphaField.H"

#include "extractedMeshData.H"
#include "pointParticle.H"

namespace MPC
{

//---------------------------------------------------------------------------//
// Constructor
//---------------------------------------------------------------------------//

AlphaField::AlphaField
(
    std::shared_ptr<ExtractedMeshData> mesh,
    double alphaMin,
    std::string technique,
    volScalarField& alphaField,
    surfaceScalarField& alphaFaceField,
    surfaceScalarField& alphaphicField,
    surfaceScalarField& phicField,
    volScalarField& alphaNN
)
:
    m_mesh(mesh),
    m_weightingTechnique(technique),
    m_alphaMin(alphaMin),
    m_alphaField(alphaField),
    m_alphaFaceField(alphaFaceField),
    m_alphaphicField(alphaphicField),
    m_phicField(phicField),
    m_alphaNN(alphaNN)
{
    // Select mapping algorithm
    if (m_weightingTechnique == "nearestNeighbour")
    {
        Info<< "LAGRANGIAN: Using nearest-neighbour mapping for alpha field" << endl;

        m_mappingAlgorithm =
            std::make_shared<NearestNeighborMapping<scalar>>(mesh);

        m_alphaNNMappingAlgorithm =
            std::make_shared<NearestNeighborMapping<scalar>>(mesh);
    }
    else if (m_weightingTechnique == "inverseTrilinear")
    {
        Info<< "LAGRANGIAN: Using inverse trilinear mapping for alpha field" << endl;

        m_mappingAlgorithm =
            std::make_shared<InverseTrilinearMapping<scalar>>(mesh);

        m_alphaNNMappingAlgorithm =
            std::make_shared<NearestNeighborMapping<scalar>>(mesh);
    }
    else
    {
        SeriousError
            << "LAGRANGIAN: Unknown alphaField weighting technique: "
            << m_weightingTechnique << endl;
    }

    Reset();
}

//---------------------------------------------------------------------------//
// Reset
//---------------------------------------------------------------------------//

void AlphaField::Reset()
{
    m_alphaField = 1.0;
    m_alphaNN    = 1.0;
}

//---------------------------------------------------------------------------//
// Add particle contribution
//---------------------------------------------------------------------------//

void AlphaField::AddParticle(Particle& particle)
{
    const scalar weight = -m_particleVolume / m_mesh->GetCellVolume();

    m_mappingAlgorithm->Map(particle, m_alphaField, weight);
    m_alphaNNMappingAlgorithm->Map(particle, m_alphaNN, weight);
}

//---------------------------------------------------------------------------//
// Enforce bounds
//---------------------------------------------------------------------------//

void AlphaField::Correct()
{
    Info<< "LAGRANGIAN: Enforcing alpha >= " << m_alphaMin << endl;

    for (scalar& alpha : m_alphaField)
    {
        alpha = max(alpha, m_alphaMin);
    }

    m_alphaField.correctBoundaryConditions();
    m_alphaNN.correctBoundaryConditions();
}

//---------------------------------------------------------------------------//
// Update field from particle list
//---------------------------------------------------------------------------//

void AlphaField::UpdateField(ParticleList pList)
{
    for (auto& particle : pList)
    {
        AddParticle(*particle);
    }

    Correct();

    // Update derived fields
    m_alphaFaceField = fvc::interpolate(m_alphaField);
    m_alphaphicField = m_alphaFaceField * m_phicField;

    m_alphaField.correctBoundaryConditions();
    m_alphaNN.correctBoundaryConditions();
}

//---------------------------------------------------------------------------//

} // namespace MPC