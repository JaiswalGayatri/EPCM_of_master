/*---------------------------------------------------------------------------*\
Author
    Jeroen Hofman

Class
    AlphaField

Description
    Handles the void fraction field (alpha) and its coupling to OpenFOAM fields.
\*---------------------------------------------------------------------------*/

#ifndef ALPHAFIELD_H
#define ALPHAFIELD_H

//---------------------------------------------------------------------------//
// Includes
//---------------------------------------------------------------------------//

#include <memory>

#include "fvCFD.H"
#include "particleCloud.H"
#include "mapping.H"

//---------------------------------------------------------------------------//
// Namespace
//---------------------------------------------------------------------------//

namespace MPC
{

// Forward declarations
class Particle;
class ExtractedMeshData;

//---------------------------------------------------------------------------//
// Class definition
//---------------------------------------------------------------------------//

class AlphaField
{
private:

    // Mesh data
    std::shared_ptr<ExtractedMeshData> m_mesh;

    // Parameters
    double      m_particleVolume{0.0};
    std::string m_weightingTechnique;
    double      m_alphaMin;

    // OpenFOAM fields
    volScalarField&     m_alphaField;
    surfaceScalarField& m_alphaFaceField;
    surfaceScalarField& m_alphaphicField;
    surfaceScalarField& m_phicField;
    volScalarField&     m_alphaNN;

    // Mapping algorithms
    std::shared_ptr<MappingAlgorithm<scalar>> m_mappingAlgorithm;
    std::shared_ptr<MappingAlgorithm<scalar>> m_alphaNNMappingAlgorithm;

    // Internal helpers
    void Correct();
    void AddParticle(Particle& particle);

public:

    // Constructor
    AlphaField
    (
        std::shared_ptr<ExtractedMeshData> mesh,
        double alphaMin,
        std::string technique,
        volScalarField& alphaField,
        surfaceScalarField& alphaFaceField,
        surfaceScalarField& alphaphicField,
        surfaceScalarField& phicField,
        volScalarField& alphaNN
    );

    // Reset fields
    void Reset();

    // Update field from particle list
    void UpdateField(ParticleList pList);

    // Accessor
    const volScalarField& GetField() const
    {
        return m_alphaField;
    }

    // Setter
    void SetParticleVolume(double volume)
    {
        m_particleVolume = volume;
    }
};

//---------------------------------------------------------------------------//

} // namespace MPC

#endif // ALPHAFIELD_H