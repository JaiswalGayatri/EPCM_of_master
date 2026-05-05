/*---------------------------------------------------------------------------*\

Author
    Jeroen Hofman <j.hofman@tue.nl/jrn.hofman@gmail.com>

Class
    ParticleVelocityField

Description
    Calculates quantities related to average particle velocity per fluid cell.

\*---------------------------------------------------------------------------*/

#ifndef PARTICLEVELOCITYFIELD_H
#define PARTICLEVELOCITYFIELD_H

#include "fvCFD.H"
#include "pointParticle.H"          // Point particle header file
#include "mapping.H"                // Need the mapping of the particles to the updated grid

#include <memory>

namespace MPC
{

typedef std::vector< std::shared_ptr<Particle> > ParticleList;

class ParticleVelocityField
{
private:

    // BF 27.01.2016 Variables passed to the constructor
    bool m_fixGranT;
    std::string m_weightingTechnique;
    volVectorField& m_UpField;
    volVectorField& m_UppField; // by VV
  //  volVectorField& m_Up; // VV

    std::shared_ptr<volScalarField> m_UpSquaredField; // field of u_p&u_p
    std::shared_ptr<volScalarField> m_UpWeightingField; // weights for field normalization
    std::shared_ptr<volScalarField> m_granularTemperature;

    std::shared_ptr<volScalarField> m_cellCount; //VV
    std::shared_ptr<volVectorField> m_comVel; // center-of-mass position VV

  //  std::shared_ptr<volScalarField> m_g0; // radial distribution function field VV

    std::shared_ptr<MappingAlgorithm<Foam::vector> > m_UpMappingAlgorithm; 
    std::shared_ptr<MappingAlgorithm<scalar> > m_UpSquaredMappingAlgorithm;
    std::shared_ptr<MappingAlgorithm<scalar> > m_UpWeightingMappingAlgorithm;
public:

    // BF 27.01.2016 Constructor for the ParticleVelocityField
    ParticleVelocityField(Foam::fvMesh& ofMesh, std::shared_ptr<ExtractedMeshData> mesh,
                           std::string weightingTechnique,
                           volVectorField& Up,
                          bool fixGranT);
    void Reset();
    void UpdateField( ParticleList& particleList );

    std::shared_ptr<volScalarField> GetGranularTemperature(){ return m_granularTemperature; }
};

}
#endif // PARTICLEVELOCITYFIELD_H
