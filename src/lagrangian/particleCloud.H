/*---------------------------------------------------------------------------*\

Author
    Jeroen Hofman <j.hofman@tue.nl/jrn.hofman@gmail.com>

Class
    ParticleCloud

Description
    Class containing all particle cloud information, such as a list of particles.

\*---------------------------------------------------------------------------*/

#ifndef PARTICLECLOUD_H
#define PARTICLECLOUD_H

#include <vector>
#include <stdio.h>

#include <memory>

#include "fvCFD.H"
#include "pointParticle.H"
#include "fluidProperties.H"

namespace MPC
{

// BF 21.01.2016 Forward declaration of classes
// Need to know that the name of the class is a type but do not need to know
// the structure of the class.
// Most useful if a class contains a member that is a pointer to another class.
// For example this class contains member functions that are pointers to
// instances of the class variables MomentumExchangeField, Force, DragForce
// and WallContactForce
class ExtractedMeshData;
class Particle;
class WallContactForce;
class AlphaField;
class Force;
class MomentumExchangeField;
class PressureGradientForce;
class DragForce;
class ParticlePressureGradientForce;
class ParticleVelocityField;
class ParticleViscosityForce;

// BF 08.02.2016 Need to clarify why this is here
typedef std::vector< std::shared_ptr<Particle> > ParticleList;

class ParticleCloud
{
private:

    std::string m_partPosFile;
    std::string m_partVelFile;
    size_t m_numParticles;                  // Store the number of particles read in for the program

    const Foam::Time& m_runTime;
    std::shared_ptr<WallContactForce> m_wallContactForce;
    std::string m_injectionMethod;
    std::shared_ptr<ParticleProperties> m_particleProperties;
    std::vector< std::shared_ptr<Particle> > m_particleList;
    std::shared_ptr<ExtractedMeshData> m_extractedMeshData;

    std::vector< std::shared_ptr<Force> > m_forceList;
    bool  m_applyInitialGravity;

    // BF 08.02.2016 Shared pointers to other instances of the classes.
    std::shared_ptr<PressureGradientForce> m_presGradForce;
    std::shared_ptr<DragForce> m_dragForce;
    std::shared_ptr<Force> m_partPresGradForce;
    std::shared_ptr<ParticleViscosityForce> m_partViscForce;

public:

    ParticleCloud( Foam::fvMesh& ofMesh, const IOdictionary& particleProperties, const Foam::Time& runTime, std::shared_ptr<ExtractedMeshData> mesh,
                   volScalarField& alphaField, volScalarField& alphaNN,
                   volVectorField& ucField, volScalarField& fluidPressure,
                   volScalarField& partP, volVectorField& gradPartP, volVectorField& uP, std::shared_ptr<volScalarField> granT,
                   std::shared_ptr<FluidProperties> fluidProperties,
                   std::shared_ptr<MomentumExchangeField> momentumExchangeField);

    // BF 07.03.2016 Why is this std::chared_ptr<Particle> part?
    // Particle is a class type and stored at pointParticle.c
    void AddParticle( std::shared_ptr<Particle> part );
    void Advance( double deltaT,
                  std::shared_ptr<AlphaField> alphaField,
                  std::shared_ptr<ParticleVelocityField> UpField );

    // BF 07.03.2016 Update the volume fraction field and the particle velocity field
    void UpdateFields( std::shared_ptr<AlphaField> alphaField,
                  std::shared_ptr<ParticleVelocityField> UpField,
                       bool updateParticlePressure );
    void InjectParticles(std::shared_ptr<AlphaField> alphaField, Foam::dictionary& wallDict);

    size_t Size() const{ return m_particleList.size(); }
    const Particle& GetParticle( size_t indx ) const{ return *m_particleList[indx]; }
    const ParticleList& GetParticleList() const{ return m_particleList; }
    std::shared_ptr<ParticleProperties> GetParticleProperties() const{ return m_particleProperties; }
};

}

#endif // PARTICLECLOUD_H
