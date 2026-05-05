// BF 01.03.2016
// Particle viscosity calculation

#ifndef PARTICLEVISCOSITYFORCE_H
#define PARTICLEVISCOSITYFORCE_H

#include "fvCFD.H"

#include "force.H"
#include "customInterpolation.H"
#include "pointParticle.H"
#include "particleCloud.H"

#include "particleTensorFields.H"

#include "mapping.H"  //VV

#include <memory>


namespace MPC
{

class ParticleMeshField;

typedef std::vector< std::shared_ptr<Particle> > ParticleList;

// BF 01.03.2016 Inherit from the Force class
class ParticleViscosityForce : public Force
{
private:
    // class with particle tensor fields, such as G, C etc.
    std::shared_ptr<ParticleTensorFields> m_tensorFields;
    std::shared_ptr<ParticleTensorFields> m_volVectorField; // by VV

    std::shared_ptr<volScalarField> m_ViscWeightingField; // VV weights for field normalization
    std::shared_ptr<MappingAlgorithm<scalar> > m_ViscWeightingMappingAlgorithm; //VV

    // for viscus tensors VV
    std::shared_ptr<ParticleMeshField> m_particleviscFaceXX;
    std::shared_ptr<ParticleMeshField> m_particleviscFaceXY;
    std::shared_ptr<ParticleMeshField> m_particleviscFaceXZ;

    std::shared_ptr<ParticleMeshField> m_particleviscFaceYX;
    std::shared_ptr<ParticleMeshField> m_particleviscFaceYY;
    std::shared_ptr<ParticleMeshField> m_particleviscFaceYZ;

    std::shared_ptr<ParticleMeshField> m_particleviscFaceZX;
    std::shared_ptr<ParticleMeshField> m_particleviscFaceZY;
    std::shared_ptr<ParticleMeshField> m_particleviscFaceZZ;

    std::shared_ptr< Interpolation<Foam::vector> > m_UpInterp;

    // BF 01.03.2016
    // Variables associated with the particles
    double m_e;                                 // restitution coefficient --> in the particleViscosity bracket of forces bracket in particleProperties
    Foam::dimensionedScalar m_particleDensity;
    Foam::dimensionedScalar m_particleDiameter;
    Foam::dimensionedScalar m_particleMass;
    Foam::dimensionedScalar m_deltaT;  // by VV
 //   double m_deltaT;                            // ?
    double m_epsilonMax;                        // ?

    volScalarField& m_alpha; // void fraction field
    std::shared_ptr<volScalarField> m_granT; // granular temperature field
    std::shared_ptr<ExtractedMeshData> m_mesh;

    std::shared_ptr<volScalarField> m_g0; // radial distribution function field
    std::shared_ptr<volScalarField> m_particleCellCount; // # particles in cell field
    std::shared_ptr<volScalarField> m_bulkVisc; // bulk viscosity
    std::shared_ptr<volScalarField> m_shearVisc; // shear viscosity

    std::shared_ptr<volScalarField> m_lamdadiss; // bulk viscosity
  //  std::shared_ptr<volScalarField> m_K1; // bulk viscosity
  //  std::shared_ptr<volScalarField> m_K2; // bulk viscosity
  //  std::shared_ptr<volScalarField> m_K3; // bulk viscosity
  // std::shared_ptr<volScalarField> m_K4; // bulk viscosity

    std::shared_ptr<volTensorField> m_viscousStress; // 'sigma'
    std::shared_ptr<volVectorField> m_viscousForce; // \int_V \nabla \cdot \sigma dV

    std::shared_ptr< Interpolation<Foam::vector> > m_viscForceInterp; // interpolator for viscuous force
    std::shared_ptr< Interpolation<scalar> > m_alphaInterp; // interpolation for void fraction field

    void UpdateBulkViscosity( volScalarField& eps );
    void UpdateShearViscosity( volScalarField& eps );

    void Updatelamdadiss( volScalarField& eps ); // dissipation p-p by VV

    void ComputeIntDivergenceOfStress(); // Compute viscous force from viscous stress
 public:

    // Constructor
    ParticleViscosityForce( Foam::fvMesh& ofMesh, std::shared_ptr<ExtractedMeshData> mesh, double e, double particleDensity, double particleDiameter, double particleMass,
                            double deltaT,
                            double epsilonMax, volScalarField& alpha, std::shared_ptr<volScalarField> granT, std::string interpolationMethod );

    virtual Foam::vector GetForce( Particle& particle ) const final;
    virtual ~ParticleViscosityForce(){}
    virtual Foam::vector CorrectVelocity( std::shared_ptr<Particle> particle );
   // virtual Foam::vector CorrectVelocitylamda( std::shared_ptr<Particle> particle ); // VV
    virtual void UpdateFields( ParticleList& particleList );

};

}

#endif // PARTICLEVISCOSITYFORCE_H
