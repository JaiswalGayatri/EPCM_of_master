#ifndef PARTICLETENSORFIELDS_H
#define PARTICLETENSORFIELDS_H

#include "fvCFD.H"
#include <memory>

#include "particleCloud.H"

namespace MPC
{

class ParticleTensorFields
{
private:
    std::shared_ptr<volTensorField> m_G;
    std::shared_ptr<volTensorField> m_C;

    std::shared_ptr<volScalarField> m_cellCount;
    std::shared_ptr<volVectorField> m_comPos; // center-of-mass position
    std::shared_ptr<volVectorField> m_comVel; // center-of-mass velocity

    std::shared_ptr<volTensorField> m_gradPartVel; // grad(V_p) estimate
    std::shared_ptr<volTensorField> m_D; // Deformation tensor estimate

    void CalculateCenterOfMassFields( const ParticleList& particleList );
    void CalculateTensorFields( const ParticleList& particleList );
    void EstimateParticleVelocityGradient();

public:
    ParticleTensorFields( Foam::fvMesh& mesh );

    void Reset();
    void UpdateFields( const ParticleList& particleList );

    std::shared_ptr<volTensorField> GetD(){ return m_D; }
    std::shared_ptr<volVectorField> GetcomVel(){ return m_comVel; } // by VV
};

}
#endif // PARTICLETENSORFIELDS_H
