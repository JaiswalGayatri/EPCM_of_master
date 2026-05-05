/*---------------------------------------------------------------------------*\

Author
    Jeroen Hofman <j.hofman@tue.nl/jrn.hofman@gmail.com>

Class
    PressureGradientForce

Description
    Pressure gradient force applied to particles according to the Ishii
    formulation of particle motion in multiphase systems.

\*---------------------------------------------------------------------------*/
#ifndef PRESSUREGRADIENTFORCE_H
#define PRESSUREGRADIENTFORCE_H

#include "force.H"
#include "customInterpolation.H"

namespace MPC
{
class Particle;
class ExtractedMeshData;
class ParticleMeshField;

// Fluid pressure gradient force as applied to particles
class PressureGradientForce : public Force
{
private:
    double m_particleVolume;
    double m_fluidDensity;

    volScalarField& m_fluidPressure;
    std::shared_ptr<ParticleMeshField> m_fluidPressureGradient;
public:
    PressureGradientForce( double particleVolume, double fluidDensity, volScalarField& fluidPressure, std::shared_ptr<ExtractedMeshData> mesh, Foam::fvMesh& ofMesh );

    void UpdateFields();
    virtual Foam::vector GetForce( Particle& particle ) const override;
};

}
#endif // PRESSUREGRADIENTFORCE_H
