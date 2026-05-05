#include "pressureGradientForce.H"

#include "pointParticle.H"
#include "extractedMeshData.H"
#include "particleMeshField.H"



namespace MPC
{

PressureGradientForce::PressureGradientForce( double particleVolume, double fluidDensity
                                              , volScalarField& fluidPressure, std::shared_ptr<ExtractedMeshData> mesh,
                                              Foam::fvMesh& ofMesh)
    :   Force("PressureGradient")
    ,   m_particleVolume(particleVolume)
    ,   m_fluidDensity(fluidDensity)
    ,   m_fluidPressure(fluidPressure)
{

    Info << "LAGRANGIAN: Adding fluid pressure gradient force according to gradient calculation on the cell faces. " << endl;
    m_fluidPressureGradient = std::make_shared<ParticleMeshField>(ofMesh,mesh,"fluidPressure");
    UpdateFields();
}

void PressureGradientForce::UpdateFields()
{
    for( int cell=0; cell<m_fluidPressure.internalField().size(); cell++ )
        m_fluidPressureGradient->SetCellCenterValue(cell,m_fluidPressure[cell]);
    // Fluid pressure gradient is determined on the cell faces
    m_fluidPressureGradient->ComputeFaceGradients();

   // Info << "LAGRANGIAN vikrant: " << m_fluidPressure  << endl;
}

Foam::vector PressureGradientForce::GetForce( Particle& particle ) const
{
    // local gradient applied to particles is calculated from interpolation from the gradient
    // from cell faces, done in UpdateFields()
    // Originally we calculated the gradient field with fvc::grad(p) in the cell nodes, using OpenFOAMs internal
    // gradient calculation via a colocated grid, but interpolating this to particle positions gives strange checkerboard
    // results and is hence not very suitable, so we choose to do staggered grid implementation here.
    auto localGradP = m_fluidPressureGradient->GetLocalGradient(particle.GetPosition());

    Foam::vector g = Foam::vector::zero; // VV
          g = {0.,0.,-9.81}; //VV

    // Pressure in OF is kinematic pressure, so multiply by density to get the 'real' pressure!
          // For model A, Ishii
   //return -m_particleVolume*m_fluidDensity*localGradP;
          // For model B, JAckson ( virtallu added force in oressure gradient function but this is not force due to pressure gradient)
   return -m_particleVolume*m_fluidDensity*g;



}

}
