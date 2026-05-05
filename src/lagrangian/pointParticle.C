#include "pointParticle.H"
#include "force.H"
#include "gravity.H"
#include "vectorUtils.H"
#include "extractedMeshData.H"

#include <memory>

namespace MPC
{

// BF 20.01.2016 Constructor for the particle class
Particle::Particle( size_t id, double mass, bool applyGrav)
    : m_id(id)
    , m_mass(mass)
    , m_isStuck(false)
    , m_dragCoefficient(0)
{
    if( applyGrav )
    {
        // Initial forces are already present, like gravity, i.e. a(0) != 0
        m_acceleration = Foam::vector(0.,0.,0.);
        auto grav = std::make_shared<Gravity>(mass);
        m_acceleration = (1/mass) * grav->GetForce(*this);
    }
    else
        m_acceleration = {0.,0.,0.};
    m_prevIntermVel = {0.,0.,0.};
}

// BF 20.01.2016 Calculate the acceleration for the particle
void Particle::CalculateAcceleration( std::vector< std::shared_ptr<Force> > forceList )
{
    // For a sticking wall contact force particle positions are not updated anymore once
    // a wall is hit
    if( !m_isStuck )
    {
        m_acceleration = Foam::vector(0.,0.,0.);        // Initialise the acceleration variable
        // Only contains artifical forces
        for( auto force : forceList )
            m_acceleration += (1/m_mass) * force->GetForce(*this);
    }
}

}
