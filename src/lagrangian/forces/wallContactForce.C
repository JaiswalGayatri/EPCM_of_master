#include "pointParticle.H"
#include "wallContactForce.H"

#include "extractedMeshData.H"
#include "vectorUtils.H"

#include <map>

namespace MPC
{
WallContactForce::WallContactForce( std::shared_ptr<ExtractedMeshData> mesh, double diameter,
                                    bool particlesOnWallX, bool particlesOnWallY, bool particlesOnWallZ )
    :   m_mesh(mesh)
    ,   m_radius(0.5*diameter)
    ,   m_particlesOnWallX(particlesOnWallX)
    ,   m_particlesOnWallY(particlesOnWallY)
    ,   m_particlesOnWallZ(particlesOnWallZ)
{
    m_effMinX = m_mesh->GetXMin() + m_radius;
    m_effMaxX = m_mesh->GetXMax() - m_radius;
    m_effMinY = m_mesh->GetYMin() + m_radius;
    m_effMaxY = m_mesh->GetYMax() - m_radius;
    m_effMinZ = m_mesh->GetZMin() + m_radius;
    m_effMaxZ = m_mesh->GetZMax() - m_radius;

    if( particlesOnWallX )
    {
        Info << "LAGRANGIAN: Treating x-direction as symmetry direction, particles are allowed on the boundary faces" << endl;
        m_effMinX = m_mesh->GetXMin();
        m_effMaxX = m_mesh->GetXMax();
    }
    if( particlesOnWallY )
    {
        Info << "LAGRANGIAN: Treating y-direction as symmetry direction, particles are allowed on the boundary faces" << endl;
        m_effMinY = m_mesh->GetYMin();
        m_effMaxY = m_mesh->GetYMax();
     }
    if( particlesOnWallZ )
    {
        Info << "LAGRANGIAN: Treating z-direction as symmetry direction, particles are allowed on the boundary faces" << endl;
        m_effMinZ = m_mesh->GetZMin();
        m_effMaxZ = m_mesh->GetZMax();
    }
}


// BF 07.03.2016 Correct the interaction of the particles with the sticking wall
// Specify the wallInteraction type in particleProperties file under the sub-directory wallInteraction
bool StickingWallContactForce::Correct( std::shared_ptr<Particle> particle )
{
    auto& pos = particle->GetPosition();

    // BF 07.03.2016 Check if the particle has hit a wall
    bool hitWall = false;

    // Check the position of the particle
    if( pos[0] < m_effMinX )
    {
        pos[0] = m_effMinX;
        hitWall = true;
    }
    if( pos[0] > m_effMaxX )
    {
        pos[0] = m_effMaxX;
        hitWall = true;
    }
    if( pos[1] < m_effMinY )
    {
        pos[1] = m_effMinY;
        hitWall = true;
    }
    if( pos[1] > m_effMaxY )
    {
        pos[1] = m_effMaxY;
        hitWall = true;
    }
    if( pos[2] < m_effMinZ )
    {
        pos[2] = m_effMinZ;
        hitWall = true;
    }
    if( pos[2] > m_effMaxZ )
    {
        pos[2] = m_effMaxZ;
        hitWall = true;
    }

    // BF 07.03.2016 set the particle to be stuck to the wall
    // if hit wall then set velocity to zero and acceleration to zero
    // particle is then stuck to the wall.
    if( hitWall )
    {
        auto& vel = particle->GetVelocity();
        vel = {0.,0.,0.};
        auto& acc = particle->GetAcceleration();
        acc = {0.,0.,0.};

        // BF 07.03.2016 If stuck set the Boolean stuck variable
        particle->IsStuck();
    }

    // BF 07.03.2016 return variable if it has hit the wall.
    return hitWall;
}

HardSphereContactForce::HardSphereContactForce( std::shared_ptr<ExtractedMeshData> mesh, std::shared_ptr<ParticleProperties> particleProperties,
                                                double diameter, double deltaT, bool particlesOnWallX, bool particlesOnWallY, bool particlesOnWallZ )
        : WallContactForce(mesh,diameter,particlesOnWallX,particlesOnWallY,particlesOnWallZ), m_particleProperties(particleProperties), m_deltaT(deltaT)
{}

void HardSphereContactForce::DoFinalCheck( Foam::vector& pos )
{
    double epsilon = 1e-9;
    pos[0] = max(m_effMinX+epsilon,pos[0]);
    pos[0] = min(m_effMaxX-epsilon,pos[0]);
    pos[1] = max(m_effMinY+epsilon,pos[1]);
    pos[1] = min(m_effMaxY-epsilon,pos[1]);
    pos[2] = max(m_effMinZ+epsilon,pos[2]);
    pos[2] = min(m_effMaxZ-epsilon,pos[2]);
}

void HardSphereContactForce::CorrectVelocity( const Foam::vector& pos,
                                                      const Foam::vector& vel,
                                                      const Foam::vector& normal,
                                                      Foam::vector& velAfter)
{
    auto normalVelVec = (normal&vel) * normal;
    auto tangVelVec = vel - normalVelVec;
    auto normTangVelVec = mag(tangVelVec);
    auto tangUnitVec = normTangVelVec != 0 ? 1 / normTangVelVec * tangVelVec : tangVelVec;

    velAfter = - m_particleProperties->en * normalVelVec;

    double normFricCoeff =  m_particleProperties->mu0 * - ( 1 + m_particleProperties->en) * (normal&vel);
    double tangFricCoeff = 2. / 7. * ( 1 + m_particleProperties->beta0 ) * (tangUnitVec&vel);

    if( normFricCoeff >= tangFricCoeff )
        velAfter += tangVelVec - tangFricCoeff * tangUnitVec;
    else
        velAfter += tangVelVec - normFricCoeff * tangUnitVec;
}


void HardSphereContactForce::CorrectPosition( double tVelAfterCol,
                                                      const Foam::vector& velBeforeCol,
                                                      const Foam::vector& velAfterCol,
                                                      Foam::vector& pos)
{
    // the position was calculated with the velocity before the collision with the wall
    // however during the last part of the time-step the position should be updated
    // with the velocity after the collision, the correction is done below.
    pos += - tVelAfterCol * velBeforeCol + tVelAfterCol * velAfterCol;
}

void HardSphereContactForce::CorrectParticleTrajectory( const Foam::vector& wallNormal, Foam::vector& pos,
                                              Foam::vector& vel, double tVelAfterCol )
{
    Foam::vector velNew = {0., 0., 0.};
    CorrectVelocity(pos,vel,wallNormal,velNew);
    CorrectPosition(tVelAfterCol,vel,velNew,pos);
    vel = velNew;
}

// Corrects the particle trajectory and velocity according to the hard sphere model
// see Deen, N. G., Van Sint Annaland, M., Van der Hoef, M. a., & Kuipers, J. a M. (2007).
// Review of discrete particle modeling of fluidized beds. Chemical Engineering Science, 62(1-2), 28–44.
// This method creates a map of wall hit times to wall normals
// as one correction might not be enough, i.e. in one time-step a particle might
// hit up to 3 walls if it is in a corner of a rectangular mesh
bool HardSphereContactForce::Correct( std::shared_ptr<Particle> particle )
{
    // BF 07.03.2016, get the position and velocity of the particle of interest
    auto& pos = particle->GetPosition();
    auto& vel = particle->GetVelocity();

    Foam::vector normal = {0., 0., 0.};

    // map of wall hit times and wall normals
    std::map< double, Foam::vector > wallHitList;

    if( pos[0] < m_effMinX )
    {
        normal = {1.0, 0.0, 0.0};
        double tContact = m_deltaT - abs((m_effMinX - pos[0]) / vel[0]);
        wallHitList.insert( std::make_pair(tContact,normal) );
    }
    if( pos[0] > m_effMaxX )
    {
        normal = {-1.0, 0.0, 0.0};
        double tContact = m_deltaT - abs((-m_effMaxX + pos[0]) / vel[0]);
        wallHitList.insert( std::make_pair(tContact,normal) );
    }
    if( pos[1] < m_effMinY )
    {
        normal = {0.0, 1.0, 0.0};
        double tContact = m_deltaT - abs((m_effMinY - pos[1]) / vel[1]);
        wallHitList.insert( std::make_pair(tContact,normal) );
    }
    if( pos[1] > m_effMaxY )
    {
        normal = {0.0, -1.0, 0.0};
        double tContact = m_deltaT - abs((-m_effMaxY + pos[1]) / vel[1]);
        wallHitList.insert( std::make_pair(tContact,normal) );
    }
    if( pos[2] < m_effMinZ )
    {
        normal = {0.0, 0.0, 1.0};
        double tContact = m_deltaT - abs((m_effMinZ - pos[2]) / vel[2]);
        wallHitList.insert( std::make_pair(tContact,normal) );
    }
    if( pos[2] > m_effMaxZ )
    {
        normal = {0.0, 0.0, -1.0};
        double tContact = m_deltaT - abs((-m_effMaxZ + pos[2]) / vel[2]);
        wallHitList.insert( std::make_pair(tContact,normal) );
    }

    for( auto& wallHit: wallHitList )
        CorrectParticleTrajectory(wallHit.second,pos,vel,m_deltaT-wallHit.first);

    // Since a small error is made in calculating back positions we do a final check
    // to make sure particles are staying inside the domain
    // This is needed as particle corrections are first order (the tContact computation)
    // This method usually does not change the particle position.
    if( wallHitList.size() )
        DoFinalCheck(pos);

    return wallHitList.size();
}
}
