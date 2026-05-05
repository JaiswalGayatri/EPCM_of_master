/*---------------------------------------------------------------------------*\

Author
    Jeroen Hofman <j.hofman@tue.nl/jrn.hofman@gmail.com>

Class
    WallContactForce

Description
    Base class for forces applicable to particles hitting walls.

\*---------------------------------------------------------------------------*/

#ifndef WALLCONTACTFORCE_H
#define WALLCONTACTFORCE_H

#include <memory>
#include "pointParticle.H"

// BF 07.03.2016 Foam namespace to include the class dictionary
namespace Foam
{
    class dictionary;
}

namespace MPC
{

// BF 07.03.2016 Forward declaration
class ExtractedMeshData;
//class Particle;


class WallContactForce
{

protected:
    std::shared_ptr<ExtractedMeshData> m_mesh;
    double m_radius;

    bool m_particlesOnWallX;
    bool m_particlesOnWallY;
    bool m_particlesOnWallZ;

    double m_effMinX;
    double m_effMinY;
    double m_effMinZ;
    double m_effMaxX;
    double m_effMaxY;
    double m_effMaxZ;

public:
    WallContactForce( std::shared_ptr<ExtractedMeshData> mesh, double diameter,
                      bool particlesOnWallX, bool particlesOnWallY, bool particlesOnWallZ);
    virtual bool Correct( std::shared_ptr<Particle> particle ) = 0;
    virtual ~WallContactForce(){}
};

class StickingWallContactForce : public WallContactForce
{
public:
    using WallContactForce::WallContactForce;
    virtual bool Correct( std::shared_ptr<Particle> particle ) override;
    virtual ~StickingWallContactForce(){}
};

class HardSphereContactForce : public WallContactForce
{
private:
    std::shared_ptr<ParticleProperties> m_particleProperties;
    double m_deltaT;

    void CorrectVelocity( const Foam::vector& pos,
                          const Foam::vector& vel,
                          const Foam::vector& normal,
                          Foam::vector& velAfter);
    void CorrectPosition( double tVelAfterCol,
                          const Foam::vector& velBeforeCol,
                          const Foam::vector& velAfterCol,
                          Foam::vector& pos);
    void CorrectParticleTrajectory( const Foam::vector& wallNormal, Foam::vector& pos,
                                              Foam::vector& vel, double tVelAfterCol );

    void DoFinalCheck( Foam::vector& pos );
public:
    HardSphereContactForce( std::shared_ptr<ExtractedMeshData> mesh, std::shared_ptr<ParticleProperties> particleProperties,
                            double diameter, double deltaT, bool particlesOnWallX, bool particlesOnWallY, bool particlesOnWallZ );

    virtual bool Correct( std::shared_ptr<Particle> particle ) override;
    virtual ~HardSphereContactForce(){}
};

} // end of namespace MPC

#endif // WALLCONTACTFORCE_H
