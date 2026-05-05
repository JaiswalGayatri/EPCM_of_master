/*---------------------------------------------------------------------------*\

Author
    Jeroen Hofman <j.hofman@tue.nl/jrn.hofman@gmail.com>

Class
    Force

Description
    Base class for forces applicable to particles.

\*---------------------------------------------------------------------------*/

#ifndef FORCE_H
#define FORCE_H

#include <vector>
#include <memory>

#include "vectorUtils.H"

/* BF 12.05.2016 namespace Foam includes FOAM class IOdictionary */
namespace Foam
{
    class IOdictionary;
}

/* BF 12.05.2016 namespace MPC includes Particle class and ExtractedMeshData class */
namespace MPC
{

class Particle;
typedef std::vector< std::shared_ptr<Particle> > ParticleList;
class ExtractedMeshData;


class Force
{
protected:
    std::string m_typeName;
public:
    Force( std::string typeName ) : m_typeName(typeName){}
    virtual Foam::vector GetForce( Particle& particle ) const = 0;
    const std::string& GetTypeName() const{ return m_typeName; }
    virtual ~Force(){}

    // prototype used for particle pressure
    virtual Foam::vector CorrectVelocity( std::shared_ptr<Particle> particle ){ return Foam::vector::zero; }

    virtual void UpdateFields( ParticleList& particleList ){}
};


}
#endif // FORCE_H
