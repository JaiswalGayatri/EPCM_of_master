#ifndef GRAVITY_H
#define GRAVITY_H

#include "force.H"

namespace MPC
{

// BF 19.01.2016 Gravity is a derived class of the base class Force
// Syntax: class [DERVIED CLASS] : public [BASE CLASS]
// Note this is public inheritance
class Gravity : public Force
{
private:
    Foam::vector g;
    double m_mass;
public:
    Gravity( double mass );
    virtual Foam::vector GetForce( Particle& particle ) const override{ return m_mass*g; }
    virtual ~Gravity(){}
};

}
#endif // GRAVITY_H
