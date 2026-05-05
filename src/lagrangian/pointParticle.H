/*---------------------------------------------------------------------------*\

Author
    Jeroen Hofman <j.hofman@tue.nl/jrn.hofman@gmail.com>

Class
    Particle

Description
    Class containing all particle information.

\*---------------------------------------------------------------------------*/


#ifndef PARTICLE_H
#define PARTICLE_H

#include <vector>
#include <stdio.h>
#include <memory>

// BF 19.01.2016 OpenFOAM header file - vector file for CFD
#include "fvCFD.H"

// BF 19.01.2016 Forces header file, with information on the forces for the particles
#include "forces/force.H"

// BF 19.01.2016 Embedded in the namespace MPC, along with all other classes
namespace MPC
{

// BF 19.01.2016 Forward declaration of the ExtractedMeshData class
class ExtractedMeshData;
//class Force;

struct ParticleProperties
{
    // General properties for the particles contained in a structure
    double mass;
    double density;
    double diameter;
    double volume;
    std::string shape;

    // Hard sphere model coefficients
    double mu0;
    double beta0;
    double en;
};

class Particle
{

    // BF 20.01.2016 Only accessible with the public member functions of the class or any other derived class
private:
    Foam::vector m_position;
    Foam::vector m_velocity;
    Foam::vector m_acceleration;

    Foam::vector m_prevIntermVel;       // Previous interval particle velocity

    size_t m_id;                        // id for the particle
    double m_mass;

    bool m_isStuck;                     // isStuck property, why is this included?
    size_t m_fluidCellIndex;            // index for the fluid cell for the particle

    double m_dragCoefficient;

public:

    // BF 20.01.2016 Two constructors - one with no arguements and the second defining the arguements percisely
    Particle(){}
    Particle( size_t idx, double mass, bool applyGrav);

    // BF 20.01.2016 Get functions for the private member variables
    double GetPosition( size_t idx ) const{ return m_position[idx]; }
    double GetVelocity( size_t idx ) const{ return m_velocity[idx]; }
    double GetAcceleration( size_t idx ) const{ return m_acceleration[idx]; }
    Foam::vector& GetPosition() { return m_position; }
    Foam::vector& GetVelocity() { return m_velocity; }
    Foam::vector& GetAcceleration() { return m_acceleration; }
    const Foam::vector& GetPosition() const{ return m_position; }    // Returns an address to a position and it is of type Foam::vector&
    const Foam::vector& GetVelocity() const{ return m_velocity; }
    const Foam::vector& GetAcceleration() const{ return m_acceleration; }
    size_t GetId() const{ return m_id; }
    double GetDragCoefficient() const{ return m_dragCoefficient; }
    size_t GetFluidCellIndex() const{ return m_fluidCellIndex; }

    // BF 20.01.2016 Set member functions
    void SetPosition( Foam::vector pos ){ m_position = pos; }
    void SetVelocity( Foam::vector vel ){ m_velocity = vel; }
    void SetAcceleration( Foam::vector acceleration ){ m_acceleration = acceleration; }
    void SetId( size_t id ){ m_id = id; }
    void IsStuck(){ m_isStuck = true; }
    void SetDragCoefficient( double dragCoefficient ){ m_dragCoefficient = dragCoefficient; }

    void CalculateAcceleration( std::vector< std::shared_ptr<Force> > forceList );
    void SetFluidCellIndex( size_t idx ){ m_fluidCellIndex = idx; }

    const Foam::vector& GetPrevIntermVel() const{ return m_prevIntermVel; }
    void SetPrevIntermVel( Foam::vector vel ){ m_prevIntermVel = vel; }
};

}

#endif // PARTICLE_H
