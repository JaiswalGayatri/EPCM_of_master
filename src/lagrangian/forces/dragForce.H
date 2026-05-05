/*---------------------------------------------------------------------------*\

Author
    Jeroen Hofman <j.hofman@tue.nl/jrn.hofman@gmail.com>

Class
    DragForce

Description
    Class computing drag force based on void fraction field and velocity field.

\*---------------------------------------------------------------------------*/

#ifndef DRAGFORCE_H
#define DRAGFORCE_H

#include <memory>

#include "fvCFD.H"
#include "force.H"
#include "pointParticle.H"
#include "fluidProperties.H"

#include "interpolationCellPoint.H"
#include "interpolationCell.H"
#include "customInterpolation.H"
#include "extractedMeshData.H"

namespace MPC
{

class AlphaField;
class MomentumExchangeField;

// BF 20.01.2016 DragForce is a derived class of Force
class DragForce : public Force
{
protected:
    volVectorField& m_ucField; // fluid vel field
    volScalarField& m_alphaField; // void fraction field
    std::shared_ptr<ParticleProperties> m_particleProperties;
    std::shared_ptr<FluidProperties> m_fluidProperties;
    std::shared_ptr<MomentumExchangeField> m_momentumExchangeField;

    bool m_fluid2ParticleCoupling;
    std::string m_interpolationTechnique;

    std::shared_ptr< Interpolation<scalar> > m_alphaInterp; // void fraction field interp
    std::shared_ptr< Interpolation<Foam::vector> > m_ucInterp; // fluid vel field interp

public:
    DragForce( volScalarField& alphaField, volVectorField& ucField,
               std::shared_ptr<ParticleProperties> particleProperties,
               std::shared_ptr<FluidProperties> fluidProperties,
               std::shared_ptr<MomentumExchangeField> momentumExchangeField,
               bool fluid2ParticleCoupling,
               std::string interpolationTechnique,
               std::shared_ptr<ExtractedMeshData> mesh);
    virtual Foam::vector GetForce( Particle& particle ) const final;

    // BF 20.01.2016 See below in the classes for the drag forces ErgunWenYu and BeestraDragForce
    // This method is overwritten by different drag forces (i.e. Ergun-Wen-Yu, Beetstra)
    virtual double ComputeDragCoefficient( double voidFraction, double Re) const = 0;

    void UpdateFields();
    virtual ~DragForce(){}
};

// BF 20.01.2016 Wen and Yu Drag Force for dense and dilute regimes
// Ergun for the dense regimes
// Wen Yu for the dilute regimes
// Equation 3 and 4 from the paper of N.G. Deen et al, Chemical Engineering Science, 62, (2007), 28 - 44
class ErgunWenYuDragForce : public DragForce
{
public:

    // BF 20.01.2016 related to the virtual function declaration in the base class DragForce
    using DragForce::DragForce;

    // BF 20.01.2016 final at the end of the virtual function
    // The keyword final specifies that a virtual function cannot be overridden in a derived class or that a class cannot be
    // inherited from.
    virtual double ComputeDragCoefficient( double voidFraction, double Re ) const final;
    virtual ~ErgunWenYuDragForce(){}
};

// BF 20.01.2016
// Equation 6 from the paper of N.G. Deen et al, Chemical Engineering Science, 62, (2007), 28 - 44
class BeetstraDragForce : public DragForce
{
public:
    using DragForce::DragForce;
    virtual double ComputeDragCoefficient( double voidFraction, double Re ) const final;
    virtual ~BeetstraDragForce(){}
};

// BF 04.02.2016
// Derived class for the drag force expression for the rod particles
// To set the access for this type of the drag force you need to change the value in the particleProperties file
// At the moment the two cases are ErgunWenYu and Beestra. Need to add the additional type to this.
class rodDPMDragForce : public DragForce
{
public:
    using DragForce::DragForce;
    virtual double ComputeDragCoefficient( double voidFraction, double Re) const final;
    virtual ~rodDPMDragForce() {}
};

}
#endif // DRAGFORCE_H
