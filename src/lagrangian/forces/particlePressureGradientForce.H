/*---------------------------------------------------------------------------*\

Author
    Jeroen Hofman <j.hofman@tue.nl/jrn.hofman@gmail.com>

Class
    ParticlePressureGradientForce

Description
    Calculates the pressure felt by the (point) particles so they don't
    overpack. Although a force, it's use is different because a correction
    to velocity is applied directly instead of via adding a force.
\*---------------------------------------------------------------------------*/

#ifndef PARTICLEPRESSUREFORCE_H
#define PARTICLEPRESSUREFORCE_H

#include "force.H"
#include "fvCFD.H"

#include "customInterpolation.H"
#include "pointParticle.H"
#include "particleCloud.H"

#include "particleTensorFields.H" // VV

namespace Foam
{
    template< class Type>
    class AveragingMethod;
}

namespace MPC
{

class ParticleMeshField;

typedef std::vector< std::shared_ptr<Particle> > ParticleList;
//
// ************************************************************************************************ //

// New derived class based on ideas of Johan to construct force
// such that total kinetic and 'pressure' energy is conserved
class ParticlePressure : public Force
{


protected:

    volScalarField& m_partP;
    volScalarField& m_alpha;
    volVectorField& m_Up; // VV

    std::string m_interpolationTechnique;

    double m_deltaX;
    double m_deltaY;
    double m_deltaZ;
    double m_epsilonMax;
    double m_particleDensity;
    double m_deltaT;

     std::shared_ptr<volVectorField> m_gradAlpha; // VV
     std::shared_ptr< Interpolation<Foam::vector> > m_gradAlphaInterp; // VV



    std::shared_ptr< Interpolation<Foam::vector> > m_particlePressureInterp;
    std::shared_ptr< Interpolation<scalar> > m_alphaInterp; // VV
    std::shared_ptr< Interpolation<Foam::vector> > m_UpInterp; // VV

    std::shared_ptr<ParticleMeshField> m_alphagrad;
    std::shared_ptr<ParticleMeshField> m_particleFraction; //  VV



    double m_epsPressureCutoff;
    dimensionedScalar m_pressureAtEpsCutoff;


public:
    ParticlePressure( Foam::fvMesh& ofMesh,std::shared_ptr<ExtractedMeshData> mesh, volScalarField& partP, volScalarField& alpha, volVectorField& Up,
                      double epsilonMax, double partDensity, std::string interpolationTechnique, double deltaT,
                      double epsPressureCutoff );

    virtual Foam::vector GetForce( Particle& particle ) const final;
    virtual ~ParticlePressure(){}

    virtual Foam::vector CorrectVelocity( std::shared_ptr<Particle> particle ) final;
};

// ************************************************************************************************ //

// Simplest idea where the force is proportional to the difference
// of derivatives with respect to epsilon
class HarrisCrightonDeriv : public ParticlePressure
{
private:
    double m_beta;
    dimensionedScalar m_pStar;

public:
    HarrisCrightonDeriv( Foam::fvMesh& ofMesh,std::shared_ptr<ExtractedMeshData> mesh, volScalarField& partP, volScalarField& alpha, volVectorField& Up,
                         double epsilonMax, double partDensity, std::string interpolationTechnique, double deltaT,
                         double beta, double pStar, double epsPressureCutoff )
        : ParticlePressure(ofMesh,mesh,partP,alpha, Up, epsilonMax,partDensity,interpolationTechnique,deltaT,epsPressureCutoff)
        , m_beta(beta)
        , m_pStar(dimensionedScalar("0",dimensionSet(1,-1,-2,0,0),pStar)){}
     virtual ~HarrisCrightonDeriv(){}
     virtual void UpdateFields( ParticleList& particleList ) final;
};

// ************************************************************************************************ //

// Second idea where pressure is given by
// \int_0^eps P/eps^2 d eps + P/eps, applied to Harris Crighton
class HarrisCrightonIntegral : public ParticlePressure
{
private:
    double m_beta;
    dimensionedScalar m_pStar;
public:
    HarrisCrightonIntegral( Foam::fvMesh& ofMesh,std::shared_ptr<ExtractedMeshData> mesh, volScalarField& partP, volScalarField& alpha,volVectorField& Up,
                         double epsilonMax, double partDensity, std::string interpolationTechnique, double deltaT,
                         double beta, double pStar, double epsPressureCutoff )
        : ParticlePressure(ofMesh, mesh,partP,alpha, Up, epsilonMax,partDensity,interpolationTechnique,deltaT,epsPressureCutoff)
        , m_beta(beta)
        , m_pStar(dimensionedScalar("0",dimensionSet(1,-1,-2,0,0),pStar)){}
    virtual ~HarrisCrightonIntegral(){}

    virtual void UpdateFields( ParticleList& particleList ) final;
};

// ************************************************************************************************ //

// Second idea where pressure is given by
// \int_0^eps P/eps^2 d eps + P/eps, applied to Lun
class LunIntegral : public ParticlePressure
{
private:
    volScalarField& m_granT;
    double m_e;
    dimensionedScalar m_partDensityDim;

public:
    static double GetIntegralG0( double eps, double epsMax );

public:
    LunIntegral(Foam::fvMesh& ofMesh, std::shared_ptr<ExtractedMeshData> mesh, volScalarField& partP, volScalarField& alpha, volVectorField& Up,
                         double epsilonMax, double partDensity, std::string interpolationTechnique, double deltaT,
                         volScalarField& granT, double epsPressureCutoff, double e )
        : ParticlePressure(ofMesh, mesh,partP,alpha, Up, epsilonMax,partDensity,interpolationTechnique,deltaT,epsPressureCutoff)
        , m_granT(granT)
        , m_e(e)
        , m_partDensityDim(dimensionedScalar("0",dimensionSet(1,-1,-2,0,0),partDensity)){}

    virtual ~LunIntegral(){}

    virtual void UpdateFields( ParticleList& particleList ) final;
};

// ************************************************************************************************ //

// Second idea where pressure is given by
// \int_0^eps P/eps^2 d eps + P/eps, applied to Lun and Harris Crighton
class LunHarrisCrightonIntegral : public ParticlePressure
{
private:
    volScalarField& m_granT;
    double m_e;
    dimensionedScalar m_partDensityDim;
    double m_beta;
    dimensionedScalar m_pStar;

public:
    LunHarrisCrightonIntegral( Foam::fvMesh& ofMesh,std::shared_ptr<ExtractedMeshData> mesh, volScalarField& partP, volScalarField& alpha, volVectorField& Up,
                         double epsilonMax, double partDensity, std::string interpolationTechnique, double deltaT,
                         volScalarField& granT, double epsPressureCutoff, double e, double beta, double pStar );

    virtual ~LunHarrisCrightonIntegral(){}

    virtual void UpdateFields( ParticleList& particleList ) final;
};


// ************************************************************************************************ //
// Below this line particle pressure models are incomplete or unstable, using these is at your own
// risk. All best working models are ABOVE this line.
// ************************************************************************************************ //

class ParticlePressureGradientForce : public Force
{
protected:
    double m_epsilonMax;

    volScalarField& m_alpha;
    volVectorField& m_Up;

    std::string m_weightingTechnique;

    std::shared_ptr< Interpolation<Foam::vector> > m_UpInterp;
public:
    ParticlePressureGradientForce( std::shared_ptr<ExtractedMeshData> mesh, volScalarField& alpha, volVectorField& Up, double epsilonMax, std::string weightingTechnique );

    virtual Foam::vector GetForce( Particle& particle ) const final;
    virtual ~ParticlePressureGradientForce(){}
};

// ************************************************************************************************ //

class HarrisCrightonRelCorrVel : public ParticlePressureGradientForce
{
 protected:
    Foam::fvMesh& m_ofMesh;

    double m_pStar;
    double m_beta;
    double m_e;
    double m_particleMass;
    std::shared_ptr<volVectorField> m_gradAlpha;

    volScalarField& m_partP;
    volVectorField& m_gradPartP;

    double m_particleDensity;
    double m_deltaT;

    std::shared_ptr< Interpolation<Foam::vector> > m_gradPartPInterp;
    std::shared_ptr< Interpolation<scalar> > m_alphaInterp;
    std::shared_ptr< Interpolation<Foam::vector> > m_gradAlphaInterp;

    std::shared_ptr<ParticleMeshField> m_particleFraction; //  VV
    std::shared_ptr<ParticleMeshField> m_particlePressure; // VV

    std::shared_ptr<volVectorField> m_comVel; // VV
    std::shared_ptr<volScalarField> m_cellCount; // VV


public:
    HarrisCrightonRelCorrVel( Foam::fvMesh& ofMesh, std::shared_ptr<ExtractedMeshData> mesh, volScalarField& partP, volVectorField& gradPartP, volScalarField& alpha, volVectorField& Up, double pStar, double epsilonMax, double beta, double e, double particleMass, std::string weightingTechnique, double particleDensity, double deltaT );

    virtual ~HarrisCrightonRelCorrVel(){}

    virtual Foam::vector CorrectVelocity( std::shared_ptr<Particle> particle ) override;
    virtual void UpdateFields( ParticleList& particleList ) override;
};

// ************************************************************************************************ //

class HarrisCrightonAbsCorrVel : public HarrisCrightonRelCorrVel
{
public:
    using HarrisCrightonRelCorrVel::HarrisCrightonRelCorrVel;

    virtual ~HarrisCrightonAbsCorrVel(){}

    virtual Foam::vector CorrectVelocity( std::shared_ptr<Particle> particle ) final;
};

// ************************************************************************************************ //

class LunCapped : public ParticlePressureGradientForce
{
private:
    double m_e;

    double m_particleDensity;
    double m_deltaT;

    double m_velocityLimit;

    std::shared_ptr<volScalarField> m_granT;

    std::shared_ptr< Interpolation<scalar> > m_alphaInterp;

    std::shared_ptr<ParticleMeshField> m_particlePressure;

public:
    LunCapped( Foam::fvMesh& ofMesh, std::shared_ptr<ExtractedMeshData> mesh, volScalarField& alpha, volVectorField& Up, double epsilonMax, double e, std::string weightingTechnique, double particleDensity, double deltaT, double velocityLimit, std::shared_ptr<volScalarField> granT );

    virtual ~LunCapped(){}

    virtual Foam::vector CorrectVelocity( std::shared_ptr<Particle> particle ) final;
    virtual void UpdateFields( ParticleList& particleList ) final;
};

// ************************************************************************************************ //

class HarrisCrightonSmoothed : public ParticlePressureGradientForce
{
private:
    double m_pStar;
    double m_beta;

    double m_particleDensity;
    double m_deltaT;

    double m_velocityLimit;
    double m_pressureCutoff;
    double m_presAtCutoff;

    std::shared_ptr< Interpolation<scalar> > m_alphaInterp;

    std::shared_ptr<ParticleMeshField> m_particlePressure;
public:
    HarrisCrightonSmoothed( Foam::fvMesh& ofMesh, std::shared_ptr<ExtractedMeshData> mesh, volScalarField& alpha, volVectorField& Up, double pStar, double epsilonMax, double beta, std::string weightingTechnique, double particleDensity, double deltaT, double velocityLimit, double pressureCutoff );

    virtual ~HarrisCrightonSmoothed(){}

    virtual Foam::vector CorrectVelocity( std::shared_ptr<Particle> particle ) final;
    virtual void UpdateFields( ParticleList& particleList ) final;
};

// ************************************************************************************************ //

class HarrisCrightonLun : public ParticlePressureGradientForce
{
private:
    double m_e;
    double m_pStar;
    double m_beta;

    double m_particleMass; // VV

    double m_particleDensity;
    double m_deltaT;

    double m_velocityLimit;
    double m_pressureCutoff;
    double m_presAtCutoff;

    std::shared_ptr<volVectorField> m_comVel; // VV
    std::shared_ptr<volScalarField> m_cellCount; // VV

    std::shared_ptr<ParticleTensorFields> m_tensorFields; // VV

    std::shared_ptr<volVectorField> m_gradAlpha; // VV


    std::shared_ptr<volScalarField> m_granT;

    std::shared_ptr< Interpolation<scalar> > m_alphaInterp;

    std::shared_ptr< Interpolation<Foam::vector> > m_gradAlphaInterp; // VV

    std::shared_ptr<ParticleMeshField> m_particlePressure;
    std::shared_ptr<ParticleMeshField> m_particlePressureLun; // VV
     std::shared_ptr<ParticleMeshField> m_particleFraction; //  VV
     std::shared_ptr<ParticleMeshField>m_particleGasFraction; // vv

public:
    HarrisCrightonLun( Foam::fvMesh& ofMesh, std::shared_ptr<ExtractedMeshData> mesh, volScalarField& alpha, volVectorField& Up, double pStar, double epsilonMax, double beta, double particleMass, std::string weightingTechnique, double particleDensity, double deltaT, double velocityLimit, double pressureCutoff, double e, std::shared_ptr<volScalarField> granT );

    virtual ~HarrisCrightonLun(){}

    virtual Foam::vector CorrectVelocity( std::shared_ptr<Particle> particle ) final;
    virtual void UpdateFields( ParticleList& particleList ) final;


};

// ************************************************************************************************ //

class OpenFOAMHarrisCrightonAbsCorrVel : public ParticlePressureGradientForce
{
protected:
    Foam::fvMesh& m_ofMesh;

    double m_pStar;
    double m_beta;
    double m_e;
    double m_particleMass;

    double m_particleDensity;
    double m_deltaT;


    autoPtr<AveragingMethod<scalar> > volumeAverage_;
    autoPtr<AveragingMethod<Foam::vector> > uAverage_;
    autoPtr<AveragingMethod<scalar> > massAverage_;
    autoPtr<AveragingMethod<scalar> > stressAverage_;
    const dictionary& m_dict;

public:
    OpenFOAMHarrisCrightonAbsCorrVel( Foam::fvMesh& ofMesh, std::shared_ptr<ExtractedMeshData> mesh, volScalarField& alpha, volVectorField& Up, double pStar, double epsilonMax, double beta, double e, double particleMass, std::string weightingTechnique, double particleDensity, double deltaT, const dictionary& dict );

    virtual ~OpenFOAMHarrisCrightonAbsCorrVel(){}

    virtual Foam::vector CorrectVelocity( std::shared_ptr<Particle> particle ) override;
    virtual void UpdateFields( ParticleList& particleList ) final;

};

// ************************************************************************************************ //

class OpenFOAMHarrisCrightonSmallTimeStep : public OpenFOAMHarrisCrightonAbsCorrVel
{
public:
    using OpenFOAMHarrisCrightonAbsCorrVel::OpenFOAMHarrisCrightonAbsCorrVel;

    virtual ~OpenFOAMHarrisCrightonSmallTimeStep(){}

    virtual Foam::vector CorrectVelocity( std::shared_ptr<Particle> particle ) final;
};

// ************************************************************************************************ //

class MFixCorrVel : public ParticlePressureGradientForce
{
private:
    double m_e1;
    double m_e2;
    bool m_applyGravity;

    std::shared_ptr<volScalarField> m_coloringFunction;
    std::shared_ptr<volVectorField> m_impulseVelField;

    std::shared_ptr<volVectorField> m_comVel; // VV
    std::shared_ptr<volScalarField> m_cellCount; // VV

    std::shared_ptr<ParticleMeshField> m_particleFraction; //  VV

    std::shared_ptr< Interpolation<Foam::vector> > m_impulseVelFieldInterp;
public:
    MFixCorrVel( Foam::fvMesh& ofMesh, std::shared_ptr<ExtractedMeshData> mesh, volScalarField& alpha, volVectorField& Up, double epsilonMax, double e1, double e2, std::string weightingTechnique, bool gravity );

    virtual ~MFixCorrVel(){}

    virtual Foam::vector CorrectVelocity( std::shared_ptr<Particle> particle ) final;
    virtual void UpdateFields( ParticleList& particleList ) final;
};

// ************************************************************************************************ //

}
#endif // PARTICLEPRESSUREFORCE_H
