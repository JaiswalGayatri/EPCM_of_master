#include "particlePressureGradientForce.H"

#include "pointParticle.H"
#include "vectorUtils.H"
#include "polyMeshTetDecomposition.H"
#include "Dual.H"
#include "mathUtils.H"

#include "particleMeshField.H"

namespace MPC
{

// ************************************************************************************************ //

ParticlePressure::ParticlePressure( Foam::fvMesh& ofMesh, std::shared_ptr<ExtractedMeshData> mesh, volScalarField& partP, volScalarField& alpha, volVectorField& Up, double epsilonMax, double partDensity, std::string interpolationTechnique, double deltaT , double epsPressureCutoff )
   : Force("particlePressure")
    ,   m_partP(partP)
    ,   m_alpha(alpha)
    ,   m_Up(Up)
    ,   m_interpolationTechnique(interpolationTechnique)
    ,   m_deltaX(mesh->GetDeltaX())
    ,   m_deltaY(mesh->GetDeltaY())
    ,   m_deltaZ(mesh->GetDeltaZ())
    ,   m_epsilonMax(epsilonMax)
    ,   m_particleDensity(partDensity)
    ,   m_deltaT(deltaT)
    ,   m_epsPressureCutoff(epsPressureCutoff)
    ,   m_pressureAtEpsCutoff("0",dimensionSet(1,-1,-2,0,0),0.)
{

    // VV
    m_particleFraction = std::make_shared<ParticleMeshField>(ofMesh,mesh,"particlePressure"); // VV

    m_gradAlpha = std::make_shared<volVectorField>
    (
        IOobject
        (
            "gradAlpha",
            "0",
            ofMesh,
            IOobject::NO_READ,
            IOobject::AUTO_WRITE
        ),
        ofMesh,
        dimensionedVector
        (
            "0",
            dimensionSet(0,-1,0,0,0),
            Foam::vector::zero
         ),
        zeroGradientFvPatchVectorField::typeName
    );
    *m_gradAlpha = fvc::grad(alpha);

// VV
    if( m_interpolationTechnique == "constantDifference" )
    {
        Info << "LAGRANGIAN: Adding particle pressure force with weighting " << m_interpolationTechnique << endl;
        m_particlePressureInterp = std::make_shared< ConstantDifferenceInterpolation< Foam::vector > >(mesh,m_partP,false);
   }
    else
        SeriousError << "LAGRANGIAN: Interpolation technique for particle pressure gradient not valid, only 'constantDifference' is valid!" << endl;

    m_alphaInterp = std::make_shared< TriLinearInterpolation< Foam::scalar > >(mesh,m_alpha,false); // VV
    m_gradAlphaInterp = std::make_shared< TriLinearInterpolation< Foam::vector > >(mesh,*m_gradAlpha,false); // VV
    m_UpInterp = std::make_shared< TriLinearInterpolation< Foam::vector > >(mesh,m_Up,false); // VV
}

Foam::vector ParticlePressure::GetForce( Particle& particle ) const
{
    SeriousError << "Not implemented!" << endl;
    throw;
}

Foam::vector ParticlePressure::CorrectVelocity( std::shared_ptr<Particle> particle )
{
    const auto& pos = particle->GetPosition();

    Foam::vector localPartP = m_particlePressureInterp->Interpolate(pos);
   //  Foam::vector localPartP = 0.0*m_particlePressureInterp->Interpolate(pos); // by VV
   //  localPartP = m_particlePressureInterp->Interpolate(pos); // by VV

  //  auto localVoidFraction = m_alphaInterp->Interpolate(pos); // VV

    localPartP[0] *= 1. / m_deltaX;
    localPartP[1] *= 1. / m_deltaY;
    localPartP[2] *= 1. / m_deltaZ;

    return - m_deltaT * localPartP / m_particleDensity ;
    // VV start
    /*
    const auto& vel = particle->GetVelocity();
    auto localUpCell = m_UpInterp->Interpolate(pos);
  //  auto localGradVoidFraction = m_gradAlphaInterp->Interpolate(pos);
    auto localGradVoidFraction = m_particleFraction->GetLocalGradient(pos);

    auto uRel = vel - localUpCell;

    // ends

  // Info << "LAGRANGIAN vikrant: " << uRel << endl;
    auto uCorr = Foam::vector::zero;
   // uCorr = - m_deltaT * localPartP / ( (1 - localVoidFraction) * m_particleDensity ) ;

    if((uRel & (localGradVoidFraction)) > 0)
     {
       uCorr = - m_deltaT * localPartP / ( (1 - localVoidFraction) * m_particleDensity ) ;

      }
    uCorr =  minMod(uCorr,- (1.0 + 0.95)*uRel * mag(vel)/max(mag(uRel),SMALL));

  /*  if((uCorr & uRel) > 0)
             uCorr = 0.0 * uRel;


    else
        {
            if(mag(uCorr & uRel) > (1.0 + 0.95)*mag(uRel) *mag(uRel))
           uCorr = - (1.0 + 0.95)*uRel ;//    uRel * mag(vel)/(mag(uRel));
         //   uCorr =  -(1.0 + m_e)*uRel * mag(vel)/max(mag(uRel),SMALL);

        }

*/

   // uCorr = - m_deltaT * localPartP / m_particleDensity ;

  //  uCorr = - m_deltaT * localPartP / ( (1 - localVoidFraction) * m_particleDensity ) ; // VV


   // return - m_deltaT * localGradP / ( (1 - localVoidFraction) * m_particleDensity );


    //    uCorr = 0.0*uCorr;

 //   return uCorr;

   //  return - m_deltaT * localPartP / m_particleDensity ; // comment by VV, localPartP is pressure grad, w.r.t eps, so no solid frac in denominator

 //  return - m_deltaT * localPartP / (m_particleDensity *(1 + m_deltaT * particle->GetDragCoefficient() / (m_particleDensity *2.049e-5 ))); // implicit drag, by VV

}

// ************************************************************************************************ //

void HarrisCrightonDeriv::UpdateFields( ParticleList& particleList )
{

      volScalarField eps = min(m_epsilonMax-0.001,1-m_alpha);
     volScalarField epsmin = eps*0.0 + 0.55;
      volScalarField epsmax = eps*0.0 + 0.64;
    m_pressureAtEpsCutoff = m_pStar * std::pow(m_epsPressureCutoff,m_beta-1.) * (m_epsPressureCutoff+m_beta*(m_epsilonMax-m_epsPressureCutoff)) /
            std::pow(m_epsilonMax-m_epsPressureCutoff,2.0);


    // Derivative of Harris Crighton wrt eps
    // P = (P* eps^b / (eps_max - eps))b
    // P' = P* eps^(b-1) (eps + beta(eps_max - eps)) / (eps_max-eps)^2
    // pressure curve is shifted downwards such that it starts at 0
    // at the pressure cutoff point
  //  if (eps > epsmin) // VV
     m_partP = m_pStar * pow(eps,m_beta-1.) * (eps+m_beta*(m_epsilonMax-eps)) /
             pow(m_epsilonMax-eps,2.0) - m_pressureAtEpsCutoff;
  //if (eps > epsmin)
   //   if(eps < epsmax)
   //  m_partP = m_pStar * (pow((eps- m_epsPressureCutoff),m_beta)/pow((max(m_epsilonMax - eps,max(1e-7*(1.0 - eps), SMALL))),3.0)) *((m_beta/(eps- m_epsPressureCutoff)) + 3.0/(max(m_epsilonMax - eps,max(1e-7*(1.0 - eps), SMALL))));


  //   m_partP = m_pStar * pow(eps,m_beta) / (max(m_epsilonMax - eps,max(1e-7*(1.0 - eps), SMALL)));

  //   for( int cell = 0; cell < m_alpha.internalField().size(); cell++ )
  //    {
  //        double epsilon = 1. - m_alpha[cell];
   //       m_particleFraction->SetCellCenterValue(cell,epsilon);
  //   }

    // m_particleFraction->SetCellCenterValue(cell,m_alpha[cell]);

  //  m_particleFraction->ComputeFaceGradients();

  //   m_partP = m_pStar * pow(eps,m_beta-1.) * (eps+m_beta*(max((m_epsilonMax-eps), max(0.0000001*(1-eps), SMALL)))) /
    //         pow(max((m_epsilonMax-eps), max(0.0000001*(1-eps), SMALL)),2.0); // by VV
   //  denominator max((m_epsilonMax-eps), max(0.0000001*(1-eps), SMALL))
/*
    volScalarField epsss = eps*0.0+0.5;
  //  volScalarField epss = eps*0.0+0.64;



if(eps > epsss)
    m_partP = m_pStar * pow(eps,m_beta-1.) * (eps+m_beta*(m_epsilonMax-eps)) /
            pow(m_epsilonMax-eps,2.0);
else
    m_partP = 0.0*m_pStar * pow(eps,m_beta-1.) * (eps+m_beta*(m_epsilonMax-eps)) /
            pow(m_epsilonMax-eps,2.0);
*/
         // Make sure pressure is always positive, since we shift it
    m_partP = max(dimensionedScalar("0",dimensionSet(1,-1,-2,0,0),0.),m_partP);



  //  m_partP.correctBoundaryConditions(); // by VV

    m_particlePressureInterp->UpdateField();
    //  m_alphaInterp->UpdateField(); // VV
}

// ************************************************************************************************ //

void HarrisCrightonIntegral::UpdateFields( ParticleList& particleList )
{
    volScalarField eps = min(m_epsilonMax-0.001,1-m_alpha);

    // Sum of Integral of Harris crighton / eps*eps from 0 to eps
    // and Harris Crighton / eps
    // P' = \int_0^eps P* eps^b / (eps^2*(epsMax-eps)) + P* eps^b / (eps*(epsMax - eps))

    // NOTE: we neglect the lowerbound of the integral as this is constant wrt eps
    // Since we use the pressure for particle interpolation this constant will drop out

    // pressure curve is shifted downwards such that it starts at 0
    // at the pressure cutoff point to avoid a sudden jump around this value

    // Integrals are computed at WolframAlpha.com, unfortunately have to do it manually for
    // each beta.
    if( abs(m_beta-2.)<1e-10 )
    {
        m_pressureAtEpsCutoff = m_pStar * -std::log(m_epsilonMax - m_epsPressureCutoff) + \
                m_pStar * m_epsPressureCutoff / (m_epsilonMax - m_epsPressureCutoff);

        m_partP = m_pStar * -log(m_epsilonMax - eps) + \
                m_pStar * eps / (m_epsilonMax - eps) - m_pressureAtEpsCutoff;
    }
    else if( abs(m_beta-3.)<1e-10 )
    {
        m_pressureAtEpsCutoff = m_pStar * (-m_epsilonMax * std::log(m_epsilonMax - m_epsPressureCutoff) -
                                m_epsPressureCutoff) + m_pStar * m_epsPressureCutoff * m_epsPressureCutoff /
                (m_epsilonMax - m_epsPressureCutoff);

        m_partP = m_pStar * (-m_epsilonMax * log(m_epsilonMax - eps) - eps) +
                m_pStar * eps * eps / (m_epsilonMax - eps) - m_pressureAtEpsCutoff;
    }
    else if( abs(m_beta-4.)<1e-10 )
    {
        m_pressureAtEpsCutoff = m_pStar * (- m_epsPressureCutoff*m_epsPressureCutoff/2. -
                                m_epsilonMax * m_epsilonMax * std::log(m_epsilonMax - m_epsPressureCutoff) -
                                m_epsPressureCutoff * m_epsilonMax + 3 * m_epsilonMax * m_epsilonMax /2. ) +
                m_pStar * m_epsPressureCutoff * m_epsPressureCutoff * m_epsPressureCutoff /
                (m_epsilonMax - m_epsPressureCutoff);

        m_partP = m_pStar * (- eps*eps/2. - m_epsilonMax * m_epsilonMax * log(m_epsilonMax - eps)
                             - eps * m_epsilonMax + 3 * m_epsilonMax * m_epsilonMax /2. ) +
                m_pStar * eps * eps * eps / (m_epsilonMax - eps) - m_pressureAtEpsCutoff;
    }
    else if( abs(m_beta-5.)<1e-10 )
    {
        m_pressureAtEpsCutoff = m_pStar * (1./6. * (-2*m_epsPressureCutoff*m_epsPressureCutoff*m_epsPressureCutoff -
                                3*m_epsPressureCutoff*m_epsPressureCutoff*m_epsilonMax -
                                6*m_epsilonMax*m_epsilonMax*m_epsilonMax *
                                std::log(m_epsilonMax - m_epsPressureCutoff) -
                                6*m_epsPressureCutoff*m_epsilonMax*m_epsilonMax +
                                11*m_epsilonMax*m_epsilonMax*m_epsilonMax )) +
                                m_pStar*m_epsPressureCutoff*m_epsPressureCutoff*m_epsPressureCutoff*m_epsPressureCutoff /
                                (m_epsilonMax - m_epsPressureCutoff);

        m_partP = m_pStar * (1./6. * (-2*eps*eps*eps-3*eps*eps*m_epsilonMax -
                  6*m_epsilonMax*m_epsilonMax*m_epsilonMax * log(m_epsilonMax - eps) -
                  6*eps*m_epsilonMax*m_epsilonMax + 11*m_epsilonMax*m_epsilonMax*m_epsilonMax )) +
                  m_pStar * eps * eps * eps * eps / (m_epsilonMax - eps) - m_pressureAtEpsCutoff;
    }
    else
    {
        Info << "ERROR: Beta only allowed between 2 and 5." << endl;
        throw;
    }

    // Info << "LAGRANGIAN vikrant: " << eps << endl;
    // Make sure pressure is always positive, since we shift it
    m_partP = max(dimensionedScalar("0",dimensionSet(1,-1,-2,0,0),0.),m_partP);

      //  Info << "LAGRANGIAN vikrant: " << m_partP << endl;
    m_particlePressureInterp->UpdateField();

}

// ************************************************************************************************ //

// Integral of radial distribution function from 0 to eps
// with g0 as defined in MathUtils::ComputeRadialDistributionFunction
// Integral obtained via WolframAlpha.com
double LunIntegral::GetIntegralG0( double eps, double epsMax )
{
    double epsDivCube = std::pow(eps/epsMax,3.0);

    double upperBound = 4.75226 * ( std::pow(eps,3.0) - std::pow(epsMax,3.0) ) / std::pow(1 - epsDivCube,0.67802) +
            eps * MathUtils::ComputeHyperGeometricSeries(1./3.,0.67802,4./3.,epsDivCube) +
            1.12866 * std::pow(eps,4.0) * MathUtils::ComputeHyperGeometricSeries(0.67802,4./3.,7./3.,epsDivCube) +
            1.25 * std::pow(eps,2.0) * MathUtils::ComputeHyperGeometricSeries(2./3.,0.67802,5./3.,epsDivCube) +
            4.75226 * std::pow(epsMax,3.0);

    double lowerBound = 0.0;

    return upperBound - lowerBound;
}

void LunIntegral::UpdateFields( ParticleList& particleList )
{
    volScalarField eps = min(m_epsilonMax-0.001,1-m_alpha);

    double g0AtEpsCutoff = MathUtils::ComputeRadialDistributionFunction(m_epsPressureCutoff,m_epsilonMax);

    volScalarField pressureAtEpsCutoff = 2 * (1 + m_e) * m_partDensityDim * m_granT * (
                GetIntegralG0(m_epsPressureCutoff,m_epsilonMax) +
                m_epsilonMax * g0AtEpsCutoff);

    // Sum of Integral of Lun / eps*eps from 0 to eps
    // and Lun / eps
    // with (kinetic part of) Lun: 2(1+e)eps*g0*eps*rho*granT

    // pressure curve is shifted downwards such that it starts at 0
    // at the pressure cutoff point to avoid a sudden jump around this value
     for( int cell=0; cell<m_partP.internalField().size(); cell++ )
    {
        double g0AtEps = MathUtils::ComputeRadialDistributionFunction(eps[cell],m_epsilonMax);
        m_partP[cell] = 2 * (1 + m_e) * m_particleDensity * m_granT[cell] * (
                    GetIntegralG0(eps[cell],m_epsilonMax) +
                    m_epsilonMax * g0AtEps) - pressureAtEpsCutoff[cell];
    }


    // Make sure pressure is always positive, since we shift it
    m_partP = max(dimensionedScalar("0",dimensionSet(1,-1,-2,0,0),0.),m_partP);
    m_particlePressureInterp->UpdateField();

}

// ************************************************************************************************ //

LunHarrisCrightonIntegral::LunHarrisCrightonIntegral( Foam::fvMesh& ofMesh,std::shared_ptr<ExtractedMeshData> mesh, volScalarField& partP, volScalarField& alpha, volVectorField& Up,
                         double epsilonMax, double partDensity, std::string interpolationTechnique, double deltaT,
                         volScalarField& granT, double epsPressureCutoff, double e, double beta, double pStar )
        : ParticlePressure(ofMesh, mesh,partP,alpha, Up, epsilonMax,partDensity,interpolationTechnique,deltaT,epsPressureCutoff)
        , m_granT(granT)
        , m_e(e)
        , m_partDensityDim(dimensionedScalar("0",dimensionSet(1,-1,-2,0,0),partDensity))
        , m_beta(beta)
        , m_pStar(dimensionedScalar("0",dimensionSet(1,-1,-2,0,0),pStar))
{
    Info << "LAGRANGIAN: WARNING: When using combined Harris Crighton and Lun pressure, pressure cutoff only applies to Harris Crighton!" << endl;
    if( m_beta-2.0>1e-10 )
    {
        Info << "LAGRANGIAN: For combined Harris Crighton and Lun only beta = 2 allowed!" << endl;
        throw;
    }
}

void LunHarrisCrightonIntegral::UpdateFields( ParticleList& particleList )
{
    volScalarField eps = min(m_epsilonMax-0.001,1-m_alpha);

    // Sum of Integral of Harris crighton / eps*eps from 0 to eps
    // and Harris Crighton / eps
    // P' = \int_0^eps P* eps^b / (eps^2*(epsMax-eps)) + P* eps^b / (eps*(epsMax - eps))
    // NOTE: we neglect the lowerbound of the integral as this is constant wrt eps
    // Since we use the pressure for particle interpolation this constant will drop out

    // pressure curve is shifted downwards such that it starts at 0
    // at the pressure cutoff point to avoid a sudden jump around this value
    // NOTE: beta == 2!

    m_pressureAtEpsCutoff = m_pStar * -std::log(m_epsilonMax - m_epsPressureCutoff) + \
            m_pStar * m_epsPressureCutoff / (m_epsilonMax - m_epsPressureCutoff);
    m_partP = m_pStar * -log(m_epsilonMax - eps) + \
            m_pStar * eps / (m_epsilonMax - eps) - m_pressureAtEpsCutoff;


    // Make sure pressure is always positive, since we shift it
     m_partP = max(dimensionedScalar("0",dimensionSet(1,-1,-2,0,0),0.),m_partP);
    // m_partP = max(dimensionedScalar("0",dimensionSet(1,-1,-2,0,0),0.),0.0*m_partP); // by VV

   // Info << "LAGRANGIAN vikrant: Pressure " <<    m_partP    << endl; //by VV

    // Adding the Lun part

    // Sum of Integral of Lun / eps*eps from 0 to eps
    // and Lun / eps
    // with (kinetic part of) Lun: 2(1+e)eps*g0*eps*rho*granT
    // Lun is unshifted!

  double g0AtEpsCutoff = MathUtils::ComputeRadialDistributionFunction(m_epsPressureCutoff,m_epsilonMax);
    volScalarField pressureAtEpsCutoff = 2 * (1 + m_e) * m_partDensityDim * m_granT * (
               LunIntegral::GetIntegralG0(m_epsPressureCutoff,m_epsilonMax) +
                m_epsilonMax * g0AtEpsCutoff);

   for( int cell=0; cell<m_partP.internalField().size(); cell++ )
    {
        double g0AtEps = MathUtils::ComputeRadialDistributionFunction(eps[cell],m_epsilonMax);
        m_partP[cell] += 2 * (1 + m_e) * m_particleDensity * m_granT[cell] * (
                    LunIntegral::GetIntegralG0(eps[cell],m_epsilonMax) +
                    m_epsilonMax * g0AtEps) - pressureAtEpsCutoff[cell];
         }
/*
    for( int cell=0; cell<m_partP.internalField().size(); cell++ )
   {
       double g0AtEps = MathUtils::ComputeRadialDistributionFunction(eps[cell],m_epsilonMax);
       m_partP[cell] += 2 * (1 + m_e) * m_particleDensity * m_granT[cell] * (
                  LunIntegral::GetIntegralG0(eps[cell],m_epsilonMax) +
                   m_epsilonMax * g0AtEps) - pressureAtEpsCutoff[cell];
   }*/
    m_partP = max(dimensionedScalar("0",dimensionSet(1,-1,-2,0,0),0.),m_partP);
 // Info << "LAGRANGIAN vikrant: Pressure test " <<    m_partP    << endl; //by VV
  //  Info << "LAGRANGIAN vikrant: Pressure " <<    eps    << endl; //by VV
    m_particlePressureInterp->UpdateField();

}
// ************************************************************************************************ //

// ************************************************************************************************ //
// Below this line particle pressure models are incomplete or unstable, using these is at your own
// risk. All best working models are ABOVE this line.
// ************************************************************************************************ //

ParticlePressureGradientForce::ParticlePressureGradientForce( std::shared_ptr<ExtractedMeshData> mesh, volScalarField& alpha, volVectorField& Up, double epsilonMax, std::string weightingTechnique )
    :   Force("particlePressureGradientForce")
    ,   m_epsilonMax(epsilonMax)
    ,   m_alpha(alpha)
    ,   m_Up(Up)
    ,   m_weightingTechnique(weightingTechnique)
{

    if( m_weightingTechnique == "nearestNeighbour" )
    {
        Info << "LAGRANGIAN: Adding particle pressure gradient force with weighting " << m_weightingTechnique << endl;
        m_UpInterp = std::make_shared< NearestNeighbourInterpolation< Foam::vector > >(mesh,m_Up,false);
    }
    else if( m_weightingTechnique == "cellPoint" )
    {
        Info << "LAGRANGIAN: Adding particle pressure gradient force with weighting " << m_weightingTechnique << endl;
        m_UpInterp = std::make_shared< CellPointInterpolation< Foam::vector > >(mesh,m_Up,false);
    }
    else if( m_weightingTechnique == "trilinear" )
    {
        Info << "LAGRANGIAN: Adding particle pressure gradient force with weighting " << m_weightingTechnique << endl;
         m_UpInterp = std::make_shared< TriLinearInterpolation< Foam::vector > >(mesh,m_Up,false);
     //  m_UpInterp = std::make_shared< ConstantDifferenceInterpolation< Foam::vector > >(mesh,m_Up[0],false);

    }
    else
        SeriousError << "LAGRANGIAN: Interpolation technique for particle pressure gradient not recognized!" << endl;
}

HarrisCrightonRelCorrVel::HarrisCrightonRelCorrVel( Foam::fvMesh& ofMesh, std::shared_ptr<ExtractedMeshData> mesh, volScalarField& partP, volVectorField& gradPartP, volScalarField& alpha, volVectorField& Up, double pStar, double epsilonMax, double beta, double e, double particleMass, std::string weightingTechnique, double particleDensity, double deltaT )
   :   ParticlePressureGradientForce(mesh,alpha,Up,epsilonMax,weightingTechnique)
   ,   m_ofMesh(ofMesh)
   ,   m_pStar(pStar)
   ,   m_beta(beta)
   ,   m_e(e)
   ,   m_particleMass(particleMass)
   ,   m_partP(partP)
   ,   m_gradPartP(gradPartP)
   ,   m_particleDensity(particleDensity)
   ,   m_deltaT(deltaT)
{

    // VV

    m_particleFraction = std::make_shared<ParticleMeshField>(ofMesh,mesh,"particlePressure"); // VV

    m_cellCount = std::make_shared<volScalarField>
            (
       IOobject
       (
           "particlesInCellCount",
           "0",
           ofMesh,
           IOobject::NO_READ,
           IOobject::AUTO_WRITE
       ),
       ofMesh,
       0.0
   );


   m_comVel = std::make_shared<volVectorField>
           (
      IOobject
      (
           "centerOfMassVelocity",
          "0",
          ofMesh,
          IOobject::NO_READ,
          IOobject::AUTO_WRITE
      ),
      ofMesh,
      dimensionedVector("0", dimensionSet(0,1,-1,0,0), Foam::vector::zero)
  );

   // vv
    m_gradAlpha = std::make_shared<volVectorField>
    (
        IOobject
        (
            "gradAlpha",
            "0",
            ofMesh,
            IOobject::NO_READ,
            IOobject::AUTO_WRITE
        ),
        ofMesh,
        dimensionedVector
        (
            "0",
            dimensionSet(0,-1,0,0,0),
            Foam::vector::zero
         ),
        zeroGradientFvPatchVectorField::typeName
    );
    *m_gradAlpha = fvc::grad(alpha);



    if( m_weightingTechnique == "nearestNeighbour" )
    {
        Info << "LAGRANGIAN: Adding particle pressure gradient force with weighting " << m_weightingTechnique << endl;
        m_gradPartPInterp = std::make_shared< NearestNeighbourInterpolation< Foam::vector > >(mesh,m_gradPartP,false);
        m_alphaInterp = std::make_shared< NearestNeighbourInterpolation< Foam::scalar > >(mesh,m_alpha,false);
        m_gradAlphaInterp = std::make_shared< NearestNeighbourInterpolation< Foam::vector > >(mesh,*m_gradAlpha,false);
    }
    else if( m_weightingTechnique == "cellPoint" )
    {
        Info << "LAGRANGIAN: Adding particle pressure gradient force with weighting " << m_weightingTechnique << endl;
        m_gradPartPInterp = std::make_shared< CellPointInterpolation< Foam::vector > >(mesh,m_gradPartP,false);
        m_alphaInterp = std::make_shared< CellPointInterpolation< Foam::scalar > >(mesh,m_alpha,false);
        m_gradAlphaInterp = std::make_shared< CellPointInterpolation< Foam::vector > >(mesh,*m_gradAlpha,false);
    }
    else if( m_weightingTechnique == "trilinear" )
    {
        Info << "LAGRANGIAN: Adding particle pressure gradient force with weighting " << m_weightingTechnique << endl;
        m_gradPartPInterp = std::make_shared< TriLinearInterpolation< Foam::vector > >(mesh,m_gradPartP,false);
        m_alphaInterp = std::make_shared< TriLinearInterpolation< Foam::scalar > >(mesh,m_alpha,false);
        m_gradAlphaInterp = std::make_shared< TriLinearInterpolation< Foam::vector > >(mesh,*m_gradAlpha,false);

    }
    else
        SeriousError << "LAGRANGIAN: Interpolation technique for particle pressure gradient not recognized!" << endl;

  //  UpdateField(alpha);
}

LunCapped::LunCapped( Foam::fvMesh& ofMesh, std::shared_ptr<ExtractedMeshData> mesh, volScalarField& alpha, volVectorField& Up, double epsilonMax, double e, std::string weightingTechnique, double particleDensity, double deltaT, double velocityLimit, std::shared_ptr<volScalarField> granT )
   :   ParticlePressureGradientForce(mesh,alpha,Up,epsilonMax,weightingTechnique)
   ,   m_e(e)
   ,   m_particleDensity(particleDensity)
   ,   m_deltaT(deltaT)
   ,   m_velocityLimit(velocityLimit)
   ,   m_granT(granT)
{
    m_particlePressure = std::make_shared<ParticleMeshField>(ofMesh,mesh,"particlePressure");

    Info << "LAGRANGIAN: particle pressure ==> Gradient of particle pressure trilinearly interpolated from face gradient values!!!" << endl;
    if( m_weightingTechnique == "nearestNeighbour" )
    {
        Info << "LAGRANGIAN: Adding particle pressure gradient force with interpolation of local solid volume fraction " << m_weightingTechnique << endl;
        m_alphaInterp = std::make_shared< NearestNeighbourInterpolation< Foam::scalar > >(mesh,m_alpha,false);
    }
    else if( m_weightingTechnique == "cellPoint" )
    {
        Info << "LAGRANGIAN: Adding particle pressure gradient force with interpolation of local solid volume fraction " << m_weightingTechnique << endl;
        m_alphaInterp = std::make_shared< CellPointInterpolation< Foam::scalar > >(mesh,m_alpha,false);
    }
    else if( m_weightingTechnique == "trilinear" )
    {
        Info << "LAGRANGIAN: Adding particle pressure gradient force with interpolation of local solid volume fraction" << m_weightingTechnique << endl;
        m_alphaInterp = std::make_shared< TriLinearInterpolation< Foam::scalar > >(mesh,m_alpha,false);
    }
    else
        SeriousError << "LAGRANGIAN: Interpolation technique for particle pressure gradient (for local solid volume fraction) not recognized!" << endl;
}

HarrisCrightonSmoothed::HarrisCrightonSmoothed( Foam::fvMesh& ofMesh, std::shared_ptr<ExtractedMeshData> mesh, volScalarField& alpha, volVectorField& Up, double pStar, double epsilonMax, double beta, std::string weightingTechnique, double particleDensity, double deltaT, double velocityLimit, double pressureCutoff )
   :   ParticlePressureGradientForce(mesh,alpha,Up,epsilonMax,weightingTechnique)
   ,   m_pStar(pStar)
   ,   m_beta(beta)
   ,   m_particleDensity(particleDensity)
   ,   m_deltaT(deltaT)
   ,   m_velocityLimit(velocityLimit)
   ,   m_pressureCutoff(pressureCutoff)
{
    m_particlePressure = std::make_shared<ParticleMeshField>(ofMesh,mesh,"particlePressure");

    m_presAtCutoff = m_pStar * std::pow(m_pressureCutoff,m_beta) / (m_epsilonMax - m_pressureCutoff);

    Info << "LAGRANGIAN: particle pressure ==> Gradient of particle pressure trilinearly interpolated from face gradient values!!!" << endl;
    if( m_weightingTechnique == "nearestNeighbour" )
    {
        Info << "LAGRANGIAN: Adding particle pressure gradient force with interpolation of local solid volume fraction " << m_weightingTechnique << endl;
        m_alphaInterp = std::make_shared< NearestNeighbourInterpolation< Foam::scalar > >(mesh,m_alpha,false);
    }
    else if( m_weightingTechnique == "cellPoint" )
    {
        Info << "LAGRANGIAN: Adding particle pressure gradient force with interpolation of local solid volume fraction " << m_weightingTechnique << endl;
        m_alphaInterp = std::make_shared< CellPointInterpolation< Foam::scalar > >(mesh,m_alpha,false);
    }
    else if( m_weightingTechnique == "trilinear" )
    {
        Info << "LAGRANGIAN: Adding particle pressure gradient force with interpolation of local solid volume fraction" << m_weightingTechnique << endl;
        m_alphaInterp = std::make_shared< TriLinearInterpolation< Foam::scalar > >(mesh,m_alpha,false);
    }
    else
        SeriousError << "LAGRANGIAN: Interpolation technique for particle pressure gradient (for local solid volume fraction) not recognized!" << endl;
}

HarrisCrightonLun::HarrisCrightonLun( Foam::fvMesh& ofMesh, std::shared_ptr<ExtractedMeshData> mesh, volScalarField& alpha, volVectorField& Up, double pStar, double epsilonMax, double beta, double particleMass, std::string weightingTechnique, double particleDensity, double deltaT, double velocityLimit, double pressureCutoff, double e, std::shared_ptr<volScalarField> granT )
    :   ParticlePressureGradientForce(mesh,alpha,Up,epsilonMax,weightingTechnique)
   ,   m_e(e)
   ,   m_pStar(pStar)
   ,   m_beta(beta)
   ,   m_particleMass(particleMass)
   ,   m_particleDensity(particleDensity)
   ,   m_deltaT(deltaT)
   ,   m_velocityLimit(velocityLimit)
   ,   m_pressureCutoff(pressureCutoff)
   ,   m_granT(granT)
{
    m_particlePressure = std::make_shared<ParticleMeshField>(ofMesh,mesh,"particlePressure");
    m_particlePressureLun = std::make_shared<ParticleMeshField>(ofMesh,mesh,"particlePressure"); // VV
    m_particleFraction = std::make_shared<ParticleMeshField>(ofMesh,mesh,"particlePressure"); // VV
    m_particleGasFraction = std::make_shared<ParticleMeshField>(ofMesh,mesh,"particlePressure"); // VV //

    m_tensorFields = std::make_shared<ParticleTensorFields>(ofMesh);//VV
    m_presAtCutoff = m_pStar * std::pow(m_pressureCutoff,m_beta) / (m_epsilonMax - m_pressureCutoff);

    // VV

     m_cellCount = std::make_shared<volScalarField>
             (
        IOobject
        (
            "particlesInCellCount",
            "0",
            ofMesh,
            IOobject::NO_READ,
            IOobject::AUTO_WRITE
        ),
        ofMesh,
        0.0
    );


    m_comVel = std::make_shared<volVectorField>
            (
       IOobject
       (
            "centerOfMassVelocity",
           "0",
           ofMesh,
           IOobject::NO_READ,
           IOobject::AUTO_WRITE
       ),
       ofMesh,
       dimensionedVector("0", dimensionSet(0,1,-1,0,0), Foam::vector::zero)
   );

    m_gradAlpha = std::make_shared<volVectorField>
    (
        IOobject
        (
            "gradAlpha",
            "0",
            ofMesh,
            IOobject::NO_READ,
            IOobject::AUTO_WRITE
        ),
        ofMesh,
        dimensionedVector
        (
            "0",
            dimensionSet(0,-1,0,0,0),
            Foam::vector::zero
         ),
        zeroGradientFvPatchVectorField::typeName
    );
    *m_gradAlpha = fvc::grad(alpha);



   //VV

    Info << "LAGRANGIAN: particle pressure ==> Gradient of particle pressure trilinearly interpolated from face gradient values!!!" << endl;
    if( m_weightingTechnique == "nearestNeighbour" )
    {
        Info << "LAGRANGIAN: Adding particle pressure gradient force with interpolation of local solid volume fraction " << m_weightingTechnique << endl;
        m_alphaInterp = std::make_shared< NearestNeighbourInterpolation< Foam::scalar > >(mesh,m_alpha,false);
        m_gradAlphaInterp = std::make_shared< NearestNeighbourInterpolation< Foam::vector > >(mesh,*m_gradAlpha,false); // VV
    }
    else if( m_weightingTechnique == "cellPoint" )
    {
        Info << "LAGRANGIAN: Adding particle pressure gradient force with interpolation of local solid volume fraction " << m_weightingTechnique << endl;
        m_alphaInterp = std::make_shared< CellPointInterpolation< Foam::scalar > >(mesh,m_alpha,false);
        m_gradAlphaInterp = std::make_shared< CellPointInterpolation< Foam::vector > >(mesh,*m_gradAlpha,false); // VV

    }
    else if( m_weightingTechnique == "trilinear" )
    {
        Info << "LAGRANGIAN: Adding particle pressure gradient force with interpolation of local solid volume fraction" << m_weightingTechnique << endl;
        m_alphaInterp = std::make_shared< TriLinearInterpolation< Foam::scalar > >(mesh,m_alpha,false);
        m_gradAlphaInterp = std::make_shared< TriLinearInterpolation< Foam::vector > >(mesh,*m_gradAlpha,false); // VV
       // m_gradAlphaInterp = std::make_shared< CellPointInterpolation< Foam::vector > >(mesh,*m_gradAlpha,false); // VV



    }
    else
        SeriousError << "LAGRANGIAN: Interpolation technique for particle pressure gradient (for local solid volume fraction) not recognized!" << endl;
}

OpenFOAMHarrisCrightonAbsCorrVel::OpenFOAMHarrisCrightonAbsCorrVel( Foam::fvMesh& ofMesh, std::shared_ptr<ExtractedMeshData> mesh, volScalarField& alpha, volVectorField& Up, double pStar, double epsilonMax, double beta, double e, double particleMass, std::string weightingTechnique, double particleDensity, double deltaT, const dictionary& dict )
   :   ParticlePressureGradientForce(mesh,alpha,Up,epsilonMax,weightingTechnique)
   ,   m_ofMesh(ofMesh)
   ,   m_pStar(pStar)
   ,   m_beta(beta)
   ,   m_e(e)
   ,   m_particleMass(particleMass)
   ,   m_particleDensity(particleDensity)
   ,   m_deltaT(deltaT)
   ,   m_dict(dict)
{
    volumeAverage_= (Foam::AveragingMethod<scalar>::New
        (
            IOobject
            (
                "volumeAverage",
                "0",
                ofMesh,
                IOobject::NO_READ,
                IOobject::AUTO_WRITE
            ),
            dict,
            ofMesh
        ));

    uAverage_= (Foam::AveragingMethod<Foam::vector>::New
        (
            IOobject
            (
                "uAverage",
                "0",
                ofMesh,
                IOobject::NO_READ,
                IOobject::AUTO_WRITE
             ),
            dict,
            ofMesh
        ));

    massAverage_= (Foam::AveragingMethod<scalar>::New
        (
            IOobject
            (
                "massAverage",
                "0",
                ofMesh,
                IOobject::NO_READ,
                IOobject::AUTO_WRITE
             ),
            dict,
            ofMesh
        ));
}

MFixCorrVel::MFixCorrVel( Foam::fvMesh& ofMesh, std::shared_ptr<ExtractedMeshData> mesh, volScalarField& alpha, volVectorField& Up, double epsilonMax, double e1, double e2, std::string weightingTechnique, bool gravity )
    :   ParticlePressureGradientForce(mesh,alpha,Up,epsilonMax,weightingTechnique)
    ,   m_e1(e1)
    ,   m_e2(e2)
    ,   m_applyGravity(gravity)
{

    Info << "LAGRANGIAN: WARNING; assuming gravity is acting in negative z-direction." <<endl;

    m_particleFraction = std::make_shared<ParticleMeshField>(ofMesh,mesh,"particlePressure"); // VV
    m_coloringFunction = std::make_shared<volScalarField>
    (
        IOobject
        (
            "coloringField",
            "0",
            ofMesh,
            IOobject::NO_READ,
            IOobject::AUTO_WRITE
        ),
        ofMesh,
        0,
        zeroGradientFvPatchVectorField::typeName
    );

    m_impulseVelField = std::make_shared<volVectorField>
    (
        IOobject
        (
            "impulseVelField",
            "0",
            ofMesh,
            IOobject::NO_READ,
            IOobject::AUTO_WRITE
        ),
        ofMesh,
        dimensionedVector
        (
            "0",
            dimensionSet(0,-1,0,0,0),
            Foam::vector::zero
        ),
        zeroGradientFvPatchVectorField::typeName
    );

    // VV
   m_cellCount = std::make_shared<volScalarField>
            (
       IOobject
       (
           "particlesInCellCount",
           "0",
           ofMesh,
           IOobject::NO_READ,
           IOobject::AUTO_WRITE
       ),
       ofMesh,
       0.0
   );


   m_comVel = std::make_shared<volVectorField>
           (
      IOobject
      (
           "centerOfMassVelocity",
          "0",
          ofMesh,
          IOobject::NO_READ,
          IOobject::AUTO_WRITE
      ),
      ofMesh,
      dimensionedVector("0", dimensionSet(0,1,-1,0,0), Foam::vector::zero)
  );

   //VV
    if( m_weightingTechnique == "nearestNeighbour" )
    {
        Info << "LAGRANGIAN: Adding particle pressure gradient force with weighting " << m_weightingTechnique << endl;
        m_impulseVelFieldInterp = std::make_shared< NearestNeighbourInterpolation< Foam::vector > >(mesh,*m_impulseVelField,false);
    }
    else if( m_weightingTechnique == "cellPoint" )
    {
        Info << "LAGRANGIAN: Adding particle pressure gradient force with weighting " << m_weightingTechnique << endl;
        m_impulseVelFieldInterp = std::make_shared< CellPointInterpolation< Foam::vector > >(mesh,*m_impulseVelField,false);
    }
    else if( m_weightingTechnique == "trilinear" )
    {
        Info << "LAGRANGIAN: Adding particle pressure gradient force with weighting " << m_weightingTechnique << endl;
        m_impulseVelFieldInterp = std::make_shared< TriLinearInterpolation< Foam::vector > >(mesh,*m_impulseVelField,false);
    }
    else
        SeriousError << "LAGRANGIAN: Interpolation technique for particle pressure gradient not recognized!" << endl;
}

void HarrisCrightonRelCorrVel::UpdateFields( ParticleList& particleList )
{

    *m_cellCount = 0.;
  //  *m_comPos = dimensionedVector("0", dimensionSet(0,1,0,0,0), Foam::vector::zero);
    *m_comVel = dimensionedVector("0", dimensionSet(0,1,-1,0,0), Foam::vector::zero);

    for( auto& particle : particleList )
    {
        int idx = particle->GetFluidCellIndex();
       // Foam::vector pos = particle->GetPosition();
      //  Foam::vector vel = particle->GetVelocity();
     //   double volume = m_particleMass / m_particleDensity;

        (*m_cellCount)[idx]++;
       // (*m_comPos)[idx] += (particle->GetPosition() - (*m_comPos)[idx])/((*m_cellCount)[idx]);
      //   (*m_comVel)[idx] += particle->GetVelocity() ;
        (*m_comVel)[idx] +=(particle->GetVelocity() - (*m_comVel)[idx])/((*m_cellCount)[idx]);
    }
   m_Up = *m_comVel;

  //  (*m_comVel) = (*m_comVel)/(*m_cellCount);
   // (*m_comVel)[idx] +=  (*m_comVel)[idx]/((*m_cellCount)[idx]);

 m_UpInterp->UpdateField();


    // Harrison - Crighton isotropic particle pressure
    for( int cell = 0; cell < m_alpha.internalField().size(); cell++ )
    {
        double epsilon = 1. - m_alpha[cell];
        // Retain value of previous time-step for overpacked cells
      //  if( epsilon >= m_epsilonMax )
        //    continue;
        if( epsilon >= 0.5)
        m_partP[cell] = m_pStar * std::pow(epsilon,m_beta) / max((m_epsilonMax - epsilon),1e-7*(1-epsilon));

        m_particleFraction->SetCellCenterValue(cell,epsilon);

    }

    m_particleFraction->ComputeFaceGradients();

    m_partP.correctBoundaryConditions();

    m_gradPartP = fvc::grad(m_partP);
    m_gradPartP.correctBoundaryConditions();

    m_gradPartPInterp->UpdateField();
    m_alphaInterp->UpdateField();

   *m_gradAlpha = fvc::grad(m_alpha);
    m_gradAlpha->correctBoundaryConditions();
    m_gradAlphaInterp->UpdateField();

    m_UpInterp->UpdateField();
}

void OpenFOAMHarrisCrightonAbsCorrVel::UpdateFields( ParticleList& particleList )
{
    volumeAverage_() = 0;
    uAverage_() = Foam::vector::zero;
    massAverage_() = 0;

    for( auto& particle : particleList )
    {
        int cellIdx = particle->GetFluidCellIndex();
        Foam::vector pos = particle->GetPosition();
        Foam::vector vel = particle->GetVelocity();
        double volume = m_particleMass / m_particleDensity;

        int tetFaceI = 0;
        int tetPointI = 0;

        m_ofMesh.findTetFacePt(cellIdx,pos,tetFaceI,tetPointI);
        tetIndices tetIs(cellIdx,tetFaceI,tetPointI,m_ofMesh);

        // similar to OF in MPPICParcelTrackingDatal.H, by VV
        volumeAverage_->add(pos, tetIs, volume); // for solidFraction, (!! dual mesh) VV
        uAverage_->add(pos, tetIs, m_particleMass*vel);
        massAverage_->add(pos, tetIs, m_particleMass);

      }


    volumeAverage_->average();
    massAverage_->average();
    uAverage_->average(massAverage_);

    stressAverage_ = (Foam::AveragingMethod<scalar>::New
        (
            IOobject
            (
                "stressAverage",
                "0",
                m_ofMesh,
                IOobject::NO_READ,
                IOobject::AUTO_WRITE
            ),
            m_dict,
            m_ofMesh
         ));

 //if (volumeAverage_ < 0.6)
   stressAverage_() = \
        m_pStar
      * pow(volumeAverage_(), m_beta)
      / (max
        (
            m_epsilonMax - volumeAverage_(),
            max(1e-7*(1.0 - volumeAverage_()), SMALL)
        ));


  // Info << "LAGRANGIAN vikrant OFAbs: " << volumeAverage_() << endl;
 // Info << "LAGRANGIAN vikrant: " << stressAverage_() << endl;
  //   stressAverage_() = m_pStar * pow(volumeAverage_(), m_beta-1.)*(volumeAverage_() + m_beta*(m_epsilonMax-volumeAverage_()))/pow(m_epsilonMax-volumeAverage_(),2.0) - 198.28;
             // m_partP = m_pStar * pow(eps,m_beta-1.) * (eps+m_beta*(m_epsilonMax-eps)) /pow(m_epsilonMax-eps,2.0) - m_pressureAtEpsCutoff;

    // stressAverage_() = min(1000.0,stressAverage_());

      // derivative below by VV
  //  m_partP = m_pStar * pow(eps,m_beta-1.) * (eps+m_beta*(m_epsilonMax-eps)) /
   //         pow(m_epsilonMax-eps,2.0) - m_pressureAtEpsCutoff;

 }

void MFixCorrVel::UpdateFields( ParticleList& particleList )
{

    *m_cellCount = 0.;
    *m_comVel = dimensionedVector("0", dimensionSet(0,1,-1,0,0), Foam::vector::zero);

    for( auto& particle : particleList )
    {
        int idx = particle->GetFluidCellIndex();
       (*m_cellCount)[idx]++;
       (*m_comVel)[idx] +=(particle->GetVelocity() - (*m_comVel)[idx])/((*m_cellCount)[idx]);
    }
   m_Up = *m_comVel;
   m_UpInterp->UpdateField();


    *m_coloringFunction = 0.;

    for( int cell = 0; cell < m_alpha.internalField().size(); cell++ )
    {
        double epsilon = 1. - m_alpha[cell];
        if( epsilon >= m_epsilonMax )
            (*m_coloringFunction)[cell] = epsilon;

         m_particleFraction->SetCellCenterValue(cell,epsilon);
    }
    m_coloringFunction->correctBoundaryConditions();

    m_particleFraction->ComputeFaceGradients();


    m_UpInterp->UpdateField();

    *m_impulseVelField = -fvc::grad(*m_coloringFunction);
    m_impulseVelFieldInterp->UpdateField();
}


Foam::vector HarrisCrightonAbsCorrVel::CorrectVelocity( std::shared_ptr<Particle> particle )
{




    const auto& vel = particle->GetVelocity();
    const auto& pos = particle->GetPosition();

    auto localGradP = m_gradPartPInterp->Interpolate(pos);
    auto localVoidFraction = m_alphaInterp->Interpolate(pos);
   // auto localGradVoidFraction = m_gradAlphaInterp->Interpolate(pos);
    auto localGradVoidFraction = m_particleFraction->GetLocalGradient(pos);

    auto localUpCell = m_UpInterp->Interpolate(pos);
    auto uRel = vel - localUpCell;

    auto uCorr = Foam::vector::zero;

   // uCorr = - m_deltaT * localGradP / ( (1 - localVoidFraction) * m_particleDensity ) ; // VV
    // Correction only applied if particle is moving towards a denser region
    // See equation 39 in D.M. Snider; An incompessible three-dimensional Multiphase
    // Particle-in-Cell Model for dense Particle Flows

   if((uRel & localGradVoidFraction) > 0) // Inner product less than zero
    {
        uCorr = - m_deltaT * localGradP / ( (1 - localVoidFraction) * m_particleDensity ) ;
    }



  uCorr =

    minMod
    (
        uCorr,
      // represents 'bouncing' off a dense region
      - (1.0 + m_e)*uRel *
      mag(vel)/max(mag(uRel),SMALL)
    );


  //   test 1
  /*
    if((uCorr & uRel) > 0)
            uCorr = 0.0 * uRel;
    else
    {
        if(mag(uCorr & uRel) > (1.0 + m_e)*mag(uRel) *mag(vel))
            uCorr = - (1.0 + m_e)*uRel * mag(vel)/(mag(uRel));
         // uCorr =  -(1.0 + m_e)*uRel * mag(vel)/max(mag(uRel),SMALL);// Abs like OF

    }
    */

    return uCorr;

}

void LunCapped::UpdateFields( ParticleList& particleList )
{
    // Harrison - Crighton isotropic particle pressure
    for( int cell = 0; cell < m_alpha.internalField().size(); cell++ )
    {
        double epsilon = 1. - m_alpha[cell];
        if( epsilon >= m_epsilonMax )
            continue;
        double P = (1 + 2*(1+m_e) * epsilon *
                    MathUtils::ComputeRadialDistributionFunction(epsilon,m_epsilonMax) ) *
                epsilon * m_particleDensity * (*m_granT)[cell];
        // Retain value of previous time-step for overpacked cells
        if( P > (m_particlePressure->GetMinimumCellDimension() * m_epsilonMax * \
                     m_velocityLimit * \
                     m_particleDensity / (m_deltaT) ) )
            continue;
        m_particlePressure->SetCellCenterValue(cell,P);
    }

    m_particlePressure->ComputeFaceGradients();


    m_alphaInterp->UpdateField();
    m_UpInterp->UpdateField();
}
Foam::vector LunCapped::CorrectVelocity( std::shared_ptr<Particle> particle )
{
    const auto& pos = particle->GetPosition();

    auto localGradP = m_particlePressure->GetLocalGradient(pos);
    auto localVoidFraction = m_alphaInterp->Interpolate(pos);

    return - m_deltaT * localGradP / ( (1 - localVoidFraction) * m_particleDensity );
}

void HarrisCrightonSmoothed::UpdateFields( ParticleList& particleList )
{
    // Harrison - Crighton isotropic particle pressure
    for( int cell = 0; cell < m_alpha.internalField().size(); cell++ )
    {
        double epsilon = 1. - m_alpha[cell];
        double P = 0.0;

        if( epsilon > m_pressureCutoff )
        {
          P = m_pStar * std::pow(epsilon,m_beta) / (m_epsilonMax - epsilon) - m_presAtCutoff;

       //   P = m_pStar*std::pow((epsilon - m_pressureCutoff),m_beta)/std::pow((max(m_epsilonMax - epsilon,max(1e-7*(1.0 - epsilon), SMALL))),m_velocityLimit);


       /*     double maxP = (m_particlePressure->GetMinimumCellDimension() * m_epsilonMax * \
                         m_velocityLimit * m_particleDensity / (m_deltaT) );

            // Retain value of previous time-step for overpacked cells
            if( epsilon >= m_epsilonMax  || P > maxP )
                continue;
       */
        }
       // Info << "LAGRANGIAN vikrant: Coefficent Pressure" <<  P << endl;
        m_particlePressure->SetCellCenterValue(cell,P);

    }
    m_particlePressure->ComputeFaceGradients();


    m_alphaInterp->UpdateField();
    m_UpInterp->UpdateField();

}

Foam::vector HarrisCrightonSmoothed::CorrectVelocity( std::shared_ptr<Particle> particle )
{
    const auto& pos = particle->GetPosition();

    auto localGradP = m_particlePressure->GetLocalGradient(pos);
    auto localVoidFraction = m_alphaInterp->Interpolate(pos);

    return - m_deltaT * localGradP / ( (1 - localVoidFraction) * m_particleDensity );
}

void HarrisCrightonLun::UpdateFields( ParticleList& particleList )
{
       *m_cellCount = 0.;
       *m_comVel = dimensionedVector("0", dimensionSet(0,1,-1,0,0), Foam::vector::zero);

       for( auto& particle : particleList )
       {
           int idx = particle->GetFluidCellIndex();
          (*m_cellCount)[idx]++;
          (*m_comVel)[idx] +=(particle->GetVelocity() - (*m_comVel)[idx])/((*m_cellCount)[idx]);
       }
      m_Up = *m_comVel;
      m_UpInterp->UpdateField();

   for( int cell = 0; cell < m_alpha.internalField().size(); cell++ )
    {
      double epsilon = 1. - m_alpha[cell];
      double P = 0.0;
      double PL = 0.0;
      /*Lun pressure for dilute regium*/
       if( epsilon < m_pressureCutoff )
       {
       if( epsilon < m_epsilonMax )
         PL = (1 + 2*(1+m_e) * epsilon * MathUtils::ComputeRadialDistributionFunction(epsilon,m_epsilonMax) ) *
             epsilon * m_particleDensity * (*m_granT)[cell];
        }


      if( epsilon > m_pressureCutoff )
      {

          if (m_velocityLimit == 1.0)
          {
              P  = m_pStar * std::pow(epsilon,m_beta) / (max(m_epsilonMax - epsilon,max(1e-7*(1.0 - epsilon), SMALL)));
           }

      if (m_velocityLimit == 3.0)
      {
       P = m_pStar*std::pow((epsilon - m_pressureCutoff),m_beta)/std::pow((max(m_epsilonMax - epsilon,max(1e-7*(1.0 - epsilon), SMALL))),m_velocityLimit);

      }
      if (m_velocityLimit == 5.0)
      {
       P = m_pStar*std::pow((epsilon - m_pressureCutoff),m_beta)/std::pow((max(m_epsilonMax - epsilon,max(1e-7*(1.0 - epsilon), SMALL))),m_velocityLimit);

        }
      if (m_velocityLimit == 6.0)
      {
       P = m_pStar*epsilon*std::pow((epsilon - m_pressureCutoff),m_beta)/std::pow((max(m_epsilonMax - epsilon,max(1e-7*(1.0 - epsilon), SMALL))),5)  ;

      }
      }

   /*   if( epsilon > m_pressureCutoff )
        //  if( epsilon < m_epsilonMax )
      {
     //  P  = m_pStar * std::pow(epsilon,m_beta) / (max(m_epsilonMax - epsilon,max(1e-7*(1.0 - epsilon), SMALL)));
     //  P = 0.05*std::pow((epsilon - m_pressureCutoff),2)/std::pow((m_epsilonMax - epsilon),3);
      // P = 0.1*epsilon*std::pow((epsilon - m_pressureCutoff),2)/std::pow((max(m_epsilonMax - epsilon,max(1e-7*(1.0 - epsilon), SMALL))),5);
       P = 0.05*std::pow((epsilon - m_pressureCutoff),2)/std::pow((max(m_epsilonMax - epsilon,max(1e-7*(1.0 - epsilon), SMALL))),3);
     //  P += m_pStar * std::pow(epsilon,m_beta) / (m_epsilonMax - epsilon) - m_presAtCutoff;
       }
       */


        m_particlePressure->SetCellCenterValue(cell,P);
        m_particleFraction->SetCellCenterValue(cell,epsilon);
        m_particleGasFraction->SetCellCenterValue(cell,m_alpha[cell]);
        m_particlePressureLun->SetCellCenterValue(cell,PL);

     }
      m_particlePressure->ComputeFaceGradients();
      m_particleFraction->ComputeFaceGradients();
      m_particlePressureLun->ComputeFaceGradients();
      m_particleGasFraction->ComputeFaceGradients();

      m_alphaInterp->UpdateField();
      m_UpInterp->UpdateField();

}

Foam::vector HarrisCrightonLun::CorrectVelocity( std::shared_ptr<Particle> particle )
{
    const auto& pos = particle->GetPosition();
    const auto& vel = particle->GetVelocity();
    auto localUpCell = m_UpInterp->Interpolate(pos);
  //  auto localGradVoidFraction = m_gradAlphaInterp->Interpolate(pos);
    auto localGradVoidFraction = m_particleFraction->GetLocalGradient(pos);
    auto localGradP = m_particlePressure->GetLocalGradient(pos);
    auto localGradPL = m_particlePressureLun->GetLocalGradient(pos);
  //  auto localVoidFraction = m_alphaInterp->Interpolate(pos);
   auto localVoidFraction = m_particleGasFraction->GetLocalinter(pos);

    auto uRel = vel - localUpCell;
    auto uCorr = Foam::vector::zero;

    auto uCorrLun = Foam::vector::zero;
   // uCorrLun = - m_deltaT * localGradPL / ( (1 - localVoidFraction) * m_particleDensity ) ;
    uCorrLun = - m_deltaT * (localGradPL) / ( (1 - localVoidFraction) * m_particleDensity\
             * (1 + m_deltaT * particle->GetDragCoefficient() / m_particleMass ) ) ;

    if((uRel & (localGradVoidFraction)) > 0)
      {
     uCorr = - m_deltaT * (localGradP)/ ( (1 - localVoidFraction) * m_particleDensity ) ;
   //  uCorr = - m_deltaT * (localGradP) / ( (1 - localVoidFraction) * m_particleDensity \
     //         * (1 + m_deltaT * particle->GetDragCoefficient() / m_particleMass ) ) ;
   //  uCorrLun = - m_deltaT * localGradPL / ( (1 - localVoidFraction) * m_particleDensity ) ;
      }
    uCorr =  minMod(uCorr,- (1.0 + m_e)*uRel * mag(vel)/max(mag(uRel),SMALL));
   // uCorrLun =  minMod(uCorrLun,- (1.0 + m_e)*uRel * mag(vel)/max(mag(uRel),SMALL));
     /*
      * MINMOD scheme below*
    auto utt = Foam::vector::zero;
    auto uttt = Foam::vector::zero;
    utt = - (1.0 + m_e)*uRel * mag(vel)/max(mag(uRel),SMALL);
    uCorr = - m_deltaT * localGradP / ( (1 - localVoidFraction) * m_particleDensity ) ;
   if((uCorr & utt)>0)
    {
    if (((mag(uCorr)) < mag(utt) ))
              uCorr = uCorr;
    else
         uCorr = - (1.0 + m_e)*uRel * mag(vel)/max(mag(uRel),SMALL);
    }
    else
        uCorr = uttt;
   */

          return uCorr;
       //  return uCorr +uCorrLun;
}

Foam::vector HarrisCrightonRelCorrVel::CorrectVelocity( std::shared_ptr<Particle> particle )
{
    const auto& vel = particle->GetVelocity();
    const auto& pos = particle->GetPosition();

   auto localGradP = m_gradPartPInterp->Interpolate(pos);
   auto localVoidFraction = m_alphaInterp->Interpolate(pos);
  //  auto localGradVoidFraction = m_gradAlphaInterp->Interpolate(pos);

    auto localGradVoidFraction = m_particleFraction->GetLocalGradient(pos);


    auto localUpCell = m_UpInterp->Interpolate(pos);
    auto uRel = vel - localUpCell;

    auto uCorr = Foam::vector::zero;

    // Correction only applied if particle is moving towards a denser region
    // See equation 39 in D.M. Snider; An incompessible three-dimensional Multiphase
    // Particle-in-Cell Model for dense Particle Flows
    if((uRel & localGradVoidFraction) > 0)
    {
        uCorr = - m_deltaT * localGradP / ( (1 - localVoidFraction) * m_particleDensity \
                /* * (1 + m_deltaT * particle->GetDragCoefficient() / m_particleMass ) */) ;
    }

    uCorr =
    // Returns the smallest scalar based on the magnitude of both scalars
    // Makes sure that the velocity correction is not ridiculously large
 /*   minMod
    (
        uCorr,
     //  represents 'bouncing' off a dense region
      - (1.0 + m_e)*uRel
    );*/

    uCorr =  minMod(uCorr,- (1.0 + m_e)*uRel * mag(vel)/max(mag(uRel),SMALL));


    return uCorr;

}

Foam::vector OpenFOAMHarrisCrightonAbsCorrVel::CorrectVelocity( std::shared_ptr<Particle> particle )
{
    int cellIdx = particle->GetFluidCellIndex();
    const auto& vel = particle->GetVelocity();
    const auto& pos = particle->GetPosition();
    int tetFaceI = 0;
    int tetPointI = 0;

    m_ofMesh.findTetFacePt(cellIdx,pos,tetFaceI,tetPointI);
    const tetIndices tetIs(cellIdx,tetFaceI,tetPointI,m_ofMesh);

    // interpolated quantities
    const scalar localSolidFraction = volumeAverage_->interpolate(pos, tetIs);
    const Foam::vector localGradSolidFraction = volumeAverage_->interpolateGrad(pos, tetIs);
    const Foam::vector localUpCell = uAverage_->interpolate(pos, tetIs);

    // stress gradient
   const Foam::vector localGradP = stressAverage_->interpolateGrad(pos, tetIs);

//    if( particle->GetId()==0 )
//    {
//        Info << "pos: " <<  pos << endl;
//        Info << "vel: " <<  vel << endl;
//        Info << "cell: " << cellIdx << tetFaceI << tetPointI << endl;
//        Info << "localsolids: " << localSolidFraction << endl;
//        Info << "localGradSolids: " << localGradSolidFraction << endl;
//        Info << "localfluidVel: " << localUpCell << endl;
//        Info << "localGradP: " << localGradP << endl;
//    }

    auto uRel = vel - localUpCell;
    auto uCorr = Foam::vector::zero;


 //   uCorr = - m_deltaT * localGradP / ( localSolidFraction * m_particleDensity ) ; // VV
 //   Info << "LAGRANGIAN vikrant: " << localGradSolidFraction << endl;

    // Correction only applied if particle is moving towards a denser region
    // See equation 39 in D.M. Snider; An incompessible three-dimensional Multiphase
    // Particle-in-Cell Model for dense Particle Flows
   // uCorr = - m_deltaT * localGradP / m_particleDensity ; // comment by VV, localPartP is pressure grad, w.r.t eps, so no solid frac in denominator
     /*(1 + m_deltaT * particle->GetDragCoefficient() / m_particleMass ) */

      if((uRel & localGradSolidFraction) > 0)
    {
       uCorr = - m_deltaT * localGradP / ( localSolidFraction * m_particleDensity ) ; // orignal
    }

        // if (localGradP[0] < 100 && localGradP[1] < 100 && localGradP[2] < 100)
       //    uCorr = - m_deltaT * localGradP / ( localSolidFraction * m_particleDensity ) ;

   // uCorr = minMod(uCorr, 1000*uRel);

  // if( particle->GetId()==0 )
   // {
     //   Info << "Unadj corr: " << uCorr << endl;
     //   Info << "Rebound corr: " << - (1.0 + m_e)*uRel << endl;
     //   Info << "Urel: " << uRel << endl;
     //   Info << "res coefficient: " << m_e << endl;
   // }

 //Info << "LAGRANGIAN VIKRANT: grad " << (uRel & localGradSolidFraction) << endl;
// Info << "LAGRANGIAN VIKRANT:  22" << - (1.0 + m_e)*uRel *mag(vel)/max(mag(uRel),SMALL) << endl;

  uCorr =
    // Returns the smallest scalar based on the magnitude of both scalars
   // Makes sure that the velocity correction is not ridiculously large
   minMod
  (
        uCorr,
      // represents 'bouncing' off a dense region
     - (1.0 + m_e)*uRel *
       mag(vel)/max(mag(uRel),SMALL)

    );



 /* uCorr = - m_deltaT * localGradP / ( localSolidFraction * m_particleDensity ) ;
  if((uCorr & uRel) > 0)
           uCorr = 0.0 * uRel;


  else
      {
          if(mag(uCorr & uRel) > (1.0 + m_e)*mag(uRel) *mag(uRel))
         uCorr = - (1.0 + m_e)*uRel ;//    uRel * mag(vel)/(mag(uRel));

      }

*/

/*
    if((uCorr & uRel) > 0)
            uCorr = 0.0 * uRel;
    else
    {
        if(mag(uCorr & uRel) > (1.0 + m_e)*mag(uRel) *mag(vel))
      uCorr = - (1.0 + m_e)*uRel * mag(vel)/(mag(uRel));
     // uCorr =  -(1.0 + m_e)*uRel * mag(vel)/max(mag(uRel),SMALL);// Abs like OF


}
*/
    return uCorr;

}

Foam::vector OpenFOAMHarrisCrightonSmallTimeStep::CorrectVelocity( std::shared_ptr<Particle> particle )
{
    int cellIdx = particle->GetFluidCellIndex();
    const auto& pos = particle->GetPosition();
    int tetFaceI = 0;
    int tetPointI = 0;

    m_ofMesh.findTetFacePt(cellIdx,pos,tetFaceI,tetPointI);
    const tetIndices tetIs(cellIdx,tetFaceI,tetPointI,m_ofMesh);

    const scalar localSolidFraction =
        volumeAverage_->interpolate(pos, tetIs);

    // stress gradient
    const Foam::vector localGradP =
        stressAverage_->interpolateGrad(pos, tetIs);

    return - m_deltaT * localGradP / ( localSolidFraction * m_particleDensity );
}

Foam::vector MFixCorrVel::CorrectVelocity( std::shared_ptr<Particle> particle )
{
    const auto& vel = particle->GetVelocity();
    const auto& pos = particle->GetPosition();

    auto localUpCell = m_UpInterp->Interpolate(pos);

    auto uRel = vel - localUpCell;

    auto localImpVel = m_impulseVelFieldInterp->Interpolate(pos);
   // auto localGradVoidFraction = m_particleFraction->GetLocalGradient(pos);
  //  auto localImpVel = m_particleFraction->GetLocalGradient(pos);
    auto partVelInp = vel & localImpVel;
    auto localVelInp = localUpCell & localImpVel;

    auto uCorr = Foam::vector::zero;
    Foam::vector gravity = Foam::vector::zero;
    if( m_applyGravity )
        gravity = {0,0,-9.81};

    // Velocity correction based on MFIX implementation of MP-PIC
    // See 'Documentation of open-source MFIX-PIC software for gas
    // solids flows'
    // NOTE: without case 1b
    if( (uRel & localImpVel) < 0 )
    {
        if ((localImpVel & gravity) < 0 && (vel & gravity) > 0 )
        {
            uCorr[0] = -(1 + m_e1)*uRel[0];
            uCorr[1] = -(1 + m_e1)*uRel[1];
            uCorr[2] = -(1 + m_e1)*vel[2];
        }
        else
            uCorr = -(1 + m_e1)*uRel;

    }
    // case 1b
    else if( (vel & localUpCell) > 0 && (vel & localImpVel) < 0 )
        uCorr = (-1 + m_e2)*vel;

    if( mag(localImpVel)>1e-10 )
    {
        //case 1
        if( partVelInp < 0 && localVelInp < 0 )
        {
            if( mag(vel) > mag(localUpCell) )
            {
                if ((localImpVel & gravity) < 0 && (vel & gravity) > 0 )
                {
                    uCorr[0] = -(1 + m_e1)*uRel[0];
                    uCorr[1] = -(1 + m_e1)*uRel[1];
                    uCorr[2] = -(1 + m_e1)*vel[2];
                }
                else
                    uCorr = -(1 + m_e1)*uRel;
            }
            else
               uCorr = (m_e2 - 1)*vel;
        }
        //case 2
        else if( partVelInp < 0 && localVelInp > 0 )
            uCorr = -(1 + m_e1)*uRel;
        //case 4
        else if( partVelInp > 0 && localVelInp > 0 && (mag(vel) < mag(localUpCell)) )
           uCorr = -(1 + m_e1)*uRel;
    }
    return uCorr;
}

Foam::vector ParticlePressureGradientForce::GetForce( Particle& particle ) const
{
    SeriousError << "Not implemented!" << endl;
    throw;
}
}
