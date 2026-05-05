#include "extractedMeshData.H"
#include "particleCloud.H"
#include "pointParticle.H"
#include "vectorUtils.H"
#include "force.H"
#include "gravity.H"
#include "wallContactForce.H"
#include "dragForce.H"
#include "lagrangianio.H"
#include "alphaField.H"
#include "momentumExchangeField.H"
#include "pressureGradientForce.H"
#include "particlePressureGradientForce.H"
#include "particleVelocityFields.H"
#include "particleViscosityForce.H"

#include <math.h>

namespace MPC
{


// BF 21.01/2016 Constructor for the particle cloud, this reads in the information from the dictionary particlePropertiesDict
// The dictionary has a default header after which the number of particles is then read in using OpenFOAM commands
ParticleCloud::ParticleCloud(  Foam::fvMesh& ofMesh, const IOdictionary& particlePropertiesDict, const Foam::Time& runTime,
                              std::shared_ptr<ExtractedMeshData> mesh, volScalarField& alphaField, volScalarField& alphaNN,
                              volVectorField& ucField, volScalarField& fluidPressure,
                              volScalarField& partP, volVectorField& gradPartP, volVectorField& uP, std::shared_ptr<volScalarField> granT,
                              std::shared_ptr<FluidProperties> fluidProperties,
                              std::shared_ptr<MomentumExchangeField> momentumExchangeField)
    :   m_runTime(runTime)
    ,   m_extractedMeshData(mesh)
    ,   m_applyInitialGravity(false)
    ,   m_presGradForce(NULL)
    ,   m_dragForce(NULL)
    ,   m_partPresGradForce(NULL)
    ,   m_partViscForce(NULL)
{

    // BF 26.02.2016 Decide if the particles are injected in a random fashion or fixed arrangement
    // Setting particle injection method
    // lookupOrDefault --> looks up a word in the dictionary and if not found sets it the default value of "random"
    m_injectionMethod = word(particlePropertiesDict.lookupOrDefault("injectionMethod",word("random")));
    if( m_injectionMethod == "random" )
        m_numParticles = readScalar(particlePropertiesDict.lookup("numberOfParticles"));
    else if( m_injectionMethod == "fixed" )
    {
        m_partPosFile = word(particlePropertiesDict.lookup("fixedParticlePositions"));
        if( particlePropertiesDict.found("fixedParticleVelocities") )
            m_partVelFile = word(particlePropertiesDict.lookup("fixedParticleVelocities") );
        else
            m_partVelFile = "";
    }
    else
        SeriousError << "LAGRANGIAN: No valid injection method: " << m_injectionMethod << endl;

    // Setting general particle properties
    // BF 26.02.2016 structure is delcared in pointParticle.h header file
    m_particleProperties = std::make_shared<ParticleProperties>();

    // To get access to a sub directory within the particle properties directory
    auto particlePropSubDict = particlePropertiesDict.subOrEmptyDict("particleProperties");

    m_particleProperties->diameter = readScalar(particlePropSubDict.lookup("diameter"));
    m_particleProperties->density = readScalar(particlePropSubDict.lookup("density"));
    m_particleProperties->shape = word(particlePropSubDict.lookup("shape"));

    if( m_particleProperties->shape == "sphere" )
        m_particleProperties->volume = M_PI / 6 * pow(m_particleProperties->diameter,3);
    else
        SeriousError << "LAGRANGIAN: Shape not defined, only 'sphere' is accepted" << endl;

    // BF 26.02.2016 Set the mass of the particles
    m_particleProperties->mass = m_particleProperties->density * m_particleProperties->volume;

    // BF 26.02.2016 Set the dictionary for the forces which is a sub folder/dictionary in the particlePropertiesDict dictionary
    // Reading force list sub-directory and then set a boolean variable if present
    auto forceDict = particlePropertiesDict.subOrEmptyDict("forces");

    // Setting gravity
    if( forceDict.found("gravity") )
    {
        Info << "LAGRANGIAN: Adding gravity as a particle force " << endl;
        m_applyInitialGravity = true;

        // Apply the gravity to the particles in the vector list (need to check this fully)
        m_forceList.push_back( std::make_shared<Gravity>(m_particleProperties->mass) );
    }

    // Setting drag model
    if( forceDict.found("drag") )
    {
        bool fluid2ParticleCoupling = true;
        auto dragDict = forceDict.subOrEmptyDict("drag");

        // BF Check if the fluidToParticleCoupling is off or on
        if( word(dragDict.lookupOrDefault("fluidToParticleCoupling",word("on"))) == "off" )
        {
            Info << "LAGRANGIAN: Turning off fluid to particle coupling in drag model" << endl;
            fluid2ParticleCoupling = false;
        }

        /* BF 29.02.2016 Select the drag model */
        // Additional drag force model to be added here
        if( word(dragDict.lookup("type")) == "ErgunWenYu" )
        {
            Info << "LAGRANGIAN: Adding Ergun Wen Yu drag as a particle force " << endl;
            m_forceList.push_back( std::make_shared<ErgunWenYuDragForce>(alphaField,ucField,m_particleProperties,
                                                               fluidProperties,momentumExchangeField,
                                                               fluid2ParticleCoupling,word(dragDict.lookup("interpolation")),m_extractedMeshData) );
            m_dragForce = dynamic_pointer_cast<DragForce>(m_forceList.back());
        }
        else if( word(dragDict.lookup("type")) == "Beetstra" )
        {
            Info << "LAGRANGIAN: Adding Beetstra drag as a particle force " << endl;
            m_forceList.push_back( std::make_shared<BeetstraDragForce>(alphaField,ucField,m_particleProperties,
                                                               fluidProperties,momentumExchangeField,
                                                               fluid2ParticleCoupling,word(dragDict.lookup("interpolation")),m_extractedMeshData) );
            m_dragForce = dynamic_pointer_cast<DragForce>(m_forceList.back());
        }
        else
            SeriousError << "LAGRANGIAN: Not a known drag model " << endl;

    }

    // Setting fluid pressure gradient force
    if( forceDict.found("pressureGradient") )
    {
        m_forceList.push_back( std::make_shared<PressureGradientForce>(m_particleProperties->volume,
                                                                        fluidProperties->density,
                                                                        fluidPressure,mesh,ofMesh));
        m_presGradForce = dynamic_pointer_cast<PressureGradientForce>(m_forceList.back());
    }

    // Setting particle pressure gradient force
    // Force is NOT added to force list, as it needs to be applied separately!

    // BF 01.04.2016
    // Selection of the pressure gradient force
    // Set in the particleProperties file under the forces{} variables
    // First need to check if the phrase particlePressureGradient is in the force dictionary
    if( forceDict.found("particlePressureGradient") )
    {
        auto presGradDict = forceDict.subOrEmptyDict("particlePressureGradient");
        auto presModel = word(presGradDict.lookup("type"));
        if( presModel == "HarrisCrightonDeriv" )
        {
            Info << "LAGRANGIAN: Creating particle pressure gradient force based on constant differences between Harris Crighton derivatives (wrt epsilon)." << endl;
            m_partPresGradForce = std::make_shared<HarrisCrightonDeriv>(ofMesh,mesh,partP,alphaField,uP,
                                                                        readScalar(presGradDict.lookup("epsilonMax")),
                                                                        m_particleProperties->density,
                                                                        word(presGradDict.lookup("interpolation")),
                                                                        runTime.deltaTValue(),
                                                                        readScalar(presGradDict.lookup("beta")),
                                                                        readScalar(presGradDict.lookup("pStar")),
                                                                        readScalar(presGradDict.lookup("epsPressureCutoff")));
        }
        else if( presModel == "HarrisCrightonIntegral" )
        {
            Info << "LAGRANGIAN: Creating particle pressure gradient force based on constant differences between integral over Harris Crighton." << endl;
            m_partPresGradForce = std::make_shared<HarrisCrightonIntegral>(ofMesh,mesh,partP,alphaField,uP,
                                                                        readScalar(presGradDict.lookup("epsilonMax")),
                                                                        m_particleProperties->density,
                                                                        word(presGradDict.lookup("interpolation")),
                                                                        runTime.deltaTValue(),
                                                                        readScalar(presGradDict.lookup("beta")),
                                                                        readScalar(presGradDict.lookup("pStar")),
                                                                        readScalar(presGradDict.lookup("epsPressureCutoff")));
        }
        else if( presModel == "LunIntegral" )
        {
            Info << "LAGRANGIAN: Creating particle pressure gradient force based on constant differences between integral over Lun." << endl;
            m_partPresGradForce = std::make_shared<LunIntegral>(ofMesh,mesh,partP,alphaField,uP,
                                                                        readScalar(presGradDict.lookup("epsilonMax")),
                                                                        m_particleProperties->density,
                                                                        word(presGradDict.lookup("interpolation")),
                                                                        runTime.deltaTValue(),
                                                                        *granT,
                                                                        readScalar(presGradDict.lookup("epsPressureCutoff")),
                                                                        readScalar(presGradDict.lookup("e")));
        }
        else if( presModel == "LunHarrisCrightonIntegral" )
        {
            Info << "LAGRANGIAN: Creating particle pressure gradient force based on constant differences between integral over Lun and Harris Crighton." << endl;
            m_partPresGradForce = std::make_shared<LunHarrisCrightonIntegral>(ofMesh,mesh,partP,alphaField,uP,
                                                                        readScalar(presGradDict.lookup("epsilonMax")),
                                                                        m_particleProperties->density,
                                                                        word(presGradDict.lookup("interpolation")),
                                                                        runTime.deltaTValue(),
                                                                        *granT,
                                                                        readScalar(presGradDict.lookup("epsPressureCutoff")),
                                                                        readScalar(presGradDict.lookup("e")),
                                                                        readScalar(presGradDict.lookup("beta")),
                                                                        readScalar(presGradDict.lookup("pStar")));
        }
        else if( presModel == "HarrisCrightonRel" )
        {
            Info << "LAGRANGIAN: WARNING: DEPRECATED MODEL, MIGHT NOT WORK CORRECTLY!" << endl;
            Info << "LAGRANGIAN: Creating particle pressure gradient force based on Harris-Crighton and  Snider velocity correction." << endl;
            m_partPresGradForce = std::make_shared<HarrisCrightonRelCorrVel>(ofMesh,mesh,partP,gradPartP,
                                                                        alphaField,uP,
                                                                        readScalar(presGradDict.lookup("pStar")),
                                                                        readScalar(presGradDict.lookup("epsilonMax")),
                                                                        readScalar(presGradDict.lookup("beta")),
                                                                        readScalar(presGradDict.lookup("e")),
                                                                        m_particleProperties->mass,
                                                                        word(presGradDict.lookup("interpolation")),
                                                                        m_particleProperties->density,
                                                                        runTime.deltaTValue());
        }
        else if( presModel == "HarrisCrightonAbs" )
        {
            Info << "LAGRANGIAN: WARNING: DEPRECATED MODEL, MIGHT NOT WORK CORRECTLY!" << endl;
            Info << "LAGRANGIAN: Creating particle pressure gradient force based on Harris-Crighton and  Snider velocity correction." << endl;
            m_partPresGradForce = std::make_shared<HarrisCrightonAbsCorrVel>(ofMesh,mesh,partP,gradPartP,
                                                                        alphaField,uP,
                                                                        readScalar(presGradDict.lookup("pStar")),
                                                                        readScalar(presGradDict.lookup("epsilonMax")),
                                                                        readScalar(presGradDict.lookup("beta")),
                                                                        readScalar(presGradDict.lookup("e")),
                                                                        m_particleProperties->mass,
                                                                        word(presGradDict.lookup("interpolation")),
                                                                        m_particleProperties->density,
                                                                        runTime.deltaTValue());
        }
        else if( presModel == "LunCapped" )
        {
            Info << "LAGRANGIAN: WARNING: DEPRECATED MODEL, MIGHT NOT WORK CORRECTLY!" << endl;
            Info << "LAGRANGIAN: Creating particle pressure gradient force based on Lun particle pressure with cap." << endl;
            m_partPresGradForce = std::make_shared<LunCapped>(ofMesh,mesh,
                                                                        alphaField,uP,
                                                                        readScalar(presGradDict.lookup("epsilonMax")),
                                                                        readScalar(presGradDict.lookup("e")),
                                                                        word(presGradDict.lookup("interpolation")),
                                                                        m_particleProperties->density,
                                                                        runTime.deltaTValue(),
                                                                        readScalar(presGradDict.lookup("velocityLimit")),
                                                                        granT);
        }
        else if( presModel == "HarrisCrightonSmoothed" )
        {
            Info << "LAGRANGIAN: WARNING: DEPRECATED MODEL, MIGHT NOT WORK CORRECTLY!" << endl;
            Info << "LAGRANGIAN: Creating particle pressure gradient force based on Harris-Crighton particle pressure with smoothing." << endl;
            m_partPresGradForce = std::make_shared<HarrisCrightonSmoothed>(ofMesh,mesh,
                                                                        alphaField,uP,
                                                                        readScalar(presGradDict.lookup("pStar")),
                                                                        readScalar(presGradDict.lookup("epsilonMax")),
                                                                        readScalar(presGradDict.lookup("beta")),
                                                                        word(presGradDict.lookup("interpolation")),
                                                                        m_particleProperties->density,
                                                                        runTime.deltaTValue(),
                                                                        readScalar(presGradDict.lookup("velocityLimit")),
                                                                        readScalar(presGradDict.lookup("pressureCutOff")));
        }
        else if( presModel == "HarrisCrightonLun" )
        {
            Info << "LAGRANGIAN: WARNING: DEPRECATED MODEL, MIGHT NOT WORK CORRECTLY!" << endl;
            Info << "LAGRANGIAN: Creating particle pressure gradient force based on Harris-Crighton and Lun particle pressure." << endl;
            m_partPresGradForce = std::make_shared<HarrisCrightonLun>(ofMesh,mesh,
                                                                        alphaField,uP,
                                                                        readScalar(presGradDict.lookup("pStar")),
                                                                        readScalar(presGradDict.lookup("epsilonMax")),
                                                                        readScalar(presGradDict.lookup("beta")),
                                                                        m_particleProperties->mass,
                                                                        word(presGradDict.lookup("interpolation")),
                                                                        m_particleProperties->density,
                                                                        runTime.deltaTValue(),
                                                                        readScalar(presGradDict.lookup("velocityLimit")),
                                                                        readScalar(presGradDict.lookup("pressureCutOff")),
                                                                        readScalar(presGradDict.lookup("e")),
                                                                        granT);
        }
        else if( presModel == "OpenFOAMHarrisCrightonAbs" )
        {
            Info << "LAGRANGIAN: WARNING: DEPRECATED MODEL, MIGHT NOT WORK CORRECTLY!" << endl;
            Info << "LAGRANGIAN: Creating particle pressure gradient force based on Harris-Crighton and  Snider velocity correction." << endl;
            m_partPresGradForce = std::make_shared<OpenFOAMHarrisCrightonAbsCorrVel>(ofMesh,mesh,
                                                                        alphaField,uP,
                                                                        readScalar(presGradDict.lookup("pStar")),
                                                                        readScalar(presGradDict.lookup("epsilonMax")),
                                                                        readScalar(presGradDict.lookup("beta")),
                                                                        readScalar(presGradDict.lookup("e")),
                                                                        m_particleProperties->mass,
                                                                        word(presGradDict.lookup("interpolation")),
                                                                        m_particleProperties->density,
                                                                        runTime.deltaTValue(),
                                                                        particlePropertiesDict);
        }
        else if( presModel == "OpenFOAMHarrisCrightonSmallTimeStep" )
        {
            Info << "LAGRANGIAN: WARNING: DEPRECATED MODEL, MIGHT NOT WORK CORRECTLY!" << endl;
            Info << "LAGRANGIAN: Creating particle pressure gradient force based on OpenFOAMs internal method without velocity correction." << endl;
            m_partPresGradForce = std::make_shared<OpenFOAMHarrisCrightonSmallTimeStep>(ofMesh,mesh,
                                                                        alphaField,uP,
                                                                        readScalar(presGradDict.lookup("pStar")),
                                                                        readScalar(presGradDict.lookup("epsilonMax")),
                                                                        readScalar(presGradDict.lookup("beta")),
                                                                        readScalar(presGradDict.lookup("e")),
                                                                        m_particleProperties->mass,
                                                                        word(presGradDict.lookup("interpolation")),
                                                                        m_particleProperties->density,
                                                                        runTime.deltaTValue(),
                                                                        particlePropertiesDict);
        }
        else if( presModel == "MFIX" )
        {
            Info << "LAGRANGIAN: WARNING: DEPRECATED MODEL, MIGHT NOT WORK CORRECTLY!" << endl;
            Info << "LAGRANGIAN: Creating particle pressure gradient force based on colouring function and MFIX velocity correction." << endl;
            m_partPresGradForce = std::make_shared<MFixCorrVel>(ofMesh,mesh,
                                                                        alphaField,uP,
                                                                        readScalar(presGradDict.lookup("epsilonMax")),
                                                                        readScalar(presGradDict.lookup("e1")),
                                                                        readScalar(presGradDict.lookup("e2")),
                                                                        word(presGradDict.lookup("interpolation")),
                                                                        forceDict.found("gravity"));
        }
        else
        {
            SeriousError << "LAGRANGIAN: Not a know particle pressure model!" << endl;
            throw;
        }
    }

    // Add particle viscous force
    if( forceDict.found("particleViscosity") )
    {
        auto viscDict = forceDict.subOrEmptyDict("particleViscosity");

        // Particle viscous forces, for now a simple switch
        Info << "LAGRANGIAN: Adding particle viscous force with same parameters as particle pressure model." << endl;
        m_partViscForce = std::make_shared<ParticleViscosityForce>(ofMesh,mesh,
                                                                       readScalar(viscDict.lookup("e")),
                                                                       m_particleProperties->density,
                                                                       m_particleProperties->diameter,
                                                                       m_particleProperties->mass,
                                                                       runTime.deltaTValue(),
                                                                       readScalar(viscDict.lookup("epsilonMax")),
                                                                       alphaField,
                                                                       granT,
                                                                       word(viscDict.lookup("interpolation")));

    }
    else
    {
        /* BF 09.09.16 No particle viscosity should be included in the prorgam */
        Info << "BF 09.09.16 Viscous forces are off";

        Info << "BF 09.09.16 Viscous forces on the particles should not be included in the program." << endl;
    }

    // BF 12.01.2017
    // Setting wall interaction
    auto wallInteraction = particlePropertiesDict.subOrEmptyDict("wallInteraction");

    // Type of wall interaction
    const word intType = wallInteraction.lookup("type");

    // Whether particles are allowed on the wall
    bool symmetryX = wallInteraction.lookupOrDefault("particlesOnWallX",false);
    bool symmetryY = wallInteraction.lookupOrDefault("particlesOnWallY",false);
    bool symmetryZ = wallInteraction.lookupOrDefault("particlesOnWallZ",false);

    // Create the object for the wall contact depending on the interaction type
    if( intType == "sticking" )
    {
        Info << "LAGRANGIAN: Setting wall contact to sticking " << endl;
        m_wallContactForce = std::make_shared<StickingWallContactForce>(mesh,m_particleProperties->diameter,
                                                                        symmetryX,symmetryY,symmetryZ);

    }

    else if( intType == "hardSphere" )
    {
        Info << "LAGRANGIAN: Setting wall contact to hardsphere with: " << endl;
        m_wallContactForce = std::make_shared<HardSphereContactForce>(mesh
                                                                      , m_particleProperties
                                                                      , m_particleProperties->diameter
                                                                      , runTime.deltaTValue()
                                                                      , symmetryX, symmetryY, symmetryZ);

        // Read the various values for the hard sphere wall from the wallInteraction dictionary
        m_particleProperties->mu0 = readScalar(wallInteraction.lookup("mu0"));
        m_particleProperties->en = readScalar(wallInteraction.lookup("en"));
        m_particleProperties->beta0 = readScalar(wallInteraction.lookup("beta0"));
        Info << "mu0: " << m_particleProperties->mu0 << " e_n: " << m_particleProperties->en \
                << " beta0: " << m_particleProperties->beta0 << endl;
    }
    else
        SeriousError << "LAGRANGIAN: No valid wall interaction force defined: " << intType << endl;

}

// BF 07.03.2016 Add a particle to the particleCloud, in particlular add it to
// m_particleList which is a vector of the particles of type std::vector< std::shared_ptr<Particle> >
void ParticleCloud::AddParticle( std::shared_ptr<Particle> part )
{
    m_particleList.push_back( part );
}

// JH Comment here
// Particle update algorithm, the core of the MPC model
// The for-loops are easy to parallellize using openMP
// however, since when calculating the new acceleration on particles
// this information is also stored in the momentum exchange field
// that part is not suitable for parallellization yet (i.e. the last
// step in the velocity Verlet algorithm)
// End of JH Comment here

// BF 07.03.2016 comment starts here.
// The main function to move and advance the particle subject to the forces on the particles
void ParticleCloud::Advance( double deltaT,
                  std::shared_ptr<AlphaField> alphaField ,
                  std::shared_ptr<ParticleVelocityField> UpField )
{
    // Update particle positions according to velocity Verlet algorithm
    Info << "LAGRANGIAN: Updating particle positions for " << int(m_particleList.size()) << " particles" << endl;
    Info << "BF 07.03.2016 Advance the particles in the system " << endl;
    for( auto& particle: m_particleList )
    {
        // BF 07.03.2016 Expressions for the update of the velocity field
        // Implicit imtermediate update of the particle velocity
        particle->GetVelocity() = 1. / ( 1 + 0.5 * deltaT * particle->GetDragCoefficient() / m_particleProperties->mass ) * \
               (particle->GetVelocity() +  0.5 * deltaT * particle->GetAcceleration() );
        particle->GetPosition() += deltaT*particle->GetVelocity();

        // BF 07.03.2016 Testing the output of the particle position
        // Info << "Particle position : " << particle->GetPosition() << endl;

        // Correct velocity and position of particles outside a domain
        // i.e. they hit a wall

        // BF 07.03.2016 Call to the WallContactForce object to correct the particle
        // Two correct functions can be called depending on the wall object declared - i.e. sticking walls or hard walls.
        // wallContactForce.h
        m_wallContactForce->Correct(particle);

        // BF 07.03.2016
        // pointParticle.h
        // void SetFluidCellIndex( size_t idx ){ m_fluidCellIndex = idx; }
        particle->SetFluidCellIndex(m_extractedMeshData->GetCellIndex(particle->GetPosition()));
    }

    // Updating the fields because particle velocities and positions have changed
    // Also updates the fluid field interpolators of Uc and p for calculating forces
    // on particles
    UpdateFields(alphaField,UpField,true);

    // BF 03.05.2016
    // Second step in the calculation
    // Velocity correction due to particle pressure gradient term, position is
    // adjusted accordingly
   if( m_partPresGradForce )
    {
        for( auto& particle: m_particleList )
        {
            // Storing the current velocity
           // particle->GetVelocity() = m_partViscForce->CorrectVelocitylamda(particle); // by VV
            Foam::vector vel = particle->GetVelocity();

            // BF 07.03.2016
            // Pressure gradient forces included here
            // Calculate velocity correction and overwrite current velocity

              particle->GetVelocity() = m_partPresGradForce->CorrectVelocity(particle);



            // BF 07.03.2016
            // Viscous forces included here
            // Additional correction for particle viscous force
            // Only executed if m_partViscForce exists

               if( m_partViscForce )
                  particle->GetVelocity() += m_partViscForce->CorrectVelocity(particle);

             //  particle->GetVelocity() = m_partViscForce->CorrectVelocity(particle);
            //   particle->GetVelocity() += m_partPresGradForce->CorrectVelocity(particle);

            // Update the position according to the corrected velocity from (possibly) both
            // artificial pressure and viscous forceparticle->GetVelocity() = m_partViscForce->CorrectVelocitylamda(particle); // by VV
            particle->GetPosition() += deltaT*particle->GetVelocity();

            // Correct the velocity and position so particle will stay in the domain
            Foam::vector corrVel = particle->GetVelocity();
            m_wallContactForce->Correct(particle);
            particle->SetFluidCellIndex(m_extractedMeshData->GetCellIndex(particle->GetPosition()));

            // The effective particle velocity of the initial position update and the position update
            // due to the particle pressure gradient force is the sum of the previous velocity and
            // the velocity correction
            particle->GetVelocity() = vel + corrVel;



        }

        // Updating the fields because particle velocities and positions have changed
        // Fields needed for calculation of artifical forces are not updated
        UpdateFields(alphaField,UpField,false);
    }

    // BF 03.05.2016
    // Final step in the calculation of the forces
    for( auto& particle: m_particleList )
    {
        // Force calculation, which EXCLUDES artificial forces
        // Since values calculated are also stored in momentum exchange fields
        // this line is at the moment NOT parallellizable
        particle->CalculateAcceleration(m_forceList);

        // Implicit final update of the particle velocity
        // since the acceleration includes minus the particle velocity itself, it is added

        particle->GetVelocity() = 1. / ( 1 + 0.5 * deltaT * particle->GetDragCoefficient() / m_particleProperties->mass ) * \
               (particle->GetVelocity() +  0.5 * deltaT * particle->GetAcceleration() );

   }
}

// BF 07.03.2016
// Update the alphafield associated with the volume fraction field and the particle velocity field UpField
void ParticleCloud::UpdateFields( std::shared_ptr<AlphaField> alphaField,
                  std::shared_ptr<ParticleVelocityField> UpField, bool updatePartPressure )
{
    // BF 07.03.2016
    // Reset Foam::vector variables
    // Reset alpha field uniform to 1
    alphaField->Reset();

    // Add particles to field
    alphaField->UpdateField(m_particleList);

    // BF 12.01.2017
    // Depending on the various flags included update the alphafield
    if( m_presGradForce )
        m_presGradForce->UpdateFields();

    if( m_dragForce )
        m_dragForce->UpdateFields();

    if( m_partPresGradForce && updatePartPressure )
    {
            UpField->Reset();
            UpField->UpdateField(m_particleList);
            m_partPresGradForce->UpdateFields(m_particleList);
            if( m_partViscForce )
                m_partViscForce->UpdateFields(m_particleList);
    }
}

// BF 12.12.2017
// Inclusion of particles in the system as part of the particleCloud
// wallDict is the subfolder in the file particleProperties containing the information for the walls such as hardSphere or sticking etc..
void ParticleCloud::InjectParticles(std::shared_ptr<AlphaField> alphaField, Foam::dictionary& wallDict)
{
    bool symmetryX = wallDict.lookupOrDefault("particlesOnWallX",false);
    bool symmetryY = wallDict.lookupOrDefault("particlesOnWallY",false);
    bool symmetryZ = wallDict.lookupOrDefault("particlesOnWallZ",false);

    // Effective diameter of the particles, depending on whether or not
    // they are allowed on walls
    double diameterX = symmetryX ? 0.0 : m_particleProperties->diameter;
    double diameterY = symmetryY ? 0.0 : m_particleProperties->diameter;
    double diameterZ = symmetryZ ? 0.0 : m_particleProperties->diameter;

  //  Info << "LAGRANGIAN: Injecting VV " << diameterY << " dooma." << endl;

    // Defines the box in which the particles should be either placed randomly
    // or checked if the position in the external file is valid
    // for symmetry boundary conditions particles are allowed on the faces and
    // so the box dimensions are equal to the boundary values
    double xMin = m_extractedMeshData->GetXMin()+0.5*diameterX;
    double xMax = m_extractedMeshData->GetXMax()-0.5*diameterX;
    double yMin = m_extractedMeshData->GetYMin()+0.5*diameterY;
    double yMax = m_extractedMeshData->GetYMax()-0.5*diameterY;
    double zMin = m_extractedMeshData->GetZMin()+0.5*diameterZ;
    double zMax = m_extractedMeshData->GetZMax()-0.5*diameterZ;

    if( m_injectionMethod == "random" )
    {
        size_t numberOfParticles = m_numParticles;
        Info << "LAGRANGIAN: Injecting " << int(numberOfParticles) << " particles randomly into the domain." << endl;

        // Injecting particles randomly inside the domain
        // We do not care about initial positions so just a simple random generator is sufficient
        // Particles are point particles so no need to check for overlap
        for( size_t i = 0; i < numberOfParticles; i++ )
        {
            std::shared_ptr<Particle> part = std::make_shared<Particle>(i,m_particleProperties->mass,m_applyInitialGravity);

            // Foam position variable - intialise
            Foam::vector pos(-1.0,-1.0,-1.0);

            pos[0] = xMin + ( double(std::rand())/RAND_MAX * (xMax - xMin ) );
            pos[1] = yMin + ( double(std::rand())/RAND_MAX * (yMax - yMin ) );
            pos[2] = zMin + ( double(std::rand())/RAND_MAX * (zMax - zMin ) );

            // Foam velocity variable - intialise
            Foam::vector vel(0.0,0.0,0.0);

            // Set the velocity and position of the particle
            part->SetVelocity(vel);
            part->SetPosition(pos);

            // Set the fluid cell index for the particle based upon the position
            part->SetFluidCellIndex(m_extractedMeshData->GetCellIndex(part->GetPosition()));

            // Add the particle to the particle list
            AddParticle(part);

        }

        // BF 12.01.2017
        // Initializing void fraction field for the program
        alphaField->Reset();
        alphaField->SetParticleVolume( m_particleProperties->volume );
        alphaField->UpdateField(m_particleList);
    }
    else if( m_injectionMethod == "fixed" )
    {
        // Read particle positions from file
        std::vector< std::vector<double> > particlePositions;
        LagrangianIO::ReadParticlePositions(m_partPosFile,particlePositions,m_runTime);

        // Read particle velocities from file (if present)
        std::vector< std::vector<double> > particleVelocities;
        LagrangianIO::ReadParticleVelocities(m_partVelFile,particleVelocities,m_runTime);

        Info << "LAGRANGIAN: Reading " << int(particlePositions.size()) << " particles according to positions specified in " \
             << m_partPosFile << endl;

        // Injecting particles according to positions read in above
        // The number of particles is inferred from the number of entries in the file
        for( size_t i = 0; i < particlePositions.size(); i++ )
        {
            std::shared_ptr<Particle> part = std::make_shared<Particle>(i,m_particleProperties->mass,m_applyInitialGravity);

            // BF 12.01.2017
            // createOfVector --> OpenFOAM function
            if( particleVelocities.size() > 0 )
                part->SetVelocity(createOfVector(particleVelocities[i]));
            else
                part->SetVelocity({0.,0.,0.});

            // createOfVector --> OpenFOAM function
            part->SetPosition(createOfVector(particlePositions[i]));

            // Check if particle is inside rectangular box
            double epsilon = 1e-10;
            if( particlePositions[i][0] >= xMin - epsilon &&
                particlePositions[i][0] <= xMax + epsilon &&
                particlePositions[i][1] >= yMin - epsilon &&
                particlePositions[i][1] <= yMax + epsilon &&
                particlePositions[i][2] >= zMin - epsilon &&
                particlePositions[i][2] <= zMax + epsilon )
            {
                part->SetFluidCellIndex(m_extractedMeshData->GetCellIndex(part->GetPosition()));
                AddParticle(part);
            }
            else
            {
                Info << "LAGRANGIAN: Rejecting particle " << int(i) << " with position " << particlePositions[i][0] << " " \
                    << particlePositions[i][1] \
                    << " " << particlePositions[i][2] << " and velocity " << part->GetVelocity(0) << " " << part->GetVelocity(1) \
                    << " " << part->GetVelocity(2) << endl;
            }
        }

        // Initializing void fraction field
        alphaField->Reset();
        alphaField->SetParticleVolume( m_particleProperties->volume );
        alphaField->UpdateField(m_particleList);
    }
    else
        SeriousError << "LAGRANGIAN: Injection method not recognised!" << endl;

}

}
