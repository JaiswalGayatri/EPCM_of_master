#include "lagrangianio.H"
#include "particleCloud.H"
#include "pointParticle.H"
#include "messageStream.H"
#include "vectorUtils.H"
#include "alphaField.H"
#include "extractedMeshData.H"

#include <iostream>
#include <fstream>
#include <sstream>
#include <sys/stat.h>
#include <sys/types.h>
#include <string>

namespace MPC
{

LagrangianIO::LagrangianIO( size_t writeInterval, double deltaT, std::shared_ptr<ParticleCloud> particleCloud,
                            std::shared_ptr<AlphaField> alphaField, const std::string casePath,
                            std::shared_ptr<ExtractedMeshData> mesh)
    :   m_writePos(true)
    ,   m_writeVel(true)
    ,   m_writeInterval(writeInterval)
    ,   m_deltaT(deltaT)
    ,   m_particleCloud(particleCloud)
    ,   m_alphaField(alphaField)
    ,   m_casePath(casePath)
    ,   m_mesh(mesh)
{
}

bool LagrangianIO::writeHeader( std::ofstream& os, const std::string& name, const std::string& filePath, int numParticles ) const
{
    if (!os.good())
    {
        Info<< "IOobject::writeHeader(Ostream&) : "
            << "no stream open for write" << nl
            << endl;

        return false;
    }

    IOobject::writeBanner(os)
        << "FoamFile\n{\n"
        << "    version     " << "2.0" << ";\n"
        << "    format      " << "ascii" << ";\n"
        << "    class       " << "Cloud<passiveParticle>" << ";\n";

    os  << "    location    " << filePath << ";\n"
        << "    object      " << name << ";\n"
        << "}" << nl;

    IOobject::writeDivider(os) << endl;

    os << numParticles << "\n";
    os << "(\n";

    return true;
}

bool LagrangianIO::writeFooter( std::ofstream& os ) const
{
    if (!os.good())
    {
        Info<< "IOobject::writeHeader(Ostream&) : "
            << "no stream open for write" << nl
            << endl;

        return false;
    }

    os << ")\n";
    os << IOobject::writeEndDivider(os);
    return true;
}

void LagrangianIO::write( size_t timeStep, const std::string& timeName )
{
    bool writeForce = false;

    if( timeStep % m_writeInterval != 0 )
        return;

    // Creates folder for lagrangian data in the case folder
    // TODO: Make it cross-platform and get rid of general ugliness
    std::string lagrangianPath = m_casePath + "/" + timeName + "/lagrangian/";
    std::string partDataPath = lagrangianPath + "particleCloud/";
    std::string filePath = timeName + "/lagrangian/particleCloud";
    Foam::Info << "LAGRANGIAN: Writing particle data to " << partDataPath << Foam::endl;
    ::mkdir(lagrangianPath.c_str(),S_IRWXU | S_IRWXG | S_IROTH | S_IXOTH);
    ::mkdir(partDataPath.c_str(),S_IRWXU | S_IRWXG | S_IROTH | S_IXOTH);

    int numParticles = m_particleCloud->Size();

    // Creates files in the lagrangian subfolder in the proper timedirectory
    std::ofstream partPosData;
    std::string partPosPath = partDataPath + "/positions";
    partPosData.open( partPosPath.c_str() );
    writeHeader(partPosData,"positions",filePath,numParticles);

    std::ofstream partVelData;
    std::string partVelPath = partDataPath + "/velocities";
    partVelData.open( partVelPath.c_str() );
    writeHeader(partVelData,"velocities",filePath,numParticles);

    std::ofstream partForceData;
    if( writeForce )
    {
        std::string partForcePath = partDataPath + "/forces";
        partForceData.open( partForcePath.c_str() );
        writeHeader(partForceData,"forces",filePath,numParticles);
    }

    // Dumps particle data in the files
    double mass = m_particleCloud->GetParticleProperties()->mass;
    for( auto particle : m_particleCloud->GetParticleList() )
    {
        partVelData << "("<<particle->GetVelocity(0);
        partPosData << "("<<particle->GetPosition(0);
        for( size_t dim = 1; dim<3; dim++ )
        {
            partVelData << " " <<particle->GetVelocity(dim);
            partPosData << " " <<particle->GetPosition(dim);
        }
        partVelData << ")\n";
        partPosData << ") " << int(particle->GetFluidCellIndex()) << "\n";
    }
    writeFooter(partPosData); writeFooter(partVelData);
    partPosData.close();  partVelData.close();

    if( writeForce )
    {
        for( auto particle : m_particleCloud->GetParticleList() )
        {
            partForceData << "("<<particle->GetAcceleration(0);
            for( size_t dim = 1; dim<3; dim++ )
            {
                partForceData << " " <<particle->GetAcceleration(dim) * mass;
            }
            partForceData << ")\n";
        }
        writeFooter(partForceData);
        partForceData.close();
    }
}


// Very crude method of reading particle positions from file
// I cba to make a proper file reader just yet, and OF uses all kinds of inaccessible macros
void LagrangianIO::ReadParticlePositions( const std::string& partPosPath, std::vector< std::vector<double> >& particlePositions, const Foam::Time& runTime )
{
    std::string line;
    std::ifstream partPos;
    std::string partPosPathStr = runTime.rootPath() + "/" + runTime.globalCaseName() + "/" + runTime.constant() + "/" + partPosPath;
    partPos.open(partPosPathStr.c_str());
    if( partPos.is_open() )
    {
        while( getline( partPos , line ) )
        {
            std::vector< std::string > splitLine = split(line,' ');
            particlePositions.push_back( std::vector<double>(3,0.0) );
            particlePositions.back()[0] = atof(splitLine[0].c_str());
            particlePositions.back()[1] = atof(splitLine[1].c_str());
            particlePositions.back()[2] = atof(splitLine[2].c_str());
         }
         partPos.close();
     }
    else
        SeriousError << "LAGRANGIAN: Unable to open particle position file " << partPosPathStr << endl;
}

// TODO: merge this with reading particle positions
// this is now mostly used for testing
void LagrangianIO::ReadParticleVelocities( const std::string& partVelPath, std::vector< std::vector<double> >& particleVelocities, const Foam::Time& runTime )
{
    if( partVelPath != "" )
    {
        Info << "LAGRANGIAN: Reading particle velocities from " << partVelPath << endl;
        std::string line;
        std::ifstream partVel;
        std::string partVelPathStr = runTime.rootPath() + "/" + runTime.globalCaseName() + "/" + runTime.constant() + "/" + partVelPath;
        partVel.open(partVelPathStr.c_str());
        if( partVel.is_open() )
        {
            while( getline( partVel , line ) )
            {
                std::vector< std::string > splitLine = split(line,' ');
                particleVelocities.push_back( std::vector<double>(3,0.0) );
                particleVelocities.back()[0] = atof(splitLine[0].c_str());
                particleVelocities.back()[1] = atof(splitLine[1].c_str());
                particleVelocities.back()[2] = atof(splitLine[2].c_str());
             }
             partVel.close();
         }
        else
            SeriousError << "LAGRANGIAN: Unable to open particle velocity file " << partVelPathStr << endl;
        }
    }
}
