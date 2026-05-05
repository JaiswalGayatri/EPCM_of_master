/*---------------------------------------------------------------------------*\

Author
    Jeroen Hofman <j.hofman@tue.nl/jrn.hofman@gmail.com>

Class
    LagrangianIO

Description
    Contains the methods responsible for writing Lagrangian MPC data to the
    case folder.

\*---------------------------------------------------------------------------*/


#ifndef LAGRANGIANIO_H
#define LAGRANGIANIO_H

#include <stdlib.h>
#include <string>
#include <vector>

#include <memory>

#include "fvCFD.H"

namespace MPC
{

class ParticleCloud;
class AlphaField;
class ExtractedMeshData;

class LagrangianIO
{
private:
    bool m_writePos;
    bool m_writeVel;

    size_t m_writeInterval;
    double m_deltaT;

    std::shared_ptr<ParticleCloud> m_particleCloud;
    std::shared_ptr<AlphaField> m_alphaField;
    std::string m_casePath;

    std::shared_ptr<ExtractedMeshData> m_mesh;
    bool writeHeader( std::ofstream& os, const std::string& name, const std::string& filePath, int numParticles) const;
    bool writeFooter( std::ofstream& os ) const;
public:
    LagrangianIO( size_t writeInterval, double deltaT, std::shared_ptr<ParticleCloud> particleCloud,
                  std::shared_ptr<AlphaField> alphaField, const std::string casePath,
                  std::shared_ptr<ExtractedMeshData> mesh);

    void write( size_t timeStep, const std::string& timeName );
    static void ReadParticlePositions( const std::string& partPosPath, std::vector< std::vector<double> >& particlePositions, const Foam::Time& runTime );

    static void ReadParticleVelocities( const std::string& partVelPath, std::vector< std::vector<double> >& particleVelocities, const Foam::Time& runTime );
};

}

#endif // LAGRANGIANIO_H
