 /*---------------------------------------------------------------------------*\

Author
    Jeroen Hofman <j.hofman@tue.nl/jrn.hofman@gmail.com>

Class
    MomentumExchangeField

Description
    Contains all information regarding the momentum exchange field.

\*---------------------------------------------------------------------------*/

#ifndef MOMENTUMEXCHANGEFIELD_H
#define MOMENTUMEXCHANGEFIELD_H

#include <memory>
#include <string>
#include <vector>

#include "fvCFD.H"

#include "mapping.H"

namespace MPC
{

// Forward declaration
class ExtractedMeshData;

// Momentum Exchanged Field - class
// This can be nearestNeighbour ot inverseTrilinear
class MomentumExchangeField
{
private:
    double m_numCells;
    double m_cellVolume;
    volVectorField& m_Uc;
    std::string m_weightingTechnique;

    volVectorField& m_explicitField;
    volScalarField& m_implicitField;

    std::shared_ptr<MappingAlgorithm<Foam::vector> > m_explicitMappingAlgorithm;
    std::shared_ptr<MappingAlgorithm<scalar> > m_implicitMappingAlgorithm;

public:
    MomentumExchangeField( std::shared_ptr<ExtractedMeshData> mesh,
                           volVectorField& Uc,
                           std::string weightingTechnique,
                           volVectorField& explicitField,
                           volScalarField& implicitField);

    void AddExchangeTerm( Particle& particle, double betaForce,
                          const Foam::vector& partVel,
                          const Foam::vector& cellFluidVel,
                          const Foam::vector& localFluidVel);

    void Reset();
    void Correct();
};

}

#endif // MOMENTUMEXCHANGEFIELD_H
