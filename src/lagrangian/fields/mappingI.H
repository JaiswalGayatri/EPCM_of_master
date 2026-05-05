#ifndef MAPPINGI_H
#define MAPPINGI_H

#include "mapping.H"
#include "pointParticle.H"

namespace MPC
{
    template< class T >
    void NearestNeighborMapping<T>::Map( MPC::Particle& particle, Field& field, const T& value )
    {
        // Assigns full particle value to nearest cell node
        field[ particle.GetFluidCellIndex() ] += value;
    }

    template< class T >
    void InverseTrilinearMapping<T>::Map( MPC::Particle& particle, Field& field, const T& value )
    {
        // Assigns normalized weighted value to surrounding 8 cell nodes
        std::vector<size_t> cellIndices;
        std::vector<double> weights;
        this->m_mesh->CalculateNeighbouringCellIndices(particle.GetPosition(),cellIndices,weights);

        // VV
        for( size_t index = 0; index < cellIndices.size(); index++ )
        {
             field[ cellIndices[index] ] += value * 0.0;
        }
        // VV
             for( size_t index = 0; index < cellIndices.size(); index++ )
             {
                  field[ cellIndices[index] ] += value * weights[index];
             }



    }
}

#endif // MAPPINGI_H
