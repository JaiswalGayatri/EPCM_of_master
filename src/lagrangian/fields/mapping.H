#ifndef MAPPING_H
#define MAPPING_H

#include "fvCFD.H"
#include "extractedMeshData.H"
#include "pointParticle.H"

#include <memory>

namespace MPC
{

// Mapping defines the interpolation of particle properties to the
// Eulerian grid (as opposed to the interpolation class)

template< class T >
class MappingAlgorithm
{
    typedef GeometricField<T, fvPatchField, volMesh> Field;
protected:
    std::shared_ptr<ExtractedMeshData> m_mesh;
public:
    MappingAlgorithm( std::shared_ptr<ExtractedMeshData> mesh )
        :m_mesh(mesh){}
    virtual void Map( Particle& particle, Field& field, const T& value ) = 0;

    virtual ~MappingAlgorithm(){}
};

template< class T >
class NearestNeighborMapping : public MappingAlgorithm<T>
{
    typedef GeometricField<T, fvPatchField, volMesh> Field;

public:
    using MappingAlgorithm<T>::MappingAlgorithm;

    virtual void Map( Particle& particle, Field& field, const T& value ) override;

    virtual ~NearestNeighborMapping(){}
};

template< class T >
class InverseTrilinearMapping : public MappingAlgorithm<T>
{
    typedef GeometricField<T, fvPatchField, volMesh> Field;

public:
    using MappingAlgorithm<T>::MappingAlgorithm;

    virtual void Map( Particle& particle, Field& field, const T& value ) override;

    virtual ~InverseTrilinearMapping(){}
};

}

#include "mappingI.H"

#endif // MAPPING_H
