#ifndef PARTICLEMESH_H
#define PARTICLEMESH_H

#include <vector>
#include <memory>

#include "fvCFD.H"

namespace MPC
{

class ExtractedMeshData;

typedef std::vector< std::vector< std::vector<double> > > vec3;
typedef std::vector< std::vector<double> > vec2;
typedef std::vector<double> vec1;

// Class that describes custom fields that are not provided by OpenFOAM
// This is essentially a class that describes fields for a staggered grid
// So field values are assigned in cell nodes, field gradient values are
// assigned at the cell faces
// Gradient fields are represented by a normal OF volScalarField, but the
// field values actually represent values of the gradient at the face
// 'to the left' of the node it's actually assigned to
// So m_fieldGradX[0] represents the value of the gradient to the left
// of the first cell, m_fieldGradX[1] represents the value of the gradient
// in the x-direction between the first and second cell etc.
class ParticleMeshField
{
private:
    vec3 m_cellCenterValues;

    vec3 m_cellFaceP;
    vec3 m_cellFaceGradientX;
    vec3 m_cellFaceGradientY;
    vec3 m_cellFaceGradientZ;

    vec1 m_coefficentalpha;

    double m_deltaX;
    double m_deltaY;
    double m_deltaZ;

    double m_minX;
    double m_minY;
    double m_minZ;

    int m_numCells;
    int m_numCellsX;
    int m_numCellsY;
    int m_numCellsZ;

    // Fields only used for writing output
    std::shared_ptr<volScalarField> m_field;
    std::shared_ptr<volScalarField> m_fieldGradX;
    std::shared_ptr<volScalarField> m_fieldGradY;
    std::shared_ptr<volScalarField> m_fieldGradZ;

    // Ugly, but avoids a lot of 'if'-statements, thereby
    // speeding up the code
   // double InterpolateFaceGradientX( const Foam::vector& pos );
   // double InterpolateFaceGradientY( const Foam::vector& pos );
   // double InterpolateFaceGradientZ( const Foam::vector& pos );
  //  double InterpolateCenter( const Foam::vector& pos ); // VV

    void ResetGradients();

public:
    ParticleMeshField( Foam::fvMesh& ofMesh, std::shared_ptr<ExtractedMeshData> mesh, const std::string& fieldName );

    void SetCellCenterValue( int cell, double value );
    void ComputeFaceGradients();
    void ComputeXFaceGradients();
    void ComputeYFaceGradients();
    void ComputeZFaceGradients();

    double InterpolateFaceGradientX( const Foam::vector& pos );
    double InterpolateFaceGradientY( const Foam::vector& pos );
    double InterpolateFaceGradientZ( const Foam::vector& pos );

    double InterpolateCenter( const Foam::vector& pos ); // VV
    double GetMinimumCellDimension() const{ return min(m_deltaX,min(m_deltaY,m_deltaZ)); }

    Foam::vector GetLocalGradient( const Foam::vector& pos );

    double GetLocalinter(const Foam::vector& pos  ); // VV
};

}

#endif // PARTICLEMESH_H
