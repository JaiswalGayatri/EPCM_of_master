/*---------------------------------------------------------------------------*\

Author
    Jeroen Hofman <j.hofman@tue.nl/jrn.hofman@gmail.com>

Class
    ExtractedMeshData

Description
    Contains mesh variables extracted from the OF mesh. The OF mesh is very
    detailed and not very user-friendly. This class collects all useful variables
    needed for the MPC simulation.

\*---------------------------------------------------------------------------*/

#ifndef EXTRACTEDMESHDATA_H
#define EXTRACTEDMESHDATA_H

#include "fvCFD.H"

#include <vector>

namespace MPC
{

class ExtractedMeshData
{

// BF 19.01.2016 Protected data variables for the class.
// max and min for x,y,z or the size of the system
// m_qCells controlled by m_deltaQ
// Protected is between public and private.
// Can be accessed within the body of the base class, by members and friends of the base class and by members and friends of any class
// derived from the base class
protected:
    double m_xMin;
    double m_xMax;
    double m_yMin;
    double m_yMax;
    double m_zMin;
    double m_zMax;
    size_t m_xCells;
    size_t m_yCells;
    size_t m_zCells;
    double m_deltaX;
    double m_deltaY;
    double m_deltaZ;

    double m_cellVolume;
    size_t m_numCells;

    // BF 19.01.2016 Define an instance of m_cellCenterList, a 2D array of class template vector to store double variables
    std::vector< std::vector<double> > m_cellCenterList;

public:

    const std::vector< std::vector<double> >& GetCellCenters() const{ return m_cellCenterList; }

    // BF 22.01.2016 Multiple constructor, passes a constant fvMesh pointer to mesh object
    ExtractedMeshData( const Foam::fvMesh& mesh );
    ExtractedMeshData(){}

    // BF 19.01.2016 A series of get functions for the protected variables
    double GetXMin() const{ return m_xMin; }
    double GetYMin() const{ return m_yMin; }
    double GetZMin() const{ return m_zMin; }
    double GetXMax() const{ return m_xMax; }
    double GetYMax() const{ return m_yMax; }
    double GetZMax() const{ return m_zMax; }
    size_t GetXCells() const{ return m_xCells; }
    size_t GetYCells() const{ return m_yCells; }
    size_t GetZCells() const{ return m_zCells; }
    double GetDeltaX() const{ return m_deltaX; }
    double GetDeltaY() const{ return m_deltaY; }
    double GetDeltaZ() const{ return m_deltaZ; }

    size_t GetNumCells() const{ return m_numCells; }
    double GetCellVolume() const{ return m_cellVolume; }

    size_t GetCellIndex( size_t x, size_t y, size_t z );
    size_t GetCellIndex( const Foam::vector& pos );

    // BF 19.01.2016 Member functions for the calculation of the neighbouring cell indices
    void CalculateNeighbouringCellIndices( const Foam::vector& pos, std::vector<size_t>& indices,
                                           std::vector<double>& weights);

    void CalculateNeighbouringCellIndices( const Foam::vector& pos, std::vector<size_t>& indices,
                                           double& distX, double& distY, double& distZ);

    void CalculateNeighbouringCellNodes( int cellIndexX, int cellIndexY, int cellIndexZ, std::vector<size_t>& indices);

    ~ExtractedMeshData(){}
};

}

#endif // EXTRACTEDMESHDATA_H
