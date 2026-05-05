#include "extractedMeshData.H"

#include <cmath>

namespace MPC
{

ExtractedMeshData::ExtractedMeshData( const Foam::fvMesh& mesh )
    :   m_xMin(1e99)
    ,   m_xMax(-1e99)
    ,   m_yMin(1e99)
    ,   m_yMax(-1e99)
    ,   m_zMin(1e99)
    ,   m_zMax(-1e99)
{
    Info << "LAGRANGIAN: Extracting mesh data from OpenFOAM mesh" << endl;
    Info << "LAGRANGIAN: WARNING; ASSUMING REGULAR CUBIC MESH\n" << endl;

    // Ugly but effective way of finding extrema
    for( auto coord : mesh.points() )
    {
        m_xMin = min(coord[0],m_xMin);
        m_xMax = max(coord[0],m_xMax);
        m_yMin = min(coord[1],m_yMin);
        m_yMax = max(coord[1],m_yMax);
        m_zMin = min(coord[2],m_zMin);
        m_zMax = max(coord[2],m_zMax);
    }


    Info << "LAGRANGIAN: Minima: " << " x: " << m_xMin << " y: " << m_yMin << " z: " << m_zMin << endl;
    Info << "LAGRANGIAN: Maxima: " << " x: " << m_xMax << " y: " << m_yMax << " z: " << m_zMax << endl;

    // JH Comment on the calculation of delta_x, delta_y and delta_z
    // Calculation of delta depends on ordering of vertices in Openfoam mesh, there is no guarantee this will always work!
    m_deltaX = mesh.points()[1][0] - mesh.points().first()[0];
    m_xCells = round((m_xMax-m_xMin)/m_deltaX);

    m_deltaY = mesh.points()[m_xCells+1][1] - mesh.points().first()[1];
    m_yCells = round((m_yMax-m_yMin)/m_deltaY);

    m_deltaZ = mesh.points()[(m_xCells+1)*(m_yCells+1)][2] - mesh.points().first()[2];
    m_zCells = round((m_zMax-m_zMin)/m_deltaZ);

    Info << "LAGRANGIAN: #Cells: " << " x: " << int(m_xCells) << " y: " << int(m_yCells) << " z: " << int(m_zCells) << endl;
    Info << "LAGRANGIAN: Deltas: " << " x: " << m_deltaX << " y: " << m_deltaY << " z: " << m_deltaZ << endl;


    m_cellVolume = m_deltaX*m_deltaY*m_deltaZ;
    Info << "LAGRANGIAN: Cell volume: " << m_cellVolume << endl;
    m_numCells = m_xCells*m_yCells*m_zCells;

    // BF 22.01.2016 Declare the 2-d vector array for the centres of the cells on the grid
    m_cellCenterList = std::vector< std::vector<double> >(m_numCells, std::vector<double>(3,0.0));
    for( size_t x = 0; x < m_xCells; x++ )
    {
        for( size_t y = 0; y < m_yCells; y++ )
        {
            for( size_t z = 0; z < m_zCells; z++ )
            {
                // BF 22.01.2016 Cell index calculated from x, y and z
                size_t cellIdx =  x + m_xCells*y + m_xCells*m_yCells*z;

                // If x = 0, y = 0, z = 0 then the centre is (0.5, 0.5, 0.5) - fine
                m_cellCenterList[cellIdx][0] = (x + 0.5)*m_deltaX;
                m_cellCenterList[cellIdx][1] = (y + 0.5)*m_deltaY;
                m_cellCenterList[cellIdx][2] = (z + 0.5)*m_deltaZ;
            }
        }
    }

    // BF 22.01.2016 Error checking on the declaraiton of the grid.
    Info << "LAGRANGIAN: Checking whether grid is cubic with fixed deltas..." << endl;
    for( auto& point: mesh.points() )
    {
        // Check whether are all vertex coordinates are divisible by just obtained deltas
        double remainderX = (point[0]-m_xMin)/m_deltaX - round((point[0]-m_xMin)/m_deltaX);
        double remainderY = (point[1]-m_yMin)/m_deltaY - round((point[1]-m_yMin)/m_deltaY);
        double remainderZ = (point[2]-m_zMin)/m_deltaZ - round((point[2]-m_zMin)/m_deltaZ);
        if( remainderX > 1e-8 || remainderY > 1e-8 ||
                remainderZ > 1e-8 )
        {
            SeriousError << "LAGRANGIAN: Grid not cubic!" << endl;
            throw;
        }
    }

}

// BF 20.01.2016 Calculate the Cell Index from the x, y and z coordinates for the cell index
size_t ExtractedMeshData::GetCellIndex( size_t x, size_t y, size_t z )
{
     return x + y * m_xCells + z * m_yCells * m_xCells;

}

// BF 20.01.2016 Get the cell index from the Foam vector variable for the position
size_t ExtractedMeshData::GetCellIndex( const Foam::vector& pos )
{
    double xIdx = floor((pos[0]-m_xMin)/m_deltaX);
    double yIdx = floor((pos[1]-m_yMin)/m_deltaY);
    double zIdx = floor((pos[2]-m_zMin)/m_deltaZ);

  //   Info << "LAGRANGIAN vikrant LZZZ: " << m_xMin << endl;

  //  Info << "LAGRANGIAN vikrant LXX: " << pos[0] << endl;

   // Info << "LAGRANGIAN vikrant LYY: " << pos[1] << endl;

  //  Info << "LAGRANGIAN vikrant LZZZ: " << pos[2] << endl;

    // Call to the member function passing (size_t x, size_t y, size_t z)
    return GetCellIndex(xIdx,yIdx,zIdx);
}

// Calculates the 8 neighbouring cells of a particle given its location
// Also calculates the relative weights of these cell nodes based on the particle
// position
void ExtractedMeshData::CalculateNeighbouringCellIndices( const Foam::vector& pos, std::vector<size_t>& indices,
                                           std::vector<double>& weights)
{


    double uncorrLx = (pos[0]-m_xMin)/m_deltaX-0.5;
    double uncorrLy = (pos[1]-m_yMin)/m_deltaY-0.5;
    double uncorrLz = (pos[2]-m_zMin)/m_deltaZ-0.5;



    //Info << "LAGRANGIAN vikrant LXX: " << pos[0] << endl;

  //  Info << "LAGRANGIAN vikrant LYY: " << pos[1] << endl;

   // Info << "LAGRANGIAN vikrant LZZZ: " << pos[2] << endl;

    double uncorrLxFl = floor(uncorrLx); // comment by VV nearest integer: floor
    double uncorrLyFl = floor(uncorrLy);
    double uncorrLzFl = floor(uncorrLz);

    double distLx = uncorrLx - uncorrLxFl;
    double distLy = uncorrLy - uncorrLyFl;
    double distLz = uncorrLz - uncorrLzFl;

    double lx = max(0.,uncorrLxFl);
    double ly = max(0.,uncorrLyFl);
    double lz = max(0.,uncorrLzFl);

    double rx = min(m_xCells-1.,uncorrLxFl+1);
    double ry = min(m_yCells-1.,uncorrLyFl+1);
    double rz = min(m_zCells-1.,uncorrLzFl+1);


     indices = {
        GetCellIndex(lx,ly,lz),
        GetCellIndex(lx,ly,rz),
        GetCellIndex(lx,ry,lz),
        GetCellIndex(lx,ry,rz),
        GetCellIndex(rx,ly,lz),
        GetCellIndex(rx,ly,rz),
        GetCellIndex(rx,ry,lz),
        GetCellIndex(rx,ry,rz)
    };


    weights = {
      (1 - distLx) * (1 - distLy) * (1 - distLz),
      (1 - distLx) * (1 - distLy) * distLz,
      (1 - distLx) * distLy * (1 - distLz),
      (1 - distLx) * distLy * distLz,
      distLx * (1 - distLy) * (1 - distLz),
      distLx * (1 - distLy) * distLz,
      distLx * distLy * (1 - distLz),
      distLx * distLy * distLz
    };

 //  Info << "LAGRANGIAN vikrant LZZZ: " << distLz << endl;

}

// Calculates the 8 neighbouring cells of a particle given its location
// Also assigns the distance to these cell nodes
void ExtractedMeshData::CalculateNeighbouringCellIndices( const Foam::vector& pos, std::vector<size_t>& indices,
                                           double& distX, double& distY, double& distZ)
{
    double uncorrLx = (pos[0]-m_xMin)/m_deltaX-0.5;
    double uncorrLy = (pos[1]-m_yMin)/m_deltaY-0.5;
    double uncorrLz = (pos[2]-m_zMin)/m_deltaZ-0.5;

    double uncorrLxFl = floor(uncorrLx);
    double uncorrLyFl = floor(uncorrLy);
    double uncorrLzFl = floor(uncorrLz);

    double distLx = uncorrLx - uncorrLxFl;
    double distLy = uncorrLy - uncorrLyFl;
    double distLz = uncorrLz - uncorrLzFl;

    double lx = max(0.,uncorrLxFl);
    double ly = max(0.,uncorrLyFl);
    double lz = max(0.,uncorrLzFl);

    double rx = min(m_xCells-1.,uncorrLxFl+1);
    double ry = min(m_yCells-1.,uncorrLyFl+1);
    double rz = min(m_zCells-1.,uncorrLzFl+1);

    indices = {
        GetCellIndex(lx,ly,lz),
        GetCellIndex(lx,ly,rz),
        GetCellIndex(lx,ry,lz),
        GetCellIndex(lx,ry,rz),
        GetCellIndex(rx,ly,lz),
        GetCellIndex(rx,ly,rz),
        GetCellIndex(rx,ry,lz),
        GetCellIndex(rx,ry,rz)
    };

    distX = distLx;
    distY = distLy;
    distZ = distLz;
}

// Calculates the 6 neighbouring cell indices of a cell with index (cellIndexX,cellIndexY,cellIndexZ)
// and returns the result in indices.
void ExtractedMeshData::CalculateNeighbouringCellNodes( int cellIndexX, int cellIndexY, int cellIndexZ, std::vector<size_t>& indices)
{
    int cellIndexXLeft = std::max(0.,cellIndexX-1.);
    int cellIndexXRight = std::min(m_xCells-1.,cellIndexX+1.);
    int cellIndexYLeft = std::max(0.,cellIndexY-1.);
    int cellIndexYRight = std::min(m_yCells-1.,cellIndexY+1.);
    int cellIndexZLeft = std::max(0.,cellIndexZ-1.);
    int cellIndexZRight = std::min(m_zCells-1.,cellIndexZ+1.);

    indices = {
        GetCellIndex(cellIndexXLeft,cellIndexY,cellIndexZ),
        GetCellIndex(cellIndexXRight,cellIndexY,cellIndexZ),
        GetCellIndex(cellIndexX,cellIndexYLeft,cellIndexZ),
        GetCellIndex(cellIndexX,cellIndexYRight,cellIndexZ),
        GetCellIndex(cellIndexX,cellIndexY,cellIndexZLeft),
        GetCellIndex(cellIndexX,cellIndexY,cellIndexZRight)
    };
}

}
