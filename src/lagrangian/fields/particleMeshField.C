#include "particleMeshField.H"
#include "coeff.H"

#include "extractedMeshData.H"

namespace MPC
{

ParticleMeshField::ParticleMeshField( Foam::fvMesh& ofMesh, std::shared_ptr<ExtractedMeshData> mesh, const std::string& fieldName )
    : m_deltaX(mesh->GetDeltaX())
    , m_deltaY(mesh->GetDeltaY())
    , m_deltaZ(mesh->GetDeltaZ())
    , m_minX(mesh->GetXMin())
    , m_minY(mesh->GetYMin())
    , m_minZ(mesh->GetZMin())
    , m_numCells(mesh->GetNumCells())
    , m_numCellsX(mesh->GetXCells())
    , m_numCellsY(mesh->GetYCells())
    , m_numCellsZ(mesh->GetZCells())
{
    m_cellCenterValues = vec3( m_numCellsX, vec2( m_numCellsY, vec1(m_numCellsZ,0.0) ) );

    m_cellFaceP = vec3( m_numCellsX, vec2( m_numCellsY, vec1(m_numCellsZ,0.0) ) );
    m_cellFaceGradientX= vec3( m_numCellsX, vec2( m_numCellsY, vec1(m_numCellsZ,0.0) ) );
    m_cellFaceGradientY= vec3( m_numCellsX, vec2( m_numCellsY, vec1(m_numCellsZ,0.0) ) );
    m_cellFaceGradientZ= vec3( m_numCellsX, vec2( m_numCellsY, vec1(m_numCellsZ,0.0) ) );



    m_field = std::make_shared<volScalarField>
    (
        IOobject
        (
            fieldName,
            "0",
            ofMesh,
            IOobject::NO_READ,
            IOobject::AUTO_WRITE
        ),
        ofMesh,
        dimensionedScalar("0", dimless, 0)
    );

    m_fieldGradX = std::make_shared<volScalarField>
    (
        IOobject
        (
            fieldName+"GradXLeftFace",
            "0",
            ofMesh,
            IOobject::NO_READ,
            IOobject::AUTO_WRITE
        ),
        ofMesh,
        dimensionedScalar("0", dimless, 0)
    );
    m_fieldGradY = std::make_shared<volScalarField>
    (
        IOobject
        (
            fieldName+"GradYLeftFace",
            "0",
            ofMesh,
            IOobject::NO_READ,
            IOobject::AUTO_WRITE
        ),
        ofMesh,
        dimensionedScalar("0", dimless, 0)
    );
    m_fieldGradZ = std::make_shared<volScalarField>
    (
        IOobject
        (
            fieldName+"GradZLeftFace",
            "0",
            ofMesh,
            IOobject::NO_READ,
            IOobject::AUTO_WRITE
        ),
        ofMesh,
        dimensionedScalar("0", dimless, 0)
    );
    ResetGradients();
}

void ParticleMeshField::ResetGradients()
{
    m_cellFaceGradientX = vec3( m_numCellsX+1, vec2( m_numCellsY, vec1(m_numCellsZ,0.0) ) );
    m_cellFaceGradientY = vec3( m_numCellsX, vec2( m_numCellsY+1, vec1(m_numCellsZ,0.0) ) );
    m_cellFaceGradientZ = vec3( m_numCellsX, vec2( m_numCellsY, vec1(m_numCellsZ+1,0.0) ) );

    *m_fieldGradX = 0;
    *m_fieldGradY = 0;
    *m_fieldGradZ = 0;
}

void ParticleMeshField::ComputeXFaceGradients()
{
    // Gradients are set to zero at the boundaries

    ResetGradients();
    for( int iX=0; iX<m_numCellsX; iX++ )
    {
        for( int iY=0; iY<m_numCellsY; iY++ )
        {
            for( int iZ=0; iZ<m_numCellsZ; iZ++ )
            {
                int unShiftedIndex = iX + iY*m_numCellsX + iZ*m_numCellsX*m_numCellsY;
               if( iX >= 1 )
                {
                  m_cellFaceGradientX[iX][iY][iZ] = (m_cellCenterValues[iX][iY][iZ] - m_cellCenterValues[iX-1][iY][iZ])/m_deltaX;
                     (*m_fieldGradX)[unShiftedIndex] = m_cellFaceGradientX[iX][iY][iZ];
                }
            }
        }
    }


    for( int iX=0; iX<m_numCellsX; iX++ )
    {
        for( int iY=0; iY<m_numCellsY; iY++ )
        {
            for( int iZ=0; iZ<m_numCellsZ; iZ++ )
            {
                int unShiftedIndex = iX + iY*m_numCellsX + iZ*m_numCellsX*m_numCellsY;

                if( iX == 0 )
                {
                    m_cellFaceGradientX[0][iY][iZ] = m_cellFaceGradientX[1][iY][iZ];
                    m_cellFaceGradientX[m_numCellsX][iY][iZ] = m_cellFaceGradientX[m_numCellsX-1][iY][iZ];

                  //  m_cellFaceGradientX[0][iY][iZ] = (m_cellFaceGradientX[1][iY][iZ]);
                  //  m_cellFaceGradientX[m_numCellsX][iY][iZ] = m_cellCenterValues[m_numCellsX-1][iY][iZ]/m_deltaX;

                    (*m_fieldGradX)[unShiftedIndex] = m_cellFaceGradientX[0][iY][iZ];

                }

            }
        }
    }


}

void ParticleMeshField::ComputeYFaceGradients()
{
    // Gradients are set to zero at the boundaries

    ResetGradients();

    for( int iX=0; iX<m_numCellsX; iX++ )
    {
        for( int iY=0; iY<m_numCellsY; iY++ )
        {
            for( int iZ=0; iZ<m_numCellsZ; iZ++ )
            {
                int unShiftedIndex = iX + iY*m_numCellsX + iZ*m_numCellsX*m_numCellsY;
                if( iY >= 1 )
                {
                  m_cellFaceGradientY[iX][iY][iZ] = (m_cellCenterValues[iX][iY][iZ] - m_cellCenterValues[iX][iY-1][iZ])/m_deltaY;
                      (*m_fieldGradY)[unShiftedIndex] = m_cellFaceGradientY[iX][iY][iZ];
                }
            }
        }
    }

    for( int iX=0; iX<m_numCellsX; iX++ )
    {
        for( int iY=0; iY<m_numCellsY; iY++ )
        {
            for( int iZ=0; iZ<m_numCellsZ; iZ++ )
            {
                int unShiftedIndex = iX + iY*m_numCellsX + iZ*m_numCellsX*m_numCellsY;

                if( iY == 0 )
                {
                    m_cellFaceGradientY[iX][0][iZ] = m_cellFaceGradientY[iX][1][iZ];
                    m_cellFaceGradientY[iX][m_numCellsY][iZ] = m_cellFaceGradientY[iX][m_numCellsY-1][iZ];
                  //  m_cellFaceGradientY[iX][0][iZ] = (m_cellFaceGradientY[iX][1][iZ] + m_cellFaceGradientY[iX][2][iZ])/2.0;
                  //  m_cellFaceGradientY[iX][m_numCellsY][iZ] = m_cellCenterValues[iX][m_numCellsY-1][iZ] /m_deltaY;
                    (*m_fieldGradY)[unShiftedIndex] = m_cellFaceGradientY[iX][0][iZ];


                }

            }
        }
    }



}


void ParticleMeshField::ComputeZFaceGradients()
{
    // Gradients are set to zero at the boundaries


    ResetGradients();

    for( int iX=0; iX<m_numCellsX; iX++ )
    {
        for( int iY=0; iY<m_numCellsY; iY++ )
        {
            for( int iZ=0; iZ<m_numCellsZ; iZ++ )
            {
                int unShiftedIndex = iX + iY*m_numCellsX + iZ*m_numCellsX*m_numCellsY;
                if( iZ >= 1 )
                {
                m_cellFaceGradientZ[iX][iY][iZ] = (m_cellCenterValues[iX][iY][iZ] - m_cellCenterValues[iX][iY][iZ-1])/m_deltaZ;
                 (*m_fieldGradZ)[unShiftedIndex] = m_cellFaceGradientZ[iX][iY][iZ];

                }
            }
        }
    }

    for( int iX=0; iX<m_numCellsX; iX++ )
    {
        for( int iY=0; iY<m_numCellsY; iY++ )
        {
            for( int iZ=0; iZ<m_numCellsZ; iZ++ )
            {
                int unShiftedIndex = iX + iY*m_numCellsX + iZ*m_numCellsX*m_numCellsY;

                if( iZ == 0 )
                {
                    m_cellFaceGradientZ[iX][iY][0] = m_cellFaceGradientZ[iX][iY][1];
                    m_cellFaceGradientZ[iX][iY][m_numCellsZ] = m_cellFaceGradientZ[iX][iY][m_numCellsZ-1];
                   // m_cellFaceGradientZ[iX][iY][0] = (m_cellFaceGradientZ[iX][iY][1] + m_cellFaceGradientZ[iX][iY][2])/2.0;
                   // m_cellFaceGradientZ[iX][iY][m_numCellsZ] = m_cellCenterValues[iX][iY][m_numCellsZ-1]/m_deltaZ;
                    (*m_fieldGradZ)[unShiftedIndex] = m_cellFaceGradientZ[iX][iY][0];

                // Info << "LAGRANGIAN vikrant: " << (*m_fieldGradZ)[unShiftedIndex]  << endl;

                }

            }
        }
    }


}



void ParticleMeshField::ComputeFaceGradients()
{
    // Gradients are set to zero at the boundaries



    ResetGradients();


    for( int iX=0; iX<m_numCellsX; iX++ )
    {
        for( int iY=0; iY<m_numCellsY; iY++ )
        {
            for( int iZ=0; iZ<m_numCellsZ; iZ++ )
            {
                int unShiftedIndex = iX + iY*m_numCellsX + iZ*m_numCellsX*m_numCellsY;
               if( iX >= 1 )
                {
                  m_cellFaceGradientX[iX][iY][iZ] = (m_cellCenterValues[iX][iY][iZ] - m_cellCenterValues[iX-1][iY][iZ])/m_deltaX;
                     (*m_fieldGradX)[unShiftedIndex] = m_cellFaceGradientX[iX][iY][iZ];
                }
                if( iY >= 1 )
                {
                  m_cellFaceGradientY[iX][iY][iZ] = (m_cellCenterValues[iX][iY][iZ] - m_cellCenterValues[iX][iY-1][iZ])/m_deltaY;
                      (*m_fieldGradY)[unShiftedIndex] = m_cellFaceGradientY[iX][iY][iZ];
                }
                if( iZ >= 1 )
                {
                m_cellFaceGradientZ[iX][iY][iZ] = (m_cellCenterValues[iX][iY][iZ] - m_cellCenterValues[iX][iY][iZ-1])/m_deltaZ;
                 (*m_fieldGradZ)[unShiftedIndex] = m_cellFaceGradientZ[iX][iY][iZ];

                }
             }
        }


    }

    // Setting the boundary cell face gradient equal to the gradient one cell inwards
    for( int iX=0; iX<m_numCellsX; iX++ )
    {
        for( int iY=0; iY<m_numCellsY; iY++ )
        {
            for( int iZ=0; iZ<m_numCellsZ; iZ++ )
            {
                int unShiftedIndex = iX + iY*m_numCellsX + iZ*m_numCellsX*m_numCellsY;

                if( iX == 0 )
                {
                    m_cellFaceGradientX[0][iY][iZ] = m_cellFaceGradientX[1][iY][iZ];
                    m_cellFaceGradientX[m_numCellsX][iY][iZ] = m_cellFaceGradientX[m_numCellsX-1][iY][iZ];

                  //  m_cellFaceGradientX[0][iY][iZ] = (m_cellFaceGradientX[1][iY][iZ]);
                  //  m_cellFaceGradientX[m_numCellsX][iY][iZ] = m_cellCenterValues[m_numCellsX-1][iY][iZ]/m_deltaX;

                    (*m_fieldGradX)[unShiftedIndex] = m_cellFaceGradientX[0][iY][iZ];

                }
                if( iY == 0 )
                {
                    m_cellFaceGradientY[iX][0][iZ] = m_cellFaceGradientY[iX][1][iZ];
                    m_cellFaceGradientY[iX][m_numCellsY][iZ] = m_cellFaceGradientY[iX][m_numCellsY-1][iZ];
                  //  m_cellFaceGradientY[iX][0][iZ] = (m_cellFaceGradientY[iX][1][iZ] + m_cellFaceGradientY[iX][2][iZ])/2.0;
                  //  m_cellFaceGradientY[iX][m_numCellsY][iZ] = m_cellCenterValues[iX][m_numCellsY-1][iZ] /m_deltaY;
                    (*m_fieldGradY)[unShiftedIndex] = m_cellFaceGradientY[iX][0][iZ];


                }
                if( iZ == 0 )
                {
                    m_cellFaceGradientZ[iX][iY][0] = m_cellFaceGradientZ[iX][iY][1];
                    m_cellFaceGradientZ[iX][iY][m_numCellsZ] = m_cellFaceGradientZ[iX][iY][m_numCellsZ-1];
                   // m_cellFaceGradientZ[iX][iY][0] = (m_cellFaceGradientZ[iX][iY][1] + m_cellFaceGradientZ[iX][iY][2])/2.0;
                   // m_cellFaceGradientZ[iX][iY][m_numCellsZ] = m_cellCenterValues[iX][iY][m_numCellsZ-1]/m_deltaZ;
                    (*m_fieldGradZ)[unShiftedIndex] = m_cellFaceGradientZ[iX][iY][0];

                // Info << "LAGRANGIAN vikrant: " << (*m_fieldGradZ)[unShiftedIndex]  << endl;

                }
             }
        }
    }


}



double ParticleMeshField::InterpolateFaceGradientX( const Foam::vector& pos )
{
    double uncorrLx = (pos[0]-m_minX)/m_deltaX ;
    double uncorrLy = (pos[1]-m_minY)/m_deltaY-0.5;  // distance from face, VV
    double uncorrLz = (pos[2]-m_minZ)/m_deltaZ-0.5;  // distance from face, VV

   // double uncorrLy = (pos[1]-m_minY)/m_deltaY;  // distance from center, VV
  //  double uncorrLz = (pos[2]-m_minZ)/m_deltaZ;  // distance from face, VV

    double uncorrLxFl = floor(uncorrLx); // 0, 2, 3
    double uncorrLyFl = floor(uncorrLy); // 0 to 14
    double uncorrLzFl = floor(uncorrLz);

    double distLx = (uncorrLx - uncorrLxFl);
    double distLy = (uncorrLy - uncorrLyFl);
    double distLz = (uncorrLz - uncorrLzFl);

    double lx = max(0.,uncorrLxFl);
    double ly = max(0.,uncorrLyFl);
    double lz = max(0.,uncorrLzFl);

    double rx = min(m_numCellsX,uncorrLxFl+1);
    double ry = min(m_numCellsY-1.,uncorrLyFl+1);
    double rz = min(m_numCellsZ-1.,uncorrLzFl+1);


   return \
     (m_cellFaceGradientX[lx][ly][lz] * (1 - distLx) * (1 - distLy) * (1 - distLz) +
      m_cellFaceGradientX[lx][ly][rz] * (1 - distLx) * (1 - distLy) * distLz +
      m_cellFaceGradientX[lx][ry][lz] * (1 - distLx) * distLy * (1 - distLz) +
      m_cellFaceGradientX[lx][ry][rz] * (1 - distLx) * distLy * distLz +
      m_cellFaceGradientX[rx][ly][lz] * distLx * (1 - distLy) * (1 - distLz) +
      m_cellFaceGradientX[rx][ly][rz] * distLx * (1 - distLy) * distLz +
      m_cellFaceGradientX[rx][ry][lz] * distLx * distLy * (1 - distLz) +
      m_cellFaceGradientX[rx][ry][rz] * distLx * distLy * distLz);



}

double ParticleMeshField::InterpolateFaceGradientY( const Foam::vector& pos )
{
    double uncorrLx = (pos[0]-m_minX)/m_deltaX-0.5;
  //  double uncorrLx = (pos[0]-m_minX)/m_deltaX;
    double uncorrLy = (pos[1]-m_minY)/m_deltaY ;
    double uncorrLz = (pos[2]-m_minZ)/m_deltaZ-0.5;
  //  double uncorrLz = (pos[2]-m_minZ)/m_deltaZ;

    double uncorrLxFl = floor(uncorrLx);
    double uncorrLyFl = floor(uncorrLy);
    double uncorrLzFl = floor(uncorrLz);

    double distLx = (uncorrLx - uncorrLxFl);
    double distLy = (uncorrLy - uncorrLyFl);
    double distLz = (uncorrLz - uncorrLzFl);




    double lx = max(0.,uncorrLxFl);
    double ly = max(0.,uncorrLyFl);
    double lz = max(0.,uncorrLzFl);

    double rx = min(m_numCellsX-1.,uncorrLxFl+1);
    double ry = min(m_numCellsY,uncorrLyFl+1);
    double rz = min(m_numCellsZ-1.,uncorrLzFl+1);

    return \
      (m_cellFaceGradientY[lx][ly][lz] * (1 - distLx) * (1 - distLy) * (1 - distLz) +
      m_cellFaceGradientY[lx][ly][rz] * (1 - distLx) * (1 - distLy) * distLz +
      m_cellFaceGradientY[lx][ry][lz] * (1 - distLx) * distLy * (1 - distLz) +
      m_cellFaceGradientY[lx][ry][rz] * (1 - distLx) * distLy * distLz +
      m_cellFaceGradientY[rx][ly][lz] * distLx * (1 - distLy) * (1 - distLz) +
      m_cellFaceGradientY[rx][ly][rz] * distLx * (1 - distLy) * distLz +
      m_cellFaceGradientY[rx][ry][lz] * distLx * distLy * (1 - distLz) +
      m_cellFaceGradientY[rx][ry][rz] * distLx * distLy * distLz);



}

double ParticleMeshField::InterpolateFaceGradientZ( const Foam::vector& pos )
{
    double uncorrLx = (pos[0]-m_minX)/m_deltaX-0.5;
    double uncorrLy = (pos[1]-m_minY)/m_deltaY-0.5;

  //  double uncorrLx = (pos[0]-m_minX)/m_deltaX;
  //  double uncorrLy = (pos[1]-m_minY)/m_deltaY;
    double uncorrLz = (pos[2]-m_minZ)/m_deltaZ;

    double uncorrLxFl = floor(uncorrLx);
    double uncorrLyFl = floor(uncorrLy);
    double uncorrLzFl = floor(uncorrLz);

    double distLx = (uncorrLx - uncorrLxFl);
    double distLy = (uncorrLy - uncorrLyFl);
    double distLz = (uncorrLz - uncorrLzFl);



    double lx = max(0.,uncorrLxFl);
    double ly = max(0.,uncorrLyFl);
    double lz = max(0.,uncorrLzFl);

    double rx = min(m_numCellsX-1.,uncorrLxFl+1);
    double ry = min(m_numCellsY-1.,uncorrLyFl+1);
    double rz = min(m_numCellsZ,uncorrLzFl+1);

    return \
     (m_cellFaceGradientZ[lx][ly][lz] * (1 - distLx) * (1 - distLy) * (1 - distLz) +
      m_cellFaceGradientZ[lx][ly][rz] * (1 - distLx) * (1 - distLy) * distLz +
      m_cellFaceGradientZ[lx][ry][lz] * (1 - distLx) * distLy * (1 - distLz) +
      m_cellFaceGradientZ[lx][ry][rz] * (1 - distLx) * distLy * distLz +
      m_cellFaceGradientZ[rx][ly][lz] * distLx * (1 - distLy) * (1 - distLz) +
      m_cellFaceGradientZ[rx][ly][rz] * distLx * (1 - distLy) * distLz +
      m_cellFaceGradientZ[rx][ry][lz] * distLx * distLy * (1 - distLz) +
      m_cellFaceGradientZ[rx][ry][rz] * distLx * distLy * distLz);

}

Foam::vector ParticleMeshField::GetLocalGradient( const Foam::vector& pos )
{
    return Foam::vector(InterpolateFaceGradientX(pos),InterpolateFaceGradientY(pos),InterpolateFaceGradientZ(pos));
}

// VV

double ParticleMeshField::InterpolateCenter( const Foam::vector& pos )
{
    double uncorrLx = (pos[0]-m_minX)/m_deltaX;
    double uncorrLy = (pos[1]-m_minY)/m_deltaY;
    double uncorrLz = (pos[2]-m_minZ)/m_deltaZ;

    double uncorrLxFl = floor(uncorrLx);
    double uncorrLyFl = floor(uncorrLy);
    double uncorrLzFl = floor(uncorrLz);

    double distLx = (uncorrLx - uncorrLxFl);
    double distLy = (uncorrLy - uncorrLyFl);
    double distLz = (uncorrLz - uncorrLzFl);



    double lx = max(0.,uncorrLxFl);
    double ly = max(0.,uncorrLyFl);
    double lz = max(0.,uncorrLzFl);

    double rx = min(m_numCellsX-1.,uncorrLxFl+1);
    double ry = min(m_numCellsY-1.,uncorrLyFl+1);
    double rz = min(m_numCellsZ,uncorrLzFl+1);

 //   Info << "LAGRANGIAN vikrant: test Z direction " << m_deltaY << endl;

    return \
     (m_cellCenterValues[lx][ly][lz] * (1 - distLx) * (1 - distLy) * (1 - distLz) +
      m_cellCenterValues[lx][ly][rz] * (1 - distLx) * (1 - distLy) * distLz +
      m_cellCenterValues[lx][ry][lz] * (1 - distLx) * distLy * (1 - distLz) +
      m_cellCenterValues[lx][ry][rz] * (1 - distLx) * distLy * distLz +
      m_cellCenterValues[rx][ly][lz] * distLx * (1 - distLy) * (1 - distLz) +
      m_cellCenterValues[rx][ly][rz] * distLx * (1 - distLy) * distLz +
      m_cellCenterValues[rx][ry][lz] * distLx * distLy * (1 - distLz) +
      m_cellCenterValues[rx][ry][rz] * distLx * distLy * distLz);

}


double ParticleMeshField::GetLocalinter( const Foam::vector& pos )
{
    return InterpolateCenter(pos);
}

// VV

void ParticleMeshField::SetCellCenterValue( int cellIdx, double value )
{
    int zIdx = cellIdx/(m_numCellsX*m_numCellsY);
    int yIdx = (cellIdx - zIdx*m_numCellsX*m_numCellsY)/m_numCellsX;
    int xIdx = cellIdx - zIdx*m_numCellsX*m_numCellsY - yIdx*m_numCellsX;
    m_cellCenterValues[xIdx][yIdx][zIdx] = value;
    (*m_field)[cellIdx] = value;
 }

}
