#include "particleViscosityForce.H"

#include "mathUtils.H"

#include <math.h>


#include "particleMeshField.H" // VV

// BF 07.03.2016
// Namespace command - note the bracket at the end of the file

namespace MPC
{

ParticleViscosityForce::ParticleViscosityForce( Foam::fvMesh& ofMesh, std::shared_ptr<ExtractedMeshData> mesh, double e, double particleDensity, double particleDiameter, double particleMass,
                                                double deltaT,
                            double epsilonMax, volScalarField& alpha, std::shared_ptr<volScalarField> granT, std::string interpolationMethod )
    :   Force("particleViscousForce")
    ,   m_e(e)
    ,   m_particleDensity(dimensionedScalar("0",dimensionSet(1,-3,0,0,0),particleDensity))
    ,   m_particleDiameter(dimensionedScalar("0",dimensionSet(0,1,0,0,0),particleDiameter))
    ,   m_particleMass(dimensionedScalar("0",dimensionSet(1,0,0,0,0),particleMass))
    ,   m_deltaT(dimensionedScalar("0",dimensionSet(0,0,1,0,0),deltaT))
    ,   m_epsilonMax(epsilonMax)
    ,   m_alpha(alpha)
    ,   m_granT(granT)
    ,   m_mesh(mesh)
{
    m_tensorFields = std::make_shared<ParticleTensorFields>(ofMesh);
    m_particleviscFaceXX = std::make_shared<ParticleMeshField>(ofMesh,mesh,"particleVisc"); // VV
    m_particleviscFaceXY = std::make_shared<ParticleMeshField>(ofMesh,mesh,"particleVisc"); // VV
    m_particleviscFaceXZ = std::make_shared<ParticleMeshField>(ofMesh,mesh,"particleVisc"); // VV

    m_particleviscFaceYX = std::make_shared<ParticleMeshField>(ofMesh,mesh,"particleVisc"); // VV
    m_particleviscFaceYY = std::make_shared<ParticleMeshField>(ofMesh,mesh,"particleVisc"); // VV
    m_particleviscFaceYZ = std::make_shared<ParticleMeshField>(ofMesh,mesh,"particleVisc"); // VV

    m_particleviscFaceZX = std::make_shared<ParticleMeshField>(ofMesh,mesh,"particleVisc"); // VV
    m_particleviscFaceZY = std::make_shared<ParticleMeshField>(ofMesh,mesh,"particleVisc"); // VV
    m_particleviscFaceZZ = std::make_shared<ParticleMeshField>(ofMesh,mesh,"particleVisc"); // VV

    // BF 01.03.2016
    // Define all fields as OF fields
    // Start by defining all fields as OF fields
    m_particleCellCount = std::make_shared<volScalarField>
    (
        IOobject
        (
            "particleCellCount",
            "0",
            ofMesh,
            IOobject::NO_READ,
            IOobject::AUTO_WRITE
        ),
        ofMesh,
        0
    );

    // Radial distribution function
    m_g0 = std::make_shared<volScalarField>
    (
        IOobject
        (
            "g0",
            "0",
            ofMesh,
            IOobject::NO_READ,
            IOobject::AUTO_WRITE
        ),
        ofMesh,
        0,
        zeroGradientFvPatchScalarField::typeName
    );

    // Shear Viscosity - OF field
    m_shearVisc = std::make_shared<volScalarField>
    (
        IOobject
        (
            "shearViscosity",
            "0",
            ofMesh,
            IOobject::NO_READ,
            IOobject::AUTO_WRITE
        ),
        ofMesh,
        dimensionedScalar("0", dimensionSet(1,-1,-1,0,0), 0),
        zeroGradientFvPatchScalarField::typeName
    );

    // Bulk Viscosity - OF field
    m_bulkVisc = std::make_shared<volScalarField>
    (
        IOobject
        (
            "bulkViscosity",
            "0",
            ofMesh,
            IOobject::NO_READ,
            IOobject::AUTO_WRITE
        ),
        ofMesh,
        dimensionedScalar("0", dimensionSet(1,-1,-1,0,0), 0),
        zeroGradientFvPatchScalarField::typeName
    );
  // dissipiation by VV
    m_lamdadiss = std::make_shared<volScalarField>
    (
        IOobject
        (
            "PPdissipation",
            "0",
            ofMesh,
            IOobject::NO_READ,
            IOobject::AUTO_WRITE
        ),
        ofMesh,
        0,
        zeroGradientFvPatchScalarField::typeName
    );
/*
    m_K1 = std::make_shared<volScalarField>
    (
        IOobject
        (
            "PPK1",
            "0",
            ofMesh,
            IOobject::NO_READ,
            IOobject::AUTO_WRITE
        ),
        ofMesh,
        0,
        zeroGradientFvPatchScalarField::typeName
    );

    m_K2 = std::make_shared<volScalarField>
    (
        IOobject
        (
            "PPK2",
            "0",
            ofMesh,
            IOobject::NO_READ,
            IOobject::AUTO_WRITE
        ),
        ofMesh,
        0,
        zeroGradientFvPatchScalarField::typeName
    );

    m_K3 = std::make_shared<volScalarField>
    (
        IOobject
        (
            "PPK3",
            "0",
            ofMesh,
            IOobject::NO_READ,
            IOobject::AUTO_WRITE
        ),
        ofMesh,
        0,
        zeroGradientFvPatchScalarField::typeName
    );

    m_K4 = std::make_shared<volScalarField>
    (
        IOobject
        (
            "PPK4",
            "0",
            ofMesh,
            IOobject::NO_READ,
            IOobject::AUTO_WRITE
        ),
        ofMesh,
        0,
        zeroGradientFvPatchScalarField::typeName
    );

*/
    // The Viscous Stress or Sigma in the expressions
    m_viscousStress = std::make_shared<volTensorField>
        (
            IOobject
            (
                "viscousStress",
                "0",
                ofMesh,
                IOobject::NO_READ,
                IOobject::AUTO_WRITE
            ),
            ofMesh,
            dimensionedTensor("0", dimensionSet(1,-1,-2,0,0), pTraits<tensor>::zero)
        );

    // The viscous force \int_V \nabla \cdot \sigma dV   // volume integral over V, del.sigma dV, added by VV
    m_viscousForce = std::make_shared<volVectorField>
        (
            IOobject
            (
                "viscousForce",
                "0",
                ofMesh,
                IOobject::NO_READ,
                IOobject::AUTO_WRITE
            ),
            ofMesh,
            dimensionedVector("0", dimensionSet(1,1,-2,0,0), Foam::vector::zero),
            zeroGradientFvPatchVectorField::typeName
       );

    m_ViscWeightingField = std::make_shared<volScalarField>
    (
        IOobject
        (
            "UpWeights",
            "0",
            ofMesh,
            IOobject::NO_READ,
            IOobject::NO_WRITE
        ),
        ofMesh,
        0
    );

    // BF 01.04.2016
    // Select the interpolation approach for the viscous force
    if( interpolationMethod == "nearestNeighbour" )
    {
        Info << "LAGRANGIAN: Adding particle viscosity force with weighting " << interpolationMethod << endl;
        Info << "LAGRANGIAN: Warning: the viscous force on a particle is interpolated with nearest neighbour, divided by the total amount of particles in the cell " << interpolationMethod << endl;
        Info << "LAGRANGIAN: BF 01.04.2016 all done with " << interpolationMethod << endl;
        m_viscForceInterp = std::make_shared< NearestNeighbourInterpolation< Foam::vector > >(mesh,*m_viscousForce,false);
        m_alphaInterp = std::make_shared< NearestNeighbourInterpolation< Foam::scalar > >(mesh,m_alpha,false);
    }
    else if( interpolationMethod == "cellPoint" )
    {
        Info << "LAGRANGIAN: Adding particle viscosity force with weighting " << interpolationMethod << endl;
        Info << "LAGRANGIAN: Warning: the viscous force on a particle is interpolated with nearest neighbour, divided by the total amount of particles in the cell " << interpolationMethod << endl;
        Info << "LAGRANGIAN: BF 01.04.2016 all done with " << interpolationMethod << endl;
      //  m_viscForceInterp = std::make_shared< NearestNeighbourInterpolation< Foam::vector > >(mesh,*m_viscousForce,false);
        m_viscForceInterp = std::make_shared< CellPointInterpolation< Foam::vector > >(mesh,*m_viscousForce,false); //by VV
        m_alphaInterp = std::make_shared< CellPointInterpolation< Foam::scalar > >(mesh,m_alpha,false);
    }
    else if( interpolationMethod == "trilinear" )
    {
        Info << "LAGRANGIAN: Adding particle viscosity force with weighting " << interpolationMethod << endl;
        Info << "LAGRANGIAN: Warning: the viscous force on a particle is interpolated with nearest neighbour, divided by the total amount of particles in the cell " << interpolationMethod << endl;
        Info << "LAGRANGIAN: BF 01.04.2016 all done with " << interpolationMethod << endl;
        m_viscForceInterp = std::make_shared< NearestNeighbourInterpolation< Foam::vector > >(mesh,*m_viscousForce,false); // by VV reasoned, intensionaly kept
       // m_viscForceInterp = std::make_shared< TriLinearInterpolation< Foam::vector > >(mesh,*m_viscousForce,false); //
        m_alphaInterp = std::make_shared< TriLinearInterpolation< Foam::scalar > >(mesh,m_alpha,false);

        m_ViscWeightingMappingAlgorithm = std::make_shared< InverseTrilinearMapping<scalar> >(mesh); //
       // m_UpInterp = std::make_shared< TriLinearInterpolation< Foam::vector > >(mesh,m_Up,false);
    }
    else
        SeriousError << "LAGRANGIAN: Interpolation technique for particle viscosity force not recognized!" << endl;
}

// BF 01.04.2016
// Update the bulk viscosity
// Where is eps calculated?
void ParticleViscosityForce::UpdateBulkViscosity( volScalarField& eps )
{
    // See table 2.2 (note the extra eps) in PHD thesis:
    // Cylindrical fluidized beds, Vikrant Verma
    volTensorField& D = *m_tensorFields->GetD(); // VV
     volScalarField epsmin = eps*0.0+0.5;
/*
    *m_K1 = 2.0*(1+m_e)*m_particleDensity*(*m_g0);
    *m_K3 = 0.5*m_particleDiameter*m_particleDensity*( \

                 (std::sqrt(M_PI)/(3.0*(3.0*m_e+1)))*(0.5*(3.0* m_e+1)+0.4*(1.0*m_e)*(3.0*m_e-1)*m_e*(*m_g0)) +  8.0*m_e*(*m_g0)*(1.0+m_e)/(5.0*std::sqrt(M_PI)));

    *m_K2 = (4.0*m_particleDiameter*m_particleDensity*(1+m_e)*eps*(*m_g0))/(3.0*std::sqrt(M_PI)) - 2.0* (*m_K3)/3.0;

     *m_K4 = 12.0*(1-m_e*m_e)*m_particleDensity*(*m_g0)/(m_particleDiameter*std::sqrt(M_PI));

     *m_granT = pow((-m_K1*eps*D+ sqrt(m_K1*m_K1*D*D*eps*eps))/(2.0*eps*m_K4),2.0);

*/

 if(eps < epsmin)
  (*m_bulkVisc) = 4./3. * eps * eps * m_particleDensity * m_particleDiameter * (*m_g0) \
            * (1 + m_e) * sqrt(*m_granT/M_PI);

 //   (*m_bulkVisc) = 4./3. * eps * m_particleDensity * m_particleDiameter * (*m_g0) \
 //            * (1 + m_e) * sqrt(*m_granT/M_PI);

    // (*m_bulkVisc) = dimensionedScalar("0", dimensionSet(1,-1,-1,0,0), 1.0); // // for constant viscosity model , VV

  }

//dissipation by VV

void ParticleViscosityForce::Updatelamdadiss( volScalarField& eps )
{
    // derivation in notebook for lamda, factor taking into account p-p dissipation from franular temperature
     (*m_lamdadiss) =  sqrt (mag(1.0 - 3.0/2.0*(1.0 - exp (-12.0*(1.0-m_e*m_e)*(eps*(*m_g0)*m_deltaT/m_particleDiameter)*sqrt(*m_granT/M_PI)))));
   //  Info << "LAGRANGIAN vikrant: C " <<  (*m_lamdadiss)  << endl; //by VV
}


void ParticleViscosityForce::UpdateShearViscosity( volScalarField& eps )
{
    volTensorField& D = *m_tensorFields->GetD();
    volScalarField epsmin = eps*0.0+0.5;
    volScalarField epsmax = eps*0.0+0.64;

  //  if(eps < epsmin)
    // below is orignal
/*     if(eps < epsmin)
   (*m_shearVisc) = 1.01600 * 5./96. * M_PI * m_particleDensity * m_particleDiameter * \
            sqrt(*m_granT/M_PI) * (1 + 8./5. * (1 + m_e) / 2. * eps * (*m_g0)) * \
           (1 + 8./5. * eps * (*m_g0)) / (*m_g0) + \
           4./5. * eps * eps * m_particleDensity * m_particleDiameter * (*m_g0) \
           * (1 + m_e) * sqrt(*m_granT/M_PI);*/

 //   (*m_shearVisc) = dimensionedScalar("0",dimensionSet(1,-1,-2,0,0),10)*(pow((eps),2))/((max(epsmax - eps,max(1e-7*(1.0 - eps), SMALL))))*(std::sqrt((2.0))*std::sin(28.5))/(4.0*sqrt((((D) && (D)) + (*m_granT/(m_particleDiameter*m_particleDiameter))))); //Accurate VV


  /*  (*m_shearVisc) = 1.01600 * 5./96. * M_PI * m_particleDensity * m_particleDiameter * \
             sqrt(*m_granT/M_PI) * (1 + 8./5. * (1 + m_e) / 2. * eps * (*m_g0)) * \
            (1 + 8./5. * eps * (*m_g0)) / (eps*(*m_g0)) + \
            4./5. * eps * m_particleDensity * m_particleDiameter * (*m_g0) \
            * (1 + m_e) * sqrt(*m_granT/M_PI);*/

    if(eps > epsmin)
    {
        if(eps < epsmax)
  //  (*m_shearVisc) = dimensionedScalar("0",dimensionSet(1,-1,-2,0,0),0.1)*eps*((eps - 0.62)*(eps - 0.62)/((max(0.64 - eps,max(1e-7*(1.0 - eps), SMALL)))*(max(0.64 - eps,max(1e-7*(1.0 - eps), SMALL)))*(max(0.64 - eps,max(1e-7*(1.0 - eps), SMALL)))))*\
    //                                                                       eps*(sqrt(2)*sin(28))\
     //                                                                           /sqrt((((D) && (D)) + (*m_granT/(m_particleDiameter*m_particleDiameter)))) ;


    //(*m_shearVisc) = dimensionedScalar("0",dimensionSet(1,-1,-2,0,0),0.1)*(pow((eps - epsmin),2)/pow((max(epsmax - eps,max(1e-7*(1.0 - eps), SMALL))),5))*eps\
      //                 *(sqrt(2)*sin(28))\
      //               /2.0*sqrt((((D) && (D)) + (*m_granT/(m_particleDiameter*m_particleDiameter)))) ;

    (*m_shearVisc) = dimensionedScalar("0",dimensionSet(1,-1,-2,0,0),0.05)*(pow((eps - epsmin),2)/(pow((epsmax-eps), 3)))*(std::sqrt((2.0))*std::sin(28.5))/(4.0*sqrt((((D) && (D)) + (*m_granT/(m_particleDiameter*m_particleDiameter))))); //Accurate VV

   // (*m_shearVisc) = dimensionedScalar("0",dimensionSet(1,-1,-2,0,0),0.1)*eps*(pow((eps - epsmin),2)/(pow((max(epsmax - eps,max(1e-7*(1.0 - eps), SMALL))),5)))/(sqrt((((D) && (D)) + (*m_granT/(m_particleDiameter*m_particleDiameter)))));

}

  /*  (*m_shearVisc) = 1.01600 * 5./96. * M_PI * m_particleDensity * m_particleDiameter * \
             sqrt(*m_granT/M_PI) * (1 + 8./5. * (1 + m_e) / 2. * eps * (*m_g0)) * \
            (1 + 8./5. * eps * (*m_g0)) / (max(eps,SMALL) *(*m_g0)) + \
            4./5. * eps * m_particleDensity * m_particleDiameter * (*m_g0) \
            * (1 + m_e) * sqrt(*m_granT/M_PI);*/

  //  (*m_shearVisc) = dimensionedScalar("0", dimensionSet(1,-1,-1,0,0), 0.0); // for constant viscosity model , VV
 //    Info << "LAGRANGIAN vikrant: C " <<  (*m_g0)  << endl; //by VV
}

// Compute the divergence of the field, based on
// \int_V div(field) = \sum_{faces} field_value_on_face \dot surface_normal
// the field value on the face is calculated by simple linear interpolation
// between cell nodes adjacent to the face
void ParticleViscosityForce::ComputeIntDivergenceOfStress()
{
    double deltaX = m_mesh->GetDeltaX();
    double deltaY = m_mesh->GetDeltaY();
    double deltaZ = m_mesh->GetDeltaZ();
    for( int iX=0; iX<int(m_mesh->GetXCells()); iX++ )
    {
        for( int iY=0; iY<int(m_mesh->GetYCells()); iY++ )
        {
            for( int iZ=0; iZ<int(m_mesh->GetZCells()); iZ++ )
            {
                std::vector<size_t> indices;
                m_mesh->CalculateNeighbouringCellNodes(iX,iY,iZ,indices);
            // double tt = ( ((*m_viscousStress)[m_mesh->GetCellIndex(iX,iY,iZ)] & Foam::vector(1,0,0))& Foam::vector(1,0,0));
            // Info << "LAGRANGIAN vikrant: ZZZZ " << tt   << endl; //by VV

                (*m_viscousForce)[m_mesh->GetCellIndex(iX,iY,iZ)] =
                        (0.5 * (-(*m_viscousStress)[indices[0]]+(*m_viscousStress)[indices[1]]) & Foam::vector(1,0,0) * deltaY * deltaZ) +
                        (0.5 * (-(*m_viscousStress)[indices[2]]+(*m_viscousStress)[indices[3]]) & Foam::vector(0,1,0) * deltaX * deltaZ) +
                        (0.5 * (-(*m_viscousStress)[indices[4]]+(*m_viscousStress)[indices[5]]) & Foam::vector(0,0,1) * deltaX * deltaY);
              //  Info << "LAGRANGIAN vikrant: CSSSS " <<  ((0.5 * (-(*m_viscousStress)[indices[0]]+(*m_viscousStress)[indices[1]]) & Foam::vector(1,0,0))& Foam::vector(1,0,0))  << endl; //by VV
              //  Info << "LAGRANGIAN vikrant: ZZZZ " << (*m_viscousStress).xx()   << endl; //by VV
           }
            }
        }



   // double tt = ( ((*m_viscousStress)[8] & Foam::vector(1,0,0))& Foam::vector(1,0,0));
    // Info << "LAGRANGIAN vikrant: ZZZZ " << tt   << endl; //by VV
    }


void ParticleViscosityForce::UpdateFields( ParticleList& particleList )
{
    m_tensorFields->UpdateFields(particleList);

    volScalarField eps = min(m_epsilonMax-0.001,1-m_alpha);

    volVectorField& comVel = *m_tensorFields->GetcomVel(); // VV
  //  volScalarField eps = (1-m_alpha);
    *m_g0 = MathUtils::ComputeRadialDistributionFunction(eps,m_epsilonMax);

     m_g0->correctBoundaryConditions();

    UpdateBulkViscosity(eps);
    UpdateShearViscosity(eps);
    m_shearVisc->correctBoundaryConditions();
    m_bulkVisc->correctBoundaryConditions();

/*
   Updatelamdadiss(eps);  // dissipation by VV

     m_lamdadiss->correctBoundaryConditions(); // VV

    // p-p dissipation obtained GT equation; to update particle velcoity by VV starts
    for( auto particle : particleList )
   {        size_t idx = particle->GetFluidCellIndex();

       Foam::vector deltaVel = particle->GetVelocity() - (comVel)[idx];
        particle->GetVelocity() = (comVel)[idx] +  (*m_lamdadiss)[idx] * deltaVel;
     //  Info << "LAGRANGIAN vikrant: DDDD " <<  particle->GetVelocity()  << endl; //by VV
    }

 m_tensorFields->UpdateFields(particleList);

 // p-p dissipatio ends
*/
    volTensorField& D = *m_tensorFields->GetD();
    volScalarField epsmin = eps*0.0+0.5;
    volScalarField epst = eps*0.0+0.64;
    // if(eps<epsmin)
   // (*m_viscousStress) = 2 * eps*(*m_shearVisc) * D;// + eps*((*m_bulkVisc) - 2./3. * (*m_shearVisc)) * tr(D) * Foam::tensor::I; // for constant viscosity model , eps should be taken hereVV
 //    if(eps < epsmin)
   //    (*m_viscousStress) = 2*(*m_shearVisc) * D;// - ( 2./3. * (*m_shearVisc)) * tr(D) *Foam::tensor::I; // added by VV, Orignal one
    // (*m_viscousStress) = 2*(*m_shearVisc) * D + ((*m_bulkVisc) - 2./3. * (*m_shearVisc)) * tr(D) *Foam::tensor::I; // added by VV, Orignal one


  if(eps > epsmin)
   {
   if(eps<epst)
  //  (*m_viscousStress) = dimensionedScalar("0",dimensionSet(1,-1,-2,0,0),0.1)*(pow((eps - epsmin),2)/pow((max(m_epsilonMax - eps,max(1e-7*(1.0 - eps), SMALL))),5))*eps*eps\
     //                 *(sqrt(2)*sin(28)*(D))\
     //               /2.0*sqrt((((D) && (D)) + (*m_granT/(m_particleDiameter*m_particleDiameter)))) ;

  // (*m_viscousStress) = 2*(*m_shearVisc) * D - ( 2./3. * (*m_shearVisc)) * tr(D) *Foam::tensor::I; // added by VV, Orignal one
   (*m_viscousStress) = eps*(*m_shearVisc) * D ; // Accurate VV

   }

    m_viscousStress->correctBoundaryConditions();

    for( int cell = 0; cell < m_alpha.internalField().size(); cell++ )
     {
       double epsilon = 1. - m_alpha[cell];
       double FXX = (*m_viscousStress)[cell].component(tensor::XX) ;
       double FXY = (*m_viscousStress)[cell].component(tensor::XY) ;
       double FXZ = (*m_viscousStress)[cell].component(tensor::XZ) ;

       double FYY = (*m_viscousStress)[cell].component(tensor::YY) ;
       double FYZ = (*m_viscousStress)[cell].component(tensor::YZ) ;
       double FZZ = (*m_viscousStress)[cell].component(tensor::ZZ) ;

       m_particleviscFaceXX->SetCellCenterValue(cell,FXX);
       m_particleviscFaceXY->SetCellCenterValue(cell,FXY);
       m_particleviscFaceXZ->SetCellCenterValue(cell,FXZ);

       m_particleviscFaceYX->SetCellCenterValue(cell,FXY);
       m_particleviscFaceYY->SetCellCenterValue(cell,FYY);
       m_particleviscFaceYZ->SetCellCenterValue(cell,FYZ);

       m_particleviscFaceZX->SetCellCenterValue(cell,FXZ);
       m_particleviscFaceZY->SetCellCenterValue(cell,FYZ);
       m_particleviscFaceZZ->SetCellCenterValue(cell,FZZ);

      // Info << "LAGRANGIAN vikrant: CCCC " << D  << endl; //by VV


     //  Info << "LAGRANGIAN vikrant: TTCC" << FX << endl; //by VV
    }
    m_particleviscFaceXX->ComputeXFaceGradients();
    m_particleviscFaceXY->ComputeYFaceGradients();
    m_particleviscFaceXZ->ComputeZFaceGradients();

    m_particleviscFaceYX->ComputeXFaceGradients();
    m_particleviscFaceYY->ComputeYFaceGradients();
    m_particleviscFaceYZ->ComputeZFaceGradients();

    m_particleviscFaceZX->ComputeXFaceGradients();
    m_particleviscFaceZY->ComputeYFaceGradients();
    m_particleviscFaceZZ->ComputeZFaceGradients();


    ComputeIntDivergenceOfStress();
    m_viscousForce->correctBoundaryConditions();

    m_viscForceInterp->UpdateField();
    m_alphaInterp->UpdateField();

    // Particle cell count is calculated to know how to
    // 'divide' the viscous force back to the particles
    // For now the cell count is very simple, for the future
    // it should be weighted as is done in particleVelocityFields.H
    // i.e. according to some weighting scheme which is consistent
    // across the simulation. Now for instance, granular temperature
    // can be calculated by mapping the particles trilinearly to the grid
    // even though the normalisation below is according to nearest neighbour,
    // this is inconsistent.

 /*    *m_ViscWeightingField  = dimensionedScalar("0", dimless, 0);
    for( auto particle : particleList )
    {
        m_ViscWeightingMappingAlgorithm->Map(*particle,*m_ViscWeightingField,1);
    }
   Info << "LAGRANGIAN vikrant: CCCC " <<  (*m_ViscWeightingField)[12]  << endl; //by VV
   */

   // for( int idx = 0; idx<m_viscousForce.internalField().size(); idx++ )
   // {
   //     if( (*m_ViscWeightingField)[idx] != 0.0 )
    //    {
      //     m_viscousForce[idx] /= (*m_ViscWeightingField)[idx];


     //   }

//}
    *m_particleCellCount = 0.0;
    for( auto particle : particleList )
        (*m_particleCellCount)[particle->GetFluidCellIndex()]++;
   //Info << "LAGRANGIAN vikrant: PPP " <<  (*m_particleCellCount)[12]  << endl; //by VV
   }



Foam::vector ParticleViscosityForce::CorrectVelocity( std::shared_ptr<Particle> particle )
{
    //volVectorField& comVel = *m_tensorFields->GetcomVel(); // VV

  //  size_t idx = particle->GetFluidCellIndex();
    //       Foam::vector deltaVel = particle->GetVelocity() - (comVel)[idx];
      //     particle->GetVelocity() = (comVel)[idx] +  (*m_lamdadiss)[idx] * deltaVel;

    // BF 07.03.2016
    // First return the position of the particle, store as auto& but the variable type is Foam::vector&
    // pointParticle.h and pointParticle.c
    const auto& pos = particle->GetPosition();


   // const auto& vel = particle->GetVelocity();
    //auto localUpCell = m_UpInterp->Interpolate(pos);

    //InterpolateFaceGradientX(pos)
   //  auto localGradSTXX = m_particleviscFaceXX->InterpolateFaceGradientX(pos);
    // auto localGradSTXY = m_particleviscFaceXY->InterpolateFaceGradientY(pos);
    // auto localGradSTXZ = m_particleviscFaceXZ->InterpolateFaceGradientZ(pos);

    // auto localGradSTX = (m_particleviscFaceXX->InterpolateFaceGradientX(pos) + m_particleviscFaceYX->InterpolateFaceGradientX(pos)  + m_particleviscFaceZX->InterpolateFaceGradientX(pos)) ;
    // auto localGradSTY = (m_particleviscFaceXY->InterpolateFaceGradientY(pos) + m_particleviscFaceYY->InterpolateFaceGradientY(pos) + m_particleviscFaceYZ->InterpolateFaceGradientY(pos));
     //auto localGradSTZ = (m_particleviscFaceXZ->InterpolateFaceGradientZ(pos) + m_particleviscFaceYZ->InterpolateFaceGradientZ(pos) + m_particleviscFaceZZ->InterpolateFaceGradientZ(pos));

     auto localGradSTX = (m_particleviscFaceXX->InterpolateFaceGradientX(pos) + m_particleviscFaceXY->InterpolateFaceGradientY(pos)  + m_particleviscFaceXZ->InterpolateFaceGradientZ(pos)) ;
     auto localGradSTY = (m_particleviscFaceYX->InterpolateFaceGradientX(pos) + m_particleviscFaceYY->InterpolateFaceGradientY(pos) + m_particleviscFaceYZ->InterpolateFaceGradientZ(pos));
     auto localGradSTZ = (m_particleviscFaceZX->InterpolateFaceGradientX(pos) + m_particleviscFaceYZ->InterpolateFaceGradientY(pos) + m_particleviscFaceZZ->InterpolateFaceGradientZ(pos));


    // double deltaX = m_mesh->GetDeltaX();
   //  double deltaY = m_mesh->GetDeltaY();
   //  double deltaZ = m_mesh->GetDeltaZ();
     //auto localForce  = Foam::vector::zero;

     auto localVoidFrac = m_alphaInterp->Interpolate(pos);

     auto localForce = (localGradSTX*Foam::vector(1,0,0) + localGradSTY*Foam::vector(0,1,0) + localGradSTZ*Foam::vector(0,0,1))/(2526.0*(1-localVoidFrac));
    // Info << "LAGRANGIAN vikrant: DDCCCC" <<   m_particleDensity   << endl; //by VV
    // Calculate the number of particles in the cell
    // *m_particleCellCount is an array and particle->GetFluidCellIndex() is the index for the fluid particle
    int numParticlesInCell = (*m_particleCellCount)[particle->GetFluidCellIndex()];
    // int numParticlesInCell = (*m_ViscWeightingField)[particle->GetFluidCellIndex()];
  //  Info << "LAGRANGIAN vikrant: DDCCCC" <<  localForce  << endl; //by VV

    //auto localVoidFrac = m_alphaInterp->Interpolate(pos);
    // Always nearest neighbour! So force in cell where particle resides is returned
    // BF 07.03.2016 Interpolate of the viscous force of the variable pos is at customInterpolation.h
    auto localViscForce = m_viscForceInterp->Interpolate(pos);

    auto uCorrviss = Foam::vector::zero;
    //   uCorrviss =  - 0.0002 * (localForce);//m_particleMass.value();
         uCorrviss =  - 0.0002 *(localViscForce/numParticlesInCell) / m_particleMass.value();
     //  Info << "LAGRANGIAN vikrant: DDCCCC" <<   uCorrviss   << endl; //by VV  m_particleDensity
    // Apply very simple scaling of the force by number of particles in the cell

   //  return - m_deltaT *(localViscForce/numParticlesInCell) / m_particleMass.value() ;
      //return -  0.0002 *(localViscForce/numParticlesInCell) / m_particleMass.value(); // by VV, time is define scale so for checking purpose 0.0002 dt is fixed here, need to generalize later
     //   return -  0.0002 *(localForce/numParticlesInCell)  / m_particleMass.value();
        return   uCorrviss;


 }
/*
Foam::vector ParticleViscosityForce::CorrectVelocitylamda( std::shared_ptr<Particle> particle )
{
    volVectorField& comVel = *m_tensorFields->GetcomVel(); // VV

    size_t idx = particle->GetFluidCellIndex();
           Foam::vector deltaVel = particle->GetVelocity() - (comVel)[idx];
           particle->GetVelocity() = (comVel)[idx] +  (*m_lamdadiss)[idx] * deltaVel;

           return particle->GetVelocity() ;

}*/


Foam::vector ParticleViscosityForce::GetForce( Particle& particle ) const
{
    SeriousError << "Not implemented!" << endl;
    throw;
}

}
