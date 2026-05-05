#include "momentumExchangeField.H"

#include "extractedMeshData.H"
#include "vectorUtils.H"

namespace MPC
{

// Constructor for the class MomentumExchangeField
MomentumExchangeField::MomentumExchangeField(
                           std::shared_ptr<ExtractedMeshData> mesh,
                           volVectorField& Uc,
                           std::string weightingTechnique,
                           volVectorField& explicitField,
                           volScalarField& implicitField)
    : m_numCells(mesh->GetNumCells())
    , m_cellVolume(mesh->GetCellVolume())
    , m_Uc(Uc)
    , m_weightingTechnique(weightingTechnique)
    , m_explicitField(explicitField)
    , m_implicitField(implicitField)
{
    // BF 15.03.2016
    // nearestNeighbour is read in from the particleProperties file in mpcSolver.c in the constructor for the class
    // using the command word(particlePropertiesDict.lookup("momentumExchangeFieldWeighting"))
    if( m_weightingTechnique == "nearestNeighbour" )
    {
        // BF 15.03.2016
        // Declare the explicit and implicit fields using the template functions in mappingI.h
        Info << "LAGRANGIAN: Using nearest neighbor mapping algorithm for momentum exchange field" << endl;
        m_explicitMappingAlgorithm = std::make_shared< NearestNeighborMapping<Foam::vector> >(mesh);
        m_implicitMappingAlgorithm = std::make_shared< NearestNeighborMapping<scalar> >(mesh);
    }
    else if( m_weightingTechnique == "inverseTrilinear" )
    {
        // BF 15.03.2016
        // Declare the explicit and implicit fields using the template functions in mappingI.h
        Info << "LAGRANGIAN: Using inverse trilinear mapping algorithm for momentum exchange field" << endl;
        m_explicitMappingAlgorithm = std::make_shared< InverseTrilinearMapping<Foam::vector> >(mesh);
        m_implicitMappingAlgorithm = std::make_shared< InverseTrilinearMapping<scalar> >(mesh);
    }
    else
        SeriousError << "LAGRANGIAN: Weighting technique for momentum exchange field " << m_weightingTechnique << " unkown" << endl;

    Reset();
}

// BF 15.03.2016
// Add an exchange term to a particular volume depending on the properties of the particle
void MomentumExchangeField::AddExchangeTerm( Particle& particle, double betaForce,
                          const Foam::vector& partVel,
                          const Foam::vector& cellFluidVel,
                          const Foam::vector& localFluidVel)
{
    // The explicit mapping is not entirely complete yet
    // The last part is added in the Correct() method
    // BF 15.03.2016
    // Why is the last part of the mapping done in the Correct() method?
    m_explicitMappingAlgorithm->Map(particle,m_explicitField,
                                    betaForce / m_cellVolume *
                                    (partVel - localFluidVel ));
    m_implicitMappingAlgorithm->Map(particle,m_implicitField,
                                    betaForce / m_cellVolume);

}

// BF 15.03.2016
// Resets for the momentum exchange field
void MomentumExchangeField::Reset()
{
    // BF 15.03.2016
    // Set the initial value and dimensions of the implicitField
    // dimensions in this case are kg m-3 s-1
    m_implicitField = dimensionedScalar("0",dimensionSet(1,-3,-1,0,0),0);

    // BF 15.03.2016
    // Set the initial value and dimensions of the explicitField
    // dimensions in this case are kg m-3 s-1
    m_explicitField = dimensionedVector
        (
            "0",
            dimensionSet(1,-2,-2,0,0),
            Foam::vector::zero
        );
}

// BF 15.03.2016
// A correction term for the exchange field
void MomentumExchangeField::Correct()
{
    // Complete the explicit field
    // i.e. beta/V_cell * (u_p - u_fluid_local + u_fluid)
    // where - u_fluid_local + u_fluid is nearly zero
   //  m_explicitField += m_implicitField*m_Uc;// - solidFraction*m_fluidProperties->density*g;
      m_explicitField += m_implicitField*m_Uc; // VV

    m_implicitField.correctBoundaryConditions();
    m_explicitField.correctBoundaryConditions();
}

}
