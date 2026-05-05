#ifndef MATHUTILS_H
#define MATHUTILS_H

#include "fvCFD.H"

namespace MPC
{

namespace MathUtils
{
    double ComputeHyperGeometricSeries( double a, double b, double c, double z, int n=10 );
    double ComputeRadialDistributionFunction( double eps, double epsMax );
    volScalarField ComputeRadialDistributionFunction( volScalarField& eps, double epsMax );

}

}

#endif // MATHUTILS_H
