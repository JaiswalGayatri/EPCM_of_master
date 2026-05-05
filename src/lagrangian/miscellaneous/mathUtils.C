#include "mathUtils.H"

#include <math.h>

namespace MPC
{

namespace MathUtils
{
    // Compute hyper geometric series 1F2(a,b,c,z) for n iterations
    double ComputeHyperGeometricSeries( double a, double b, double c, double z, int n )
    {
        double F = 1.0;
        double an = 1.0;
        double bn = 1.0;
        double cn = 1.0;
        double nFac = 1.0;
        for( int i=1; i<n; i++ )
        {
            an *= (a+i);
            bn *= (b+i);
            cn *= (c+i);
            nFac *= i;

            F += an*bn/cn*pow(z,n)/nFac;
        }
        return F;
    }

    // Compute radial distribution function according to Ma and Ahmadi
    double ComputeRadialDistributionFunction( double eps, double epsMax )
    {
      //  return (1+2.5*eps+4.5904*eps*eps+4.515439*eps*eps*eps)/
           //     std::pow(1-std::pow(eps/epsMax,3.0),0.67802);

  return 1.0/(1.0 - (std::pow(eps/epsMax,1.0/3.0)));

  //     return 1.0 + 4.0*eps*(1+2.5*eps+4.5904*eps*eps+4.515439*eps*eps*eps)/
     //          std::pow(1-std::pow(eps/epsMax,3.0),0.67802); // by VV

      }

    // Compute radial distribution function according to Ma and Ahmadi
    volScalarField ComputeRadialDistributionFunction( volScalarField& eps, double epsMax )
    {
       // return (1+2.5*eps+4.5904*eps*eps+4.515439*eps*eps*eps)/
       //        pow(1-pow(eps/epsMax,3.0),0.67802);

         return 1.0/(1.0 - (pow(eps/epsMax,1.0/3.0)));

    //   return 1+4.0*eps*(1+2.5*eps+4.5904*eps*eps+4.515439*eps*eps*eps)/
     //           pow(1-pow(eps/epsMax,3.0),0.67802); // by VV
    }



}

}
