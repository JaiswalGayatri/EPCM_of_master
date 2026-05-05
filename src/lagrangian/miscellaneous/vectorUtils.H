 /*---------------------------------------------------------------------------*\

Author
    Jeroen Hofman <j.hofman@tue.nl/jrn.hofman@gmail.com>

Class
    VectorUtils

Description
    Various vector utilities.

\*---------------------------------------------------------------------------*/

#ifndef VECTORUTILS_H
#define VECTORUTILS_H

#include <algorithm>
#include <functional>
#include <assert.h>
#include <vector>
#include <string>
#include <sstream>

#include "fvCFD.H"

using namespace std;

namespace MPC
{

// Adds two vectors and returns the result in a third vector
template <typename T>
std::vector<T> operator+(const std::vector<T>& a, const std::vector<T>& b)
{
    assert(a.size() == b.size());

    std::vector<T> result;
    result.reserve(a.size());

    std::transform(a.begin(), a.end(), b.begin(),
                   std::back_inserter(result), std::plus<T>());
    return result;
}

// Adds two vectors and returns the result in the first vector
template <typename T>
std::vector<T>& operator+=(std::vector<T>& a, const std::vector<T>& b)
{
    assert(a.size() == b.size());

    std::vector<T> result;
    result.reserve(a.size());

    std::transform(a.begin(), a.end(), b.begin(),
                   a.begin(), std::plus<T>());
    return a;
}



// Subtracts two vectors and returns the result in a third vector
template <typename T>
std::vector<T> operator-(const std::vector<T>& a, const std::vector<T>& b)
{
    assert(a.size() == b.size());

    std::vector<T> result;
    result.reserve(a.size());

    std::transform(a.begin(), a.end(), b.begin(),
                   std::back_inserter(result), std::minus<T>());
    return result;
}

// Multiplies a vector by a scalar (from the left) and returns the result as a vector
template <class T, class Q>
std::vector <T> operator* (const Q c, std::vector <T> A)
{
    std::transform (A.begin (), A.end (), A.begin (),
                 std::bind1st (std::multiplies <T> () , c)) ;
    return A ;
}

// From http://stackoverflow.com/a/236803/1685276
// Splits a string according to delimiters
std::vector<std::string> &split( const std::string &s, char delim, std::vector<std::string> &elems );
std::vector<std::string> split( const std::string &s, char delim );

// Computes norm of a vector, see
// https://www.safaribooksonline.com/library/view/c-cookbook/0596007612/ch11s12.html
template<typename Iter_T>
long double vectorNorm(Iter_T first, Iter_T last) {
  return sqrt(inner_product(first, last, first, 0.0L));
}

// Computes inner product of a vector
template<typename T>
long double innerProduct(const std::vector<T>& a, const std::vector<T>& b) {
    assert(a.size()==b.size());
    return inner_product(a.begin(), a.end(), b.begin(), 0.0L);
}
// Computes vector norm of a vector
template<typename T>
long double vectorNorm(const std::vector<T>& a) {
    return sqrt(inner_product(a.begin(), a.end(), a.begin(), 0.0L));
}

// Creates an openfoam type vector given a std::vector
template<typename T>
Foam::Vector<T> createOfVector( const std::vector<T>& vec )
{
    assert(vec.size()==3);
    return Foam::Vector<T>(vec[0],vec[1],vec[2]);
}

// Creates an openfoam type vector given a std::vector
template<typename T>
std::vector<T> createStdVector( Foam::Vector<T>& vec )
{
    assert(vec.size()==3);
    std::vector<T> stdVec = {vec[0],vec[1],vec[2]};
    return stdVec;
}

}
#endif // VECTORUTILS_H
