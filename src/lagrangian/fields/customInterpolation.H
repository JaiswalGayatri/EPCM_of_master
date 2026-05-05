#ifndef CUSTOM_INTERPOLATION_H
#define CUSTOM_INTERPOLATION_H

//---------------------------------------------------------------------------//
// Includes
//---------------------------------------------------------------------------//

#include <memory>

#include "fvCFD.H"
#include "extractedMeshData.H"
#include "interpolationCell.H"
#include "interpolationCellPoint.H"

//---------------------------------------------------------------------------//
// Namespace
//---------------------------------------------------------------------------//

namespace MPC
{

//---------------------------------------------------------------------------//
// Base Interpolation Class
//---------------------------------------------------------------------------//

template<class T>
class Interpolation
{
protected:
    using Field = GeometricField<T, fvPatchField, volMesh>;

    std::shared_ptr<ExtractedMeshData> mesh_;
    std::shared_ptr<Field>             field_;
    bool                               fieldDefinedOnWall_{false};

public:
    // Constructors
    Interpolation(std::shared_ptr<ExtractedMeshData> mesh,
                  Field& field,
                  bool fieldDefinedOnWall);

    Interpolation(std::shared_ptr<ExtractedMeshData> mesh,
                  bool fieldDefinedOnWall);

    virtual ~Interpolation() = default;

    // Interface
    virtual void updateField() {}
    virtual T interpolate(const Foam::vector& pos) = 0;

protected:
    int getIndex(int x, int y, int z);
};

//---------------------------------------------------------------------------//
// Trilinear Interpolation
//---------------------------------------------------------------------------//

template<class T>
class TriLinearInterpolation : public Interpolation<T>
{
private:
    using Field = GeometricField<T, fvPatchField, volMesh>;

    std::shared_ptr<interpolation<T>> wallInterp_;

public:
    using Interpolation<T>::Interpolation;

    void updateField() override;
    T interpolate(const Foam::vector& pos) override;

    ~TriLinearInterpolation() override = default;
};

//---------------------------------------------------------------------------//
// Nearest Neighbour Interpolation
//---------------------------------------------------------------------------//

template<class T>
class NearestNeighbourInterpolation : public Interpolation<T>
{
private:
    using Field = GeometricField<T, fvPatchField, volMesh>;

public:
    using Interpolation<T>::Interpolation;

    T interpolate(const Foam::vector& pos) override;

    ~NearestNeighbourInterpolation() override = default;
};

//---------------------------------------------------------------------------//
// Cell-Point Interpolation (OpenFOAM Wrapper)
//---------------------------------------------------------------------------//

template<class T>
class CellPointInterpolation : public Interpolation<T>
{
private:
    using Field = GeometricField<T, fvPatchField, volMesh>;

    std::shared_ptr<interpolation<T>> interp_;

public:
    using Interpolation<T>::Interpolation;

    void updateField() override;
    T interpolate(const Foam::vector& pos) override;

    ~CellPointInterpolation() override = default;
};

//---------------------------------------------------------------------------//
// Constant Difference Interpolation
//---------------------------------------------------------------------------//

template<class T>
class ConstantDifferenceInterpolation : public Interpolation<T>
{
private:
    using Field       = GeometricField<T, fvPatchField, volMesh>;
    using ScalarField = GeometricField<scalar, fvPatchField, volMesh>;

    ScalarField& scalarField_;

public:
    ConstantDifferenceInterpolation(std::shared_ptr<ExtractedMeshData> mesh,
                                    ScalarField& field,
                                    bool fieldDefinedOnWall);

    T interpolate(const Foam::vector& pos) override;

    ~ConstantDifferenceInterpolation() override = default;
};

//---------------------------------------------------------------------------//

} // namespace MPC

#include "customInterpolationI.H"

#endif // CUSTOM_INTERPOLATION_H