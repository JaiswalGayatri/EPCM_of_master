#ifndef CUSTOM_INTERPOLATION_I_H
#define CUSTOM_INTERPOLATION_I_H

#include "customInterpolation.H"
#include "vectorUtils.H"

namespace MPC
{

//---------------------------------------------------------------------------//
// Base Interpolation
//---------------------------------------------------------------------------//

template<class T>
Interpolation<T>::Interpolation(std::shared_ptr<ExtractedMeshData> mesh,
                                Field& field,
                                bool fieldDefinedOnWall)
    : mesh_(std::move(mesh)),
      field_(std::shared_ptr<Field>(&field, [](Field*){})), // non-owning
      fieldDefinedOnWall_(fieldDefinedOnWall)
{}

template<class T>
Interpolation<T>::Interpolation(std::shared_ptr<ExtractedMeshData> mesh,
                                bool fieldDefinedOnWall)
    : mesh_(std::move(mesh)),
      fieldDefinedOnWall_(fieldDefinedOnWall)
{}

//---------------------------------------------------------------------------//
// Trilinear Interpolation
//---------------------------------------------------------------------------//

template<class T>
void TriLinearInterpolation<T>::updateField()
{
    wallInterp_ = std::make_shared<interpolationCellPoint<T>>(
        *this->field_
    );
}

template<class T>
T TriLinearInterpolation<T>::interpolate(const Foam::vector& pos)
{
    const std::vector<double> deltas =
    {
        this->mesh_->GetDeltaX(),
        this->mesh_->GetDeltaY(),
        this->mesh_->GetDeltaZ()
    };

    // Initialize value
    T value = 0.0 * (*this->field_)[this->mesh_->GetCellIndex(pos)];

    // Check if near wall
    const bool closeToWall =
        pos[0] < 0.5 * deltas[0] ||
        pos[0] >= deltas[0] * (this->mesh_->GetXCells() - 0.5) ||
        pos[1] < 0.5 * deltas[1] ||
        pos[1] >= deltas[1] * (this->mesh_->GetYCells() - 0.5) ||
        pos[2] < 0.5 * deltas[2] ||
        pos[2] >= deltas[2] * (this->mesh_->GetZCells() - 0.5);

    if (!this->fieldDefinedOnWall_ || !closeToWall)
    {
        std::vector<size_t> cellIndices;
        std::vector<double> weights;

        this->mesh_->CalculateNeighbouringCellIndices(pos, cellIndices, weights);

        for (size_t i = 0; i < cellIndices.size(); ++i)
        {
            value += weights[i] * (*this->field_)[cellIndices[i]];
        }
    }
    else
    {
        value = wallInterp_->interpolate(pos,
                                         this->mesh_->GetCellIndex(pos));
    }

    return value;
}

//---------------------------------------------------------------------------//
// Nearest Neighbour
//---------------------------------------------------------------------------//

template<class T>
T NearestNeighbourInterpolation<T>::interpolate(const Foam::vector& pos)
{
    return (*this->field_)[this->mesh_->GetCellIndex(pos)];
}

//---------------------------------------------------------------------------//
// Cell-Point Interpolation
//---------------------------------------------------------------------------//

template<class T>
void CellPointInterpolation<T>::updateField()
{
    interp_ = std::make_shared<interpolationCellPoint<T>>(
        *this->field_
    );
}

template<class T>
T CellPointInterpolation<T>::interpolate(const Foam::vector& pos)
{
    return interp_->interpolate(pos,
                                this->mesh_->GetCellIndex(pos));
}

//---------------------------------------------------------------------------//
// Constant Difference Interpolation
//---------------------------------------------------------------------------//

template<class T>
ConstantDifferenceInterpolation<T>::ConstantDifferenceInterpolation(
    std::shared_ptr<ExtractedMeshData> mesh,
    ScalarField& field,
    bool fieldDefinedOnWall)
    : Interpolation<T>(std::move(mesh), fieldDefinedOnWall),
      scalarField_(field)
{}

template<class T>
T ConstantDifferenceInterpolation<T>::interpolate(const Foam::vector& pos)
{
    std::vector<size_t> cellIndices;
    double distX{}, distY{}, distZ{};

    this->mesh_->CalculateNeighbouringCellIndices(
        pos, cellIndices, distX, distY, distZ
    );

    Foam::vector value{0, 0, 0};

    // Corner values
    const double lxlylz = scalarField_[cellIndices[0]];
    const double lxlyrz = scalarField_[cellIndices[1]];
    const double lxrylz = scalarField_[cellIndices[2]];
    const double lxryrz = scalarField_[cellIndices[3]];
    const double rxlylz = scalarField_[cellIndices[4]];
    const double rxlyrz = scalarField_[cellIndices[5]];
    const double rxrylz = scalarField_[cellIndices[6]];
    const double rxryrz = scalarField_[cellIndices[7]];

    // Interpolation
    value[0] =
        (rxlylz - lxlylz) * (1 - distY) * (1 - distZ) +
        (rxrylz - lxrylz) * distY * (1 - distZ) +
        (rxlyrz - lxlyrz) * (1 - distY) * distZ +
        (rxryrz - lxryrz) * distY * distZ;

    value[1] =
        (lxrylz - lxlylz) * (1 - distX) * (1 - distZ) +
        (rxrylz - rxlylz) * distX * (1 - distZ) +
        (lxryrz - lxlyrz) * (1 - distX) * distZ +
        (rxryrz - rxlyrz) * distX * distZ;

    value[2] =
        (lxlyrz - lxlylz) * (1 - distX) * (1 - distY) +
        (rxlyrz - rxlylz) * distX * (1 - distY) +
        (lxryrz - lxrylz) * (1 - distX) * distY +
        (rxryrz - rxrylz) * distX * distY;

    return value;
}

//---------------------------------------------------------------------------//

} // namespace MPC

#endif // CUSTOM_INTERPOLATION_I_H