#include "gravity.H"

namespace MPC
{

//---------------------------------------------------------------------------//
// Constructor
//---------------------------------------------------------------------------//

Gravity::Gravity(double mass)
:
    Force("gravity"),   // FIXED: was incorrectly "drag"
    m_mass(mass),
    g(Foam::vector(0.0, 0.0, -9.81))
{
    // Gravity vector initialized (constant field)
}

//---------------------------------------------------------------------------//

} // namespace MPC