namespace CGAL {
namespace Surface_mesh_simplification {
/*!
\ingroup PkgSurfaceMeshSimplificationRef

The class `LindstromTurk_cost` provides a model for the `GetCost` concept.
It computes the collapse cost following the Lindstrom-Turk strategy
(Section \ref SurfaceMeshSimplificationLindstromTurkStrategy).

\tparam TriangleMesh is the type of surface mesh being simplified, and must be a model of the `MutableFaceGraph` and `HalfedgeListGraph` concepts.

\cgalModels{GetCost}

\sa `CGAL::Surface_mesh_simplification::LindstromTurk_placement<TriangleMesh>`
\sa `CGAL::Surface_mesh_simplification::LindstromTurk_params`

*/
template <typename TriangleMesh>
class LindstromTurk_cost {
public:

/// \name Types
/// @{

/// The parameter type encapsulating the Lindstrom-Turk weighting factors.
typedef CGAL::Surface_mesh_simplification::LindstromTurk_params LindstromTurk_params;

/// @}

/// \name Creation
/// @{

/*!
Initializes the policy with the given weighting parameters.
See `LindstromTurk_params` and Section \ref SurfaceMeshSimplificationLindstromTurkStrategy
for details on the meaning and default values of these weights.
*/
LindstromTurk_cost(const LindstromTurk_params& LT_params = LindstromTurk_params());

/// @}

/// \name Operations
/// @{

/*!
Returns the cost of collapsing the edge (represented by its profile) considering
the new `placement` computed for it.
*/
std::optional<typename Edge_profile::FT>
operator()(const Edge_profile& edge_profile,
           const std::optional<typename Edge_profile::Point>& placement) const;

/// @}

};

} // namespace Surface_mesh_simplification
} // namespace CGAL
