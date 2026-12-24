namespace CGAL {
namespace Surface_mesh_simplification {

/*!
\ingroup PkgSurfaceMeshSimplificationRef

The class `LindstromTurk_placement` provides a model for the `GetPlacement` concept.
It computes the placement, that is, the new position for the remaining vertex after
a halfedge collapse, following the Lindstrom-Turk strategy
(Section \ref SurfaceMeshSimplificationLindstromTurkStrategy).

\tparam TriangleMesh is the type of surface mesh being simplified, and must be a model of the `MutableFaceGraph` and `HalfedgeListGraph` concepts.

\cgalModels{GetPlacement}

\sa `CGAL::Surface_mesh_simplification::LindstromTurk_cost<TriangleMesh>`
\sa `CGAL::Surface_mesh_simplification::LindstromTurk_params`

*/
template <typename TriangleMesh>
class LindstromTurk_placement
{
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
  LindstromTurk_placement(const LindstromTurk_params& LT_params = LindstromTurk_params());

  /// @}

  /// \name Operations
  /// @{

  /*!
  Returns the new position for the remaining vertex after collapsing the edge
  (represented by its profile).
  */
  std::optional<typename Edge_profile::Point>
  operator()(const Edge_profile& profile) const;

  /// @}

};

} // namespace Surface_mesh_simplification
} // namespace CGAL
