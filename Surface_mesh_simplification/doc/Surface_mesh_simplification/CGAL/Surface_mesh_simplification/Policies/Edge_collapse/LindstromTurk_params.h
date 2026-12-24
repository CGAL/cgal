namespace CGAL {
namespace Surface_mesh_simplification {

/*!
\ingroup PkgSurfaceMeshSimplificationRef

The class `LindstromTurk_params` encapsulates the weighting parameters used by
the Lindstrom-Turk cost and placement policies
(Section \ref SurfaceMeshSimplificationLindstromTurkStrategy).

All three weights are used when computing the collapse cost in `LindstromTurk_cost`.
When computing the placement in `LindstromTurk_placement`, only `m_volume_weight`
and `m_boundary_weight` are used (when the edge profile includes boundary edges).

\sa `CGAL::Surface_mesh_simplification::LindstromTurk_cost<TriangleMesh>`
\sa `CGAL::Surface_mesh_simplification::LindstromTurk_placement<TriangleMesh>`
*/
struct LindstromTurk_params
{
  /// \name Creation
  /// @{

  /*!
  Default constructor. Initializes `m_volume_weight` to `0.5`,
  `m_boundary_weight` to `0.5`, and `m_shape_weight` to `0`.
  */
  LindstromTurk_params();

  /*!
  Initializes the parameters with the given weights.

  \param volume_weight weight of the volume optimization term.
  \param boundary_weight weight of the boundary optimization term.
  \param shape_weight weight of the shape optimization term (used only in the collapse cost).
  */
  LindstromTurk_params(double volume_weight, double boundary_weight, double shape_weight);

  /// @}

  /// \name Data Members
  /// @{

  /*!
  Weight of the volume optimization term. Defaults to `0.5`.
  */
  double m_volume_weight;

  /*!
  Weight of the boundary optimization term. Defaults to `0.5`.
  */
  double m_boundary_weight;

  /*!
  Weight of the shape optimization term (used only in the collapse cost). Defaults to `0`.
  */
  double m_shape_weight;

  /// @}
};

} // namespace Surface_mesh_simplification
} // namespace CGAL
