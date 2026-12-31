namespace CGAL {
namespace Surface_mesh_simplification {

/*!
\ingroup PkgSurfaceMeshSimplificationRef

The class `LindstromTurk_parameters` stores the weights of the volume, boundary, and shape
optimization terms used by the policies `LindstromTurk_cost` and `LindstromTurk_placement`.

See Section \ref SurfaceMeshSimplificationLindstromTurkStrategy for details on the meaning of these weights.

\sa `CGAL::Surface_mesh_simplification::LindstromTurk_cost<TriangleMesh>`
\sa `CGAL::Surface_mesh_simplification::LindstromTurk_placement<TriangleMesh>`

*/
class LindstromTurk_parameters
{
public:
  /// \name Creation
  /// @{

  /*!
  initializes the volume and boundary weights to `0.5`, and the shape weight to `0`.
  */
  LindstromTurk_parameters();

  /*!
  initializes the weights with the given values, which should be non-negative.
  */
  LindstromTurk_parameters(double volume_weight, double boundary_weight, double shape_weight);

  /// @}

  /// \name Access Functions
  /// @{

  /*!
  returns the weight of the volume optimization term.
  */
  double volume_weight() const;

  /*!
  returns the weight of the boundary optimization term.
  */
  double boundary_weight() const;

  /*!
  returns the weight of the shape optimization term. It is used only by `LindstromTurk_cost`.
  */
  double shape_weight() const;

  /// @}

};

} // namespace Surface_mesh_simplification
} // namespace CGAL
