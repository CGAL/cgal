#include <CGAL/Polygon_mesh_processing/surface_Delaunay_remeshing.h>
#include <CGAL/Polygon_mesh_processing/bbox.h>
#include <CGAL/Polygon_mesh_processing/self_intersections.h>
#include <CGAL/Polygon_mesh_processing/IO/polygon_mesh_io.h>

#include <CGAL/Surface_mesh.h>
#include <CGAL/boost/graph/helpers.h>

#include <CGAL/Exact_predicates_inexact_constructions_kernel.h>

#include <cassert>
#include <cmath>
#include <iostream>
#include <set>
#include <string>

using K     = CGAL::Exact_predicates_inexact_constructions_kernel;
using Point = K::Point_3;
using Mesh  = CGAL::Surface_mesh<Point>;

namespace PMP = CGAL::Polygon_mesh_processing;
namespace params = CGAL::parameters;

Mesh read_mesh(const std::string& name)
{
  Mesh mesh;
  const bool ok = PMP::IO::read_polygon_mesh(CGAL::data_file_path(name), mesh);
  assert(ok && CGAL::is_triangle_mesh(mesh));
  CGAL_USE(ok);
  std::cout << name << std::endl;
  return mesh;
}

// a coarse size, for which `non_manifold()` does not give a manifold set of facets
double coarse_size(const Mesh& mesh)
{
  const CGAL::Bbox_3 bb = PMP::bbox(mesh);
  return 0.1 * std::sqrt(CGAL::square(bb.x_span()) + CGAL::square(bb.y_span()) + CGAL::square(bb.z_span()));
}

// Non-manifold edges and vertices are duplicated when the facets
// of the complex are converted to a triangle mesh
bool has_duplicated_points(const Mesh& mesh)
{
  const std::set<Point> points(mesh.points().begin(), mesh.points().end());
  return points.size() != num_vertices(mesh);
}

void test_closed(const std::string& name)
{
  const Mesh mesh = read_mesh(name);
  assert(CGAL::is_closed(mesh));
  const double size = coarse_size(mesh);

  // default: deduced from the input
  const Mesh out = PMP::surface_Delaunay_remeshing(mesh, params::mesh_facet_size(size));
  assert(!CGAL::is_empty(out));
  assert(CGAL::is_closed(out));
  assert(!has_duplicated_points(out));

  const Mesh out_m = PMP::surface_Delaunay_remeshing(mesh, params::mesh_facet_size(size).manifold());
  assert(!CGAL::is_empty(out_m));
  assert(CGAL::is_closed(out_m));
  assert(!has_duplicated_points(out_m));

  // the option can also come first
  const Mesh out_mwb = PMP::surface_Delaunay_remeshing(mesh, params::manifold_with_boundary().mesh_facet_size(size));
  assert(!CGAL::is_empty(out_mwb));
  assert(!has_duplicated_points(out_mwb));

  const Mesh out_nm = PMP::surface_Delaunay_remeshing(mesh, params::mesh_facet_size(size).non_manifold());
  assert(!CGAL::is_empty(out_nm));
}

void test_open(const std::string& name)
{
  const Mesh mesh = read_mesh(name);
  assert(!CGAL::is_closed(mesh));
  const double size = coarse_size(mesh);

  // default: deduced from the input
  const Mesh out = PMP::surface_Delaunay_remeshing(mesh, params::mesh_facet_size(size));
  assert(!CGAL::is_empty(out));
  assert(!has_duplicated_points(out));

  const Mesh out_mwb = PMP::surface_Delaunay_remeshing(mesh, params::mesh_facet_size(size)
                                                                    .manifold_with_boundary());
  assert(!CGAL::is_empty(out_mwb));
  assert(!has_duplicated_points(out_mwb));

  // `manifold()` is valid when the borders are protected
  const Mesh out_m = PMP::surface_Delaunay_remeshing(mesh, params::mesh_facet_size(size)
                                                                  .mesh_edge_size(size)
                                                                  .protect_constraints(true)
                                                                  .features_angle_bound(180.)
                                                                  .manifold());
  assert(!CGAL::is_empty(out_m));
  assert(!CGAL::is_closed(out_m));
}

// The deduction must not make the refinement run forever
void test_self_intersecting(const std::string& name)
{
  const Mesh mesh = read_mesh(name);
  assert(PMP::does_self_intersect(mesh));

  const Mesh out = PMP::surface_Delaunay_remeshing(mesh, params::mesh_facet_size(coarse_size(mesh)));
  assert(!CGAL::is_empty(out));
}

// A lower bound on the facet size limits the refinement needed by the manifold criterion
void test_min_size(const std::string& name)
{
  const Mesh mesh = read_mesh(name);
  const double size = coarse_size(mesh);

  const Mesh out = PMP::surface_Delaunay_remeshing(mesh, params::mesh_facet_size(size));
  const Mesh out_min = PMP::surface_Delaunay_remeshing(mesh, params::mesh_facet_size(size)
                                                                    .mesh_facet_min_size(0.5 * size));
  assert(!CGAL::is_empty(out_min));
  assert(2 * num_faces(out_min) < num_faces(out));
}

int main()
{
  std::cout << "Random seed = " << CGAL::get_default_random().get_seed() << std::endl;

  test_closed("meshes/elephant.off");
  test_closed("meshes/fandisk.off");
  test_closed("meshes/anchor_dense.off");
  test_closed("meshes/joint_refined.off");

  test_open("meshes/lion-head.off");
  test_open("meshes/mesh_with_border.off");

  test_self_intersecting("meshes/cubes.off");
  test_self_intersecting("meshes/spheres_intersecting.off");

  test_min_size("meshes/blade.off");
  test_min_size("meshes/boeing.off");

  std::cout << "Done." << std::endl;
  return 0;
}
