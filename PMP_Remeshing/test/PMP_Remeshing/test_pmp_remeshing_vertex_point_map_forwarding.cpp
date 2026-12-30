// Check that functions taking a `vertex_point_map` named parameter do not read or write
// the points stored in the mesh: the result must not depend on the internal vertex point map.

#include <CGAL/Exact_predicates_inexact_constructions_kernel.h>
#include <CGAL/Surface_mesh.h>
#include <CGAL/boost/graph/generators.h>
#include <CGAL/Polygon_mesh_processing/measure.h>
#include <CGAL/Polygon_mesh_processing/remesh.h>
#include <CGAL/Polygon_mesh_processing/random_perturbation.h>
#include <CGAL/Polygon_mesh_processing/tangential_relaxation.h>

#include <cassert>
#include <cmath>
#include <cstdlib>
#include <iostream>
#include <vector>

typedef CGAL::Exact_predicates_inexact_constructions_kernel           K;
typedef K::Point_3                                                    Point_3;
typedef CGAL::Surface_mesh<Point_3>                                   Mesh;
typedef Mesh::Property_map<Mesh::Vertex_index, Point_3>               VPM;

namespace PMP = CGAL::Polygon_mesh_processing;
namespace params = CGAL::parameters;

// Apply `f` to a mesh using its internal vertex point map, and to the same mesh with an external map,
// all points of the internal one being at the origin.
template <typename Function>
void test(const char* name, const Function& f)
{
  std::cout << name << std::endl;

  Mesh ref;
  CGAL::make_icosahedron(ref, Point_3(0, 0, 0), 1.);
  PMP::split_long_edges(edges(ref), 0.5, ref);

  Mesh m = ref;
  VPM vpm = m.add_property_map<Mesh::Vertex_index, Point_3>("v:external_point").first;
  for(Mesh::Vertex_index v : vertices(m))
  {
    put(vpm, v, m.point(v));
    m.point(v) = Point_3(0, 0, 0);
  }

  f(ref, ref.points());
  f(m, vpm);

  assert(num_vertices(ref) > 0 && num_vertices(ref) == num_vertices(m));
  assert(num_faces(ref) == num_faces(m));

  std::vector<Point_3> ref_points, points;
  for(Mesh::Vertex_index v : vertices(ref))
    ref_points.push_back(ref.point(v));
  for(Mesh::Vertex_index v : vertices(m))
    points.push_back(get(vpm, v));
  assert(ref_points == points);
}

int main()
{
  test("split_long_edges()", [](Mesh& m, VPM vpm) {
    const std::size_t nv = num_vertices(m);
    PMP::split_long_edges(edges(m), 0.2, m, params::vertex_point_map(vpm));
    assert(num_vertices(m) > nv);
  });
  test("random_perturbation()", [](Mesh& m, VPM vpm) {
    PMP::random_perturbation(vertices(m), m, 0.01, params::vertex_point_map(vpm).random_seed(0));
  });
  test("tangential_relaxation()", [](Mesh& m, VPM vpm) {
    PMP::tangential_relaxation(vertices(m), m, params::vertex_point_map(vpm).number_of_iterations(3));
  });
  test("isotropic_remeshing()", [](Mesh& m, VPM vpm) {
    PMP::isotropic_remeshing(faces(m), 0.3, m, params::vertex_point_map(vpm).number_of_iterations(3));
  });

  std::cout << "Done" << std::endl;
  return EXIT_SUCCESS;
}
