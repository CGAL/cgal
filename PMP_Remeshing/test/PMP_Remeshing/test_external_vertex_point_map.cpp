// Check that the functions below only access points through the vertex point map passed as
// named parameter: `Mesh` has no internal property map for `CGAL::vertex_point_t`.

#include <CGAL/Exact_predicates_inexact_constructions_kernel.h>
#include <CGAL/Surface_mesh.h>

typedef CGAL::Exact_predicates_inexact_constructions_kernel           K;
typedef K::Point_3                                                    Point_3;

struct Not_a_point {};
typedef CGAL::Surface_mesh<Not_a_point>                               Mesh;
typedef Mesh::Property_map<Mesh::Vertex_index, Point_3>               VPM;

namespace boost {
template <> struct property_map<Mesh, CGAL::vertex_point_t> {};
} // namespace boost

namespace CGAL {
template <> struct graph_has_property<Mesh, CGAL::vertex_point_t> : CGAL::Tag_false {};
void get(CGAL::vertex_point_t, const Mesh&) = delete;
void get(CGAL::vertex_point_t, Mesh&) = delete;
} // namespace CGAL

#include <CGAL/boost/graph/generators.h>
#include <CGAL/Polygon_mesh_processing/measure.h>
#include <CGAL/Polygon_mesh_processing/remesh.h>
#include <CGAL/Polygon_mesh_processing/random_perturbation.h>
#include <CGAL/Polygon_mesh_processing/tangential_relaxation.h>

#include <cassert>
#include <cmath>
#include <cstdlib>
#include <iostream>

namespace PMP = CGAL::Polygon_mesh_processing;
namespace params = CGAL::parameters;

VPM make_cube(Mesh& m, const double d = 0)
{
  VPM vpm = m.add_property_map<Mesh::Vertex_index, Point_3>("v:external_point").first;
  CGAL::make_hexahedron(CGAL::Bbox_3(d, d, d, d+1, d+1, d+1), m,
                        params::vertex_point_map(vpm).geom_traits(K()).do_not_triangulate_faces(false));
  return vpm;
}

bool equal(const double a, const double b) { return std::abs(a - b) < 1e-6; }

int main()
{
  Mesh m;
  VPM vpm = make_cube(m);

  PMP::split_long_edges(edges(m), 0.3, m, params::vertex_point_map(vpm));
  assert(num_vertices(m) > 8);
  assert(equal(PMP::area(m, params::vertex_point_map(vpm)), 6));

  PMP::random_perturbation(vertices(m), m, 0.01, params::vertex_point_map(vpm).random_seed(0));
  assert(std::abs(PMP::area(m, params::vertex_point_map(vpm)) - 6) < 0.3);

  PMP::isotropic_remeshing(faces(m), 0.2, m, params::vertex_point_map(vpm).number_of_iterations(2));
  PMP::tangential_relaxation(m, params::vertex_point_map(vpm));
  assert(PMP::volume(m, params::vertex_point_map(vpm)) > 0.8);

  std::cout << "Done" << std::endl;
  return EXIT_SUCCESS;
}
