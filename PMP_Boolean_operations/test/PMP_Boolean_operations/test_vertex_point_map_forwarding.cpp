// Check that functions taking a `vertex_point_map` named parameter do not read or write
// the points stored in the mesh: the result must not depend on the internal vertex point map.

#include <CGAL/Exact_predicates_inexact_constructions_kernel.h>
#include <CGAL/Surface_mesh.h>
#include <CGAL/boost/graph/generators.h>
#include <CGAL/Polygon_mesh_processing/measure.h>
#include <CGAL/Polygon_mesh_processing/clip.h>
#include <CGAL/Polygon_mesh_processing/corefinement.h>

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

template <typename VertexPointMap>
void make_cube(Mesh& m, VertexPointMap vpm, const double d = 0)
{
  // points of the internal vertex point map are left at the origin
  CGAL::make_hexahedron(CGAL::Bbox_3(d, d, d, d+1, d+1, d+1), m,
                        params::vertex_point_map(vpm).do_not_triangulate_faces(false));
  for(Mesh::Vertex_index v : vertices(m))
    m.point(v) = Point_3(0, 0, 0);
}

int main()
{
  {
    Mesh m;
    VPM vpm = m.add_property_map<Mesh::Vertex_index, Point_3>("v:external_point").first;
    make_cube(m, vpm);
    PMP::clip(m, K::Plane_3(1, 0, 0, -0.5), params::vertex_point_map(vpm).clip_volume(true));
    assert(std::abs(PMP::volume(m, params::vertex_point_map(vpm)) - 0.5) < 1e-6);
  }
  {
    // vertex point maps of different types, but with the same value type
    Mesh m1, m2;
    VPM vpm1 = m1.add_property_map<Mesh::Vertex_index, Point_3>("v:external_point").first;
    auto vpm2 = get(CGAL::dynamic_vertex_property_t<Point_3>(), m2);
    make_cube(m1, vpm1);
    make_cube(m2, vpm2, 0.5);
    PMP::corefine(m1, m2, params::vertex_point_map(vpm1), params::vertex_point_map(vpm2));
    assert(num_vertices(m1) > 8 && num_vertices(m2) > 8);
  }

  std::cout << "Done" << std::endl;
  return EXIT_SUCCESS;
}
