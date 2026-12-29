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
#include <CGAL/Polygon_mesh_processing/clip.h>
#include <CGAL/Polygon_mesh_processing/corefinement.h>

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
  {
    Mesh m;
    VPM vpm = make_cube(m);
    PMP::clip(m, K::Plane_3(1, 0, 0, -0.5), params::vertex_point_map(vpm).clip_volume(true));
    assert(equal(PMP::volume(m, params::vertex_point_map(vpm)), 0.5));
  }
  {
    Mesh m;
    VPM vpm = make_cube(m);
    PMP::clip(m, K::Iso_cuboid_3(Point_3(0.5, 0.5, 0.5), Point_3(2, 2, 2)),
              params::vertex_point_map(vpm).clip_volume(true));
    assert(equal(PMP::volume(m, params::vertex_point_map(vpm)), 0.125));
  }
  {
    Mesh m;
    VPM vpm = make_cube(m);
    PMP::split(m, K::Plane_3(1, 0, 0, -0.5), params::vertex_point_map(vpm));
    assert(equal(PMP::area(m, params::vertex_point_map(vpm)), 6));
  }
  {
    Mesh m;
    VPM vpm = make_cube(m);
    PMP::split(m, K::Iso_cuboid_3(Point_3(0.25, 0.25, 0.25), Point_3(2, 2, 2)), params::vertex_point_map(vpm));
    assert(equal(PMP::area(m, params::vertex_point_map(vpm)), 6));
  }
  {
    Mesh m1, m2, out;
    VPM vpm1 = make_cube(m1), vpm2 = make_cube(m2, 0.5);
    VPM vpm_out = out.add_property_map<Mesh::Vertex_index, Point_3>("v:external_point").first;
    PMP::corefine_and_compute_union(m1, m2, out, params::vertex_point_map(vpm1), params::vertex_point_map(vpm2),
                                    params::vertex_point_map(vpm_out));
    assert(equal(PMP::volume(out, params::vertex_point_map(vpm_out)), 1.875));
  }
  {
    // vertex point maps of different types, but with the same value type
    Mesh m1, m2;
    VPM vpm1 = make_cube(m1);
    auto vpm2 = get(CGAL::dynamic_vertex_property_t<Point_3>(), m2);
    CGAL::make_hexahedron(CGAL::Bbox_3(0.5, 0.5, 0.5, 1.5, 1.5, 1.5), m2,
                          params::vertex_point_map(vpm2).geom_traits(K()).do_not_triangulate_faces(false));
    PMP::corefine(m1, m2, params::vertex_point_map(vpm1), params::vertex_point_map(vpm2));
    assert(num_vertices(m1) > 8 && num_vertices(m2) > 8);
  }

  std::cout << "Done" << std::endl;
  return EXIT_SUCCESS;
}
