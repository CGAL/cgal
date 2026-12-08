// Regression test for https://github.com/CGAL/cgal/issues/9102:
// an input with a numerically degenerate sharp edge (two needle faces
// around an edge of length ~1e-15) must be meshed without assertion.

#include <CGAL/Exact_predicates_inexact_constructions_kernel.h>
#include <CGAL/Mesh_complex_3_in_triangulation_3.h>
#include <CGAL/Mesh_criteria_3.h>
#include <CGAL/Mesh_triangulation_3.h>
#include <CGAL/Polyhedral_mesh_domain_with_features_3.h>
#include <CGAL/Surface_mesh.h>
#include <CGAL/make_mesh_3.h>

#include <cassert>
#include <iostream>

using K = CGAL::Exact_predicates_inexact_constructions_kernel;
using Point = K::Point_3;
using Mesh = CGAL::Surface_mesh<Point>;
using Mesh_domain = CGAL::Polyhedral_mesh_domain_with_features_3<K, Mesh>;
using Tr = CGAL::Mesh_triangulation_3<Mesh_domain, CGAL::Default,
                                      CGAL::Sequential_tag>::type;
using C3t3 = CGAL::Mesh_complex_3_in_triangulation_3<Tr>;
using Mesh_criteria = CGAL::Mesh_criteria_3<Tr>;

namespace params = CGAL::parameters;

int main()
{
  // A pyramid with a square base, whose apex is split into two points at
  // distance ~1e-15, linked by two needle faces.
  Mesh m;
  const double h = 59.397, e = 4.82863e-16;
  auto b0 = m.add_vertex(Point(-13, -13, 0));
  auto b1 = m.add_vertex(Point( 13, -13, 0));
  auto b2 = m.add_vertex(Point( 13,  13, 0));
  auto b3 = m.add_vertex(Point(-13,  13, 0));
  auto a1 = m.add_vertex(Point(-e,  e, h));
  auto a2 = m.add_vertex(Point( e, -e, h));
  m.add_face(b0, b1, a1);
  m.add_face(b1, b2, a1);
  m.add_face(b2, b3, a2);
  m.add_face(b3, b0, a2);
  m.add_face(a1, b2, a2); // needle
  m.add_face(a2, b0, a1); // needle
  m.add_face(b0, b3, b2);
  m.add_face(b0, b2, b1);
  assert(CGAL::is_closed(m) && m.number_of_faces() == 8);

  Mesh_domain domain(m);
  domain.detect_features(60);

  Mesh_criteria criteria(params::edge_size(4.6).edge_distance(0.46)
                         .facet_angle(25).facet_size(4.6).facet_distance(0.46)
                         .cell_radius_edge_ratio(3).cell_size(4.6));

  C3t3 c3t3 = CGAL::make_mesh_3<C3t3>(domain, criteria,
                                      params::no_perturb().no_exude());

  std::cout << c3t3.triangulation().number_of_vertices() << " vertices, "
            << c3t3.number_of_facets_in_complex() << " facets" << std::endl;
  assert(c3t3.number_of_facets_in_complex() > 0);
  assert(c3t3.number_of_cells_in_complex() > 0);

  return EXIT_SUCCESS;
}
