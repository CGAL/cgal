#include <CGAL/Exact_predicates_inexact_constructions_kernel.h>

#include <CGAL/Mesh_triangulation_3.h>
#include <CGAL/Mesh_complex_3_in_triangulation_3.h>
#include <CGAL/Mesh_criteria_3.h>

#include <CGAL/Labeled_mesh_domain_3.h>
#include <CGAL/make_mesh_3.h>
#include <CGAL/IO/File_medit.h>

#include <fstream>
#include <iostream>

// Domain
typedef CGAL::Exact_predicates_inexact_constructions_kernel K;
typedef K::FT FT;
typedef K::Point_3 Point;
typedef CGAL::Labeled_mesh_domain_3<K> Mesh_domain;

// Triangulation
typedef CGAL::Mesh_triangulation_3<Mesh_domain>::type Tr;
typedef CGAL::Mesh_complex_3_in_triangulation_3<Tr> C3t3;

// Criteria
typedef CGAL::Mesh_criteria_3<C3t3> Mesh_criteria;

namespace params = CGAL::parameters;

// Function
FT ellipsoid_function(const Point& p)
{
  const FT x2 = p.x() * p.x();
  const FT y2 = p.y() * p.y();
  const FT z2 = p.z() * p.z();

  return x2 + 2 * y2 + 4 * z2 - 1;
}

int main()
{
  // Domain (Sphere_3 constructor uses squared radius)
  Mesh_domain domain =
    Mesh_domain::create_implicit_mesh_domain(ellipsoid_function,
                                             K::Sphere_3(CGAL::ORIGIN, 2.));

  // Mesh criteria
  // The facet size is large: the surface is refined where its curvature is high,
  // until the normals of neighbor facets differ by at most 15 degrees
  Mesh_criteria criteria(params::facet_angle(25)
                                .facet_size(0.5)
                                .facet_normal_angle(15)
                                .cell_radius_edge_ratio(3));

  // Mesh generation
  C3t3 c3t3 = CGAL::make_mesh_3<C3t3>(domain, criteria);

  std::cout << "Number of surface facets: "
            << c3t3.number_of_facets_in_complex() << std::endl;

  // Output
  std::ofstream medit_file("out.mesh");
  CGAL::IO::write_MEDIT(medit_file, c3t3);

  return 0;
}
