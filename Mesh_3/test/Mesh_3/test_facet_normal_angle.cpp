#include <CGAL/Exact_predicates_inexact_constructions_kernel.h>

#include <CGAL/Mesh_triangulation_3.h>
#include <CGAL/Mesh_complex_3_in_triangulation_3.h>
#include <CGAL/Mesh_criteria_3.h>
#include <CGAL/Surface_mesh.h>
#include <CGAL/boost/graph/generators.h>

#include <CGAL/Labeled_mesh_domain_3.h>
#include <CGAL/Polyhedral_mesh_domain_with_features_3.h>
#include <CGAL/make_mesh_3.h>

#include <algorithm>
#include <cmath>
#include <cstdlib>
#include <iostream>
#include <vector>

typedef CGAL::Exact_predicates_inexact_constructions_kernel K;
typedef K::FT FT;
typedef K::Point_3 Point;

namespace params = CGAL::parameters;

// Largest angle (in degrees) between the normals of two surface facets
// sharing an edge that is not in the 1D complex
template <typename C3t3>
double max_normal_angle(const C3t3& c3t3)
{
  typedef typename C3t3::Triangulation Tr;
  typedef typename Tr::Vertex_handle Vertex_handle;

  const Tr& tr = c3t3.triangulation();
  auto cp = tr.geom_traits().construct_point_3_object();

  double max_angle = 0.;
  for(const typename Tr::Edge& e : tr.finite_edges())
  {
    if(c3t3.is_in_complex(e))
      continue;

    const auto [va, vb] = tr.vertices(e);

    // vertices opposite to `e` in its incident surface facets
    std::vector<Vertex_handle> opposite;
    typename Tr::Facet_circulator fcirc = tr.incident_facets(e), done(fcirc);
    do
    {
      if(!c3t3.is_in_complex(*fcirc))
        continue;
      for(Vertex_handle v : tr.vertices(*fcirc))
        if(v != va && v != vb)
          opposite.push_back(v);
    }
    while(++fcirc != done);

    for(std::size_t i = 0; i < opposite.size(); ++i)
    {
      for(std::size_t j = i + 1; j < opposite.size(); ++j)
      {
        const double dihedral_angle = CGAL::to_double(
          CGAL::approximate_dihedral_angle(cp(tr.point(va)), cp(tr.point(vb)),
                                           cp(tr.point(opposite[i])),
                                           cp(tr.point(opposite[j]))));
        max_angle = (std::max)(max_angle, 180. - std::abs(dihedral_angle));
      }
    }
  }
  return max_angle;
}

bool check_bound(const double max_angle, const double bound)
{
  std::cout << "  max normal angle: " << max_angle
            << " (bound: " << bound << ")" << std::endl;
  return max_angle <= bound + 1e-3;
}

FT ellipsoid_function(const Point& p)
{
  return CGAL::square(p.x()) + 2 * CGAL::square(p.y()) + 4 * CGAL::square(p.z()) - 1;
}

bool test_smooth_surface()
{
  typedef CGAL::Labeled_mesh_domain_3<K> Mesh_domain;
  typedef CGAL::Mesh_triangulation_3<Mesh_domain>::type Tr;
  typedef CGAL::Mesh_complex_3_in_triangulation_3<Tr> C3t3;
  typedef CGAL::Mesh_criteria_3<C3t3> Mesh_criteria;

  std::cout << "Ellipsoid" << std::endl;

  Mesh_domain domain =
    Mesh_domain::create_implicit_mesh_domain(ellipsoid_function,
                                             K::Sphere_3(CGAL::ORIGIN, 2.),
                                             params::relative_error_bound(1e-6));
  const double bound = 20.;

  Mesh_criteria loose_criteria(params::facet_angle(25).facet_size(0.5));
  const C3t3 loose = CGAL::make_mesh_3<C3t3>(domain, loose_criteria,
                                             params::no_perturb().no_exude());

  Mesh_criteria criteria(params::facet_angle(25).facet_size(0.5)
                                .facet_normal_angle(bound));
  const C3t3 c3t3 = CGAL::make_mesh_3<C3t3>(domain, criteria,
                                            params::no_perturb().no_exude());

  std::cout << "  surface facets without / with the criterion: "
            << loose.number_of_facets_in_complex() << " / "
            << c3t3.number_of_facets_in_complex() << std::endl;

  // the bound must not be satisfied without the criterion
  if(check_bound(max_normal_angle(loose), bound))
  {
    std::cerr << "Error: the criterion is not needed to satisfy the bound" << std::endl;
    return false;
  }
  return c3t3.number_of_facets_in_complex() > loose.number_of_facets_in_complex()
      && check_bound(max_normal_angle(c3t3), bound);
}

// The sharp edges are in the 1D complex: they must be ignored by the criterion,
// otherwise the refinement would not terminate
bool test_sharp_features()
{
  typedef CGAL::Surface_mesh<Point> Surface_mesh;
  typedef CGAL::Polyhedral_mesh_domain_with_features_3<K, Surface_mesh> Mesh_domain;
  typedef CGAL::Mesh_triangulation_3<Mesh_domain>::type Tr;
  typedef CGAL::Mesh_complex_3_in_triangulation_3<Tr> C3t3;
  typedef CGAL::Mesh_criteria_3<C3t3> Mesh_criteria;

  std::cout << "Tetrahedron with sharp features" << std::endl;

  Surface_mesh sm;
  CGAL::make_tetrahedron(Point(0, 0, 0), Point(1, 0, 0),
                         Point(0, 1, 0), Point(0, 0, 1), sm);
  Mesh_domain domain(sm);
  domain.detect_features();

  const double bound = 10.;
  Mesh_criteria criteria(params::edge_size(0.2).facet_angle(25).facet_size(0.2)
                                .facet_normal_angle(bound));
  const C3t3 c3t3 = CGAL::make_mesh_3<C3t3>(domain, criteria,
                                            params::no_perturb(), params::no_exude(),
                                            params::manifold());

  return c3t3.number_of_edges_in_complex() > 0
      && c3t3.number_of_facets_in_complex() > 0
      && check_bound(max_normal_angle(c3t3), bound);
}

int main()
{
  if(!test_smooth_surface())
  {
    std::cerr << "Error: test_smooth_surface() failed" << std::endl;
    return EXIT_FAILURE;
  }
  if(!test_sharp_features())
  {
    std::cerr << "Error: test_sharp_features() failed" << std::endl;
    return EXIT_FAILURE;
  }

  std::cout << "Done" << std::endl;
  return EXIT_SUCCESS;
}
