#include <CGAL/Exact_predicates_inexact_constructions_kernel.h>
#include <CGAL/Alpha_shape_3.h>
#include <CGAL/Alpha_shape_cell_base_3.h>
#include <CGAL/Alpha_shape_vertex_base_3.h>
#include <CGAL/Delaunay_triangulation_3.h>

#include <cassert>
#include <iterator>
#include <type_traits>
#include <utility>
#include <vector>

typedef CGAL::Exact_predicates_inexact_constructions_kernel  K;
typedef CGAL::Alpha_shape_vertex_base_3<K>                    Vb;
typedef CGAL::Alpha_shape_cell_base_3<K>                      Fb;
typedef CGAL::Triangulation_data_structure_3<Vb, Fb>          Tds;
typedef CGAL::Delaunay_triangulation_3<K, Tds>                Dt;
typedef CGAL::Alpha_shape_3<Dt>                               Alpha_shape_3;
typedef K::Point_3                                            Point;

static_assert(std::is_constructible<Alpha_shape_3, Dt&>::value, "");
static_assert(std::is_constructible<Alpha_shape_3, Dt&&>::value, "");

std::vector<Point> make_points()
{
  std::vector<Point> points;
  for(int i = 0; i < 4; ++i)
    for(int j = 0; j < 4; ++j)
      for(int k = 0; k < 4; ++k)
        points.push_back(Point(i, j, k + 0.1 * ((i + 2 * j) % 3)));
  return points;
}

// Compares the result of a construction with the one of the existing `Dt&` constructor.
void check_same(const Alpha_shape_3& as, const Alpha_shape_3& ref)
{
  assert(as.number_of_vertices() == ref.number_of_vertices());
  assert(as.number_of_alphas() == ref.number_of_alphas());
  assert(as.get_mode() == ref.get_mode());
  assert(as.get_alpha() == ref.get_alpha());
  assert(as.find_optimal_alpha(1) != as.alpha_end());
  assert(*as.find_optimal_alpha(1) == *ref.find_optimal_alpha(1));

  std::vector<Alpha_shape_3::Facet> facets, ref_facets;
  as.get_alpha_shape_facets(std::back_inserter(facets), Alpha_shape_3::REGULAR);
  ref.get_alpha_shape_facets(std::back_inserter(ref_facets), Alpha_shape_3::REGULAR);
  assert(facets.size() == ref_facets.size());
}

int main()
{
  const std::vector<Point> points = make_points();
  const Alpha_shape_3::NT alpha = 1;

  Dt ref_dt(points.begin(), points.end());
  const Alpha_shape_3 ref(ref_dt, alpha, Alpha_shape_3::GENERAL);
  assert(ref_dt.number_of_vertices() == 0); // the `Dt&` constructor swaps `dt` out
  assert(ref.number_of_alphas() > 0);

  // From a triangulation passed with std::move().
  Dt dt(points.begin(), points.end());
  const Alpha_shape_3 from_moved(std::move(dt), alpha, Alpha_shape_3::GENERAL);
  check_same(from_moved, ref);

  // From a temporary.
  const Alpha_shape_3 from_temporary(Dt(points.begin(), points.end()), alpha, Alpha_shape_3::GENERAL);
  check_same(from_temporary, ref);

  // Default alpha and mode.
  Dt ref_dt2(points.begin(), points.end());
  const Alpha_shape_3 ref2(ref_dt2);
  const Alpha_shape_3 from_temporary2(Dt(points.begin(), points.end()));
  check_same(from_temporary2, ref2);
  assert(from_temporary2.get_mode() == Alpha_shape_3::REGULARIZED);

  return 0;
}
