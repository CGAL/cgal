#include <CGAL/Exact_predicates_inexact_constructions_kernel.h>
#include <CGAL/Alpha_shape_2.h>
#include <CGAL/Alpha_shape_face_base_2.h>
#include <CGAL/Alpha_shape_vertex_base_2.h>
#include <CGAL/Delaunay_triangulation_2.h>

#include <cassert>
#include <iterator>
#include <type_traits>
#include <utility>
#include <vector>

typedef CGAL::Exact_predicates_inexact_constructions_kernel  K;
typedef CGAL::Alpha_shape_vertex_base_2<K>                    Vb;
typedef CGAL::Alpha_shape_face_base_2<K>                      Fb;
typedef CGAL::Triangulation_data_structure_2<Vb, Fb>          Tds;
typedef CGAL::Delaunay_triangulation_2<K, Tds>                Dt;
typedef CGAL::Alpha_shape_2<Dt>                               Alpha_shape_2;
typedef K::Point_2                                            Point;

static_assert(std::is_constructible<Alpha_shape_2, Dt&>::value, "");
static_assert(std::is_constructible<Alpha_shape_2, Dt&&>::value, "");

std::vector<Point> make_points()
{
  std::vector<Point> points;
  for(int i = 0; i < 5; ++i)
    for(int j = 0; j < 5; ++j)
      points.push_back(Point(i, j + 0.1 * ((i + 2 * j) % 3)));
  return points;
}

// Compares the result of a construction with the one of the existing `Dt&` constructor.
void check_same(Alpha_shape_2& as, Alpha_shape_2& ref)
{
  assert(as.number_of_vertices() == ref.number_of_vertices());
  assert(as.number_of_alphas() == ref.number_of_alphas());
  assert(as.get_mode() == ref.get_mode());
  assert(as.get_alpha() == ref.get_alpha());
  assert(as.find_optimal_alpha(1) != as.alpha_end());
  assert(*as.find_optimal_alpha(1) == *ref.find_optimal_alpha(1));

  assert(std::distance(as.alpha_shape_edges_begin(), as.alpha_shape_edges_end()) ==
         std::distance(ref.alpha_shape_edges_begin(), ref.alpha_shape_edges_end()));
}

int main()
{
  const std::vector<Point> points = make_points();
  const Alpha_shape_2::FT alpha = 1;

  Dt ref_dt(points.begin(), points.end());
  Alpha_shape_2 ref(ref_dt, alpha, Alpha_shape_2::REGULARIZED);
  assert(ref_dt.number_of_vertices() == 0); // the `Dt&` constructor swaps `dt` out
  assert(ref.number_of_alphas() > 0);

  // From a triangulation passed with std::move().
  Dt dt(points.begin(), points.end());
  Alpha_shape_2 from_moved(std::move(dt), alpha, Alpha_shape_2::REGULARIZED);
  check_same(from_moved, ref);

  // From a temporary.
  Alpha_shape_2 from_temporary(Dt(points.begin(), points.end()), alpha, Alpha_shape_2::REGULARIZED);
  check_same(from_temporary, ref);

  // Default alpha and mode.
  Dt ref_dt2(points.begin(), points.end());
  Alpha_shape_2 ref2(ref_dt2);
  Alpha_shape_2 from_temporary2(Dt(points.begin(), points.end()));
  check_same(from_temporary2, ref2);
  assert(from_temporary2.get_mode() == Alpha_shape_2::GENERAL);
  assert(from_temporary2.get_alpha() == 0);

  return 0;
}
