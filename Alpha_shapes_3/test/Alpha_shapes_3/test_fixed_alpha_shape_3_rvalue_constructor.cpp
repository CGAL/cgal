#include <CGAL/Exact_predicates_inexact_constructions_kernel.h>
#include <CGAL/Fixed_alpha_shape_3.h>
#include <CGAL/Fixed_alpha_shape_cell_base_3.h>
#include <CGAL/Fixed_alpha_shape_vertex_base_3.h>
#include <CGAL/Delaunay_triangulation_3.h>

#include <cassert>
#include <iterator>
#include <type_traits>
#include <utility>
#include <vector>

typedef CGAL::Exact_predicates_inexact_constructions_kernel  K;
typedef CGAL::Fixed_alpha_shape_vertex_base_3<K>              Vb;
typedef CGAL::Fixed_alpha_shape_cell_base_3<K>                Cb;
typedef CGAL::Triangulation_data_structure_3<Vb, Cb>          Tds;
typedef CGAL::Delaunay_triangulation_3<K, Tds>                Dt;
typedef CGAL::Fixed_alpha_shape_3<Dt>                         Fixed_alpha_shape_3;
typedef K::Point_3                                            Point;

static_assert(std::is_constructible<Fixed_alpha_shape_3, Dt&>::value, "");
static_assert(std::is_constructible<Fixed_alpha_shape_3, Dt&&>::value, "");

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
void check_same(Fixed_alpha_shape_3& as, Fixed_alpha_shape_3& ref)
{
  assert(as.number_of_vertices() == ref.number_of_vertices());
  assert(as.get_alpha() == ref.get_alpha());

  std::vector<Fixed_alpha_shape_3::Facet> facets, ref_facets;
  as.get_alpha_shape_facets(std::back_inserter(facets), Fixed_alpha_shape_3::REGULAR);
  ref.get_alpha_shape_facets(std::back_inserter(ref_facets), Fixed_alpha_shape_3::REGULAR);
  assert(facets.size() == ref_facets.size());

  std::vector<Fixed_alpha_shape_3::Cell_handle> cells, ref_cells;
  as.get_alpha_shape_cells(std::back_inserter(cells), Fixed_alpha_shape_3::INTERIOR);
  ref.get_alpha_shape_cells(std::back_inserter(ref_cells), Fixed_alpha_shape_3::INTERIOR);
  assert(cells.size() == ref_cells.size());
}

int main()
{
  const std::vector<Point> points = make_points();
  const Fixed_alpha_shape_3::NT alpha = 1;

  Dt ref_dt(points.begin(), points.end());
  Fixed_alpha_shape_3 ref(ref_dt, alpha);
  assert(ref_dt.number_of_vertices() == 0); // the `Dt&` constructor swaps `dt` out

  // From a triangulation passed with std::move().
  Dt dt(points.begin(), points.end());
  Fixed_alpha_shape_3 from_moved(std::move(dt), alpha);
  check_same(from_moved, ref);

  // From a temporary.
  Fixed_alpha_shape_3 from_temporary(Dt(points.begin(), points.end()), alpha);
  check_same(from_temporary, ref);

  // Default alpha.
  Dt ref_dt2(points.begin(), points.end());
  Fixed_alpha_shape_3 ref2(ref_dt2);
  Fixed_alpha_shape_3 from_temporary2(Dt(points.begin(), points.end()));
  check_same(from_temporary2, ref2);
  assert(from_temporary2.get_alpha() == 0);

  return 0;
}
