#include <CGAL/config.h>

#ifdef CGAL_USE_CORE
#include <CGAL/Arr_Bezier_curve_traits_2.h>
#include <CGAL/Arrangement_2.h>
#include <CGAL/Cartesian.h>
#include <CGAL/CORE_algebraic_number_traits.h>
#include <array>

int main()
{
  using Nt_traits = CGAL::CORE_algebraic_number_traits;
  using Rat_kernel = CGAL::Cartesian<Nt_traits::Rational>;
  using Alg_kernel = CGAL::Cartesian<Nt_traits::Algebraic>;
  using Traits = CGAL::Arr_Bezier_curve_traits_2<Rat_kernel, Alg_kernel, Nt_traits>;
  using Point = Rat_kernel::Point_2;

  // The middle control edge points opposite the chord between the endpoints.
  const std::array<Point, 4> points = {Point(0, 0), Point(-2, 2),
                                       Point(2, 2), Point(-1, 0)};
  Traits::Curve_2 curve(points.begin(), points.end());
  CGAL::Arrangement_2<Traits> arr;
  CGAL::insert(arr, curve);
  return (arr.number_of_vertices() == 5 && arr.number_of_edges() == 5 &&
          arr.number_of_faces() == 2 && arr.is_valid()) ? 0 : 1;
}
#else
int main() { return 0; }
#endif
