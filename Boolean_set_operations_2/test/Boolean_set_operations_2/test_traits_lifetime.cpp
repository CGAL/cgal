// Test that a polygon set remains valid after the set it was copied from and
// the traits object given by the user have been destroyed.

// The deprecated constructors are tested as well.
#define CGAL_NO_DEPRECATION_WARNINGS 1

#include <cassert>
#include <memory>

#include <CGAL/Exact_predicates_exact_constructions_kernel.h>
#include <CGAL/Gps_circle_segment_traits_2.h>
#include <CGAL/General_polygon_set_2.h>

using Kernel = CGAL::Exact_predicates_exact_constructions_kernel;
using Traits = CGAL::Gps_circle_segment_traits_2<Kernel>;
using Polygon_set = CGAL::General_polygon_set_2<Traits>;
using Polygon = Traits::General_polygon_2;

// Construct a unit disk centered at (x, 0).
Polygon disk(int x) {
  using Point = Traits::Point_2;
  const Kernel::Circle_2 circle(Kernel::Point_2(x, 0), 1);
  const Point left(x - 1, 0), right(x + 1, 0);
  Polygon pgn;
  pgn.push_back(Traits::X_monotone_curve_2(circle, left, right, CGAL::COUNTERCLOCKWISE));
  pgn.push_back(Traits::X_monotone_curve_2(circle, right, left, CGAL::COUNTERCLOCKWISE));
  return pgn;
}

void use(Polygon_set& set) {
  set.join(disk(1));
  assert(set.number_of_polygons_with_holes() == 1);
  set.difference(disk(0));
  assert(set.number_of_polygons_with_holes() == 1);
  assert(! set.do_intersect(disk(-2)));
}

// The traits is given by reference.
void test_reference(bool is_empty) {
  Polygon_set copy;
  {
    auto traits = std::make_unique<Traits>();
    Polygon_set set = is_empty ? Polygon_set(*traits) : Polygon_set(disk(0), *traits);
    copy = set;
    assert(copy.arrangement().geometry_traits() != traits.get());
  }
  use(copy);
}

// The traits is given by a shared pointer.
void test_shared_pointer(bool is_empty) {
  std::weak_ptr<const Traits> observer;
  {
    Polygon_set copy;
    {
      auto traits = std::make_shared<const Traits>();
      observer = traits;
      Polygon_set set = is_empty ? Polygon_set(traits) : Polygon_set(disk(0), traits);
      copy = set;
      assert(copy.arrangement().geometry_traits() == traits.get());
    }
    assert(! observer.expired());
    use(copy);
  }
  assert(observer.expired());
}

int main() {
  for (bool is_empty : {true, false}) {
    test_reference(is_empty);
    test_shared_pointer(is_empty);
  }
  return 0;
}
