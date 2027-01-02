// Test the constructors that accept a shared pointer to the geometry traits.
// An arrangement, and every copy of it, must keep the traits alive.

#include <cassert>
#include <memory>
#include <utility>

#include <CGAL/Exact_predicates_exact_constructions_kernel.h>
#include <CGAL/Arr_segment_traits_2.h>
#include <CGAL/Arrangement_2.h>
#include <CGAL/Arrangement_with_history_2.h>

using Kernel = CGAL::Exact_predicates_exact_constructions_kernel;
using Traits = CGAL::Arr_segment_traits_2<Kernel>;
using Point = Traits::Point_2;
using Segment = Traits::Curve_2;
using Arrangement = CGAL::Arrangement_2<Traits>;
using Aos = Arrangement::Base;
using Arrangement_with_history = CGAL::Arrangement_with_history_2<Traits>;

template <typename Arrangement_>
void test() {
  std::weak_ptr<const Traits> observer;
  {
    Arrangement_ assigned;
    {
      auto traits = std::make_shared<Traits>();
      observer = traits;
      Arrangement_ arr(std::move(traits));
      assert(arr.geometry_traits() == observer.lock().get());
      CGAL::insert(arr, Segment(Point(0, 0), Point(2, 2)));
      Arrangement_ copy(arr);
      assert(copy.geometry_traits() == arr.geometry_traits());
      assigned = copy;
    }
    assert(! observer.expired());
    CGAL::insert(assigned, Segment(Point(0, 2), Point(2, 0)));
    assert(assigned.number_of_vertices() == 5);
    assert(assigned.number_of_edges() == 4);
    assert(assigned.is_valid());
  }
  assert(observer.expired());
}

int main() {
  test<Arrangement>();
  test<Aos>();
  test<Arrangement_with_history>();
  return 0;
}
