#include <CGAL/Exact_predicates_inexact_constructions_kernel.h>
#include <CGAL/convex_hull_2.h>

#include <array>
#include <cassert>

int main() {
  using Kernel = CGAL::Exact_predicates_inexact_constructions_kernel;
  using Point = Kernel::Point_2;

  Kernel k;

  const std::array<Point, 5> input = {{Point(0, 0), Point(0, 2), Point(2, 2), Point(2, 0), Point(1, 1)}};

  const std::array<Point, 4> expected = {{Point(0, 0), Point(0, 2), Point(2, 2), Point(2, 0)}};

  const Point sentinel(10, 10);

  std::array<Point, 6> output;
  output.fill(sentinel);

  auto result = CGAL::convex_hull_2(input.begin(), input.end(), output.begin() + 1, k);

  assert(result == output.begin() + 5);
  assert(output[0] == sentinel);
  assert(output[5] == sentinel);

  std::array<bool, 4> found = {{false, false, false, false}};

  for(int i = 1; i <= 4; ++i) {
    bool matched = false;

    for(int j = 0; j < 4; ++j) {
      if(output[i] == expected[j]) {
        assert(!found[j]);
        found[j] = true;
        matched = true;
        break;
      }
    }

    assert(matched);
  }

  for(bool point_found : found)
    assert(point_found);

  return 0;
}