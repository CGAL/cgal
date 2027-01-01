// test_minimum_vertices.cpp

//----------------------------------------------------------
// Test the cgal environment for Optimal_transportation_reconstruction_2
// Requesting too many edge collapses must neither remove all the vertices
// nor output the corners of the internal loose bounding box (issue #8093)
//----------------------------------------------------------

#include <CGAL/Exact_predicates_inexact_constructions_kernel.h>
#include <CGAL/Optimal_transportation_reconstruction_2.h>
#include <CGAL/bounding_box.h>

#include <iostream>
#include <iterator>
#include <vector>
#include <cassert>

#include "testing_tools.h"

typedef CGAL::Exact_predicates_inexact_constructions_kernel K;
typedef K::Point_2                                          Point;
typedef K::Segment_2                                        Segment;
typedef K::Iso_rectangle_2                                  Iso_rectangle;
typedef CGAL::Optimal_transportation_reconstruction_2<K>    Otr_2;

void check_output(const Otr_2& otr2, const std::vector<Point>& points)
{
  const Iso_rectangle bbox = CGAL::bounding_box(points.begin(), points.end());

  std::vector<Point> isolated_points;
  std::vector<Segment> edges;
  otr2.list_output(
    std::back_inserter(isolated_points), std::back_inserter(edges));

  std::cout << otr2.number_of_vertices() << " vertices, "
            << isolated_points.size() << " isolated points, "
            << edges.size() << " edges" << std::endl;

  assert(!isolated_points.empty() || !edges.empty());
  for (const Point& p : isolated_points)
    assert(!bbox.has_on_unbounded_side(p));
  for (const Segment& s : edges) {
    assert(!bbox.has_on_unbounded_side(s.source()));
    assert(!bbox.has_on_unbounded_side(s.target()));
  }
}

void test(const std::vector<Point>& points)
{
  // relocation is disabled so that the vertices are input points
  {
    Otr_2 otr2(points);
    otr2.set_relocation(0);
    assert(!otr2.run(static_cast<unsigned int>(points.size()) + 10));
    assert(otr2.number_of_vertices() == 1);
    check_output(otr2, points);
  }

  for (std::size_t np = 0; np < 5; ++np) {
    Otr_2 otr2(points);
    otr2.set_relocation(0);
    assert(otr2.run_until(np) == (np > 0));
    assert(otr2.number_of_vertices() == (np > 0 ? np : 1));
    check_output(otr2, points);
  }

  {
    Otr_2 otr2(points);
    otr2.set_relocation(0);
    otr2.run_under_wasserstein_tolerance(1000);
    assert(otr2.number_of_vertices() == 1);
    check_output(otr2, points);
  }
}

int main ()
{
  std::vector<Point> stair;
  load_xy_file_points<Point>("data/stair-noise00.xy", stair);
  assert(!stair.empty());
  test(stair);

  // a square, as in the issue
  std::vector<Point> square;
  for (int i = -10; i < 10; ++i) {
    square.push_back(Point(i, -10));
    square.push_back(Point(10, i));
    square.push_back(Point(-i, 10));
    square.push_back(Point(-10, -i));
  }
  test(square);

  return 0;
}
