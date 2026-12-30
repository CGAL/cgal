#include <CGAL/K_neighbor_search.h>
#include <CGAL/Search_traits_2.h>
#include <CGAL/Simple_cartesian.h>
#include <CGAL/Weighted_Minkowski_distance.h>

#include <array>
#include <vector>

int main()
{
  using Traits = CGAL::Search_traits_2<CGAL::Simple_cartesian<double>>;
  using Point = Traits::Point_d;
  using Distance = CGAL::Weighted_Minkowski_distance<Traits>;
  using Search = CGAL::K_neighbor_search<Traits, Distance>;

  const std::array<double, 2> weights = {2, 1};
  const Distance distance(0, 2, weights.begin(), weights.end());
  const std::array<Point, 2> points = {Point(1, 1), Point(2, 0)};

  // Force separate leaves so an underestimated bound can prune the furthest point.
  const Search::Tree tree(points.begin(), points.end(), CGAL::Sliding_midpoint<Traits>(1));
  const Point query(0, 0);
  const Search search(tree, query, 1, 0, false, distance);
  if (search.begin()->first != points[1] || search.begin()->second != 4)
    return 1;

  const auto& box = tree.bounding_box();
  std::vector<double> offsets(2);
  for (const Point& q : {query, Point(3, 1)})
  {
    if (distance.max_distance_to_rectangle(q, box) != 4 ||
        distance.max_distance_to_rectangle(q, box, offsets) != 4 ||
        offsets[0] != 2 || offsets[1] != 1)
      return 2;
  }
  return 0;
}
