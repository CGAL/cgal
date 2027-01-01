#include <CGAL/Exact_predicates_exact_constructions_kernel.h>
#include <CGAL/Exact_predicates_inexact_constructions_kernel.h>
#include <CGAL/Boolean_set_operations_2.h>
#include <CGAL/Polygon_set_2.h>

#include <cassert>
#include <iostream>
#include <iterator>
#include <vector>

template <typename K>
void test_repro_9987()
{
  using Point_2 = typename K::Point_2;
  using Polygon_2 = CGAL::Polygon_2<K>;
  using Pwh_2 = CGAL::Polygon_with_holes_2<K>;

  Point_2 a[] = {{-10, 14}, {0, -12}, {-4, 0}, {-2, 0}, {0, 3}, {2, 0}, {4, 0}};
  Point_2 b[] = {{10, 14}, {-4, 0}, {4, 0}, {0, -12}};

  const Polygon_2 A(a, a + 7), B(b, b + 4);
  assert(A.is_simple() && A.is_counterclockwise_oriented());
  assert(B.is_simple() && B.is_counterclockwise_oriented());

  CGAL::Polygon_set_2<K> ps(A);
  ps.symmetric_difference(B);

  assert(ps.is_valid());
  assert(ps.arrangement().is_valid());

  // Point inside the inner island (-2,0)-(2,0)-(0,3)
  assert(ps.oriented_side(Point_2(0, 1)) == CGAL::ON_POSITIVE_SIDE);
  // Points in the surrounding hole
  assert(ps.oriented_side(Point_2(0, 3.5)) == CGAL::ON_NEGATIVE_SIDE);
  assert(ps.oriented_side(Point_2(0, -1)) == CGAL::ON_NEGATIVE_SIDE);
  // Points in the left and right wings
  assert(ps.oriented_side(Point_2(-5, 5)) == CGAL::ON_POSITIVE_SIDE);
  assert(ps.oriented_side(Point_2(5, 5)) == CGAL::ON_POSITIVE_SIDE);

  std::vector<Pwh_2> pwhs;
  ps.polygons_with_holes(std::back_inserter(pwhs));
  assert(pwhs.size() == 2);
}

template <typename K, typename Tag>
void test_free_sym_diff_tags(Tag tag)
{
  using Point_2 = typename K::Point_2;
  using Polygon_2 = CGAL::Polygon_2<K>;
  using Pwh_2 = CGAL::Polygon_with_holes_2<K>;

  Point_2 a[] = {{-10, 14}, {0, -12}, {-4, 0}, {-2, 0}, {0, 3}, {2, 0}, {4, 0}};
  Point_2 b[] = {{10, 14}, {-4, 0}, {4, 0}, {0, -12}};

  const Polygon_2 A(a, a + 7), B(b, b + 4);
  std::vector<Pwh_2> res;
  CGAL::symmetric_difference(A, B, std::back_inserter(res), tag);
  assert(res.size() == 2);

  CGAL::Polygon_set_2<K> ps;
  ps.insert(res.begin(), res.end());
  assert(ps.is_valid());
  assert(ps.arrangement().is_valid());
  assert(ps.oriented_side(Point_2(0, 1)) == CGAL::ON_POSITIVE_SIDE);
  assert(ps.oriented_side(Point_2(0, 3.5)) == CGAL::ON_NEGATIVE_SIDE);
}

template <typename K>
void test_pinch_vertex_island()
{
  using Point_2 = typename K::Point_2;
  using Polygon_2 = CGAL::Polygon_2<K>;
  using Pwh_2 = CGAL::Polygon_with_holes_2<K>;

  // Island (-4,0)-(2,0)-(0,3) touches the outer diamond at (-4,0)
  Point_2 a[] = {{-10, 14}, {0, -12}, {-4, 0}, {0, 3}, {2, 0}, {4, 0}};
  Point_2 b[] = {{10, 14}, {-4, 0}, {4, 0}, {0, -12}};

  const Polygon_2 A(a, a + 6), B(b, b + 4);
  assert(A.is_simple() && A.is_counterclockwise_oriented());
  assert(B.is_simple() && B.is_counterclockwise_oriented());

  CGAL::Polygon_set_2<K> ps(A);
  ps.symmetric_difference(B);

  assert(ps.is_valid());
  assert(ps.arrangement().is_valid());
  assert(ps.oriented_side(Point_2(-1, 1)) == CGAL::ON_POSITIVE_SIDE);
  assert(ps.oriented_side(Point_2(0, -1)) == CGAL::ON_NEGATIVE_SIDE);

  std::vector<Pwh_2> pwhs;
  ps.polygons_with_holes(std::back_inserter(pwhs));
  assert(pwhs.size() == 1);
  assert(pwhs[0].number_of_holes() == 1);
}

template <typename K>
void test_multi_hole_join_and_nested_islands()
{
  using Point_2 = typename K::Point_2;
  using Polygon_2 = CGAL::Polygon_2<K>;
  using Pwh_2 = CGAL::Polygon_with_holes_2<K>;

  // Join two polygons whose union creates 2 separate holes in one merged face,
  // each containing an island.
  Point_2 bottom_pts[] = {
    {0, 0}, {10, 0}, {10, 5}, {9, 5}, {9, 1}, {6, 1}, {6, 5},
    {4, 5}, {4, 1}, {1, 1}, {1, 5}, {0, 5}
  };
  Point_2 top_pts[] = {{0, 5}, {10, 5}, {10, 7}, {0, 7}};
  Point_2 isl1_pts[] = {{2, 2}, {3, 2}, {3, 4}, {2, 4}};
  Point_2 isl2_pts[] = {{7, 2}, {8, 2}, {8, 4}, {7, 4}};

  Polygon_2 bottom(bottom_pts, bottom_pts + 12);
  Polygon_2 top(top_pts, top_pts + 4);
  Polygon_2 isl1(isl1_pts, isl1_pts + 4);
  Polygon_2 isl2(isl2_pts, isl2_pts + 4);

  CGAL::Polygon_set_2<K> ps(bottom);
  ps.insert(isl1);
  ps.insert(isl2);
  ps.join(top);

  assert(ps.is_valid());
  assert(ps.arrangement().is_valid());
  assert(ps.oriented_side(Point_2(2.5, 3.0)) == CGAL::ON_POSITIVE_SIDE);
  assert(ps.oriented_side(Point_2(7.5, 3.0)) == CGAL::ON_POSITIVE_SIDE);
  assert(ps.oriented_side(Point_2(1.5, 3.0)) == CGAL::ON_NEGATIVE_SIDE);
  assert(ps.oriented_side(Point_2(6.5, 3.0)) == CGAL::ON_NEGATIVE_SIDE);
  assert(ps.oriented_side(Point_2(5.0, 6.0)) == CGAL::ON_POSITIVE_SIDE);

  std::vector<Pwh_2> pwhs;
  ps.polygons_with_holes(std::back_inserter(pwhs));
  assert(pwhs.size() == 3);

  // Nested island (depth 2): cut an inner hole out of island 1 via symmetric_difference
  Point_2 inner_cut_pts[] = {{2.25, 2.25}, {2.75, 2.25}, {2.75, 3.75}, {2.25, 3.75}};
  Polygon_2 inner_cut(inner_cut_pts, inner_cut_pts + 4);
  ps.symmetric_difference(inner_cut);

  assert(ps.is_valid());
  assert(ps.arrangement().is_valid());
  assert(ps.oriented_side(Point_2(2.5, 3.0)) == CGAL::ON_NEGATIVE_SIDE);
  assert(ps.oriented_side(Point_2(2.1, 3.0)) == CGAL::ON_POSITIVE_SIDE);
}

int main()
{
  test_repro_9987<CGAL::Exact_predicates_exact_constructions_kernel>();
  test_repro_9987<CGAL::Exact_predicates_inexact_constructions_kernel>();

  test_free_sym_diff_tags<CGAL::Exact_predicates_exact_constructions_kernel>(CGAL::Tag_true());
  test_free_sym_diff_tags<CGAL::Exact_predicates_exact_constructions_kernel>(CGAL::Tag_false());

  test_pinch_vertex_island<CGAL::Exact_predicates_exact_constructions_kernel>();
  test_multi_hole_join_and_nested_islands<CGAL::Exact_predicates_exact_constructions_kernel>();

  std::cout << "All test_issue_9987 checks passed.\n";
  return 0;
}
