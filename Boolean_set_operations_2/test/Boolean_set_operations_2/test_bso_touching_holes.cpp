// Regression test for issue #7733:
// Regularized Boolean operations using polyline traits (default Tag_true)
// on valid polygons with holes where boundaries touch at vertices that are
// not x-extrema.

#include <CGAL/Exact_predicates_exact_constructions_kernel.h>
#include <CGAL/Boolean_set_operations_2.h>
#include <CGAL/Polygon_set_2.h>

#include <cassert>
#include <list>
#include <sstream>
#include <vector>

using Kernel = CGAL::Exact_predicates_exact_constructions_kernel;
using Point_2 = Kernel::Point_2;
using Polygon_2 = CGAL::Polygon_2<Kernel>;
using Polygon_with_holes_2 = CGAL::Polygon_with_holes_2<Kernel>;
using Polygon_set_2 = CGAL::Polygon_set_2<Kernel>;

static void assert_same_result(const std::list<Polygon_with_holes_2>& r_true,
                               const std::list<Polygon_with_holes_2>& r_false) {
  assert(r_true.size() == r_false.size());
  Polygon_set_2 s_true, s_false;
  s_true.insert(r_true.begin(), r_true.end());
  s_false.insert(r_false.begin(), r_false.end());
  s_true.symmetric_difference(s_false);
  assert(s_true.is_empty());
}

static Polygon_2 make_polygon(std::initializer_list<const char*> coords) {
  Polygon_2 p;
  for (const char* s : coords) {
    std::stringstream ss(s);
    Point_2 pt;
    ss >> pt;
    p.push_back(pt);
  }
  return p;
}

template <typename Pgn1, typename Pgn2>
static void check_same_as_segment_traits(const Pgn1& a, const Pgn2& b) {
  assert(CGAL::do_intersect(a, b, CGAL::Tag_true()) ==
         CGAL::do_intersect(a, b, CGAL::Tag_false()));

  std::list<Polygon_with_holes_2> r_true, r_false;
  CGAL::intersection(a, b, std::back_inserter(r_true), CGAL::Tag_true());
  CGAL::intersection(a, b, std::back_inserter(r_false), CGAL::Tag_false());
  assert_same_result(r_true, r_false);

  r_true.clear();
  r_false.clear();
  CGAL::difference(a, b, std::back_inserter(r_true), CGAL::Tag_true());
  CGAL::difference(a, b, std::back_inserter(r_false), CGAL::Tag_false());
  assert_same_result(r_true, r_false);

  r_true.clear();
  r_false.clear();
  CGAL::difference(b, a, std::back_inserter(r_true), CGAL::Tag_true());
  CGAL::difference(b, a, std::back_inserter(r_false), CGAL::Tag_false());
  assert_same_result(r_true, r_false);

  r_true.clear();
  r_false.clear();
  CGAL::symmetric_difference(a, b, std::back_inserter(r_true), CGAL::Tag_true());
  CGAL::symmetric_difference(a, b, std::back_inserter(r_false), CGAL::Tag_false());
  assert_same_result(r_true, r_false);

  Polygon_with_holes_2 j_true, j_false;
  bool jb_true = CGAL::join(a, b, j_true, CGAL::Tag_true());
  bool jb_false = CGAL::join(a, b, j_false, CGAL::Tag_false());
  assert(jb_true == jb_false);
  if (jb_true) assert_same_result({j_true}, {j_false});

  r_true.clear();
  r_false.clear();
  CGAL::complement(b, std::back_inserter(r_true), CGAL::Tag_true());
  CGAL::complement(b, std::back_inserter(r_false), CGAL::Tag_false());
  assert_same_result(r_true, r_false);
}

int main() {
  // Issue #7733 case
  Polygon_2 a = make_polygon({
    "-5847875/512 -2101699/32",
    "-2039797364177/178598912 -1466249919425/22324864",
    "-1998583996511/174995456 -179580968161/2734304"
  });
  Polygon_2 b = make_polygon({
    "-11691223/1024 -4202777/64",
    "-5848211/512 -4203373/64",
    "-21454899149/1878528 -15422555627/234816",
    "-5847875/512 -2101699/32",
    "-150856560285421/13212382720 -108474006520657/1651547840",
    "-103520643402947/9066887168 -9303884293825/141670112",
    "-132688333675829/11618271232 -2980671421407/45383872",
    "-11694829/1024 -8406645/128",
    "-100615459819743/8812350464 -72340893017481/1101543808",
    "-152081528156177/13320144896 -13668185445517/208127264"
  });
  Polygon_2 c = make_polygon({
    "-2039797364177/178598912 -1466249919425/22324864",
    "-11695249/1024 -8406781/128",
    "-5847875/512 -2101699/32",
    "-11694829/1024 -8406645/128",
    "-73208853094865/6410208768 -26312662327241/400638048",
    "-1998583996511/174995456 -179580968161/2734304"
  });
  Polygon_with_holes_2 bc(b);
  bc.add_hole(c);
  check_same_as_segment_traits(a, bc);

  // Hole touching outer boundary at 1 and 2 non-x-extremum vertices
  Polygon_2 sq = make_polygon({"0 0", "5 0", "10 0", "10 10", "5 10", "0 10"});
  Polygon_2 small = make_polygon({"4.5 3", "5.5 3", "5 4"});
  Polygon_2 big = make_polygon({"1 1", "9 1", "9 9", "1 9"});

  Polygon_with_holes_2 one_touch(sq);
  one_touch.add_hole(make_polygon({"5 0", "3 5", "7 5"}));
  check_same_as_segment_traits(small, one_touch);
  check_same_as_segment_traits(big, one_touch);

  Polygon_with_holes_2 two_touch(sq);
  two_touch.add_hole(make_polygon({"5 0", "3 5", "5 10", "7 5"}));
  check_same_as_segment_traits(small, two_touch);
  check_same_as_segment_traits(big, two_touch);

  // Two holes touching each other at a non-x-extremum vertex (5, 5)
  Polygon_with_holes_2 hole_touch(sq);
  hole_touch.add_hole(make_polygon({"2 2", "5 5", "8 2", "5 3"}));
  hole_touch.add_hole(make_polygon({"2 8", "5 7", "8 8", "5 5"}));
  check_same_as_segment_traits(big, hole_touch);

  // Relatively simple outer boundary (self-touching at (5, 5)) + touching hole
  Polygon_2 pinched_outer = make_polygon({
    "0 0", "4 0", "5 5", "6 0", "10 0",
    "10 10", "6 10", "5 5", "4 10", "0 10"
  });
  Polygon_with_holes_2 pinched_pwh(pinched_outer);
  check_same_as_segment_traits(big, pinched_pwh);

  // Range intersection with Tag_true
  std::vector<Polygon_with_holes_2> pwhs{bc, one_touch, two_touch};
  std::list<Polygon_with_holes_2> r_true, r_false;
  CGAL::intersection(pwhs.begin(), pwhs.end(), std::back_inserter(r_true), CGAL::Tag_true());
  CGAL::intersection(pwhs.begin(), pwhs.end(), std::back_inserter(r_false), CGAL::Tag_false());
  assert_same_result(r_true, r_false);

  return 0;
}
