// Bbox_2 with non-integer coordinates and a homogeneous kernel with an integer RT:
// the bbox coordinates must be converted exactly, not truncated by RT constructors.

#include <CGAL/Homogeneous.h>
#include <CGAL/Simple_cartesian.h>
#include <CGAL/Exact_integer.h>
#include <CGAL/Exact_rational.h>
#include <CGAL/intersection_2.h>

#include <cassert>
#include <iostream>

template <typename K>
void test()
{
  typedef typename K::RT RT;
  typedef typename K::Point_2 P;
  typedef typename K::Segment_2 S;
  typedef typename K::Triangle_2 T;
  typedef typename K::Iso_rectangle_2 Rec;

  auto q = [](int x, int y, int w) { return P(RT(x), RT(y), RT(w)); };

  // [0.5, 1.5]^2: objects around (0.2, 0.2) are in [0, 1]^2 (truncated box) but not in the box,
  // the point (1.25, 1.25) is in the box but not in [0, 1]^2
  const CGAL::Bbox_2 b(0.5, 0.5, 1.5, 1.5);
  const P in = q(5, 5, 4), out = q(1, 1, 5);
  const S s(q(1, 1, 10), out);
  const T t(q(1, 1, 10), out, q(1, 2, 10));
  const Rec r(q(1, 1, 10), out);

  assert(CGAL::do_intersect(b, in) && CGAL::do_intersect(in, b));
  assert(CGAL::intersection(b, in) && CGAL::intersection(in, b));
  assert(!CGAL::do_intersect(b, out) && !CGAL::do_intersect(out, b));
  assert(!CGAL::intersection(b, out));
  assert(!CGAL::do_intersect(b, s) && !CGAL::do_intersect(s, b));
  assert(!CGAL::intersection(b, s) && !CGAL::intersection(s, b));
  assert(!CGAL::do_intersect(b, t) && !CGAL::do_intersect(t, b));
  assert(!CGAL::intersection(b, t) && !CGAL::intersection(t, b));
  assert(!CGAL::do_intersect(b, r) && !CGAL::do_intersect(r, b));
  assert(!CGAL::intersection(b, r) && !CGAL::intersection(r, b));
  assert(CGAL::do_intersect(b, S(q(1, 1, 5), q(5, 5, 4))));
}

int main()
{
  test<CGAL::Homogeneous<CGAL::Exact_integer> >();
  test<CGAL::Simple_cartesian<CGAL::Exact_rational> >();
  std::cout << "Done" << std::endl;
  return EXIT_SUCCESS;
}
