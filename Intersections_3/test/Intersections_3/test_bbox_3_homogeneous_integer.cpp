// Bbox_3 with non-integer coordinates and a homogeneous kernel with an integer RT:
// the bbox coordinates must be converted exactly, not truncated by RT constructors.

#include <CGAL/Homogeneous.h>
#include <CGAL/Simple_cartesian.h>
#include <CGAL/Exact_integer.h>
#include <CGAL/Exact_rational.h>
#include <CGAL/intersection_3.h>

#include <cassert>
#include <iostream>

template <typename K>
void test()
{
  typedef typename K::RT RT;
  typedef typename K::Point_3 P;
  typedef typename K::Triangle_3 T;
  typedef typename K::Plane_3 Pl;
  typedef typename K::Tetrahedron_3 Tet;

  auto q = [](int x, int y, int z, int w) { return P(RT(x), RT(y), RT(z), RT(w)); };

  // [0.5, 1.5]^3: objects around (0.2, 0.2, 0.2) are in [0, 1]^3 (truncated box) but not in the box,
  // the point (1.25, 1.25, 1.25) is in the box but not in [0, 1]^3
  const CGAL::Bbox_3 b(0.5, 0.5, 0.5, 1.5, 1.5, 1.5);
  const P in = q(5, 5, 5, 4), out = q(1, 1, 1, 5);
  const T t(q(1, 1, 1, 10), out, q(1, 2, 1, 10));
  const Pl pl(RT(1), RT(1), RT(1), RT(-1)); // x + y + z = 1
  const Tet tet(q(1, 1, 1, 10), out, q(1, 2, 1, 10), q(1, 1, 2, 10));
  const Tet big(q(0, 0, 0, 1), q(4, 0, 0, 1), q(0, 4, 0, 1), q(0, 0, 4, 1)); // contains the box corner (0.5, 0.5, 0.5)

  assert(CGAL::do_intersect(b, in) && CGAL::do_intersect(in, b));
  assert(CGAL::intersection(b, in) && CGAL::intersection(in, b));
  assert(!CGAL::do_intersect(b, out) && !CGAL::do_intersect(out, b));
  assert(!CGAL::do_intersect(b, t) && !CGAL::do_intersect(t, b));
  assert(!CGAL::intersection(b, t) && !CGAL::intersection(t, b));
  assert(!CGAL::do_intersect(b, pl) && !CGAL::do_intersect(pl, b));
  assert(!CGAL::intersection(b, pl) && !CGAL::intersection(pl, b));
  assert(!CGAL::do_intersect(b, tet) && !CGAL::do_intersect(tet, b));
  assert(CGAL::do_intersect(b, big));
}

int main()
{
  test<CGAL::Homogeneous<CGAL::Exact_integer> >();
  test<CGAL::Simple_cartesian<CGAL::Exact_rational> >();
  std::cout << "Done" << std::endl;
  return EXIT_SUCCESS;
}
