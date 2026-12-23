#include <CGAL/Exact_predicates_inexact_constructions_kernel.h>
#include <cassert>
#include <iostream>

typedef CGAL::Exact_predicates_inexact_constructions_kernel K;

int main()
{
  K::Has_on_unbounded_side_2 has_on_unbounded_side_2;
  K::Has_on_unbounded_side_3 has_on_unbounded_side_3;

  // circle of radius 2 centered at the origin
  K::Circle_2 c(K::Point_2(0, 0), 4);
  K::Iso_rectangle_2 far_r(K::Point_2(5, 5), K::Point_2(6, 6));
  K::Iso_rectangle_2 near_r(K::Point_2(1, 1), K::Point_2(3, 3));

  assert(has_on_unbounded_side_2(c, far_r));
  assert(has_on_unbounded_side_2(far_r, c));
  assert(!has_on_unbounded_side_2(c, near_r));
  assert(!has_on_unbounded_side_2(near_r, c));

  // sphere of radius 2 centered at the origin
  K::Sphere_3 s(K::Point_3(0, 0, 0), 4);
  K::Iso_cuboid_3 far_b(K::Point_3(5, 5, 5), K::Point_3(6, 6, 6));
  K::Iso_cuboid_3 near_b(K::Point_3(1, 1, 1), K::Point_3(3, 3, 3));

  assert(has_on_unbounded_side_3(s, far_b));
  assert(has_on_unbounded_side_3(far_b, s));
  assert(!has_on_unbounded_side_3(s, near_b));
  assert(!has_on_unbounded_side_3(near_b, s));

  std::cout << "done" << std::endl;
  return 0;
}
