// Moving one of the 3 vertices of a 2D triangulation out of its supporting plane
// must keep the triangulation valid: the orientation of the face, which is only
// defined relative to the supporting plane, might have to be flipped.

#include <CGAL/Exact_predicates_inexact_constructions_kernel.h>
#include <CGAL/Delaunay_triangulation_3.h>

#include <algorithm>
#include <cassert>
#include <iostream>
#include <iterator>
#include <vector>

typedef CGAL::Exact_predicates_inexact_constructions_kernel K;
typedef K::Point_3                                          Point;

template <class Tr>
void test(bool give_new_cells)
{
  const std::vector<Point> points = { Point(11648, 12133, 13333),
                                      Point(20681, 24500, 26403),
                                      Point(29355,  9507, 20197) };
  const Point target(3144, 743, 5795);

  std::vector<int> order = { 0, 1, 2 };
  do
  {
    Tr tr;
    typename Tr::Vertex_handle v;
    for(int i : order)
    {
      typename Tr::Vertex_handle vh = tr.insert(points[i]);
      if(i == 2)
        v = vh;
    }
    assert(tr.dimension() == 2);
    assert(tr.is_valid());

    typename Tr::Vertex_handle res;
    if(give_new_cells)
    {
      std::vector<typename Tr::Cell_handle> cells;
      res = tr.move_if_no_collision_and_give_new_cells(v, target, std::back_inserter(cells));
    }
    else
    {
      res = tr.move_if_no_collision(v, target);
    }

    assert(res == v);
    assert(v->point() == target);
    assert(tr.dimension() == 2);
    assert(tr.is_valid());
  }
  while(std::next_permutation(order.begin(), order.end()));
}

int main()
{
  typedef CGAL::Delaunay_triangulation_3<K>                      DT;
  typedef CGAL::Delaunay_triangulation_3<K, CGAL::Fast_location> DH;

  test<DT>(false);
  test<DT>(true);
  test<DH>(false);
  test<DH>(true);

  std::cout << "done" << std::endl;
  return EXIT_SUCCESS;
}
