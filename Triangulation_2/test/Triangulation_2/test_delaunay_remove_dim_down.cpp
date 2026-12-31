#include <CGAL/Exact_predicates_inexact_constructions_kernel.h>
#include <CGAL/Delaunay_triangulation_2.h>

#include <cassert>

typedef CGAL::Exact_predicates_inexact_constructions_kernel K;
typedef K::Point_2                                          Point;
typedef CGAL::Delaunay_triangulation_2<K>                   Dt;

// Removing the only vertex that is not on the line of the others must
// decrease the dimension, whatever the degree of the vertex is.
int main()
{
  for(int n = 2; n < 20; ++n)
    for(int x = -2; x < n + 2; ++x)
      for(int first = 0; first < n; ++first)
      {
        Dt dt;
        for(int i = 0; i < n; ++i)
          dt.insert(Point((first + i) % n, 0));
        assert(dt.dimension() == 1);

        for(int y = -1; y <= 1; y += 2)
        {
          Dt::Vertex_handle v = dt.insert(Point(x, y));
          assert(dt.dimension() == 2);
          dt.remove(v);
          assert(dt.dimension() == 1);
          assert(dt.is_valid());
          assert(dt.number_of_vertices() == std::size_t(n));
        }
      }
  return 0;
}
