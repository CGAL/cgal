#include <CGAL/Exact_predicates_inexact_constructions_kernel.h>
#include <cassert>
#include <CGAL/range_search_delaunay_2.h>
#include <CGAL/point_generators_2.h>
#include <CGAL/algorithm.h>
#include <list>
#include <algorithm>
#include <vector>

typedef CGAL::Exact_predicates_inexact_constructions_kernel  K;

typedef K::Point_2         Point_2;
typedef K::Triangle_2      Triangle_2;
typedef K::Iso_rectangle_2 Iso_rectangle_2;
typedef K::Circle_2        Circle_2;

typedef CGAL::Delaunay_triangulation_2<K>                 Delaunay;
typedef CGAL::Delaunay_triangulation_2<K>::Edge           Edge;
typedef CGAL::Delaunay_triangulation_2<K>::Edge_iterator  Edge_iterator;
typedef CGAL::Delaunay_triangulation_2<K>::Vertex_handle  Vertex_handle;
typedef CGAL::Delaunay_triangulation_2<K>::Vertex         Vertex;


Delaunay PSet;


template <typename Shape>
struct Has_not_on_unbounded_side {
  Has_not_on_unbounded_side(const Shape& s)
   : shape(s)
  {}

  bool operator()(const Point_2& p) const
  {
    return ! shape.has_on_unbounded_side(p);
  }

private:
  Shape shape;
};


int main()
{
  CGAL::Random rnd = CGAL::Random(7812);
  CGAL::Random_points_in_disc_2<Point_2> rpg(100, rnd);
  std::list<Point_2> points;
  std::list<Vertex_handle> LV;

  std::copy_n(rpg, 1000, std::back_inserter(points));
  PSet.insert(points.begin(), points.end());

  Point_2 p(10, 10), q(50, 10), r(50, 50), s(10, 50);

  std::cout << "range search for circle" << std::endl;
  Circle_2 circle(p, q);
  range_search(PSet, circle, back_inserter(LV));

  std::list<Point_2>::difference_type m =
           std::count_if(points.begin(),
                         points.end(),
                         Has_not_on_unbounded_side<Circle_2>(circle));
  assert((std::size_t) m == LV.size());


  std::cout << "range search for triangle" << std::endl;

  LV.clear();
  range_search(PSet, p ,q, r,back_inserter(LV));

  m =  std::count_if(points.begin(),
                     points.end(),
                     Has_not_on_unbounded_side<Triangle_2>(Triangle_2(p,q,r)));
  assert((std::size_t) m == LV.size());

  std::cout << "range search for iso rectangle" << std::endl;
  LV.clear();
  range_search(PSet, p ,q, r ,s, back_inserter(LV));

  m =  std::count_if(points.begin(),
                     points.end(),
                     Has_not_on_unbounded_side<Iso_rectangle_2>(Iso_rectangle_2(p,r)));
  assert((std::size_t) m == LV.size());
    Delaunay dt;
  std::vector<Vertex_handle> expected = {
    dt.insert(Point_2(0, 0)), dt.insert(Point_2(1, 0)), dt.insert(Point_2(0, 1))
  };
  Circle_2 disk(Point_2(0, 0), 4);
  std::vector<Vertex_handle> out(3);
  auto end = range_search(dt, disk, out.begin());
  assert(end == out.end());
  assert(std::is_permutation(out.begin(), end, expected.begin()));

  struct Match_all {
    bool operator()(const Point_2&) const { return true; }
    void set_result(bool) {}
  } match;
  for (bool stop : {false, true}) {
    std::fill(out.begin(), out.end(), Vertex_handle());
    end = range_search(dt, disk, out.begin(), match, stop);
    if (stop) {
      assert(end == out.begin() + 1);
      assert(std::find(expected.begin(), expected.end(), out.front()) != expected.end());
      assert(out[1] == Vertex_handle() && out[2] == Vertex_handle());
    } else {
      assert(end == out.end());
      assert(std::is_permutation(out.begin(), end, expected.begin()));
    }
  }
  return 0;
}
