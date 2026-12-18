#include <CGAL/Exact_predicates_inexact_constructions_kernel.h>
#include <CGAL/Exact_predicates_exact_constructions_kernel.h>
#include <cassert>
#include <CGAL/Point_set_2.h>
#include <CGAL/point_generators_2.h>
#include <CGAL/algorithm.h>
#include <list>
#include <vector>
#include <iterator>


typedef CGAL::Exact_predicates_inexact_constructions_kernel  K;
typedef K::Point_2         Point_2;
typedef K::Triangle_2      Triangle_2;
typedef K::Iso_rectangle_2 Iso_rectangle_2;
typedef K::Circle_2        Circle_2;
typedef CGAL::Point_set_2<K>::Edge    Edge;
typedef CGAL::Point_set_2<K>::Edge_iterator  Edge_iterator;
typedef CGAL::Point_set_2<K>::Vertex_handle  Vertex_handle;
typedef CGAL::Point_set_2<K>::Vertex  Vertex;

CGAL::Point_set_2<K> PSet;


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


void test_no_mutation()
{
  typedef CGAL::Exact_predicates_inexact_constructions_kernel K;
  typedef K::Point_2 Point_2;
  typedef K::Circle_2 Circle_2;
  typedef CGAL::Point_set_2<K> Point_set_2;

  Point_set_2 ps;
  ps.insert(Point_2(0,0));
  ps.insert(Point_2(4,0));
  ps.insert(Point_2(4,4));
  ps.insert(Point_2(0,4));
  ps.insert(Point_2(2,2));

  std::size_t nv_before = ps.number_of_vertices();
  std::size_t ne_before = std::distance(ps.finite_edges_begin(), ps.finite_edges_end());

  Circle_2 circle(Point_2(1.5, 1.5), 4.0);

  std::list<typename Point_set_2::Vertex_handle> LV;
  ps.range_search(circle, std::back_inserter(LV));

  std::size_t nv_after = ps.number_of_vertices();
  std::size_t ne_after = std::distance(ps.finite_edges_begin(), ps.finite_edges_end());

  assert(nv_before == nv_after);
  assert(ne_before == ne_after);

  std::vector<Point_2> pts;
  pts.push_back(Point_2(0,0));
  pts.push_back(Point_2(4,0));
  pts.push_back(Point_2(4,4));
  pts.push_back(Point_2(0,4));
  pts.push_back(Point_2(2,2));

  std::size_t expected = std::count_if(pts.begin(), pts.end(),
      Has_not_on_unbounded_side<Circle_2>(circle));
  assert(LV.size() == expected);

  std::cout << "test_no_mutation OK" << std::endl;
}


void test_boundary_point()
{
  typedef CGAL::Exact_predicates_exact_constructions_kernel EK;
  typedef EK::Point_2 EPoint;
  typedef EK::Circle_2 ECircle;
  typedef CGAL::Point_set_2<EK> EPoint_set;

  EPoint_set ps;
  ps.insert(EPoint(1,0));
  ps.insert(EPoint(-1,0));
  ps.insert(EPoint(0,1));
  ps.insert(EPoint(0,-1));

  std::size_t nv_before = ps.number_of_vertices();
  std::size_t ne_before = std::distance(ps.finite_edges_begin(), ps.finite_edges_end());

  ECircle circle(EPoint(0,0), 1);

  std::list<typename EPoint_set::Vertex_handle> LV;
  ps.range_search(circle, std::back_inserter(LV));

  std::size_t nv_after = ps.number_of_vertices();
  std::size_t ne_after = std::distance(ps.finite_edges_begin(), ps.finite_edges_end());

  assert(nv_before == nv_after);
  assert(ne_before == ne_after);
  assert(LV.size() == 4);

  std::cout << "test_boundary_point OK" << std::endl;
}


int main()
{
  CGAL::Random rnd = CGAL::Random(7812);
  CGAL::Random_points_in_disc_2<Point_2> rpg(100.0, rnd);
  std::list<Point_2> points;
  std::list<Vertex_handle> LV;

  std::copy_n(rpg, 1000, std::back_inserter(points));
  PSet.insert(points.begin(), points.end());

  Point_2 p(10, 10), q(50, 10), r(50, 50), s(10, 50);

  std::cout << "range search for circle" << std::endl;
  Circle_2 circle(p, q);
  PSet.range_search(circle, back_inserter(LV));

  std::list<Point_2>::difference_type m =
           std::count_if(points.begin(),
                         points.end(),
                         Has_not_on_unbounded_side<Circle_2>(circle));
  assert((std::size_t) m == LV.size());


  std::cout << "range search for triangle" << std::endl;

  LV.clear();
  PSet.range_search(p ,q, r,back_inserter(LV));

  m =  std::count_if(points.begin(),
                     points.end(),
                     Has_not_on_unbounded_side<Triangle_2>(Triangle_2(p,q,r)));
  assert((std::size_t) m == LV.size());

  std::cout << "range search for iso rectangle" << std::endl;
  LV.clear();
  PSet.range_search(p ,q, r ,s, back_inserter(LV));

  m =  std::count_if(points.begin(),
                     points.end(),
                     Has_not_on_unbounded_side<Iso_rectangle_2>(Iso_rectangle_2(p,r)));
  assert((std::size_t) m == LV.size());
  test_no_mutation();
  test_boundary_point();
  return 0;
}
