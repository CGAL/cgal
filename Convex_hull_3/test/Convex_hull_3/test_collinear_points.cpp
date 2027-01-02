#include <CGAL/Exact_predicates_exact_constructions_kernel.h>
#include <CGAL/Exact_predicates_inexact_constructions_kernel.h>
#include <CGAL/Simple_cartesian.h>
#include <CGAL/Polyhedron_3.h>
#include <CGAL/Surface_mesh.h>
#include <CGAL/convex_hull_3.h>
#include <CGAL/Extreme_points_traits_adapter_3.h>
#include <CGAL/property_map.h>

#include <algorithm>
#include <cassert>
#include <iostream>
#include <iterator>
#include <random>
#include <vector>

// only the requirements of ConvexHullTraits_3
template <class K>
struct Minimal_traits
{
  typedef CGAL::Convex_hull_traits_3<K> Base;
  Base base;

#define CGAL_TEST_FORWARD(TYPE, OBJECT) \
  typedef typename Base::TYPE TYPE; \
  TYPE OBJECT() const { return base.OBJECT(); }

  typedef typename Base::Point_3 Point_3;
  typedef typename Base::Plane_3 Plane_3;
  typedef typename Base::Segment_3 Segment_3;
  typedef typename Base::Triangle_3 Triangle_3;
  CGAL_TEST_FORWARD(Construct_plane_3, construct_plane_3_object)
  CGAL_TEST_FORWARD(Construct_segment_3, construct_segment_3_object)
  CGAL_TEST_FORWARD(Construct_triangle_3, construct_triangle_3_object)
  CGAL_TEST_FORWARD(Equal_3, equal_3_object)
  CGAL_TEST_FORWARD(Collinear_3, collinear_3_object)
  CGAL_TEST_FORWARD(Coplanar_3, coplanar_3_object)
  CGAL_TEST_FORWARD(Has_on_positive_side_3, has_on_positive_side_3_object)
  CGAL_TEST_FORWARD(Less_xyz_3, less_xyz_3_object)
  CGAL_TEST_FORWARD(Less_signed_distance_to_plane_3, less_signed_distance_to_plane_3_object)
  CGAL_TEST_FORWARD(Traits_xy_3, construct_traits_xy_3_object)
  CGAL_TEST_FORWARD(Traits_yz_3, construct_traits_yz_3_object)
  CGAL_TEST_FORWARD(Traits_xz_3, construct_traits_xz_3_object)
#undef CGAL_TEST_FORWARD
};

template <class K, class Traits>
void test(const Traits& traits)
{
  typedef typename K::Point_3 Point_3;

  const int directions[][3] = { {1,0,0}, {0,1,0}, {0,0,1}, {1,1,0}, {0,1,-1}, {-1,0,1}, {1,-2,3}, {0,-1,-1} };
  std::mt19937 gen(0);

  for(const auto& d : directions)
  {
    std::vector<Point_3> points;
    for(int i=-10; i<=10; ++i)
    {
      points.emplace_back(5+i*d[0], -3+i*d[1], 7+i*d[2]);
      if(i%5 == 0)
        points.push_back(points.back()); // duplicates, including the endpoints
    }
    const Point_3 a = points.front(), b = points.back();
    auto are_endpoints = [&](const Point_3& p, const Point_3& q)
    { return (p == a && q == b) || (p == b && q == a); };

    for(int run=0; run<10; ++run)
    {
      std::shuffle(points.begin(), points.end(), gen);

      CGAL::Surface_mesh<Point_3> sm;
      CGAL::convex_hull_3(points.begin(), points.end(), sm, traits);
      assert(sm.number_of_vertices() == 2 && sm.number_of_faces() == 0);
      assert(are_endpoints(sm.point(*sm.vertices().begin()), sm.point(*std::next(sm.vertices().begin()))));

      // indices as points
      std::vector<std::size_t> indices(points.size()), extreme;
      for(std::size_t i=0; i<indices.size(); ++i)
        indices[i] = i;
      CGAL::extreme_points_3(indices, std::back_inserter(extreme),
                             CGAL::make_extreme_points_traits_adapter(CGAL::make_property_map(points), traits));
      assert(extreme.size() == 2);
      assert(are_endpoints(points[extreme[0]], points[extreme[1]]));
    }
  }
}

template <class K>
void test_object()
{
  typedef typename K::Point_3 Point_3;
  std::vector<Point_3> points = { Point_3(0,0,1), Point_3(0,0,0), Point_3(0,0,3), Point_3(0,0,2) };
  CGAL::Object o;
  CGAL::convex_hull_3(points.begin(), points.end(), o);
  typename K::Segment_3 s;
  assert(CGAL::assign(s, o));
  assert(s == typename K::Segment_3(points[1], points[2]) || s == typename K::Segment_3(points[2], points[1]));
}

template <class K>
void test_kernel()
{
  // default traits, which is `K` itself or `Convex_hull_traits_3<K>`
  test<K>(typename CGAL::Convex_hull_3::internal::Default_traits_for_Chull_3<typename K::Point_3>::type());
  test<K>(K());
  test<K>(CGAL::Convex_hull_traits_3<K>());
  test<K>(Minimal_traits<K>());
  test_object<K>();
}

int main()
{
  test_kernel<CGAL::Exact_predicates_inexact_constructions_kernel>();
  test_kernel<CGAL::Exact_predicates_exact_constructions_kernel>();
  test_kernel<CGAL::Simple_cartesian<double> >();
  std::cout << "Done" << std::endl;
  return 0;
}
