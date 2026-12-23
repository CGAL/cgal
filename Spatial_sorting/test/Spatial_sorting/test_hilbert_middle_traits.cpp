// Tests of Hilbert_sort_middle_policy with exact-construction kernels and with
// Spatial_sort_traits_adapter_2/3 over a traits class that has only what the
// SpatialSortingTraits_2/3 concepts require (in particular no Construct_bbox_2/3).

#include <CGAL/Exact_predicates_exact_constructions_kernel.h>
#include <CGAL/Exact_predicates_inexact_constructions_kernel.h>
#include <CGAL/hilbert_sort.h>
#include <CGAL/Spatial_sort_traits_adapter_2.h>
#include <CGAL/Spatial_sort_traits_adapter_3.h>
#include <CGAL/property_map.h>
#include <CGAL/Random.h>

#include <algorithm>
#include <array>
#include <cassert>
#include <iostream>
#include <utility>
#include <vector>

typedef CGAL::Exact_predicates_exact_constructions_kernel   Epeck;
typedef CGAL::Exact_predicates_inexact_constructions_kernel Epick;

// Minimal model of SpatialSortingTraits_2 (plus FT, needed by the adapter)
struct Minimal_traits_2
{
  typedef double FT;
  typedef std::array<double,2> Point_2;

  struct Compute_x_2 { double operator()(const Point_2& p) const { return p[0]; } };
  struct Compute_y_2 { double operator()(const Point_2& p) const { return p[1]; } };
  struct Less_x_2 { bool operator()(const Point_2& p, const Point_2& q) const { return p[0] < q[0]; } };
  struct Less_y_2 { bool operator()(const Point_2& p, const Point_2& q) const { return p[1] < q[1]; } };

  Compute_x_2 compute_x_2_object() const { return Compute_x_2(); }
  Compute_y_2 compute_y_2_object() const { return Compute_y_2(); }
  Less_x_2 less_x_2_object() const { return Less_x_2(); }
  Less_y_2 less_y_2_object() const { return Less_y_2(); }
};

// Minimal model of SpatialSortingTraits_3 (plus FT, needed by the adapter)
struct Minimal_traits_3
{
  typedef double FT;
  typedef std::array<double,3> Point_3;

  struct Compute_x_3 { double operator()(const Point_3& p) const { return p[0]; } };
  struct Compute_y_3 { double operator()(const Point_3& p) const { return p[1]; } };
  struct Compute_z_3 { double operator()(const Point_3& p) const { return p[2]; } };
  struct Less_x_3 { bool operator()(const Point_3& p, const Point_3& q) const { return p[0] < q[0]; } };
  struct Less_y_3 { bool operator()(const Point_3& p, const Point_3& q) const { return p[1] < q[1]; } };
  struct Less_z_3 { bool operator()(const Point_3& p, const Point_3& q) const { return p[2] < q[2]; } };

  Compute_x_3 compute_x_3_object() const { return Compute_x_3(); }
  Compute_y_3 compute_y_3_object() const { return Compute_y_3(); }
  Compute_z_3 compute_z_3_object() const { return Compute_z_3(); }
  Less_x_3 less_x_3_object() const { return Less_x_3(); }
  Less_y_3 less_y_3_object() const { return Less_y_3(); }
  Less_z_3 less_z_3_object() const { return Less_z_3(); }
};

// Middle policy only looks at to_double() of the coordinates, so sorting exact points
// must give the same order as sorting their double approximations (points with equal
// approximations are interchangeable, and both ranges get the same shuffle).
void test_epeck_2()
{
  std::cout << "Testing 2D (middle policy) with Epeck... " << std::flush;
  typedef Epeck::FT FT;

  std::vector<Epeck::Point_2> v;
  // Used to overflow the stack: the interval bbox of these points is wider than to_double().
  v.push_back(Epeck::Point_2(FT(2)/3, FT(2)/7));
  v.push_back(Epeck::Point_2(FT(8)/9, FT(2)/3));
  v.push_back(Epeck::Point_2(FT(0),   FT(7)/3));

  CGAL::Random random(42);
  for(int i=0; i<200; ++i)
    v.push_back(Epeck::Point_2(FT(random.get_int(-50, 50)) / random.get_int(1, 30),
                               FT(random.get_int(-50, 50)) / random.get_int(1, 30)));

  std::vector<Epick::Point_2> w;
  for(const Epeck::Point_2& p : v)
    w.push_back(Epick::Point_2(CGAL::to_double(p.x()), CGAL::to_double(p.y())));

  CGAL::hilbert_sort(v.begin(), v.end(), CGAL::Hilbert_sort_middle_policy());
  CGAL::hilbert_sort(w.begin(), w.end(), CGAL::Hilbert_sort_middle_policy());
  for(std::size_t i=0; i<w.size(); ++i)
    assert(CGAL_IA_FORCE_TO_DOUBLE(CGAL::to_double(v[i].x())) == CGAL_IA_FORCE_TO_DOUBLE(w[i].x()) &&
           CGAL_IA_FORCE_TO_DOUBLE(CGAL::to_double(v[i].y())) == CGAL_IA_FORCE_TO_DOUBLE(w[i].y()));
  std::cout << "OK." << std::endl;
}

void test_epeck_3()
{
  std::cout << "Testing 3D (middle policy) with Epeck... " << std::flush;
  typedef Epeck::FT FT;

  std::vector<Epeck::Point_3> v;
  v.push_back(Epeck::Point_3(FT(2)/3, FT(2)/7, FT(5)/11));
  v.push_back(Epeck::Point_3(FT(8)/9, FT(2)/3, FT(1)/3));
  v.push_back(Epeck::Point_3(FT(0),   FT(7)/3, FT(4)/7));

  CGAL::Random random(43);
  for(int i=0; i<200; ++i)
    v.push_back(Epeck::Point_3(FT(random.get_int(-50, 50)) / random.get_int(1, 30),
                               FT(random.get_int(-50, 50)) / random.get_int(1, 30),
                               FT(random.get_int(-50, 50)) / random.get_int(1, 30)));

  std::vector<Epick::Point_3> w;
  for(const Epeck::Point_3& p : v)
    w.push_back(Epick::Point_3(CGAL::to_double(p.x()), CGAL::to_double(p.y()), CGAL::to_double(p.z())));

  CGAL::hilbert_sort(v.begin(), v.end(), CGAL::Hilbert_sort_middle_policy());
  CGAL::hilbert_sort(w.begin(), w.end(), CGAL::Hilbert_sort_middle_policy());
  for(std::size_t i=0; i<w.size(); ++i)
    assert(CGAL_IA_FORCE_TO_DOUBLE(CGAL::to_double(v[i].x())) == CGAL_IA_FORCE_TO_DOUBLE(w[i].x()) &&
           CGAL_IA_FORCE_TO_DOUBLE(CGAL::to_double(v[i].y())) == CGAL_IA_FORCE_TO_DOUBLE(w[i].y()) &&
           CGAL_IA_FORCE_TO_DOUBLE(CGAL::to_double(v[i].z())) == CGAL_IA_FORCE_TO_DOUBLE(w[i].z()));
  std::cout << "OK." << std::endl;
}

// The adapter must compile with a base traits without Construct_bbox_2/3,
// and give the same order as sorting the points themselves.
void test_adapter_2()
{
  std::cout << "Testing 2D (middle policy) with Spatial_sort_traits_adapter_2... " << std::flush;
  typedef Minimal_traits_2::Point_2 Point;
  typedef std::pair<Point, int> Point_with_info;
  typedef CGAL::Spatial_sort_traits_adapter_2<Minimal_traits_2,
            CGAL::First_of_pair_property_map<Point_with_info> > Adapter;

  std::vector<Point> pts = { {0.,8.}, {8.,0.}, {2.,2.}, {3.,2.}, {0.,0.25}, {0.5,0.}, {8.,4.} };
  std::vector<Point_with_info> data;
  for(std::size_t i=0; i<pts.size(); ++i)
    data.push_back(std::make_pair(pts[i], int(i)));

  CGAL::hilbert_sort(pts.begin(), pts.end(), Minimal_traits_2(), CGAL::Hilbert_sort_middle_policy());
  CGAL::hilbert_sort(data.begin(), data.end(), Adapter(), CGAL::Hilbert_sort_middle_policy());
  for(std::size_t i=0; i<pts.size(); ++i)
    assert(data[i].first == pts[i]);
  std::cout << "OK." << std::endl;
}

void test_adapter_3()
{
  std::cout << "Testing 3D (middle policy) with Spatial_sort_traits_adapter_3... " << std::flush;
  typedef Minimal_traits_3::Point_3 Point;
  typedef std::pair<Point, int> Point_with_info;
  typedef CGAL::Spatial_sort_traits_adapter_3<Minimal_traits_3,
            CGAL::First_of_pair_property_map<Point_with_info> > Adapter;

  std::vector<Point> pts = { {0.,0.,8.}, {0.,8.,0.}, {8.,0.,0.}, {2.,2.,2.}, {3.,2.,2.}, {2.,3.,2.},
                             {0.25,0.5,0.75}, {4.,4.,4.}, {0.5,0.,0.5} };
  std::vector<Point_with_info> data;
  for(std::size_t i=0; i<pts.size(); ++i)
    data.push_back(std::make_pair(pts[i], int(i)));

  CGAL::hilbert_sort(pts.begin(), pts.end(), Minimal_traits_3(), CGAL::Hilbert_sort_middle_policy());
  CGAL::hilbert_sort(data.begin(), data.end(), Adapter(), CGAL::Hilbert_sort_middle_policy());
  for(std::size_t i=0; i<pts.size(); ++i)
    assert(data[i].first == pts[i]);
  std::cout << "OK." << std::endl;
}

int main()
{
  test_epeck_2();
  test_epeck_3();
  test_adapter_2();
  test_adapter_3();
  return 0;
}
