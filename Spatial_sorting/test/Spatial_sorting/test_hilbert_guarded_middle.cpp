// Tests of Hilbert_sort_guarded_middle_policy:
// - on well distributed points, it gives exactly the order of the middle policy;
// - on points that make the splits at the middle unbalanced at every level (a dense
//   cluster and a geometric sequence of points towards it), it switches to the
//   median policy, and still gives a permutation of the input;
// - it works with an exact-construction kernel, with traits that model only
//   SpatialSortingTraits_2/3, through spatial_sort(), and on the sphere.

#include <CGAL/Exact_predicates_exact_constructions_kernel.h>
#include <CGAL/Exact_predicates_inexact_constructions_kernel.h>
#include <CGAL/hilbert_sort.h>
#include <CGAL/spatial_sort.h>
#include <CGAL/spatial_sort_on_sphere.h>
#include <CGAL/Random.h>
#include <CGAL/Projection_traits_xy_3.h>
#include <CGAL/Spatial_sorting/internal/fast_hilbert_sort_policy.h>

#include <algorithm>
#include <array>
#include <cassert>
#include <cmath>
#include <iostream>
#include <vector>

typedef CGAL::Exact_predicates_inexact_constructions_kernel Epick;
typedef CGAL::Exact_predicates_exact_constructions_kernel   Epeck;

template <class Point>
bool same_points(std::vector<Point> a, std::vector<Point> b)
{
  std::sort(a.begin(), a.end());
  std::sort(b.begin(), b.end());
  return a == b;
}

// a cluster of n - chain points in [0, 2^-(chain+1)]^D, and the points (t, ..., t)
// with t = 0.75 * 2^-k for k < chain: each split at the middle separates one of
// them from all the other points
template <class Point, int D>
std::vector<Point> chain_input(int n, int chain, CGAL::Random& rnd)
{
  std::vector<Point> v;
  const double c = std::ldexp(1., -chain - 1);
  for(int i = 0; i < n - chain; ++i) {
    std::array<double, 3> a = { rnd.get_double(0, c), rnd.get_double(0, c), rnd.get_double(0, c) };
    if constexpr(D == 2) v.push_back(Point(a[0], a[1]));
    else                 v.push_back(Point(a[0], a[1], a[2]));
  }
  for(int k = 0; k < chain; ++k) {
    const double t = std::ldexp(0.75, -k);
    if constexpr(D == 2) v.push_back(Point(t, t));
    else                 v.push_back(Point(t, t, t));
  }
  return v;
}

template <class Point, int D>
std::vector<Point> random_input(int n, CGAL::Random& rnd)
{
  std::vector<Point> v;
  for(int i = 0; i < n; ++i) {
    if constexpr(D == 2) v.push_back(Point(rnd.get_double(), rnd.get_double()));
    else                 v.push_back(Point(rnd.get_double(), rnd.get_double(), rnd.get_double()));
  }
  return v;
}

template <class Kernel, int D>
void test(const char* name, int n_random, int n_chain, int chain)
{
  typedef std::conditional_t<D == 2, typename Kernel::Point_2, typename Kernel::Point_3> Point;
  CGAL::Random rnd(42);

  std::cout << "Testing " << name << ", well distributed points... " << std::flush;
  const std::vector<Point> regular = random_input<Point, D>(n_random, rnd);
  std::vector<Point> a = regular, b = regular;
  CGAL::hilbert_sort(a.begin(), a.end(), Kernel(), CGAL::Hilbert_sort_middle_policy());
  CGAL::hilbert_sort(b.begin(), b.end(), Kernel(), CGAL::Hilbert_sort_guarded_middle_policy());
  assert(a == b);
  a = regular; b = regular;
  CGAL::spatial_sort(a.begin(), a.end(), Kernel(), CGAL::Hilbert_sort_middle_policy());
  CGAL::spatial_sort(b.begin(), b.end(), Kernel(), CGAL::Hilbert_sort_guarded_middle_policy());
  assert(a == b);
  std::cout << "same order as the middle policy." << std::endl;

  std::cout << "Testing " << name << ", unbalanced splits... " << std::flush;
  const std::vector<Point> adversary = chain_input<Point, D>(n_chain, chain, rnd);
  a = adversary; b = adversary;
  CGAL::hilbert_sort(a.begin(), a.end(), Kernel(), CGAL::Hilbert_sort_middle_policy());
  CGAL::hilbert_sort(b.begin(), b.end(), Kernel(), CGAL::Hilbert_sort_guarded_middle_policy());
  assert(same_points(b, adversary));
  assert(a != b); // the median policy took over
  b = adversary;
  CGAL::spatial_sort(b.begin(), b.end(), Kernel(), CGAL::Hilbert_sort_guarded_middle_policy());
  assert(same_points(b, adversary));
  std::cout << "OK." << std::endl;
}

// Minimal models of SpatialSortingTraits_2/3: the fallback uses Less_x_2 etc.,
// which the middle policy does not.
struct Minimal_traits_2
{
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

struct Minimal_traits_3
{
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

void test_minimal_traits()
{
  std::cout << "Testing minimal traits, unbalanced splits... " << std::flush;
  std::vector<Minimal_traits_2::Point_2> v2;
  std::vector<Minimal_traits_3::Point_3> v3;
  for(int i = 0; i < 200; ++i) { v2.push_back({ 1e-30 * i, 0. }); v3.push_back({ 1e-30 * i, 0., 0. }); }
  for(int k = 0; k < 100; ++k) {
    const double t = std::ldexp(0.75, -k);
    v2.push_back({ t, t });
    v3.push_back({ t, t, t });
  }
  std::vector<Minimal_traits_2::Point_2> w2 = v2;
  std::vector<Minimal_traits_3::Point_3> w3 = v3;
  CGAL::hilbert_sort(w2.begin(), w2.end(), Minimal_traits_2(), CGAL::Hilbert_sort_guarded_middle_policy());
  CGAL::hilbert_sort(w3.begin(), w3.end(), Minimal_traits_3(), CGAL::Hilbert_sort_guarded_middle_policy());
  assert(same_points(v2, w2) && same_points(v3, w3));
  std::cout << "OK." << std::endl;
}

void test_sphere()
{
  std::cout << "Testing the sphere, well distributed points... " << std::flush;
  CGAL::Random rnd(7);
  std::vector<Epick::Point_3> v;
  for(int i = 0; i < 20000; ++i) {
    const double z = rnd.get_double(-1, 1), a = rnd.get_double(0, 6.283185307179586), r = std::sqrt(1 - z * z);
    v.push_back(Epick::Point_3(r * std::cos(a), r * std::sin(a), z));
  }
  std::vector<Epick::Point_3> a = v, b = v;
  CGAL::spatial_sort_on_sphere(a.begin(), a.end(), CGAL::Hilbert_sort_middle_policy());
  CGAL::spatial_sort_on_sphere(b.begin(), b.end(), CGAL::Hilbert_sort_guarded_middle_policy());
  assert(a == b);
  std::cout << "same order as the middle policy." << std::endl;
}

// the policy chosen by internal::Fast_hilbert_sort_policy_2/3
static_assert(std::is_same_v<CGAL::internal::Fast_hilbert_sort_policy_2<Epick>,
                             CGAL::Hilbert_sort_guarded_middle_policy>);
static_assert(std::is_same_v<CGAL::internal::Fast_hilbert_sort_policy_3<Epeck>,
                             CGAL::Hilbert_sort_guarded_middle_policy>);
static_assert(std::is_same_v<CGAL::internal::Fast_hilbert_sort_policy_3<Epick, CGAL::Parallel_tag>,
                             CGAL::Hilbert_sort_median_policy>);
// no Compute_x_2
static_assert(std::is_same_v<CGAL::internal::Fast_hilbert_sort_policy_2<CGAL::Projection_traits_xy_3<Epick> >,
                             CGAL::Hilbert_sort_median_policy>);
static_assert(std::is_same_v<CGAL::internal::Fast_hilbert_sort_policy_2<Minimal_traits_2>,
                             CGAL::Hilbert_sort_guarded_middle_policy>);
static_assert(std::is_same_v<CGAL::internal::Fast_hilbert_sort_policy_3<Minimal_traits_3>,
                             CGAL::Hilbert_sort_guarded_middle_policy>);

int main()
{
  test<Epick, 2>("2D, Epick", 100000, 20000, 500);
  test<Epick, 3>("3D, Epick", 100000, 20000, 500);
  test<Epeck, 2>("2D, Epeck", 5000, 2000, 200);
  test<Epeck, 3>("3D, Epeck", 5000, 2000, 200);
  test_minimal_traits();
  test_sphere();

  // the overloads without kernel
  std::vector<Epick::Point_2> v = random_input<Epick::Point_2, 2>(1000, CGAL::get_default_random());
  CGAL::spatial_sort(v.begin(), v.end(), CGAL::Hilbert_sort_guarded_middle_policy());
  CGAL::hilbert_sort(v.begin(), v.end(), CGAL::Hilbert_sort_guarded_middle_policy());
  std::cout << "done" << std::endl;
  return 0;
}
