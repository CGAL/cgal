// Checks that `build()`, `fast_build()`, and `efficient_build()`, both sequential and parallel,
// produce trees that give the same answers as a brute force computation for:
//   - all_intersected_primitives() (one tree traversal)
//   - first_intersection() with rays (AABB_ray_intersection)
//   - closest_point()
//   - all_pairs_of_intersecting_primitives() of a tree with itself (one tree traversal)
//   - all_pairs_of_intersecting_primitives() of two trees (two trees traversal)
// on inputs of various sizes (so that nodes with 2 and 3 primitives exist, and that
// the parallel code paths are used), including inputs with many duplicated primitives
// (degenerate splits).

#include <CGAL/Exact_predicates_inexact_constructions_kernel.h>
#include <CGAL/AABB_tree.h>
#include <CGAL/AABB_traits_3.h>
#include <CGAL/AABB_triangle_primitive_3.h>
#include <CGAL/AABB_traits_2.h>
#include <CGAL/AABB_triangle_primitive_2.h>
#include <CGAL/AABB_trees/intersection.h>
#include <CGAL/tags.h>

#ifdef CGAL_LINKED_WITH_TBB
#include <tbb/concurrent_vector.h>
#endif

#include <algorithm>
#include <cmath>
#include <cstdlib>
#include <iostream>
#include <iterator>
#include <optional>
#include <string>
#include <utility>
#include <vector>

using Kernel = CGAL::Exact_predicates_inexact_constructions_kernel;
using FT = Kernel::FT;
using Point_3 = Kernel::Point_3;
using Vector_3 = Kernel::Vector_3;
using Triangle_3 = Kernel::Triangle_3;
using Segment_3 = Kernel::Segment_3;
using Ray_3 = Kernel::Ray_3;

using Triangles = std::vector<Triangle_3>;
using Primitive_iterator = Triangles::const_iterator;
using Primitive = CGAL::AABB_triangle_primitive_3<Kernel, Primitive_iterator>;
using Traits = CGAL::AABB_traits_3<Kernel, Primitive>;
using Tree = CGAL::AABB_tree<Traits>;

using Id_pair = std::pair<std::size_t, std::size_t>;
using Primitive_pair = std::pair<Primitive_iterator, Primitive_iterator>;

// With a parallel traversal, the output iterator is used concurrently
#ifdef CGAL_LINKED_WITH_TBB
using Primitive_pairs = tbb::concurrent_vector<Primitive_pair>;
#else
using Primitive_pairs = std::vector<Primitive_pair>;
#endif

static int nb_failures = 0;

#define CHECK(cond, msg)                                                       \
  do {                                                                         \
    if(!(cond)) {                                                              \
      ++nb_failures;                                                           \
      std::cerr << "FAILURE (" << __LINE__ << "): " << msg << std::endl;       \
    }                                                                          \
  } while(false)

// ---------------------------------------------------------------------------
// Inputs
// ---------------------------------------------------------------------------

static double height(int i, int j)
{
  return 0.05 * ((i * 7 + j * 11) % 9);
}

// A height field of 2*nx*ny triangles
static Triangles make_grid(const int nx, const int ny, const Vector_3& t = Vector_3(0, 0, 0))
{
  auto point = [&](int i, int j) { return Point_3(i, j, height(i, j)) + t; };

  Triangles triangles;
  triangles.reserve(2 * nx * ny);
  for(int j = 0; j < ny; ++j)
    for(int i = 0; i < nx; ++i)
    {
      triangles.emplace_back(point(i, j), point(i + 1, j), point(i + 1, j + 1));
      triangles.emplace_back(point(i, j), point(i + 1, j + 1), point(i, j + 1));
    }
  return triangles;
}

// Many copies of a few triangles: all reference points share the same coordinates,
// which makes approximate median and SAH partitions degenerate.
static Triangles make_duplicates(const std::size_t nb_copies)
{
  const Triangle_3 t0(Point_3(0, 0, 0), Point_3(1, 0, 0), Point_3(0, 1, 0));
  const Triangle_3 t1(Point_3(5, 0, 0), Point_3(6, 0, 0), Point_3(5, 1, 0.5));
  const Triangle_3 t2(Point_3(0, 5, 1), Point_3(1, 5, 1), Point_3(0, 6, 1));

  Triangles triangles;
  for(std::size_t i = 0; i < nb_copies; ++i)
  {
    triangles.push_back(t0);
    if(i % 3 == 0) triangles.push_back(t1);
    if(i % 7 == 0) triangles.push_back(t2);
  }
  return triangles;
}

static CGAL::Bbox_3 bbox_of(const Triangles& triangles)
{
  CGAL::Bbox_3 bb;
  for(const Triangle_3& t : triangles)
    bb += t.bbox();
  return bb;
}

// Vertical segments, a few oblique segments, and segments missing the input
static std::vector<Segment_3> make_segment_queries(const Triangles& triangles)
{
  const CGAL::Bbox_3 bb = bbox_of(triangles);
  const double zmin = bb.zmin() - 1, zmax = bb.zmax() + 1;
  const int nx = static_cast<int>(std::ceil(bb.xmax() - bb.xmin()));
  const int ny = static_cast<int>(std::ceil(bb.ymax() - bb.ymin()));

  std::vector<Segment_3> queries;
  for(int j = 0; j <= ny; ++j)
    for(int i = 0; i <= nx; ++i)
    {
      const double x = bb.xmin() + i + 0.25, y = bb.ymin() + j + 0.37;
      queries.emplace_back(Point_3(x, y, zmin), Point_3(x, y, zmax));
    }

  queries.emplace_back(Point_3(bb.xmin() - 2, bb.ymin() - 2, zmin), Point_3(bb.xmin() - 2, bb.ymin() - 2, zmax));
  queries.emplace_back(Point_3(bb.xmax() + 2, bb.ymax() + 2, zmin), Point_3(bb.xmax() + 2, bb.ymax() + 2, zmax));
  queries.emplace_back(Point_3(bb.xmin() - 1, bb.ymin() + 0.5, 0.2), Point_3(bb.xmax() + 1, bb.ymax() - 0.5, 0.2));
  queries.emplace_back(Point_3(bb.xmin() + 0.5, bb.ymin() - 1, 0.3), Point_3(bb.xmax() - 0.5, bb.ymax() + 1, 0.3));
  return queries;
}

// Rays going down from above the input, slightly tilted
static std::vector<Ray_3> make_ray_queries(const Triangles& triangles)
{
  const CGAL::Bbox_3 bb = bbox_of(triangles);
  const int nx = static_cast<int>(std::ceil(bb.xmax() - bb.xmin()));
  const int ny = static_cast<int>(std::ceil(bb.ymax() - bb.ymin()));

  std::vector<Ray_3> queries;
  for(int j = 0; j <= ny; j += 2)
    for(int i = 0; i <= nx; i += 2)
    {
      const Point_3 source(bb.xmin() + i + 0.31, bb.ymin() + j + 0.13, bb.zmax() + 1);
      queries.emplace_back(source, Vector_3(0.05, -0.03, -1));
    }
  queries.emplace_back(Point_3(bb.xmin() - 5, bb.ymin() - 5, 0), Vector_3(-1, 0, 0)); // misses
  return queries;
}

static std::vector<Point_3> make_point_queries(const Triangles& triangles)
{
  const CGAL::Bbox_3 bb = bbox_of(triangles);
  std::vector<Point_3> queries;
  for(int k = 0; k < 50; ++k)
  {
    const double a = (k * 0.618034) - std::floor(k * 0.618034);
    const double b = (k * 0.414214) - std::floor(k * 0.414214);
    const double c = (k * 0.732051) - std::floor(k * 0.732051);
    queries.emplace_back(bb.xmin() - 1 + a * (bb.xmax() - bb.xmin() + 2),
                         bb.ymin() - 1 + b * (bb.ymax() - bb.ymin() + 2),
                         bb.zmin() - 1 + c * (bb.zmax() - bb.zmin() + 2));
  }
  return queries;
}

// ---------------------------------------------------------------------------
// Brute force references
// ---------------------------------------------------------------------------

template <typename TriangleRange, typename Query>
static std::vector<std::size_t> brute_force_intersected(const TriangleRange& triangles, const Query& query)
{
  std::vector<std::size_t> res;
  for(std::size_t i = 0; i < triangles.size(); ++i)
    if(CGAL::do_intersect(query, triangles[i]))
      res.push_back(i);
  return res;
}

static std::optional<FT> ray_distance(const Ray_3& ray, const Triangle_3& t)
{
  const auto inter = CGAL::intersection(ray, t);
  if(!inter)
    return std::nullopt;
  if(const Point_3* p = std::get_if<Point_3>(&*inter))
    return CGAL::squared_distance(ray.source(), *p);
  const Segment_3* s = std::get_if<Segment_3>(&*inter);
  return (std::min)(CGAL::squared_distance(ray.source(), s->source()),
                    CGAL::squared_distance(ray.source(), s->target()));
}

static std::vector<Id_pair> brute_force_pairs(const Triangles& triangles)
{
  std::vector<Id_pair> res;
  for(std::size_t i = 0; i < triangles.size(); ++i)
    for(std::size_t j = i + 1; j < triangles.size(); ++j)
      if(CGAL::do_overlap(triangles[i].bbox(), triangles[j].bbox()) &&
         CGAL::do_intersect(triangles[i], triangles[j]))
        res.emplace_back(i, j);
  return res;
}

static std::vector<Id_pair> brute_force_pairs(const Triangles& triangles_A, const Triangles& triangles_B)
{
  std::vector<Id_pair> res;
  for(std::size_t i = 0; i < triangles_A.size(); ++i)
    for(std::size_t j = 0; j < triangles_B.size(); ++j)
      if(CGAL::do_overlap(triangles_A[i].bbox(), triangles_B[j].bbox()) &&
         CGAL::do_intersect(triangles_A[i], triangles_B[j]))
        res.emplace_back(i, j);
  return res;
}

// ---------------------------------------------------------------------------
// Tests
// ---------------------------------------------------------------------------

enum class Build_method { DEFAULT, FAST, EFFICIENT };

static std::string name(Build_method m, bool parallel)
{
  std::string res = (m == Build_method::DEFAULT) ? "build" : (m == Build_method::FAST) ? "fast_build" : "efficient_build";
  return res + (parallel ? "<Parallel_tag>" : "<Sequential_tag>");
}

template <typename ConcurrencyTag>
static void build_tree(Tree& tree, Build_method m)
{
  switch(m)
  {
    case Build_method::DEFAULT:   tree.build<ConcurrencyTag>(); break;
    case Build_method::FAST:      tree.fast_build<ConcurrencyTag>(); break;
    case Build_method::EFFICIENT: tree.efficient_build<ConcurrencyTag>(); break;
  }
}

// Brute force answers, computed once per input
struct Reference
{
  Triangles other_triangles;
  std::vector<Segment_3> segments;
  std::vector<std::vector<std::size_t>> intersected; // per segment
  std::vector<Ray_3> rays;
  std::vector<std::optional<FT>> first_hit;          // per ray
  std::vector<Point_3> points;
  std::vector<FT> closest;                           // per point
  std::vector<Id_pair> self_pairs;
  std::vector<Id_pair> two_trees_pairs;

  explicit Reference(const Triangles& triangles)
  {
    const Vector_3 v(0.5, 0.3, 0.01);
    for(const Triangle_3& t : triangles)
      other_triangles.emplace_back(t[0] + v, t[1] + v, t[2] + v);

    segments = make_segment_queries(triangles);
    for(const Segment_3& q : segments)
      intersected.push_back(brute_force_intersected(triangles, q));

    rays = make_ray_queries(triangles);
    for(const Ray_3& r : rays)
    {
      std::optional<FT> ref;
      for(const Triangle_3& t : triangles)
        if(std::optional<FT> d = ray_distance(r, t))
          if(!ref || *d < *ref)
            ref = d;
      first_hit.push_back(ref);
    }

    points = make_point_queries(triangles);
    for(const Point_3& p : points)
    {
      FT ref = CGAL::squared_distance(p, triangles[0]);
      for(const Triangle_3& t : triangles)
        ref = (std::min)(ref, CGAL::squared_distance(p, t));
      closest.push_back(ref);
    }

    self_pairs = brute_force_pairs(triangles);
    two_trees_pairs = brute_force_pairs(triangles, other_triangles);
  }
};

template <typename ConcurrencyTag>
static void test_tree(const Triangles& triangles,
                      const Reference& ref,
                      Build_method m,
                      const std::string& input_name)
{
  const Triangles& other_triangles = ref.other_triangles;
  const std::vector<Id_pair>& ref_self_pairs = ref.self_pairs;
  const std::vector<Id_pair>& ref_two_trees_pairs = ref.two_trees_pairs;

  const std::string tag = input_name + " / " + name(m, ConcurrencyTag::is_parallel);
  auto id = [&](Primitive_iterator it) { return static_cast<std::size_t>(it - triangles.cbegin()); };

  Tree tree(triangles.cbegin(), triangles.cend());
  build_tree<ConcurrencyTag>(tree, m);
  CHECK(tree.size() == triangles.size(), tag << ": wrong size");

  // Determinism: building twice gives the same answers in the same order
  {
    Tree tree_bis(triangles.cbegin(), triangles.cend());
    build_tree<ConcurrencyTag>(tree_bis, m);
    std::vector<Primitive_iterator> a, b;
    const Segment_3 s(Point_3(-1, 0.5, 0.2), Point_3(1000, 1000, 0.3));
    tree.all_intersected_primitives(s, std::back_inserter(a));
    tree_bis.all_intersected_primitives(s, std::back_inserter(b));
    CHECK(a == b, tag << ": two builds of the same input give different trees");
  }

  // all_intersected_primitives()
  for(std::size_t qi = 0; qi < ref.segments.size(); ++qi)
  {
    const Segment_3& q = ref.segments[qi];
    std::vector<Primitive_iterator> its;
    tree.all_intersected_primitives(q, std::back_inserter(its));
    std::vector<std::size_t> ids;
    for(Primitive_iterator it : its)
      ids.push_back(id(it));
    std::sort(ids.begin(), ids.end());
    CHECK(ids == ref.intersected[qi], tag << ": all_intersected_primitives(" << q << ")");
    CHECK(tree.do_intersect(q) == !ids.empty(), tag << ": do_intersect(" << q << ")");
    CHECK(tree.number_of_intersected_primitives(q) == ids.size(), tag << ": number_of_intersected_primitives(" << q << ")");
  }

  // first_intersection() (uses AABB_ray_intersection)
  for(std::size_t ri = 0; ri < ref.rays.size(); ++ri)
  {
    const Ray_3& r = ref.rays[ri];
    const std::optional<FT>& first_hit = ref.first_hit[ri];
    const auto res = tree.first_intersection(r);
    CHECK(bool(res) == bool(first_hit), tag << ": first_intersection(" << r << ") existence");
    if(res && first_hit)
    {
      const FT d = *ray_distance(r, *res->second);
      CHECK(d == *first_hit, tag << ": first_intersection(" << r << ") is not the first one (" << d << " vs " << *first_hit << ")");
    }
  }

  // closest_point()
  for(std::size_t pi = 0; pi < ref.points.size(); ++pi)
  {
    const Point_3& p = ref.points[pi];
    const FT closest = ref.closest[pi];
    const FT d = CGAL::squared_distance(p, tree.closest_point(p));
    CHECK(std::abs(CGAL::to_double(d - closest)) <= 1e-9 * (1 + CGAL::to_double(closest)),
          tag << ": closest_point(" << p << ") (" << d << " vs " << closest << ")");
  }

  // Self intersection (one tree traversal)
  {
    Primitive_pairs its;
    CGAL::AABB_trees::all_pairs_of_intersecting_primitives<ConcurrencyTag>(tree, std::back_inserter(its));
    std::vector<Id_pair> pairs;
    for(const auto& p : its)
      pairs.emplace_back((std::min)(id(p.first), id(p.second)), (std::max)(id(p.first), id(p.second)));
    std::sort(pairs.begin(), pairs.end());
    CHECK(std::adjacent_find(pairs.begin(), pairs.end()) == pairs.end(), tag << ": self intersection reports duplicated pairs");
    CHECK(pairs == ref_self_pairs, tag << ": self intersection (" << pairs.size() << " pairs vs " << ref_self_pairs.size() << ")");
  }

  // Two trees traversal
  {
    auto other_id = [&](Primitive_iterator it) { return static_cast<std::size_t>(it - other_triangles.cbegin()); };
    Tree other(other_triangles.cbegin(), other_triangles.cend());
    build_tree<ConcurrencyTag>(other, m);

    Primitive_pairs its;
    CGAL::AABB_trees::all_pairs_of_intersecting_primitives(tree, other, std::back_inserter(its),
                                                           CGAL::parameters::concurrency_tag(ConcurrencyTag()));
    std::vector<Id_pair> pairs;
    for(const auto& p : its)
      pairs.emplace_back(id(p.first), other_id(p.second));
    std::sort(pairs.begin(), pairs.end());
    CHECK(pairs == ref_two_trees_pairs, tag << ": two trees intersection (" << pairs.size() << " pairs vs " << ref_two_trees_pairs.size() << ")");

    CHECK(CGAL::AABB_trees::do_intersect(tree, other) == !ref_two_trees_pairs.empty(), tag << ": two trees do_intersect");
  }
}

static void test_input(const Triangles& triangles, const std::string& input_name)
{
  std::cout << "Testing " << input_name << " (" << triangles.size() << " triangles)" << std::endl;

  const Reference ref(triangles);

  for(Build_method m : { Build_method::DEFAULT, Build_method::FAST, Build_method::EFFICIENT })
  {
    test_tree<CGAL::Sequential_tag>(triangles, ref, m, input_name);
    test_tree<CGAL::Parallel_if_available_tag>(triangles, ref, m, input_name);
  }
}

// 2D: AABB_traits_2 has its own split functors
template <typename ConcurrencyTag>
static void test_2D(const int nx, const int ny)
{
  using Point_2 = Kernel::Point_2;
  using Triangle_2 = Kernel::Triangle_2;
  using Segment_2 = Kernel::Segment_2;
  using Triangles_2 = std::vector<Triangle_2>;
  using Primitive_2 = CGAL::AABB_triangle_primitive_2<Kernel, Triangles_2::const_iterator>;
  using Tree_2 = CGAL::AABB_tree<CGAL::AABB_traits_2<Kernel, Primitive_2>>;

  Triangles_2 triangles;
  for(int j = 0; j < ny; ++j)
    for(int i = 0; i < nx; ++i)
    {
      triangles.emplace_back(Point_2(i, j), Point_2(i + 1, j), Point_2(i + 1, j + 1));
      triangles.emplace_back(Point_2(i, j), Point_2(i + 1, j + 1), Point_2(i, j + 1));
    }
  // a few duplicates to have degenerate partitions
  for(int k = 0; k < 200; ++k)
    triangles.emplace_back(Point_2(0, 0), Point_2(0.5, 0), Point_2(0, 0.5));

  std::vector<Segment_2> queries;
  for(int k = 0; k <= nx; ++k)
    queries.emplace_back(Point_2(k + 0.3, -1), Point_2(k * 0.7 + 0.1, ny + 1));
  queries.emplace_back(Point_2(-1, 0.25), Point_2(nx + 1, 0.25));

  for(Build_method m : { Build_method::DEFAULT, Build_method::FAST, Build_method::EFFICIENT })
  {
    const std::string tag = "2D grid / " + name(m, ConcurrencyTag::is_parallel);
    Tree_2 tree(triangles.cbegin(), triangles.cend());
    switch(m)
    {
      case Build_method::DEFAULT:   tree.template build<ConcurrencyTag>(); break;
      case Build_method::FAST:      tree.template fast_build<ConcurrencyTag>(); break;
      case Build_method::EFFICIENT: tree.template efficient_build<ConcurrencyTag>(); break;
    }

    for(const Segment_2& q : queries)
    {
      std::vector<Triangles_2::const_iterator> its;
      tree.all_intersected_primitives(q, std::back_inserter(its));
      std::vector<std::size_t> ids;
      for(auto it : its)
        ids.push_back(static_cast<std::size_t>(it - triangles.cbegin()));
      std::sort(ids.begin(), ids.end());
      CHECK(ids == brute_force_intersected(triangles, q), tag << ": all_intersected_primitives(" << q << ")");
    }
  }
}

int main()
{
  std::cout << "Testing 2D" << std::endl;
  test_2D<CGAL::Sequential_tag>(47, 41);
  test_2D<CGAL::Parallel_if_available_tag>(47, 41);

  // Very small inputs (root with 2, 3, 4, 5 primitives)
  for(int n : { 1, 2 })
    for(int m : { 1, 2 })
      test_input(make_grid(n, m), "grid " + std::to_string(n) + "x" + std::to_string(m));
  {
    Triangles t = make_grid(1, 2);
    t.pop_back();
    test_input(t, "3 triangles");
    Triangles t5 = make_grid(1, 3);
    t5.pop_back();
    test_input(t5, "5 triangles");
  }

  // Sizes that are not powers of 2 (many nodes with 3 primitives)
  test_input(make_grid(30, 25), "grid 30x25");
  test_input(make_grid(17, 13), "grid 17x13");

  // Degenerate partitions
  test_input(make_duplicates(700), "duplicates");

  // Larger than the parallel grain size (3000), to use the parallel code paths
  test_input(make_grid(61, 53), "grid 61x53");

  if(nb_failures != 0)
  {
    std::cerr << nb_failures << " failure(s)" << std::endl;
    return EXIT_FAILURE;
  }

  std::cout << "OK" << std::endl;
  return EXIT_SUCCESS;
}
