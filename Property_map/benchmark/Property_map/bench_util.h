// Shared code of the Property_container benchmarks.
//
// Three data structures are compared, each with four properties per element
// (a point of 3 doubles, an int, a double, a bool):
// - "new": CGAL::Property_container (CGAL/Property_container.h);
// - "experimental": CGAL::Properties::Experimental::Property_container, which
//   Orthtree used before switching to the new container; a frozen copy is in
//   Experimental_property_container.h, next to this file;
// - "Surface_mesh": the vertices of CGAL::Surface_mesh, which stores them in a
//   CGAL::Property_container too, so this column shows what the interface of
//   Surface_mesh adds. Its vertices have two more arrays: the connectivity and
//   the removal flags "v:removed".
//   Before Surface_mesh switched to Property_container, this column measured its
//   own container, CGAL/Surface_mesh/Properties.h, with the free lists in
//   Surface_mesh.h; the design document has those numbers.
//
// The programs print Markdown tables. Times are in milliseconds, the best of
// several runs, each run on a freshly built data structure.

#ifndef CGAL_PROPERTY_MAP_BENCH_UTIL_H
#define CGAL_PROPERTY_MAP_BENCH_UTIL_H

#include <CGAL/Property_container.h>
#include "Experimental_property_container.h"
#include <CGAL/Real_timer.h>
#include <CGAL/Simple_cartesian.h>
#include <CGAL/Surface_mesh.h>

#include <algorithm>
#include <array>
#include <cstdio>
#include <cstdlib>
#include <iostream>
#include <memory>
#include <numeric>
#include <random>
#include <string>
#include <vector>

namespace bench {

using Point = std::array<double, 3>;
using New = CGAL::Property_container<std::size_t>;
using Experimental = CGAL::Properties::Experimental::Property_container<std::size_t>;
using SM = CGAL::Surface_mesh<CGAL::Simple_cartesian<double>::Point_3>;
using V = SM::Vertex_index;

// value printed for a measurement that is not applicable, or skipped
constexpr double not_applicable = -1;
constexpr double skipped = -2;

// The experimental container scans for free slots. Runs whose estimated number
// of flag tests exceeds this bound would take minutes and are skipped; runs
// above `single_run_limit` are run once instead of `repeat` times.
constexpr double experimental_scan_limit = 2e11;
constexpr double single_run_limit = 1e10;

inline int repeat_for(double estimated_flag_tests, int repeat)
{
  return (estimated_flag_tests > single_run_limit) ? 1 : repeat;
}

inline std::size_t argument(int argc, char** argv, int i, std::size_t default_value)
{
  return (argc > i) ? std::strtoul(argv[i], nullptr, 10) : default_value;
}

// times `op()` after `setup()`, best of `repeat` runs
template <typename Setup, typename Op>
double best_of(int repeat, Setup setup, Op op)
{
  double best = 1e100;
  for(int r = 0; r < repeat; ++r) {
    auto state = setup();
    CGAL::Real_timer t;
    t.start();
    op(state);
    t.stop();
    best = (std::min)(best, t.time());
  }
  return best;
}

inline std::vector<std::size_t> random_subset(std::size_t n, std::size_t k, unsigned seed)
{
  std::vector<std::size_t> v(n);
  std::iota(v.begin(), v.end(), std::size_t(0));
  std::shuffle(v.begin(), v.end(), std::mt19937(seed));
  v.resize(k);
  return v;
}

inline std::string cell(double t)
{
  if(t == skipped)
    return "skipped";
  if(t < 0)
    return "n/a";
  char buf[32];
  const double ms = 1000 * t;
  std::snprintf(buf, sizeof(buf), ms >= 100 ? "%.0f" : "%.3g", ms);
  return buf;
}

// below the resolution of the timer, a ratio is meaningless
constexpr double resolution = 1e-5;

inline std::string ratio(double t, double t_new)
{
  if(t < 0 || t_new < resolution)
    return "";
  char buf[32];
  std::snprintf(buf, sizeof(buf), "%.1fx", t / t_new);
  return buf;
}

inline void table_header()
{
  std::cout << "| Operation | new [ms] | experimental [ms] | Surface_mesh [ms] | experimental / new | Surface_mesh / new |\n"
            << "|---|---:|---:|---:|---:|---:|\n";
}

inline void row(const std::string& what, double t_new, double t_exp, double t_sm)
{
  std::cout << "| " << what << " | " << cell(t_new) << " | " << cell(t_exp) << " | " << cell(t_sm)
            << " | " << ratio(t_exp, t_new) << " | " << ratio(t_sm, t_new) << " |" << std::endl;
}

// ---------------------------------------------------------------------------
// the three data structures, with four properties per element
// ---------------------------------------------------------------------------

struct New_elements
{
  New c;
  New::Handle<Point> p = c.add_property<Point>("point").value();
  New::Handle<int> i = c.add_property<int>("int").value();
  New::Handle<double> d = c.add_property<double>("double").value();
  New::Handle<bool> b = c.add_property<bool>("bool").value();

  std::size_t add(std::size_t k)
  {
    std::size_t v = c.emplace();
    p[v] = Point{ double(k), 0., 0. };
    i[v] = int(k);
    return v;
  }
  void remove(std::size_t v) { c.erase(v); }
  std::size_t size() const { return c.size(); }
  double sum() const
  {
    double s = 0;
    for(std::size_t v : c.indices())
      s += p[v][0] + i[v];
    return s;
  }
};

struct Experimental_elements
{
  Experimental c;
  Experimental::Array<Point>& p = c.add_property<Point>("point");
  Experimental::Array<int>& i = c.add_property<int>("int");
  Experimental::Array<double>& d = c.add_property<double>("double");
  Experimental::Array<bool>& b = c.add_property<bool>("bool");

  std::size_t add(std::size_t k)
  {
    std::size_t v = c.emplace();
    p[v] = Point{ double(k), 0., 0. };
    i[v] = int(k);
    return v;
  }
  void remove(std::size_t v) { c.erase(v); }
  std::size_t size() const { return c.size(); }
  double sum() const
  {
    double s = 0;
    const std::size_t n = c.capacity();
    for(std::size_t v = 0; v < n; ++v)
      if(!c.is_erased(v))
        s += p[v][0] + i[v];
    return s;
  }
};

struct SM_elements
{
  SM m;
  SM::Property_map<V, int> i = m.add_property_map<V, int>("v:int").first;
  SM::Property_map<V, double> d = m.add_property_map<V, double>("v:double").first;
  SM::Property_map<V, bool> b = m.add_property_map<V, bool>("v:bool").first;

  std::size_t add(std::size_t k)
  {
    V v = m.add_vertex(SM::Point(double(k), 0., 0.));
    i[v] = int(k);
    return std::size_t(v);
  }
  void remove(std::size_t v) { m.remove_vertex(V(v)); }
  std::size_t size() const { return m.number_of_vertices(); }
  double sum() const
  {
    double s = 0;
    for(V v : m.vertices())
      s += m.point(v).x() + i[v];
    return s;
  }
};

// a data structure with `n` elements, of which those in `removed` are removed
template <typename Elements>
struct Filled
{
  std::unique_ptr<Elements> e = std::make_unique<Elements>();
  Filled(std::size_t n, const std::vector<std::size_t>& removed)
  {
    for(std::size_t k = 0; k < n; ++k)
      e->add(k);
    for(std::size_t v : removed)
      e->remove(v);
  }
};

} // namespace bench

#endif // CGAL_PROPERTY_MAP_BENCH_UTIL_H
