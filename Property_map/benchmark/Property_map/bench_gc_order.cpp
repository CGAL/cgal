// Effect of the garbage collection order on later traversals.
//
// A triangulated grid, created in row-major order, so spatially sorted.
// Several rounds of: remove a percentage of the faces at random, and the edges
// and vertices left without face, collect garbage, then time a traversal of all
// faces that reads the points of their vertices.
//
// Three structures remove exactly the same faces, chosen by original face id:
// - a minimal halfedge structure on Property_container, laid out as Surface_mesh:
//   the edges own the removal state, the halfedges 2e and 2e+1 follow them with
//   `move_elements()`; with `KEEP_ORDER`,
// - the same with `FILL_FROM_END`,
// - Surface_mesh, which collects garbage with `KEEP_ORDER`, so this column shows
//   what its interface adds. Before Surface_mesh switched to Property_container,
//   its garbage collection filled holes from the end, and its traversals slowed
//   down from round to round, as with `FILL_FROM_END`.
//
// Under `KEEP_ORDER`, consecutive moves of halfedges are merged into runs.
//
// Usage: bench_gc_order [n = 1001 vertices per side] [rounds = 5] [percent = 10] [repeat = 5]

#include <CGAL/Property_container.h>
#include <CGAL/Simple_cartesian.h>
#include <CGAL/Surface_mesh.h>
#include <CGAL/boost/graph/Euler_operations.h>

#include <algorithm>
#include <array>
#include <chrono>
#include <cstdint>
#include <iomanip>
#include <iostream>
#include <limits>
#include <numeric>
#include <random>
#include <string>
#include <unordered_map>
#include <vector>

using Clock = std::chrono::steady_clock;
using Container = CGAL::Property_container<std::size_t>;
using u32 = std::uint32_t;
constexpr u32 null = (std::numeric_limits<u32>::max)();

struct Point { double x, y, z; };

volatile double sink = 0;

template <typename F>
double best_ms(int repeat, F f)
{
  double best = 1e300;
  for(int r = 0; r < repeat; ++r) {
    auto t0 = Clock::now();
    f();
    best = (std::min)(best, std::chrono::duration<double, std::milli>(Clock::now() - t0).count());
  }
  return best;
}

template <typename F>
double once_ms(F f)
{
  auto t0 = Clock::now();
  f();
  return std::chrono::duration<double, std::milli>(Clock::now() - t0).count();
}

// the triangles of the grid, as vertex indices, in row-major order
std::vector<std::array<u32, 3>> grid_triangles(u32 n)
{
  std::vector<std::array<u32, 3>> t;
  for(u32 j = 0; j + 1 < n; ++j)
    for(u32 i = 0; i + 1 < n; ++i) {
      u32 a = j * n + i, b = a + 1, c = a + n, d = c + 1;
      t.push_back({ a, b, d });
      t.push_back({ a, d, c });
    }
  return t;
}

// ---------------------------------------------------------------------------
// A minimal halfedge structure on Property_container, laid out as Surface_mesh:
// the edges own the removal state, the halfedges 2e and 2e+1 follow.
struct Mini_mesh
{
  Container vertices{ "v:removed" };
  Container edges{ "e:removed" };
  Container halfedges{ CGAL::Removal_tracking::OFF };
  Container faces{ "f:removed" };

  Container::Handle<Point> point = vertices.add_property<Point>("v:point").value();
  Container::Handle<u32> face_count = vertices.add_property<u32>("v:face_count", 0).value();
  Container::Handle<u32> next = halfedges.add_property<u32>("h:next", null).value();
  Container::Handle<u32> target = halfedges.add_property<u32>("h:target", null).value();
  Container::Handle<u32> hface = halfedges.add_property<u32>("h:face", null).value();
  Container::Handle<u32> fhalfedge = faces.add_property<u32>("f:halfedge", null).value();
  Container::Handle<u32> fid = faces.add_property<u32>("f:id", null).value();

  CGAL::Garbage_collection policy;

  Mini_mesh(u32 n, const std::vector<std::array<u32, 3>>& tris, CGAL::Garbage_collection p) : policy(p)
  {
    for(u32 j = 0; j < n; ++j)
      for(u32 i = 0; i < n; ++i)
        point[vertices.emplace()] = Point{ double(i), double(j), 0. };
    std::unordered_map<std::uint64_t, u32> edge_of; // (source, target) -> halfedge
    edge_of.reserve(tris.size() * 2);
    auto halfedge = [&](u32 s, u32 t) {
      auto it = edge_of.find((std::uint64_t(s) << 32) | t);
      if(it != edge_of.end())
        return it->second;
      std::size_t e = edges.emplace();
      halfedges.emplace_back();
      halfedges.emplace_back();
      u32 h = u32(2 * e);
      target[h] = t;
      target[h + 1] = s;
      edge_of[(std::uint64_t(s) << 32) | t] = h;
      edge_of[(std::uint64_t(t) << 32) | s] = h + 1;
      return h;
    };
    for(u32 k = 0; k < tris.size(); ++k) {
      const auto& t = tris[k];
      u32 f = u32(faces.emplace());
      fid[f] = k;
      u32 h[3];
      for(int i = 0; i < 3; ++i) {
        h[i] = halfedge(t[i], t[(i + 1) % 3]);
        hface[h[i]] = f;
        ++face_count[t[i]];
      }
      for(int i = 0; i < 3; ++i)
        next[h[i]] = h[(i + 1) % 3];
      fhalfedge[f] = h[0];
    }
  }

  void remove_face(u32 f)
  {
    u32 h = fhalfedge[f];
    for(int i = 0; i < 3; ++i, h = next[h]) {
      hface[h] = null;
      if(hface[h ^ 1] == null)
        edges.erase(h / 2);
      u32 v = target[h];
      if(--face_count[v] == 0)
        vertices.erase(v);
    }
    faces.erase(f);
  }

  void collect_garbage()
  {
    std::vector<std::size_t> vmap = vertices.collect_garbage(policy);
    std::vector<Container::Element_move> moves;
    std::vector<std::size_t> emap = edges.collect_garbage(
      [&](std::size_t from, std::size_t to) {
        // consecutive moves are merged into runs, as KEEP_ORDER produces them
        if(!moves.empty() && moves.back().from + moves.back().length == 2 * from &&
           moves.back().to + moves.back().length == 2 * to)
          moves.back().length += 2;
        else
          moves.push_back({ 2 * from, 2 * to, 2 });
      }, policy);
    halfedges.move_elements(moves, 2 * edges.num_indices());
    std::vector<std::size_t> fmap = faces.collect_garbage(policy);
    auto hmap = [&](u32 h) { return u32(2 * emap[h / 2] + (h & 1)); };
    for(std::size_t h = 0; h < halfedges.num_indices(); ++h) {
      if(next[h] != null && hface[h] != null)
        next[h] = hmap(next[h]);
      else
        next[h] = null; // border halfedges: not needed for this benchmark
      target[h] = u32(vmap[target[h]]);
      if(hface[h] != null)
        hface[h] = u32(fmap[hface[h]]);
    }
    for(std::size_t f = 0; f < faces.num_indices(); ++f)
      fhalfedge[f] = hmap(fhalfedge[f]);
  }

  double traverse() const
  {
    double s = 0;
    for(std::size_t f : faces.indices()) {
      u32 h = fhalfedge[f];
      for(int i = 0; i < 3; ++i, h = next[h]) {
        const Point& p = point[target[h]];
        s += p.x + p.y;
      }
    }
    return s;
  }

  std::size_t number_of_faces() const { return faces.size(); }
};

// ---------------------------------------------------------------------------
using K = CGAL::Simple_cartesian<double>;
using SM = CGAL::Surface_mesh<K::Point_3>;

struct SM_mesh
{
  SM m;
  SM::Property_map<SM::Face_index, u32> fid;

  SM_mesh(u32 n, const std::vector<std::array<u32, 3>>& tris)
  {
    fid = m.add_property_map<SM::Face_index, u32>("f:id", null).first;
    std::vector<SM::Vertex_index> v;
    for(u32 j = 0; j < n; ++j)
      for(u32 i = 0; i < n; ++i)
        v.push_back(m.add_vertex(K::Point_3(i, j, 0)));
    for(u32 k = 0; k < tris.size(); ++k)
      fid[m.add_face(v[tris[k][0]], v[tris[k][1]], v[tris[k][2]])] = k;
  }

  void remove_face(SM::Face_index f) { CGAL::Euler::remove_face(m.halfedge(f), m); }
  void collect_garbage() { m.collect_garbage(); }

  double traverse() const
  {
    double s = 0;
    for(SM::Face_index f : m.faces())
      for(SM::Halfedge_index h : CGAL::halfedges_around_face(m.halfedge(f), m)) {
        const K::Point_3& p = m.point(m.target(h));
        s += p.x() + p.y();
      }
    return s;
  }

  std::size_t number_of_faces() const { return m.number_of_faces(); }
};

// removes the faces whose original id is marked
void remove_marked(Mini_mesh& mm, const std::vector<char>& marked)
{
  std::vector<u32> fs;
  for(std::size_t f : mm.faces.indices())
    if(marked[mm.fid[f]])
      fs.push_back(u32(f));
  for(u32 f : fs)
    mm.remove_face(f);
}

void remove_marked(SM_mesh& s, const std::vector<char>& marked)
{
  std::vector<SM::Face_index> fs;
  for(SM::Face_index f : s.m.faces())
    if(marked[s.fid[f]])
      fs.push_back(f);
  for(SM::Face_index f : fs)
    s.remove_face(f);
}

int main(int argc, char** argv)
{
  auto arg = [&](int i, long d) { return argc > i ? std::stol(argv[i]) : d; };
  const u32 n = u32(arg(1, 1001));
  const int rounds = int(arg(2, 5));
  const int percent = int(arg(3, 10));
  const int repeat = int(arg(4, 5));

  const auto tris = grid_triangles(n);
  Mini_mesh keep(n, tris, CGAL::Garbage_collection::KEEP_ORDER);
  Mini_mesh fill(n, tris, CGAL::Garbage_collection::FILL_FROM_END);
  SM_mesh sm(n, tris);

  std::cout << "grid of " << n << " x " << n << " vertices, " << tris.size() << " triangles, "
            << rounds << " rounds of removing " << percent << "% of the faces, best of " << repeat << "\n\n";
  std::cout << "| Round | Faces | GC `KEEP_ORDER` [ms] | GC `FILL_FROM_END` [ms] | GC Surface_mesh [ms]"
            << " | Traversal `KEEP_ORDER` [ms] | Traversal `FILL_FROM_END` [ms] | Traversal Surface_mesh [ms] |\n"
            << "|---:|---:|---:|---:|---:|---:|---:|---:|\n";

  auto traversal_row = [&](int round, double gk, double gf, double gs) {
    double tk = best_ms(repeat, [&] { sink = sink + keep.traverse(); });
    double tf = best_ms(repeat, [&] { sink = sink + fill.traverse(); });
    double ts = best_ms(repeat, [&] { sink = sink + sm.traverse(); });
    std::cout << std::fixed << std::setprecision(1) << "| " << round << " | " << keep.number_of_faces() << " | ";
    if(round == 0)
      std::cout << " |  |  | ";
    else
      std::cout << gk << " | " << gf << " | " << gs << " | ";
    std::cout << tk << " | " << tf << " | " << ts << " |\n";
  };
  traversal_row(0, 0, 0, 0);

  std::vector<u32> alive(tris.size());
  std::iota(alive.begin(), alive.end(), u32(0));
  std::mt19937 rng(42);
  for(int r = 1; r <= rounds; ++r) {
    std::shuffle(alive.begin(), alive.end(), rng);
    const std::size_t k = alive.size() * percent / 100;
    std::vector<char> marked(tris.size(), 0);
    for(std::size_t i = 0; i < k; ++i)
      marked[alive[alive.size() - 1 - i]] = 1;
    alive.resize(alive.size() - k);

    remove_marked(keep, marked);
    remove_marked(fill, marked);
    remove_marked(sm, marked);
    double gk = once_ms([&] { keep.collect_garbage(); });
    double gf = once_ms([&] { fill.collect_garbage(); });
    double gs = once_ms([&] { sm.collect_garbage(); });

    const double a = keep.traverse(), b = fill.traverse(), c = sm.traverse();
    if(keep.number_of_faces() != alive.size() || fill.number_of_faces() != alive.size() ||
       sm.number_of_faces() != alive.size() || a != b || a != c) {
      std::cerr << "the three structures differ" << std::endl;
      return 1;
    }
    traversal_row(r, gk, gf, gs);
  }
  return 0;
}
