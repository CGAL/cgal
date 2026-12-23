// Tests the behavior of the property maps and of the removal and garbage
// collection of elements of `Surface_mesh`, as documented, so that a change of
// the underlying property container can be checked against it.
//
// Not tested on purpose, because it is not documented and may change:
// the order of the elements after garbage collection, the names of the built-in
// properties, adding a property with an existing name and another value type,
// the state of a moved-from mesh, and the names of the properties behind dynamic
// property maps.

#include <CGAL/Simple_cartesian.h>
#include <CGAL/Surface_mesh.h>
#include <CGAL/boost/graph/properties.h>

#include <algorithm>
#include <cassert>
#include <iostream>
#include <map>
#include <string>
#include <utility>
#include <vector>

using Kernel = CGAL::Simple_cartesian<double>;
using Point = Kernel::Point_3;
using Mesh = CGAL::Surface_mesh<Point>;
using V = Mesh::Vertex_index;
using H = Mesh::Halfedge_index;
using F = Mesh::Face_index;

// an n x n grid of vertices, two triangles per cell, with the properties "v:id"
// and "f:id" holding the index each element had when it was created
Mesh grid(int n)
{
  Mesh m;
  auto vid = m.add_property_map<V, int>("v:id", -1).first;
  auto fid = m.add_property_map<F, int>("f:id", -1).first;
  std::vector<V> v;
  for(int j = 0; j < n; ++j)
    for(int i = 0; i < n; ++i) {
      v.push_back(m.add_vertex(Point(i, j, 0)));
      vid[v.back()] = int(v.size()) - 1;
    }
  int k = 0;
  for(int j = 0; j + 1 < n; ++j)
    for(int i = 0; i + 1 < n; ++i) {
      V a = v[j * n + i], b = v[j * n + i + 1], c = v[(j + 1) * n + i], d = v[(j + 1) * n + i + 1];
      F f1 = m.add_face(a, b, d);
      F f2 = m.add_face(a, d, c);
      assert(f1 != Mesh::null_face() && f2 != Mesh::null_face());
      fid[f1] = k++;
      fid[f2] = k++;
    }
  return m;
}

template <typename I>
bool has_property_name(const Mesh& m, const std::string& name)
{
  std::vector<std::string> names = m.properties<I>();
  return std::find(names.begin(), names.end(), name) != names.end();
}

// the ids of the vertices of each face, by face id
std::map<int, std::vector<int>> face_vertex_ids(const Mesh& m)
{
  auto vid = m.property_map<V, int>("v:id").value();
  auto fid = m.property_map<F, int>("f:id").value();
  std::map<int, std::vector<int>> res;
  for(F f : m.faces()) {
    std::vector<int> ids;
    for(V v : CGAL::vertices_around_face(m.halfedge(f), m))
      ids.push_back(vid[v]);
    std::rotate(ids.begin(), std::min_element(ids.begin(), ids.end()), ids.end());
    res[fid[f]] = ids;
  }
  return res;
}

// the point of each vertex, by vertex id
std::map<int, Point> points_by_id(const Mesh& m)
{
  auto vid = m.property_map<V, int>("v:id").value();
  std::map<int, Point> res;
  for(V v : m.vertices())
    res[vid[v]] = m.point(v);
  return res;
}

void test_property_maps()
{
  Mesh m = grid(3);

  // add_property_map(): created once, then the existing map is returned
  auto [w, created] = m.add_property_map<V, double>("v:weight", 1.5);
  assert(created);
  auto [w2, created2] = m.add_property_map<V, double>("v:weight", 7.);
  assert(!created2);
  V v0 = *m.vertices().begin();
  assert(w[v0] == 1.5);
  w[v0] = 3.;
  assert(w2[v0] == 3.);
  put(w2, v0, 4.);
  assert(get(w, v0) == 4.);

  // property_map(): found with its value type only
  assert((m.property_map<V, double>("v:weight").has_value()));
  assert((!m.property_map<V, int>("v:weight").has_value()));
  assert((!m.property_map<V, double>("no such property").has_value()));
  assert((!m.property_map<F, double>("v:weight").has_value())); // another key type
  assert(has_property_name<V>(m, "v:weight"));

  // elements added later get the default value
  V nv = m.add_vertex(Point(9, 9, 9));
  assert(w[nv] == 1.5);

  // remove_property_map(): the name can be used again
  m.remove_property_map(w);
  assert((!m.property_map<V, double>("v:weight").has_value()));
  assert(!has_property_name<V>(m, "v:weight"));
  auto again = m.add_property_map<V, std::string>("v:weight", "x");
  assert(again.second && again.first[v0] == "x");
}

void test_removal_and_recycling()
{
  Mesh m = grid(3); // 9 vertices, 8 faces
  auto vid = m.property_map<V, int>("v:id").value();
  assert(m.number_of_vertices() == 9 && m.number_of_faces() == 8);
  assert(!m.has_garbage());

  // remove a face, then an isolated vertex
  F f0 = *m.faces().begin();
  m.remove_face(f0);
  assert(m.has_garbage() && m.is_removed(f0));
  assert(m.number_of_faces() == 7 && m.number_of_removed_faces() == 1);
  V iso = m.add_vertex(Point(5, 5, 5));
  vid[iso] = 100;
  m.remove_vertex(iso);
  assert(m.is_removed(iso) && m.number_of_removed_vertices() == 1);
  assert(m.is_valid());

  // recycling (the default): the slot of the removed vertex is reused,
  // and the new vertex gets the default values
  const auto nv = m.num_vertices();
  V r = m.add_vertex(Point(6, 6, 6));
  assert(m.num_vertices() == nv);
  assert(!m.is_removed(r));
  assert(vid[r] == -1);
  m.remove_vertex(r);

  // without recycling, new elements are always added
  m.set_recycle_garbage(false);
  V a = m.add_vertex(Point(7, 7, 7));
  assert(m.num_vertices() == nv + 1 && vid[a] == -1);
  assert(m.number_of_removed_vertices() == 1);
  m.set_recycle_garbage(true);
  assert(m.is_valid());
}

// removes the faces whose id is odd, and the vertices no longer used
void remove_some(Mesh& m)
{
  auto fid = m.property_map<F, int>("f:id").value();
  std::vector<F> to_remove;
  for(F f : m.faces())
    if(fid[f] % 2 == 1)
      to_remove.push_back(f);
  for(F f : to_remove)
    CGAL::Euler::remove_face(m.halfedge(f), m);
  std::vector<V> isolated;
  for(V v : m.vertices())
    if(m.is_isolated(v))
      isolated.push_back(v);
  for(V v : isolated)
    m.remove_vertex(v);
}

void test_garbage_collection()
{
  Mesh m = grid(5);
  auto names = m.add_property_map<V, std::string>("v:name", "").first;
  for(V v : m.vertices())
    names[v] = "n" + std::to_string(m.property_map<V, int>("v:id").value()[v]);

  remove_some(m);
  assert(m.has_garbage() && m.is_valid());
  const auto points = points_by_id(m);
  const auto faces = face_vertex_ids(m);
  const auto nv = m.number_of_vertices(), nf = m.number_of_faces(), ne = m.number_of_edges();

  m.collect_garbage();
  assert(!m.has_garbage() && m.is_valid());
  assert(m.number_of_vertices() == nv && m.num_vertices() == nv);
  assert(m.number_of_faces() == nf && m.num_faces() == nf);
  assert(m.number_of_edges() == ne && m.num_edges() == ne);
  assert(m.number_of_removed_vertices() == 0 && m.number_of_removed_faces() == 0);

  // properties and connectivity follow their elements
  assert(points_by_id(m) == points);
  assert(face_vertex_ids(m) == faces);
  auto vid = m.property_map<V, int>("v:id").value();
  for(V v : m.vertices())
    assert(names[v] == "n" + std::to_string(vid[v]));

  // the mesh can be used after the collection
  V x = m.add_vertex(Point(1, 2, 3));
  assert(vid[x] == -1 && names[x] == "");
  assert(m.is_valid());
}

// collect_garbage(visitor): undocumented, called with the maps from old to new indices
struct Record_visitor
{
  int calls = 0;
  std::map<std::size_t, std::size_t> v, h, f;

  template <typename VMap, typename HMap, typename FMap>
  void operator()(const VMap& vmap, const HMap& hmap, const FMap& fmap)
  {
    ++calls;
    for(std::size_t i = 0; i < old_v.size(); ++i)
      v[old_v[i]] = std::size_t(vmap[V(old_v[i])]);
    for(std::size_t i = 0; i < old_h.size(); ++i)
      h[old_h[i]] = std::size_t(hmap[H(old_h[i])]);
    for(std::size_t i = 0; i < old_f.size(); ++i)
      f[old_f[i]] = std::size_t(fmap[F(old_f[i])]);
  }

  std::vector<std::size_t> old_v, old_h, old_f; // indices of the elements that survive
};

void test_garbage_collection_visitor()
{
  Mesh m = grid(4);
  remove_some(m);

  Record_visitor visitor;
  std::map<std::size_t, Point> old_points;
  std::map<std::size_t, std::pair<std::size_t, std::size_t>> old_halfedge_ends; // source, target
  std::map<std::size_t, std::size_t> old_face_halfedge;
  for(V v : m.vertices()) {
    visitor.old_v.push_back(std::size_t(v));
    old_points[std::size_t(v)] = m.point(v);
  }
  for(H h : m.halfedges()) {
    visitor.old_h.push_back(std::size_t(h));
    old_halfedge_ends[std::size_t(h)] = { std::size_t(m.source(h)), std::size_t(m.target(h)) };
  }
  for(F f : m.faces()) {
    visitor.old_f.push_back(std::size_t(f));
    old_face_halfedge[std::size_t(f)] = std::size_t(m.halfedge(f));
  }

  m.collect_garbage(visitor);
  assert(visitor.calls == 1);
  assert(m.is_valid());

  for(const auto& [o, n] : visitor.v)
    assert(m.point(V(n)) == old_points[o]);
  for(const auto& [o, n] : visitor.h) {
    const auto& [s, t] = old_halfedge_ends[o];
    assert(std::size_t(m.source(H(n))) == visitor.v[s]);
    assert(std::size_t(m.target(H(n))) == visitor.v[t]);
  }
  for(const auto& [o, n] : visitor.f)
    assert(std::size_t(m.halfedge(F(n))) == visitor.h[old_face_halfedge[o]]);
}

void test_join()
{
  Mesh a = grid(3);
  auto acolor = a.add_property_map<V, int>("v:color", 42).first;
  Mesh b = grid(3);
  b.add_property_map<V, double>("v:only_in_b", 1.);
  auto bvid = b.property_map<V, int>("v:id").value();
  for(V v : b.vertices())
    bvid[v] += 1000;
  remove_some(b); // b has garbage

  const auto na = a.number_of_vertices(), nb = b.number_of_vertices();
  const auto fa = a.number_of_faces(), fb = b.number_of_faces();
  assert(a.join(b));
  assert(a.is_valid());
  assert(a.number_of_vertices() == na + nb);
  assert(a.number_of_faces() == fa + fb);

  // values of properties that exist in both are copied; the others get the default
  auto avid = a.property_map<V, int>("v:id").value();
  int from_b = 0;
  for(V v : a.vertices())
    if(avid[v] >= 1000) {
      ++from_b;
      assert(acolor[v] == 42);
    }
  assert(from_b == int(nb));
  assert((!a.property_map<V, double>("v:only_in_b").has_value()));
}

void test_copy_and_assign()
{
  Mesh m = grid(3);
  auto w = m.add_property_map<V, double>("v:weight", 2.).first;
  remove_some(m);

  // copy construction and operator=: deep copy of all properties
  Mesh copy(m);
  assert(copy.is_valid() && copy.number_of_vertices() == m.number_of_vertices());
  auto cw = copy.property_map<V, double>("v:weight");
  assert(cw.has_value());
  V v0 = *copy.vertices().begin();
  (*cw)[v0] = 99.;
  assert(w[v0] == 2.);

  Mesh assigned;
  assigned.add_property_map<V, int>("v:only_in_target", 0);
  assigned = m;
  assert((assigned.property_map<V, double>("v:weight").has_value()));
  assert(assigned.number_of_faces() == m.number_of_faces() && assigned.is_valid());

  // assign(): does not copy custom properties
  Mesh target;
  target.assign(m);
  assert(target.is_valid());
  assert(target.number_of_vertices() == m.number_of_vertices());
  assert(target.number_of_faces() == m.number_of_faces());
  assert((!target.property_map<V, double>("v:weight").has_value()));
  for(V v : m.vertices())
    assert(target.point(v) == m.point(v));

  // move: the moved-to mesh has the elements and the properties
  const auto n = m.number_of_vertices();
  Mesh moved(std::move(m));
  assert(moved.number_of_vertices() == n && moved.is_valid());
  assert((moved.property_map<V, double>("v:weight").has_value()));
  Mesh move_assigned;
  move_assigned = std::move(moved);
  assert(move_assigned.number_of_vertices() == n && move_assigned.is_valid());
  assert((move_assigned.property_map<V, double>("v:weight").has_value()));
}

void test_clear()
{
  Mesh m = grid(3);
  m.add_property_map<V, double>("v:weight", 2.);
  m.clear_without_removing_property_maps();
  assert(m.is_empty() && !m.has_garbage());
  assert((m.property_map<V, double>("v:weight").has_value()));

  m = grid(3);
  m.add_property_map<V, double>("v:weight", 2.);
  m.clear();
  assert(m.is_empty());
  assert((!m.property_map<V, double>("v:weight").has_value()));
  assert((!m.property_map<V, int>("v:id").has_value()));
}

void test_dynamic_property_maps()
{
  Mesh m = grid(3);
  const auto nprop = m.properties<V>().size();
  {
    auto d = get(CGAL::dynamic_vertex_property_t<int>(), m, 5);
    for(V v : m.vertices())
      assert(get(d, v) == 5);
    assert(m.properties<V>().size() == nprop + 1);

    // copies share the values; another dynamic map is independent
    auto d2 = d;
    V v0 = *m.vertices().begin();
    put(d, v0, 6);
    assert(get(d2, v0) == 6);
    auto e = get(CGAL::dynamic_vertex_property_t<int>(), m, 0);
    assert(get(e, v0) == 0);
    assert(m.properties<V>().size() == nprop + 2);

    // elements added while the map exists get the default value
    V nv = m.add_vertex(Point(9, 9, 9));
    assert(get(d, nv) == 5);
  }
  // the properties are removed with the last copy of the dynamic map
  assert(m.properties<V>().size() == nprop);

  auto fd = get(CGAL::dynamic_face_property_t<double>(), m, 0.5);
  for(F f : m.faces())
    assert(get(fd, f) == 0.5);

  // dynamic property maps of a const mesh
  const Mesh& cm = m;
  auto cd = get(CGAL::dynamic_vertex_property_t<int>(), cm, 3);
  for(V v : cm.vertices()) {
    assert(get(cd, v) == 3);
    put(cd, v, 4);
    assert(get(cd, v) == 4);
  }
  assert(m.properties<V>().size() == nprop);
}

int main()
{
  test_property_maps();
  test_removal_and_recycling();
  test_garbage_collection();
  test_garbage_collection_visitor();
  test_join();
  test_copy_and_assign();
  test_clear();
  test_dynamic_property_maps();
  std::cout << "done" << std::endl;
  return 0;
}
