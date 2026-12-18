#include <CGAL/Index_base.h>
#include <CGAL/Property_container.h>

#include <boost/container_hash/hash.hpp>

#include <cassert>
#include <cstdint>
#include <iostream>
#include <set>
#include <type_traits>
#include <unordered_set>
#include <utility>
#include <vector>

struct Vertex_index : CGAL::Index_base<Vertex_index> { using Index_base::Index_base; };
struct Face_index : CGAL::Index_base<Face_index> { using Index_base::Index_base; };
struct Big_index : CGAL::Index_base<Big_index, std::size_t> { using Index_base::Index_base; };

namespace std {
  template <> struct hash<Vertex_index> : CGAL::Index_hash<Vertex_index> {};
}

// detects whether `a == b`, `a < b` and `a > b` compile
template <typename A, typename B, typename = void>
struct Equality_comparable : std::false_type {};
template <typename A, typename B>
struct Equality_comparable<A, B, std::void_t<decltype(std::declval<A>() == std::declval<B>())>> : std::true_type {};
template <typename A, typename B, typename = void>
struct Less_comparable : std::false_type {};
template <typename A, typename B>
struct Less_comparable<A, B, std::void_t<decltype(std::declval<A>() < std::declval<B>())>> : std::true_type {};
template <typename A, typename B, typename = void>
struct Greater_comparable : std::false_type {};
template <typename A, typename B>
struct Greater_comparable<A, B, std::void_t<decltype(std::declval<A>() > std::declval<B>())>> : std::true_type {};

static_assert(Equality_comparable<Vertex_index, Vertex_index>::value);
static_assert(Less_comparable<Vertex_index, Vertex_index>::value);
static_assert(!Equality_comparable<Vertex_index, Face_index>::value);
static_assert(!Less_comparable<Face_index, Vertex_index>::value);
static_assert(!Greater_comparable<Vertex_index, Face_index>::value);
// no comparison with an integer, nor with a type that converts to an integer
static_assert(!Equality_comparable<Vertex_index, int>::value);
static_assert(!Less_comparable<Vertex_index, std::size_t>::value);
static_assert(!Greater_comparable<Vertex_index, unsigned int>::value);
static_assert(!Equality_comparable<Vertex_index, Big_index>::value);
static_assert(!std::is_convertible_v<Face_index, Vertex_index>);
static_assert(!std::is_convertible_v<std::size_t, Vertex_index>); // the constructor is explicit
static_assert(sizeof(Vertex_index) == 4 && sizeof(Big_index) == sizeof(std::size_t));

void test_basics()
{
  Vertex_index invalid;
  assert(!invalid.is_valid());
  assert(invalid.idx() == Vertex_index::invalid_value);

  constexpr Vertex_index v(3);
  static_assert(v.is_valid() && v.idx() == 3 && v.id() == 3);
  std::uint32_t i = v; // implicit conversion
  assert(i == 3);

  Vertex_index w(3);
  assert(w == v && !(w != v) && !(w < v) && w <= v && w >= v);
  assert(++w == Vertex_index(4) && w > v);
  assert(w++ == Vertex_index(4) && w == Vertex_index(5));
  assert(--w == Vertex_index(4));
  assert(w-- == Vertex_index(4) && w == Vertex_index(3));
  w += 10;
  assert(w == Vertex_index(13));
  w += -3;
  assert(w == Vertex_index(10));
  w.reset();
  assert(!w.is_valid());

  // indexing a std::vector
  std::vector<int> values{ 10, 11, 12, 13 };
  assert(values[v] == 13);

  // comparison with an integer, through an explicit conversion
  assert(v.idx() == 3u && std::size_t(v) == 3u);

  Big_index b(std::size_t(1) << 40);
  assert(b.idx() == (std::size_t(1) << 40) && b.is_valid());
}

void test_hash_and_ordered_containers()
{
  std::unordered_set<Vertex_index> us;
  us.insert(Vertex_index(1));
  us.insert(Vertex_index(1));
  us.insert(Vertex_index(2));
  assert(us.size() == 2);

  assert(boost::hash<Face_index>()(Face_index(7)) == boost::hash<std::size_t>()(7));

  std::set<Face_index> s{ Face_index(5), Face_index(2), Face_index(9) };
  assert(*s.begin() == Face_index(2));
}

void test_with_container()
{
  CGAL::Property_container<Vertex_index> vertices;
  CGAL::Property_container<Face_index> faces;
  auto vp = vertices.add_property<int>("v:value", 0).value();
  auto fv = faces.add_property<Vertex_index>("f:vertex").value();
  assert(!fv[faces.emplace()].is_valid()); // the default value is an invalid index

  Vertex_index v0 = vertices.emplace();
  Vertex_index v1 = vertices.emplace();
  vp[v1] = 1;
  fv[Face_index(0)] = v1;
  vertices.erase(v0);
  auto map = vertices.collect_garbage();
  fv[Face_index(0)] = Vertex_index(map[fv[Face_index(0)]]);
  assert(fv[Face_index(0)] == Vertex_index(0) && vp[fv[Face_index(0)]] == 1);

  for(Vertex_index v : vertices.indices())
    assert(vp[v] == 1);
}

int main()
{
  test_basics();
  test_hash_and_ordered_containers();
  test_with_container();
  std::cout << "done" << std::endl;
  return 0;
}
