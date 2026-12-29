#include <CGAL/Property_container.h>

#include <cassert>
#include <cstdint>
#include <iostream>
#include <string>
#include <vector>

// An index type like the ones of Surface_mesh: explicit construction,
// conversion to an integer, 32 bits.
struct My_index
{
  using size_type = std::uint32_t;
  My_index() = default;
  explicit My_index(std::size_t i) : m_i(static_cast<size_type>(i)) {}
  operator size_type() const { return m_i; }
  size_type m_i = (std::numeric_limits<size_type>::max)();
};

using Container = CGAL::Property_container<std::size_t>;

void test_properties()
{
  Container c;
  auto [ints, created] = c.get_or_add_property<int>("ints", 5);
  assert(created && ints);
  auto [ints2, created2] = c.get_or_add_property<int>("ints", 7);
  assert(!created2 && ints2 == ints);

  // a name is unique: no second property with another type
  auto [d, created3] = c.get_or_add_property<double>("ints");
  assert(!created3 && !d);
  assert(!c.add_property<double>("ints"));
  assert(!c.add_property<int>("ints"));

  assert(c.get_property<int>("ints").has_value());
  assert(!c.get_property<double>("ints").has_value());
  assert(!c.get_property<int>("nope").has_value());
  assert(c.property_type("ints") == typeid(int));
  assert(c.property_type("nope") == typeid(void));

  auto strings = c.add_property<std::string>("strings", "x").value();
  assert(c.number_of_properties() == 3);

  std::size_t i = c.emplace();
  assert(ints[i] == 5 && strings[i] == "x");

  // a property added later gets the default value for existing elements
  auto bools = c.add_property<bool>("bools", true).value();
  assert(bools[i]);
  bools[i] = false;
  put(bools, i, true);
  assert(get(bools, i));

  assert(strings.name() == "strings");
  assert(c.remove_property(strings));
  assert(!strings);
  assert(!c.property_exists("strings"));
  assert(c.remove_property("bools"));
  assert(!c.remove_property("bools"));
  assert(c.number_of_properties() == 2);
}

void test_erase_and_reuse()
{
  Container c;
  auto v = c.add_property<int>("v", -1).value();
  for(int k = 0; k < 10; ++k)
    v[c.emplace()] = k;
  assert(c.size() == 10 && c.num_indices() == 10);

  c.erase(3);
  c.erase(7);
  assert(c.size() == 8 && c.num_indices() == 10);
  assert(c.is_removed(3) && c.is_removed(7) && c.has_garbage());
  assert(v[3] == 3); // lazy: values are kept until reuse

  // LIFO reuse, values reset
  std::size_t a = c.emplace();
  std::size_t b = c.emplace();
  assert(a == 7 && b == 3);
  assert(v[a] == -1 && v[b] == -1);
  assert(c.size() == 10 && c.num_indices() == 10 && !c.has_garbage());

  // no recycling
  c.erase(0);
  c.set_recycle_garbage(false);
  assert(c.emplace() == 10);
  c.set_recycle_garbage(true);
  assert(c.emplace() == 0);

  std::size_t count = 0;
  for(std::size_t i : c.indices()) {
    assert(!c.is_removed(i));
    ++count;
  }
  assert(count == c.size());
}

void test_groups()
{
  Container c;
  auto v = c.add_property<int>("v", 0).value();
  std::size_t g0 = c.emplace_group(8);
  std::size_t g1 = c.emplace_group(8);
  std::size_t s = c.emplace();
  assert(g0 == 0 && g1 == 8 && s == 16);
  for(std::size_t i = g1; i < g1 + 8; ++i)
    v[i] = 1;

  c.erase_group(g1, 8);
  assert(c.size() == 9);
  // a single element does not take a slot of the free group
  assert(c.emplace() == 17);
  // a group of another size does not either
  assert(c.emplace_group(4) == 18);
  // a group of the same size does
  assert(c.emplace_group(8) == g1);
  for(std::size_t i = g1; i < g1 + 8; ++i)
    assert(v[i] == 0);
}

void test_garbage_collection()
{
  Container c;
  auto v = c.add_property<int>("v", -1).value();
  auto b = c.add_property<bool>("b", false).value();
  for(int k = 0; k < 10; ++k) {
    std::size_t i = c.emplace();
    v[i] = k;
    b[i] = (k % 2 == 0);
  }
  c.erase(0);
  c.erase(4);
  c.erase(5);
  c.erase(9);

  std::vector<std::pair<std::size_t, std::size_t>> moved;
  auto map = c.collect_garbage([&](std::size_t o, std::size_t n) { moved.emplace_back(o, n); });

  assert(map.size() == 10);
  assert(map[0] == Container::removed_index && map[4] == Container::removed_index);
  assert(map[1] == 0 && map[3] == 2 && map[6] == 3 && map[8] == 5);
  assert(c.size() == 6 && c.num_indices() == 6 && !c.has_garbage());

  // stable: the order is preserved
  const int expected[] = { 1, 2, 3, 6, 7, 8 };
  for(std::size_t i = 0; i < 6; ++i) {
    assert(v[i] == expected[i]);
    assert(b[i] == (expected[i] % 2 == 0));
  }
  assert(moved.size() == 6 && moved.front() == std::make_pair(std::size_t(1), std::size_t(0)));

  // free lists were cleared
  assert(c.emplace() == 6);

  // groups stay contiguous
  Container g;
  auto w = g.add_property<int>("w", 0).value();
  std::size_t g0 = g.emplace_group(4);
  std::size_t g1 = g.emplace_group(4);
  std::size_t g2 = g.emplace_group(4);
  for(std::size_t i = 0; i < 4; ++i)
    w[g2 + i] = int(i);
  g.erase_group(g1, 4);
  g.erase(g0 + 1);
  auto gm = g.collect_garbage();
  assert(gm[g2] == 3 && gm[g2 + 3] == 6);
  for(std::size_t i = 0; i < 4; ++i)
    assert(w[3 + i] == int(i));

  // no garbage: identity
  auto id = g.collect_garbage();
  for(std::size_t i = 0; i < id.size(); ++i)
    assert(id[i] == i);
}

void test_capacity()
{
  Container c;
  c.reserve(100);
  assert(c.capacity() == 100);
  auto v = c.add_property<int>("v").value();
  assert(v.array().capacity() >= 100);
  int* data = v.array().data();
  for(int k = 0; k < 100; ++k)
    c.emplace();
  assert(v.array().data() == data); // no reallocation within capacity
  c.emplace();
  assert(c.capacity() == 200);
  auto w = c.add_property<double>("w").value();
  assert(w.array().capacity() >= 200 && w.num_indices() == 101);
  c.shrink_to_fit();
  assert(c.capacity() == 101);
  c.clear();
  assert(c.size() == 0 && c.number_of_properties() == 3);
}

void test_copy_move_append()
{
  Container c;
  auto v = c.add_property<int>("v", 0).value();
  for(int k = 0; k < 5; ++k)
    v[c.emplace()] = k;
  c.erase(2);

  Container copy(c);
  auto cv = copy.get_property<int>("v").value();
  assert(cv != v && cv[4] == 4 && copy.size() == 4 && copy.is_removed(2));
  cv[4] = 40;
  assert(v[4] == 4);

  Container other;
  other.add_property<double>("only_in_other");
  other = c; // exactly the properties of c
  assert(!other.property_exists("only_in_other") && other.size() == 4);

  // move keeps handles valid
  Container moved(std::move(c));
  assert(moved.get_property<int>("v").value() == v && v[3] == 3);
  Container moved2;
  moved2 = std::move(moved);
  assert(moved2.get_property<int>("v").value() == v);

  // append
  Container a;
  auto av = a.add_property<int>("v", 7).value();
  auto ax = a.add_property<char>("x", 'x').value();
  a.emplace();
  std::size_t offset = a.append(moved2);
  assert(offset == 1 && a.num_indices() == 6 && a.size() == 5);
  assert(av[1 + 4] == 4 && ax[1 + 4] == 'x' && a.is_removed(1 + 2));
  assert(a.emplace() == 1 + 2); // free list was shifted

  // copy_properties
  Container e;
  e.emplace();
  e.add_property<int>("v", 1);
  e.copy_properties(a);
  assert(e.number_of_properties() == 3 && e.get_property<char>("x").value()[0] == 'x');
}

void test_custom_index()
{
  CGAL::Property_container<My_index> c;
  auto v = c.add_property<int>("v", 1).value();
  My_index i = c.emplace();
  My_index j = c.emplace();
  v[j] = 2;
  c.erase(i);
  auto map = c.collect_garbage();
  assert(map[1] == 0 && v[My_index(0)] == 2);
  for(My_index k : c.indices())
    assert(v[k] == 2);
}

std::vector<std::size_t> sorted_removed(const Container& c)
{
  std::vector<std::size_t> r(c.removed_indices().begin(), c.removed_indices().end());
  std::sort(r.begin(), r.end());
  return r;
}

void test_removed_indices()
{
  Container c;
  assert(c.removed_indices().begin() == c.removed_indices().end());
  for(int k = 0; k < 6; ++k)
    c.emplace();
  std::size_t g = c.emplace_group(3); // 6, 7, 8
  c.emplace_group(3);                 // 9, 10, 11
  c.erase(1);
  c.erase(4);
  c.erase_group(g, 3);
  assert((sorted_removed(c) == std::vector<std::size_t>{ 1, 4, 6, 7, 8 }));
  assert(c.is_valid());

  // only groups
  Container d;
  std::size_t g0 = d.emplace_group(2);
  std::size_t g1 = d.emplace_group(4);
  d.erase_group(g1, 4);
  d.erase_group(g0, 2);
  assert((sorted_removed(d) == std::vector<std::size_t>{ 0, 1, 2, 3, 4, 5 }));
  assert(d.is_valid());
}

void test_fill_from_end()
{
  Container c;
  auto v = c.add_property<int>("v", -1).value();
  for(int k = 0; k < 10; ++k)
    v[c.emplace()] = k;
  c.erase(1);
  c.erase(8);
  c.erase(3);
  auto map = c.collect_garbage(CGAL::Garbage_collection::FILL_FROM_END);
  // holes 1 and 3 are filled by 9 and 7, the hole 8 is beyond the new end
  assert(c.num_indices() == 7 && c.is_valid());
  assert(map[1] == Container::removed_index && map[3] == Container::removed_index &&
         map[8] == Container::removed_index);
  assert(map[9] == 1 && map[7] == 3);
  for(std::size_t i : { 0, 2, 4, 5, 6 })
    assert(map[i] == i);
  const int expected[] = { 0, 9, 2, 7, 4, 5, 6 };
  for(std::size_t i = 0; i < 7; ++i)
    assert(v[i] == expected[i]);

  // few holes: the stack of free slots is sorted instead of scanning
  Container big;
  auto bv = big.add_property<int>("v", -1).value();
  for(int k = 0; k < 1000; ++k)
    bv[big.emplace()] = k;
  for(std::size_t i : { 500, 3, 998, 10 })
    big.erase(i);
  auto bm = big.collect_garbage(CGAL::Garbage_collection::FILL_FROM_END);
  assert(big.num_indices() == 996 && big.is_valid());
  assert(bm[999] == 3 && bm[997] == 10 && bm[996] == 500 && bm[998] == Container::removed_index);
  assert(bv[3] == 999 && bv[10] == 997 && bv[500] == 996 && bv[995] == 995);

  // keep order with long runs
  for(std::size_t i : { 0, 1, 400, 995 })
    big.erase(i);
  auto km = big.collect_garbage();
  assert(big.num_indices() == 992 && km[2] == 0 && km[401] == 398 && km[994] == 991);
  assert(bv[0] == 2 && bv[398] == 401 && bv[991] == 994);

  // with groups, the order is kept
  Container g;
  auto w = g.add_property<int>("w", 0).value();
  for(int k = 0; k < 3; ++k)
    w[g.emplace_group(2)] = k;
  g.erase(0);
  auto gm = g.collect_garbage(CGAL::Garbage_collection::FILL_FROM_END);
  assert(gm[1] == 0 && gm[2] == 1 && gm[5] == 4);
}

void test_resize()
{
  Container c;
  auto v = c.add_property<int>("v", 3).value();
  c.resize(5);
  assert(c.size() == 5 && v[4] == 3);
  c.erase(1);
  c.erase(4);
  std::size_t g = c.emplace_group(4); // 5..8
  c.erase_group(g, 4);
  assert(c.is_valid());

  // cut through the removed group: 5 and 6 stay as single removed slots
  c.resize(7);
  assert(c.num_indices() == 7 && c.number_of_removed_elements() == 4 && c.is_valid());
  assert((sorted_removed(c) == std::vector<std::size_t>{ 1, 4, 5, 6 }));
  c.resize(2);
  assert(c.num_indices() == 2 && c.size() == 1 && c.is_valid());
  c.resize(4);
  assert(c.size() == 3 && !c.is_removed(3) && v[3] == 3);
}

void test_property_helpers()
{
  Container c;
  auto v = c.add_property<int>("v", 0).value();
  auto p = c.add_property<double>("p", 0.).value();
  c.add_property<char>("user1");
  c.add_property<char>("user2");
  for(int k = 0; k < 4; ++k) {
    std::size_t i = c.emplace();
    v[i] = k;
    p[i] = 0.5 * k;
  }
  c.erase(2);

  // copy_element, also inside the same container
  Container d;
  auto dv = d.add_property<int>("v", -1).value();
  auto dq = d.add_property<float>("q", 1.f).value();
  std::size_t j = d.emplace();
  dq[j] = 7.f;
  d.copy_element(c, 3, j);
  assert(dv[j] == 3 && dq[j] == 1.f);
  c.copy_element(c, 0, 1);
  assert(v[1] == 0 && p[1] == 0.);

  // assign_elements keeps the properties, takes the slots
  d.assign_elements(c);
  assert(d.num_indices() == 4 && d.is_removed(2) && d.size() == 3 && d.is_valid());
  assert(dv[3] == -1 && d.number_of_properties() == 3);
  assert(d.emplace() == 2);

  c.remove_all_properties_except({ "v", "p" });
  assert((c.properties() == std::vector<std::string>{ "cgal:removed", "v", "p" }));
}

void test_generated_names()
{
  Container c;
  c.emplace();
  auto a = c.add_property<int>("", 4).value();
  auto b = c.get_or_add_property<double>("").first; // always added
  auto d = c.add_property<int>("").value();
  assert(a && b && d && a != d);
  assert(a.name() == "cgal:0" && b.name() == "cgal:1" && d.name() == "cgal:2");
  assert(a[0] == 4);

  // a generated name can be used later
  assert(c.get_property<int>(a.name()).value() == a);
  assert(c.get_or_add_property<int>(a.name()).first == a);
  assert(!c.get_property<int>("").has_value());
  assert(!c.property_exists(""));

  // names stay unique after removal, also in a copy
  c.remove_property(b);
  auto e = c.add_property<char>("").value();
  assert(e.name() == "cgal:3");
  Container copy(c);
  assert(copy.add_property<char>("").value().name() == "cgal:4");
  assert(copy.get_property<char>("cgal:3").has_value());

  // a user name does not collide with generated names
  auto u = c.add_property<int>("anonymous-property-0").value();
  assert(u.name() == "anonymous-property-0");
  assert(c.number_of_properties() == 5);
}

void test_removal_flags()
{
  // the removal flags are a property, named at construction
  Container c("v:removed");
  assert(c.tracks_removal() && c.is_valid());
  assert((c.properties() == std::vector<std::string>{ "v:removed" }));
  auto v = c.add_property<int>("v", 0).value();
  for(int k = 0; k < 4; ++k)
    v[c.emplace()] = k;
  c.erase(1);
  auto removed = c.get_property<bool>("v:removed").value();
  assert(removed[1] && !removed[2] && get(removed, 1) == c.is_removed(1));
  assert(!c.get_property<int>("v:removed").has_value());

  // they cannot be removed
  assert(!c.remove_property(removed) && removed);
  assert(!c.remove_property("v:removed"));
  c.remove_all_properties_except({ "v" });
  c.remove_all_properties();
  assert((c.properties() == std::vector<std::string>{ "v:removed" }) && c.is_valid());
  assert(removed[1] && c.size() == 3);

  // the default name
  Container d;
  assert(d.tracks_removal() && d.property_exists(Container::default_removal_flags_name));
  assert(Container(CGAL::Removal_tracking::ON).property_exists("cgal:removed"));

  // they follow garbage collection, and copying an element does not change them
  v = c.add_property<int>("v", 0).value();
  c.erase(3);
  c.copy_element(c, 0, 3);
  assert(c.is_removed(3) && v[3] == 0);
  c.collect_garbage();
  assert(c.num_indices() == 2 && !removed[0] && !removed[1]);
  // the array of the flags has an entry per index of the capacity
  assert(removed.num_indices() == c.capacity());

  // copy and move keep the name; a moved-from container gets new flags
  Container copy(c);
  assert(copy.get_property<bool>("v:removed").value() != removed);
  Container moved(std::move(c));
  assert(moved.get_property<bool>("v:removed").value() == removed); // the handle follows
  assert(c.tracks_removal() && c.num_indices() == 0 && c.is_valid());
  assert((c.properties() == std::vector<std::string>{ "v:removed" }));
  c.emplace();
  c.erase(0);
  assert(c.is_removed(0));

  // copy_properties() does not copy the flags; append() appends them whatever their names
  Container e;
  e.copy_properties(moved);
  assert((e.properties() == std::vector<std::string>{ "cgal:removed", "v" }));
  e.emplace();
  moved.erase(1);
  e.append(moved);
  assert(e.num_indices() == 3 && e.is_removed(2) && !e.is_removed(1) && e.is_valid());
}

void test_no_removal_tracking()
{
  Container h(CGAL::Removal_tracking::OFF);
  assert(!h.tracks_removal() && h.number_of_properties() == 0 && h.is_valid());
  auto v = h.add_property<int>("v", 7).value();
  for(int k = 0; k < 6; ++k)
    v[h.emplace()] = k;
  assert(h.size() == 6 && !h.is_removed(3) && !h.has_garbage());
  std::size_t n = 0;
  for(std::size_t i : h.indices())
    n += (i < 6);
  assert(n == 6);
  h.resize(8);
  assert(v[7] == 7 && h.num_indices() == 8);

  // reset()
  h.reset(4, 2);
  assert(v[3] == 3 && v[4] == 7 && v[5] == 7 && v[6] == 7);
  v[4] = 4;
  h.reset(4);
  assert(v[4] == 7);

  // move_elements(), as after the garbage collection of a container it follows
  for(int k = 0; k < 8; ++k)
    v[k] = k;
  h.move_elements({ { 4, 2, 2 }, { 7, 4, 1 } }, 5);
  assert(h.num_indices() == 5 && v.num_indices() == 5 && h.is_valid());
  assert(v[0] == 0 && v[1] == 1 && v[2] == 4 && v[3] == 5 && v[4] == 7);

  // copies and moves keep the mode
  Container copy(h);
  assert(!copy.tracks_removal() && copy.is_valid());
  Container moved(std::move(h));
  assert(!moved.tracks_removal() && !h.tracks_removal() && h.number_of_properties() == 0);

  // a container with flags appends and assigns one without
  Container c;
  c.emplace();
  c.erase(0);
  c.append(moved);
  assert(c.num_indices() == 6 && c.is_removed(0) && !c.is_removed(5) && c.is_valid());
  Container a;
  a.assign_elements(moved);
  assert(a.num_indices() == 5 && a.size() == 5 && a.is_valid());

  // groups without tracking
  Container g(CGAL::Removal_tracking::OFF);
  assert(g.emplace_group(4) == 0 && g.emplace_group(4) == 4 && g.num_indices() == 8);
  assert(g.collect_garbage().size() == 8 && g.is_valid());
}

void test_move_elements_with_flags()
{
  // halfedges follow edges: two halfedges per edge
  Container edges("e:removed");
  Container halfedges(CGAL::Removal_tracking::OFF);
  auto target = halfedges.add_property<int>("target", -1).value();
  for(int e = 0; e < 5; ++e) {
    edges.emplace();
    target[halfedges.emplace()] = 2 * e;
    target[halfedges.emplace()] = 2 * e + 1;
  }
  edges.erase(1);
  edges.erase(3);
  std::vector<Container::Element_move> moves;
  edges.collect_garbage([&](std::size_t from, std::size_t to) {
                          moves.push_back({ 2 * from, 2 * to, 2 });
                        },
                        CGAL::Garbage_collection::FILL_FROM_END);
  halfedges.move_elements(moves, 2 * edges.num_indices());
  assert(edges.num_indices() == 3 && halfedges.num_indices() == 6);
  std::vector<int> expected = { 0, 1, 8, 9, 4, 5 }; // edge 4 fills the hole of edge 1
  for(std::size_t i = 0; i < 6; ++i)
    assert(target[i] == expected[i]);

  // a container with flags and no garbage can follow too
  Container f;
  auto w = f.add_property<int>("w").value();
  for(int k = 0; k < 4; ++k)
    w[f.emplace()] = k;
  f.move_elements({ { 3, 1, 1 } }, 2);
  assert(f.num_indices() == 2 && w[1] == 3 && !f.is_removed(1) && f.is_valid());
}

// The removal flags have `capacity()` entries, the ones from `num_indices()` on
// false, so that appending needs no work on them. `is_valid()` checks it.
void test_flags_past_the_end()
{
  Container c("v:removed");
  auto v = c.add_property<int>("v", 0).value();
  auto removed = c.get_property<bool>("v:removed").value();
  auto check = [&]() {
    assert(c.is_valid());
    assert(removed.num_indices() == c.capacity());
    for(std::size_t i = c.num_indices(); i < c.capacity(); ++i)
      assert(!removed[i]);
  };
  check();
  for(int k = 0; k < 40; ++k) {
    v[c.emplace_back()] = k;
    check();
  }
  // shrinking resize drops removed elements and clears their flags
  c.erase(35);
  c.erase(38);
  c.resize(36);
  check();
  assert(c.number_of_removed_elements() == 1 && c.is_removed(35));
  c.resize(39); // the new elements are not removed
  check();
  assert(!c.is_removed(36) && !c.is_removed(38));

  // groups
  c.erase_group(c.emplace_group_back(5), 5);
  check();
  c.emplace_group(5);
  check();

  // garbage collection, both ways
  c.erase(0);
  c.erase(20);
  c.collect_garbage();
  check();
  c.erase(3);
  c.erase(10);
  c.collect_garbage(CGAL::Garbage_collection::FILL_FROM_END);
  check();

  // move_elements
  c.move_elements({ { c.num_indices() - 1, 0, 1 } }, c.num_indices() - 1);
  check();

  // append and assign_elements, with removed elements
  Container d("v:removed");
  for(int k = 0; k < 7; ++k)
    d.emplace();
  d.erase(2);
  d.erase(6);
  const std::size_t offset = c.append(d);
  check();
  assert(c.is_removed(offset + 2) && c.is_removed(offset + 6) && !c.is_removed(offset + 5));
  c.append(c);
  check();
  c.assign_elements(d);
  check();
  assert(c.num_indices() == 7 && c.is_removed(2) && c.is_removed(6) && c.number_of_removed_elements() == 2);
  d.assign_elements(c);
  assert(d.is_valid());

  // copy, shrink_to_fit, clear, reserve
  Container copy(c);
  assert(copy.is_valid() && copy.capacity() == copy.num_indices() && copy.is_removed(6));
  c.shrink_to_fit();
  check();
  c.emplace_back();
  check();
  c.clear();
  check();
  assert(c.number_of_removed_elements() == 0);
  c.reserve(1000);
  check();
  for(int k = 0; k < 3; ++k)
    c.emplace();
  assert(!c.is_removed(0) && !c.is_removed(2));
  check();

  // swap and move
  Container e("v:removed");
  e.emplace();
  e.erase(0);
  c.swap(e);
  removed = c.get_property<bool>("v:removed").value(); // the handle followed its array into e
  check();
  assert(c.num_indices() == 1 && c.is_removed(0) && e.is_valid());
  Container moved(std::move(c));
  assert(moved.is_valid() && c.is_valid() && c.capacity() == 0);
  c.emplace();
  assert(c.is_valid() && !c.is_removed(0));
}

int main()
{
  test_flags_past_the_end();
  test_removal_flags();
  test_no_removal_tracking();
  test_move_elements_with_flags();
  test_generated_names();
  test_removed_indices();
  test_fill_from_end();
  test_resize();
  test_property_helpers();
  test_properties();
  test_erase_and_reuse();
  test_groups();
  test_garbage_collection();
  test_capacity();
  test_copy_move_append();
  test_custom_index();
  std::cout << "done" << std::endl;
  return 0;
}
