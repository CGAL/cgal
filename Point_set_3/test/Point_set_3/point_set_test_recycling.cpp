// Inserting points after removing some reuses the removed indices:
// the other points and their properties must not change, and the
// permutation of indices must stay valid.
// Also checks that the normal map can be used again after `clear()`
// and `clear_properties()`.

#include <CGAL/Simple_cartesian.h>
#include <CGAL/Point_set_3.h>

#include <cassert>
#include <iostream>
#include <map>
#include <random>
#include <vector>

using K = CGAL::Simple_cartesian<double>;
using Point = K::Point_3;
using Vector = K::Vector_3;
using Point_set = CGAL::Point_set_3<Point, Vector>;

// each live point has a unique x coordinate, equal to its "id" property
// and to the x coordinate of its normal
void check(const Point_set& ps, const std::map<int, bool>& expected_ids)
{
  auto id = ps.property_map<int>("id").value();
  std::vector<bool> seen(ps.size() + ps.number_of_removed_points(), false);
  std::map<int, bool> ids;
  for(auto it = ps.begin(); it != ps.garbage_end(); ++it) {
    const std::size_t i = std::size_t(*it);
    assert(i < seen.size() && !seen[i]); // the indices are a permutation
    seen[i] = true;
  }
  for(Point_set::Index i : ps) {
    assert(ps.point(i).x() == double(id[i]));
    assert(ps.normal(i).x() == double(id[i]));
    assert(!ps.is_removed(i));
    ids[id[i]] = true;
  }
  assert(ids == expected_ids);
}

void test_reuse()
{
  Point_set ps(true);
  auto id = ps.add_property_map<int>("id", -1).first;
  std::map<int, bool> ids;
  int next = 0;
  auto add = [&]() {
    auto it = ps.insert(Point(next, 0, 0), Vector(next, 0, 0));
    assert(id[*it] == -1); // a reused index has the default value
    id[*it] = next;
    ids[next++] = true;
  };
  for(int k = 0; k < 20; ++k)
    add();

  // the example from the bug report: remove one point, insert one
  Point_set small;
  for(int k = 0; k < 5; ++k)
    small.insert(Point(k, 0, 0));
  small.remove(small.begin() + 1);
  auto it = small.insert(Point(10, 0, 0));
  assert(small.point(*it).x() == 10);
  std::vector<double> xs;
  for(Point_set::Index i : small)
    xs.push_back(small.point(i).x());
  std::sort(xs.begin(), xs.end());
  assert((xs == std::vector<double>{ 0, 2, 3, 4, 10 }));

  // rounds of removing and inserting points at random
  std::mt19937 rng(1);
  for(int round = 0; round < 50; ++round) {
    const std::size_t k = 1 + rng() % 5;
    for(std::size_t r = 0; r < k && !ps.empty(); ++r) {
      auto victim = ps.begin() + std::ptrdiff_t(rng() % ps.size());
      ids.erase(id[*victim]);
      ps.remove(victim);
    }
    check(ps, ids);
    const std::size_t a = rng() % 7;
    for(std::size_t r = 0; r < a; ++r)
      add();
    check(ps, ids);
  }

  // a range of points
  const std::size_t before = ps.size();
  for(auto r = ps.begin() + 2; r != ps.begin() + 5; ++r)
    ids.erase(id[*r]);
  ps.remove(ps.begin() + 2, ps.begin() + 5);
  assert(ps.size() == before - 3);
  check(ps, ids);
  add();
  add();
  check(ps, ids);

  ps.collect_garbage();
  check(ps, ids);
}

void test_normals_after_clear()
{
  Point_set ps(true);
  ps.insert(Point(1, 0, 0), Vector(0, 0, 1));
  ps.clear();
  assert(!ps.has_normal_map());
  ps.insert(Point(2, 0, 0));
  assert(ps.normal(*ps.begin()) == CGAL::NULL_VECTOR); // adds the normal map again
  assert(ps.has_normal_map());

  ps.normal(*ps.begin()) = Vector(1, 0, 0);
  ps.clear_properties();
  assert(!ps.has_normal_map() && ps.size() == 1);
  assert(ps.normal(*ps.begin()) == CGAL::NULL_VECTOR);
}

int main()
{
  test_reuse();
  test_normals_after_clear();
  std::cout << "done" << std::endl;
  return 0;
}
