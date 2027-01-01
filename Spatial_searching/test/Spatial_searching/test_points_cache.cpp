#include <CGAL/Simple_cartesian.h>
#include <CGAL/Search_traits_2.h>
#include <CGAL/Search_traits_3.h>
#include <CGAL/Kd_tree.h>
#include <CGAL/K_neighbor_search.h>
#include <CGAL/Orthogonal_k_neighbor_search.h>
#include <CGAL/Incremental_neighbor_search.h>
#include <CGAL/Orthogonal_incremental_neighbor_search.h>
#include <CGAL/Fuzzy_iso_box.h>

#include <cassert>
#include <iostream>
#include <vector>

template <typename EnablePointsCache>
void test_2d()
{
  using K = CGAL::Simple_cartesian<double>;
  using Point_2 = K::Point_2;
  using Traits = CGAL::Search_traits_2<K>;
  using Splitter = CGAL::Sliding_midpoint<Traits>;
  using Tree = CGAL::Kd_tree<Traits, Splitter, CGAL::Tag_true, EnablePointsCache>;
  using Distance = CGAL::Euclidean_distance<Traits>;
  using Ortho_k_search = CGAL::Orthogonal_k_neighbor_search<Traits, Distance, Splitter, Tree>;
  using K_search = CGAL::K_neighbor_search<Traits, Distance, Splitter, Tree>;
  using Ortho_inc_search = CGAL::Orthogonal_incremental_neighbor_search<Traits, Distance, Splitter, Tree>;
  using Inc_search = CGAL::Incremental_neighbor_search<Traits, Distance, Splitter, Tree>;
  using Fuzzy_box = CGAL::Fuzzy_iso_box<Traits>;

  // 1. clear() + insert() + rebuild
  Tree tree;
  tree.insert(Point_2(0, 0));
  tree.insert(Point_2(1, 1));
  tree.build();

  tree.clear();
  tree.insert(Point_2(100, 100));
  tree.build();

  {
    Ortho_k_search s1(tree, Point_2(100, 100), 1);
    assert(s1.begin()->first == Point_2(100, 100));
    assert(s1.begin()->second == 0.0);

    K_search s2(tree, Point_2(100, 100), 1);
    assert(s2.begin()->first == Point_2(100, 100));
    assert(s2.begin()->second == 0.0);

    Ortho_inc_search s3(tree, Point_2(100, 100));
    assert(s3.begin()->first == Point_2(100, 100));
    assert(s3.begin()->second == 0.0);

    Inc_search s4(tree, Point_2(100, 100));
    assert(s4.begin()->first == Point_2(100, 100));
    assert(s4.begin()->second == 0.0);

    std::vector<Point_2> out;
    tree.search(std::back_inserter(out), Fuzzy_box(Point_2(99, 99), Point_2(101, 101)));
    assert(out.size() == 1 && out[0] == Point_2(100, 100));
    auto any_pt = tree.search_any_point(Fuzzy_box(Point_2(99, 99), Point_2(101, 101)));
    assert(any_pt.has_value() && *any_pt == Point_2(100, 100));
  }

  // 2. insert() after build() without clear()
  tree.insert(Point_2(200, 200));
  tree.build();
  {
    Ortho_k_search s1(tree, Point_2(200, 200), 1);
    assert(s1.begin()->first == Point_2(200, 200));
    assert(s1.begin()->second == 0.0);

    Ortho_k_search s2(tree, Point_2(100, 100), 1);
    assert(s2.begin()->first == Point_2(100, 100));
    assert(s2.begin()->second == 0.0);
  }

  // 3. remove() inside a leaf with size() > 1
  Tree tree2;
  tree2.insert(Point_2(0, 0));
  tree2.insert(Point_2(10, 10));
  tree2.insert(Point_2(20, 20));
  tree2.insert(Point_2(30, 30));
  tree2.build();

  tree2.remove(Point_2(0, 0));
  for (const Point_2& p : {Point_2(10, 10), Point_2(20, 20), Point_2(30, 30)}) {
    Ortho_k_search s1(tree2, p, 1);
    assert(s1.begin()->first == p);
    assert(s1.begin()->second == 0.0);

    K_search s2(tree2, p, 1);
    assert(s2.begin()->first == p);
    assert(s2.begin()->second == 0.0);
  }
  {
    Ortho_k_search s_removed(tree2, Point_2(0, 0), 1);
    assert(s_removed.begin()->first == Point_2(10, 10));
    assert(s_removed.begin()->second == 200.0);

    std::vector<Point_2> out_empty;
    tree2.search(std::back_inserter(out_empty), Fuzzy_box(Point_2(-1, -1), Point_2(1, 1)));
    assert(out_empty.empty());

    std::vector<Point_2> out_ten;
    tree2.search(std::back_inserter(out_ten), Fuzzy_box(Point_2(9, 9), Point_2(11, 11)));
    assert(out_ten.size() == 1 && out_ten[0] == Point_2(10, 10));
  }

  tree2.remove(Point_2(20, 20));
  for (const Point_2& p : {Point_2(10, 10), Point_2(30, 30)}) {
    Ortho_k_search s(tree2, p, 1);
    assert(s.begin()->first == p);
    assert(s.begin()->second == 0.0);
  }

  // 4. remove() followed by insert() + rebuild (removed_ != 0 path)
  tree2.insert(Point_2(50, 50));
  tree2.build();
  for (const Point_2& p : {Point_2(10, 10), Point_2(30, 30), Point_2(50, 50)}) {
    Ortho_k_search s(tree2, p, 1);
    assert(s.begin()->first == p);
    assert(s.begin()->second == 0.0);
  }

  // 5. remove() all points until empty, then re-insert and rebuild
  tree2.remove(Point_2(10, 10));
  tree2.remove(Point_2(30, 30));
  tree2.remove(Point_2(50, 50));
  assert(tree2.empty());

  tree2.insert(Point_2(-5, -5));
  tree2.build();
  {
    Ortho_k_search s(tree2, Point_2(-5, -5), 1);
    assert(s.begin()->first == Point_2(-5, -5));
    assert(s.begin()->second == 0.0);
  }
}

template <typename EnablePointsCache>
void test_3d_multi_leaf()
{
  using K = CGAL::Simple_cartesian<double>;
  using Point_3 = K::Point_3;
  using Traits = CGAL::Search_traits_3<K>;
  using Splitter = CGAL::Sliding_midpoint<Traits>;
  using Tree = CGAL::Kd_tree<Traits, Splitter, CGAL::Tag_true, EnablePointsCache>;
  using Distance = CGAL::Euclidean_distance<Traits>;
  using Ortho_k_search = CGAL::Orthogonal_k_neighbor_search<Traits, Distance, Splitter, Tree>;

  Tree tree;
  for (int i = 0; i < 50; ++i)
    tree.insert(Point_3(i, 2 * i, 3 * i));
  tree.build();

  // Remove half the points across multiple leaves
  for (int i = 0; i < 50; i += 2)
    tree.remove(Point_3(i, 2 * i, 3 * i));

  for (int i = 1; i < 50; i += 2) {
    Point_3 q(i, 2 * i, 3 * i);
    Ortho_k_search s(tree, q, 1);
    assert(s.begin()->first == q);
    assert(s.begin()->second == 0.0);
  }

  // Insert after removals and rebuild
  tree.insert(Point_3(1000, 1000, 1000));
  tree.build();
  {
    Ortho_k_search s(tree, Point_3(1000, 1000, 1000), 1);
    assert(s.begin()->first == Point_3(1000, 1000, 1000));
    assert(s.begin()->second == 0.0);
  }
  for (int i = 1; i < 50; i += 2) {
    Point_3 q(i, 2 * i, 3 * i);
    Ortho_k_search s(tree, q, 1);
    assert(s.begin()->first == q);
    assert(s.begin()->second == 0.0);
  }

  // Clear and rebuild with new 3D points
  tree.clear();
  for (int i = 100; i < 120; ++i)
    tree.insert(Point_3(-i, i, 2 * i));
  tree.build();
  for (int i = 100; i < 120; ++i) {
    Point_3 q(-i, i, 2 * i);
    Ortho_k_search s(tree, q, 1);
    assert(s.begin()->first == q);
    assert(s.begin()->second == 0.0);
  }
}

int main()
{
  test_2d<CGAL::Tag_true>();
  test_2d<CGAL::Tag_false>();
  test_3d_multi_leaf<CGAL::Tag_true>();
  test_3d_multi_leaf<CGAL::Tag_false>();
  std::cout << "test_points_cache: ALL PASSED\n";
  return 0;
}
