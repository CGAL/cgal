// Tests the documented node property API of `Orthtree`:
// `add_property()`, `property()`, `properties()` and `remove_property()`,
// and how node properties behave when the tree is refined, split, copied and moved.

#include <CGAL/Octree.h>
#include <CGAL/Orthtree.h>
#include <CGAL/Orthtree_traits.h>
#include <CGAL/Orthtree/Split_predicates.h>
#include <CGAL/Point_set_3.h>
#include <CGAL/Simple_cartesian.h>
#include <CGAL/point_generators_3.h>

#include <algorithm>
#include <cassert>
#include <iostream>
#include <string>
#include <utility>
#include <vector>

using Kernel = CGAL::Simple_cartesian<double>;
using Point = Kernel::Point_3;
using Point_set = CGAL::Point_set_3<Point>;
using Octree = CGAL::Octree<Kernel, Point_set, typename Point_set::Point_map>;
using Octree_without_data = CGAL::Orthtree<CGAL::Orthtree_traits<Kernel, 3>>;

template <typename Tree>
std::size_t number_of_nodes(const Tree& tree)
{
  std::size_t n = 0;
  for(auto node : tree.traverse(CGAL::Orthtrees::Preorder_traversal<Tree>(tree))) {
    (void)node;
    ++n;
  }
  return n;
}

template <typename Tree>
bool has_property_name(const Tree& tree, const std::string& name)
{
  std::vector<std::string> names = tree.properties();
  return std::find(names.begin(), names.end(), name) != names.end();
}

// `add_property()`, `property()` and `properties()`
template <typename Tree>
void test_add_and_get(Tree& tree)
{
  auto [value, created] = tree.add_property("value", 7);
  assert(created);
  assert(has_property_name(tree, "value"));
  for(auto node : tree.traverse(CGAL::Orthtrees::Preorder_traversal<Tree>(tree)))
    assert(value[node] == 7); // the default value is given to all existing nodes

  // adding it again returns the same property
  auto [value2, created2] = tree.add_property("value", 8);
  assert(!created2);
  value[tree.root()] = 42;
  assert(value2[tree.root()] == 42);
  assert(get(value2, tree.root()) == 42);
  put(value2, tree.root(), 43);
  assert(value[tree.root()] == 43);

  // `property()`
  auto found = tree.template property<int>("value");
  assert(found.has_value());
  assert((*found)[tree.root()] == 43);
  assert(!tree.template property<int>("no such property").has_value());
}

// properties follow refinement and splitting
template <typename Tree>
void test_refine_and_split(Tree& tree)
{
  auto value = tree.template property<int>("value").value();
  auto name = tree.add_property("name", std::string("default")).first;
  name[tree.root()] = "root";

  tree.refine(CGAL::Orthtrees::Maximum_depth(3));
  assert(number_of_nodes(tree) > 1);
  assert(value[tree.root()] == 43);       // values of existing nodes are kept
  assert(name[tree.root()] == "root");
  for(auto node : tree.traverse(CGAL::Orthtrees::Preorder_traversal<Tree>(tree)))
    if(node != tree.root()) {
      assert(value[node] == 7);           // new nodes get the default value
      assert(name[node] == "default");
    }

  // split a leaf by hand
  auto leaf = *tree.traverse(CGAL::Orthtrees::Leaves_traversal<Tree>(tree)).begin();
  value[leaf] = 5;
  tree.split(leaf);
  assert(!tree.is_leaf(leaf));
  assert(value[leaf] == 5);
  for(int i = 0; i < Tree::degree; ++i)
    assert(value[tree.child(leaf, i)] == 7);
}

// a copy has its own copy of the properties
template <typename Tree>
void test_copy(Tree& tree)
{
  auto value = tree.template property<int>("value").value();
  Tree copy(tree);
  auto copy_value = copy.template property<int>("value");
  assert(copy_value.has_value());
  assert((*copy_value)[copy.root()] == value[tree.root()]);
  assert(copy.template property<std::string>("name").has_value());

  (*copy_value)[copy.root()] = 1000;
  assert(value[tree.root()] == 43); // the original is unchanged

  for(auto node : tree.traverse(CGAL::Orthtrees::Preorder_traversal<Tree>(tree)))
    if(node != tree.root())
      assert((*copy_value)[node] == value[node]);
}

// the moved-to tree has the properties; the moved-from tree stays usable
template <typename Tree>
void test_move(Tree& tree)
{
  const std::size_t n = number_of_nodes(tree);
  auto value = tree.template property<int>("value").value();
  const int root_value = value[tree.root()];

  Tree moved(std::move(tree));
  assert(number_of_nodes(moved) == n);
  auto moved_value = moved.template property<int>("value");
  assert(moved_value.has_value());
  assert((*moved_value)[moved.root()] == root_value);

  // the moved-from tree is a tree with a single node, which can be used again
  assert(tree.is_leaf(tree.root()));
  assert(tree.depth(tree.root()) == 0);
  assert(number_of_nodes(tree) == 1);
  auto fresh = tree.add_property("fresh", 3).first;
  assert(fresh[tree.root()] == 3);
  tree.split(tree.root());
  for(int i = 0; i < Tree::degree; ++i)
    assert(fresh[tree.child(tree.root(), i)] == 3);

  // the moved-to tree is not affected by using the moved-from tree
  assert(number_of_nodes(moved) == n);
  assert((*moved_value)[moved.root()] == root_value);
}

// `remove_property()`
template <typename Tree>
void test_remove(Tree& tree)
{
  auto name = tree.template property<std::string>("name").value();
  assert(tree.remove_property(name));
  assert(!tree.template property<std::string>("name").has_value());
  assert(!has_property_name(tree, "name"));

  // the name can be used again, with another type
  auto again = tree.add_property("name", 2.5);
  assert(again.second);
  assert(again.first[tree.root()] == 2.5);
  assert(tree.remove_property(again.first));
}

template <typename Tree>
void test(Tree& tree)
{
  test_add_and_get(tree);
  test_refine_and_split(tree);
  test_copy(tree);
  test_remove(tree);
  test_move(tree);
}

int main()
{
  Point_set points;
  CGAL::Random random(0);
  CGAL::Random_points_in_cube_3<Point> generator(1.0, random);
  for(std::size_t i = 0; i < 200; ++i)
    points.insert(*(generator++));
  Octree octree(points, points.point_map());
  test(octree);

  Octree_without_data octree_without_data({});
  test(octree_without_data);

  std::cout << "done" << std::endl;
  return EXIT_SUCCESS;
}
