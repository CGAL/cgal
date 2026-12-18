// The traits classes of CGAL use `CGAL::Orthtrees::Node_index` as node index.
// Traits classes of users may define any model of `Index` instead, in particular
// `std::size_t`. This test checks that an orthtree works with both.

#include <CGAL/Orthtree.h>
#include <CGAL/Orthtree_traits.h>
#include <CGAL/Orthtree/Split_predicates.h>
#include <CGAL/Simple_cartesian.h>

#include <cassert>
#include <cstddef>
#include <iostream>
#include <type_traits>
#include <unordered_set>

using Kernel = CGAL::Simple_cartesian<double>;

// a traits class of a user, keeping an integer as node index
struct Traits_with_size_t : CGAL::Orthtree_traits<Kernel, 3>
{
  using Node_index = std::size_t;
};

using Tree_with_size_t = CGAL::Orthtree<Traits_with_size_t>;
using Tree = CGAL::Orthtree<CGAL::Orthtree_traits<Kernel, 3>>;

static_assert(std::is_same_v<Tree_with_size_t::Node_index, std::size_t>);
static_assert(std::is_same_v<Tree::Node_index, CGAL::Orthtrees::Node_index>);
static_assert(!std::is_convertible_v<std::size_t, Tree::Node_index>); // only explicitly

template <typename T>
void test()
{
  using Node_index = typename T::Node_index;
  T tree({});

  Node_index root = tree.root();
  assert(root == Node_index(0));
  assert(tree.is_leaf(root) && tree.depth(root) == 0);

  auto value = tree.add_property("value", 1).first;
  tree.split(root);
  assert(!tree.is_leaf(root));
  for(int i = 0; i < T::degree; ++i) {
    Node_index c = tree.child(root, i);
    assert(tree.parent(c) == root);
    assert(tree.depth(c) == 1);
    assert(value[c] == 1);
  }

  // refine a fresh tree
  T refined({});
  refined.refine(CGAL::Orthtrees::Maximum_depth(2));
  std::size_t n = 0;
  std::unordered_set<Node_index> seen;
  for(Node_index node : refined.traverse(CGAL::Orthtrees::Preorder_traversal<T>(refined))) {
    seen.insert(node);
    ++n;
  }
  assert(seen.size() == n && n == 1 + 8 + 64);

  // a node index can index a std::vector
  std::vector<int> depths(n);
  for(Node_index node : refined.traverse(CGAL::Orthtrees::Preorder_traversal<T>(refined)))
    depths[node] = int(refined.depth(node));
  assert(depths[refined.root()] == 0 && depths[refined.child(refined.root(), 0)] == 1);
}

int main()
{
  test<Tree_with_size_t>();
  test<Tree>();

  std::cout << "done" << std::endl;
  return 0;
}
