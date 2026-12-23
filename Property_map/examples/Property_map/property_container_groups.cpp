#include <CGAL/Property_container.h>

#include <cstddef>
#include <iostream>
#include <limits>
#include <string>
#include <vector>

using Index = std::size_t;
using Container = CGAL::Property_container<Index>;

const Index no_node = (std::numeric_limits<Index>::max)();

// A binary tree that subdivides the interval [0,1]. The two children of a node
// are a group: they have contiguous indices, so a node only stores the index of
// its first child, and child `i` is `first_child[n] + i`.
struct Tree
{
  Container nodes;
  Container::Handle<double> lo = nodes.add_property<double>("lo", 0.).value();
  Container::Handle<double> hi = nodes.add_property<double>("hi", 1.).value();
  Container::Handle<Index> parent = nodes.add_property<Index>("parent", no_node).value();
  Container::Handle<Index> first_child = nodes.add_property<Index>("first_child", no_node).value();
  Index root = nodes.emplace();

  bool is_leaf(Index n) const { return first_child[n] == no_node; }

  //! [Split]
  // creates the two children of the leaf `n`
  void split(Index n)
  {
    Index c = nodes.emplace_group(2);
    double mid = (lo[n] + hi[n]) / 2;
    lo[c] = lo[n];  hi[c] = mid;
    lo[c + 1] = mid;  hi[c + 1] = hi[n];
    parent[c] = parent[c + 1] = n;
    first_child[n] = c;
  }
  //! [Split]

  //! [Merge]
  // removes the two children of `n`, which must be leaves
  void merge(Index n)
  {
    nodes.erase_group(first_child[n], 2);
    first_child[n] = no_node;
  }
  //! [Merge]

  //! [Garbage_collection]
  // Garbage collection keeps the order of the nodes, so the children of a node
  // stay contiguous. The index-valued properties are updated with the map.
  void collect_garbage()
  {
    std::vector<std::size_t> old_to_new = nodes.collect_garbage();
    for(Index n : nodes.indices()) {
      if(parent[n] != no_node)
        parent[n] = old_to_new[parent[n]];
      if(first_child[n] != no_node)
        first_child[n] = old_to_new[first_child[n]];
    }
  }
  //! [Garbage_collection]

  void print(Index n, const std::string& indent = "") const
  {
    std::cout << indent << n << ": [" << lo[n] << ", " << hi[n] << "]" << std::endl;
    if(!is_leaf(n))
      for(Index i = 0; i < 2; ++i)
        print(first_child[n] + i, indent + "  ");
  }
};

int main()
{
  Tree tree;
  tree.split(tree.root);               // children 1, 2
  tree.split(1);                       // children 3, 4
  tree.split(2);                       // children 5, 6
  tree.split(4);                       // children 7, 8

  // The group 5, 6 is removed, then reused as a whole by the next split.
  tree.merge(2);
  tree.split(3);
  std::cout << "children of 3 reuse the group: " << tree.first_child[3] << std::endl;
  tree.split(2);                       // children 9, 10: no removed group to reuse
  tree.print(tree.root);

  // Remove the subtree of node 1: the indices 3 to 8 become holes.
  tree.merge(3);
  tree.merge(4);
  tree.merge(1);
  std::cout << "removed: " << tree.nodes.number_of_removed_elements()
            << ", num_indices: " << tree.nodes.num_indices() << std::endl;

  tree.collect_garbage();
  std::cout << "after garbage collection, num_indices: " << tree.nodes.num_indices() << std::endl;
  tree.print(tree.root);
  return 0;
}
