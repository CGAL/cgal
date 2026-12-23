// The removal flags of a container, and a container whose elements follow
// those of another one: two halfedges per edge, as in a halfedge data structure.

#include <CGAL/Property_container.h>

#include <cassert>
#include <iostream>
#include <vector>

using Container = CGAL::Property_container<std::size_t>;

//! [Containers]
// The edges are removed and reused; their removal flags are named "e:removed".
// The halfedges 2e and 2e+1 belong to edge e: they are never removed on their own,
// so their container does not keep track of removed elements.
struct Edges_and_halfedges
{
  Container edges{ "e:removed" };
  Container halfedges{ CGAL::Removal_tracking::OFF };
//! [Containers]

//! [Add_edge]
  // adds an edge, or reuses a removed one, and returns its first halfedge
  std::size_t add_edge()
  {
    const std::size_t e = edges.emplace();
    if(2 * e == halfedges.num_indices()) { // a new edge
      halfedges.emplace_back();
      halfedges.emplace_back();
    } else {                               // a reused edge
      halfedges.reset(2 * e, 2);
    }
    return 2 * e;
  }
//! [Add_edge]

  void remove_edge(std::size_t e) { edges.erase(e); }

//! [Garbage_collection]
  // the halfedges follow the edges
  void collect_garbage()
  {
    std::vector<Container::Element_move> moves;
    edges.collect_garbage([&](std::size_t from, std::size_t to) {
      moves.push_back({ 2 * from, 2 * to, 2 });
    });
    halfedges.move_elements(moves, 2 * edges.num_indices());
  }
//! [Garbage_collection]
};

int main()
{
  Edges_and_halfedges m;
  auto target = m.halfedges.add_property<int>("target", -1).value();
  for(int e = 0; e < 5; ++e) {
    const std::size_t h = m.add_edge();
    target[h] = 10 * e;
    target[h + 1] = 10 * e + 1;
  }
  m.remove_edge(1);
  m.remove_edge(3);

  //! [Removal_flags]
  // the removal flags are a property like any other
  auto removed = m.edges.get_property<bool>("e:removed").value();
  for(std::size_t e = 0; e < m.edges.num_indices(); ++e)
    std::cout << "edge " << e << (removed[e] ? " removed" : "") << "\n";
  //! [Removal_flags]

  // a reused edge gets halfedges with default values
  const std::size_t h = m.add_edge();
  std::cout << "reused halfedges " << h << " and " << h + 1 << ": "
            << target[h] << " " << target[h + 1] << "\n";

  m.collect_garbage();
  std::cout << "after garbage collection, the targets of the halfedges are:";
  for(std::size_t i = 0; i < m.halfedges.num_indices(); ++i)
    std::cout << " " << target[i];
  std::cout << std::endl;

  assert(m.edges.num_indices() == 4 && m.halfedges.num_indices() == 8);
  assert(target[2] == 20 && target[4] == -1 && target[6] == 40); // edge 3 was reused
  return 0;
}
