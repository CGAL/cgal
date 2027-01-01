// Copyright (c) 2026 GeometryFactory
// All rights reserved.
//
// This file is part of CGAL (www.cgal.org).
//
// $URL$
// $Id$
// SPDX-License-Identifier: GPL-3.0-or-later OR LicenseRef-Commercial
//
//
// Author(s)     : Ange Clement


#ifndef CGAL_FEATURE_GRAPH_INTERNAL_GRAPH_THINNING_H
#define CGAL_FEATURE_GRAPH_INTERNAL_GRAPH_THINNING_H

#include <CGAL/license/Feature_graph.h>

#include <cstddef>
#include <list>
#include <map>
#include <set>
#include <vector>
#include <queue>

#include <boost/graph/adjacency_list.hpp>
#include <boost/graph/breadth_first_search.hpp>
#include <boost/graph/filtered_graph.hpp>
#include <boost/graph/graph_traits.hpp>
#include <boost/property_map/property_map.hpp>
#include <boost/property_map/vector_property_map.hpp>
#include <boost/range/iterator_range.hpp>

#include <CGAL/Feature_graph/internal/feature_graph_definitions.h>
#include <CGAL/Feature_graph/internal/boost_utils.h>


namespace CGAL
{

namespace Feature_graph
{

namespace internal
{

template <typename Vertex>
struct Count_discovered_vertices_visitor : public boost::default_bfs_visitor
{
  std::size_t& number_of_vertices_ref;
  std::map<Vertex, boost::default_color_type>& colors;
  Count_discovered_vertices_visitor(std::size_t& number_of_vertices_to_change,
                                std::map<Vertex, boost::default_color_type>& colors)
    : number_of_vertices_ref(number_of_vertices_to_change),
      colors(colors)
  {}

  template <typename Graph>
  void discover_vertex(Vertex /*v*/, const Graph& /*g*/) {
      number_of_vertices_ref++;
  }

  template <typename Edge, typename Graph>
  void examine_edge(Edge edge, const Graph& graph)
  {
    const Vertex vertex = target(edge, graph);
    auto& color = colors[vertex];
    if (color == boost::white_color)
      color = boost::black_color;
  }
};

// assumes undirected graph with no self edges (v->v not possible)
template <typename Graph>
bool is_vertex_locally_connected(
  typename boost::graph_traits<Graph>::vertex_descriptor vertex, const Graph& graph)
{
  using Vertex = typename boost::graph_traits<Graph>::vertex_descriptor;
  // create neighborhood graph
  std::set<Vertex> neighbor_set;
  for (auto out_edge : boost::make_iterator_range(out_edges(vertex, graph)))
    neighbor_set.insert(target(out_edge, graph));
  const std::size_t neighbor_size = neighbor_set.size();
  if (neighbor_size <= 1)
    return true;
  auto is_neighbor_predicate = boost::is_in_subset<std::set<Vertex>>(neighbor_set);
  // check if it is connected
  std::size_t number_of_visited_vertices =
    count_connected_vertices_in_predicate(graph, *neighbor_set.begin(), is_neighbor_predicate);
  return number_of_visited_vertices == neighbor_size;
}

// Compares only the first for deterministic ordering in the priority queue
template <typename Priority, typename Handle>
struct Compare_first_greater {
  bool operator()(const std::pair<Priority, Handle>& a,
                  const std::pair<Priority, Handle>& b) const
  {
    return a.first > b.first;
  }
};

// On `Graph`, edit operations (such as `remove_vertex` or `clear_vertex`)
// should not invalidate descriptors and property maps
template <typename Graph,
          typename PriorityValuePropertyMap,
          typename IsthmusProtectedPropertyMap,
          typename ProtectedPropertyMap,
          typename NextToHolePropertyMap>
class Graph_thinner
{
  using Index_map = typename boost::property_map<Graph, boost::vertex_index_t>::type;
  using Vertex = typename boost::graph_traits<Graph>::vertex_descriptor;
  using Priority_value = typename boost::property_traits<PriorityValuePropertyMap>::value_type;
  using Is_in_queue_property_map = boost::iterator_property_map<
    std::vector<bool>::iterator, Index_map>;

  Graph& graph;
  const PriorityValuePropertyMap& priority_value_property_map;
  const IsthmusProtectedPropertyMap& isthmus_protected_property_map;
  const ProtectedPropertyMap& protected_vertices;
  NextToHolePropertyMap& next_to_hole_property_map;
  // Contains unprocessed vertices sorted by priority value (lowest first)
  std::priority_queue<std::pair<Priority_value, Vertex>,
                      std::vector<std::pair<Priority_value, Vertex>>,
                      Compare_first_greater<Priority_value, Vertex>> sorted_elements;
  // Avoid duplicate entries in the priority queue
  std::vector<bool> is_element_in_queue;
  Is_in_queue_property_map is_in_queue_property_map;

  // returns true iif the vertex is removable, i.e. it is:
  //  - not protected : more than 1 neighbor or not a pointel
  //  - is simple :
  //      - do not create hole : is next to a hole (a neighbor element has been deleted)
  //      - do not merge hole : the subgraph of neighbors is connected
  bool is_vertex_removable(Vertex vertex) const
  {
    using Vertex = typename boost::graph_traits<Graph>::vertex_descriptor;
    // check if the vertex is protected
    if (get(protected_vertices, vertex))
      return false;
    // check if the vertex is isthmus-protected
    if (get(isthmus_protected_property_map, vertex) && out_degree(vertex, graph) == 1)
      return false;
    // check if a hole is created
    if (!get(next_to_hole_property_map, vertex))
      return false;
    // check if holes are merged
    if (!is_vertex_locally_connected(vertex, graph))
      return false;
    // all checks passed
    return true;
  }

public:

  Graph_thinner(Graph& graph,
                const PriorityValuePropertyMap& priority_value_property_map,
                const IsthmusProtectedPropertyMap& isthmus_protected_property_map,
                const ProtectedPropertyMap& protected_vertices,
                NextToHolePropertyMap& next_to_hole_property_map)
    : graph(graph),
      priority_value_property_map(priority_value_property_map),
      isthmus_protected_property_map(isthmus_protected_property_map),
      protected_vertices(protected_vertices),
      next_to_hole_property_map(next_to_hole_property_map)
  {
    is_element_in_queue.resize(num_vertices(graph), false);
    is_in_queue_property_map = boost::make_iterator_property_map(
      is_element_in_queue.begin(), get(boost::vertex_index, graph)
    );
    for (Vertex vertex : boost::make_iterator_range(vertices(graph))) {
      sorted_elements.push(std::make_pair(get(priority_value_property_map, vertex), vertex));
      put(is_in_queue_property_map, vertex, true);
    }
  }

  // iteratively removes vertices from the graph based on priority until no more removable vertices are found
  void run()
  {
    while (!sorted_elements.empty())
    {
      auto [priority, vertex] = sorted_elements.top();
      sorted_elements.pop();
      if (!is_vertex_removable(vertex))
      {
        put(is_in_queue_property_map, vertex, false);
        continue;
      }
      // mark adjacent vertices to be checked again and adjacent to a hole
      for (auto out_edge : boost::make_iterator_range(out_edges(vertex, graph)))
      {
        Vertex neighbor_vertex = target(out_edge, graph);
        put(next_to_hole_property_map, neighbor_vertex, true);
        if (!get(is_in_queue_property_map, neighbor_vertex))
        {
          Priority_value neighbor_priority = get(priority_value_property_map, neighbor_vertex);
          sorted_elements.push(std::make_pair(neighbor_priority, neighbor_vertex));
          put(is_in_queue_property_map, neighbor_vertex, true);
        }
      }
      // confirm erase from priority map
      put(is_in_queue_property_map, vertex, false);
      // erase from graph
      clear_vertex(vertex, graph);
      remove_vertex(vertex, graph);
    }
  }
};


// thins the graph using a priority based on values: lower values are deleted first.
// PriorityValuePropertyMap returns a priority value for each graph element
// IsthmusProtectedPropertyMap returns true iff the graph element should be protected
//   when it is isthmus
// NextToHolePropertyMap assigns true if the element is next to a deleted element
// ProtectedPropertyMap assigns true if the element should be protected from deletion
template <typename PriorityValuePropertyMap,
          typename IsthmusProtectedPropertyMap,
          typename ProtectedPropertyMap,
          typename NextToHolePropertyMap>
void thin_feature_graph_with_priority(
  const PriorityValuePropertyMap& priority_value_property_map,
  const IsthmusProtectedPropertyMap& isthmus_protected_property_map,
  const ProtectedPropertyMap& protected_vertices,
  Construction_feature_graph& graph,
  NextToHolePropertyMap& next_to_hole_property_map)
{
  using Graph = Construction_feature_graph;
  Graph_thinner(
    graph, priority_value_property_map, isthmus_protected_property_map, protected_vertices,
    next_to_hole_property_map).run();
}

} /* namespace internal */

} /* namespace Feature_graph */

} /* namespace CGAL */


#endif // CGAL_FEATURE_GRAPH_INTERNAL_GRAPH_THINNING_H