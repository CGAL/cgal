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

#include <boost/graph/adjacency_list.hpp>
#include <boost/graph/breadth_first_search.hpp>
#include <boost/graph/filtered_graph.hpp>
#include <boost/graph/graph_traits.hpp>
#include <boost/property_map/property_map.hpp>
#include <boost/property_map/vector_property_map.hpp>
#include <boost/range/iterator_range.hpp>

#include <CGAL/Feature_graph/internal/feature_graph_definitions.h>


namespace CGAL
{

namespace Feature_graph
{

namespace internal
{

struct CountDiscoveredVerticesVisitor : public boost::default_bfs_visitor {
  std::size_t& number_of_vertices_ref;
  CountDiscoveredVerticesVisitor(std::size_t& number_of_vertices_to_change)
    : number_of_vertices_ref(number_of_vertices_to_change)
  {}

  template <typename Graph>
  void discover_vertex(
    typename boost::graph_traits<Graph>::vertex_descriptor /*v*/, const Graph& /*g*/) {
      number_of_vertices_ref++;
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
  auto induced_subgraph =
    boost::make_filtered_graph(graph, boost::keep_all(), is_neighbor_predicate);
  // check if it is connected
  std::map<Vertex, boost::default_color_type> colors;
  auto color_map = make_assoc_property_map(colors);
  std::size_t number_of_visited_vertices = 0;
  CountDiscoveredVerticesVisitor vertex_count_visitor(number_of_visited_vertices);
  boost::breadth_first_search(
      induced_subgraph,
      *neighbor_set.begin(),
      boost::visitor(vertex_count_visitor)
            .color_map(color_map)
  );
  return number_of_visited_vertices == neighbor_size;
}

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
  using Priority_iterator = typename std::map<Priority_value, std::list<Vertex>>::iterator;
  using Is_computed_property_map = boost::iterator_property_map<
    std::vector<bool>::iterator, Index_map>;

  Graph& graph;
  const PriorityValuePropertyMap& priority_value_property_map;
  const IsthmusProtectedPropertyMap& isthmus_protected_property_map;
  const ProtectedPropertyMap& protected_vertices;
  NextToHolePropertyMap& next_to_hole_property_map;
  // [TODO] replace with sorted list. Requires recursive implementation for efficient checks
  // Or replace with a priority queue for more efficient access to the lowest priority element.
  std::map<Priority_value, std::list<Vertex>> sorted_elements;
  Priority_iterator lowest_priority_to_check_iterator;
  std::vector<bool> is_element_computed_cache;
  Is_computed_property_map is_element_computed_cache_property_map;

  void initialize()
  {
    // sort vertices by priority values, and create lists for elements with the same values.
    sorted_elements.clear();
    for (Vertex vertex : boost::make_iterator_range(vertices(graph)))
      sorted_elements[get(priority_value_property_map, vertex)].push_back(vertex);
    lowest_priority_to_check_iterator = sorted_elements.begin();

    // cache the removable property to not compute it multiple times
    is_element_computed_cache.clear();
    is_element_computed_cache.resize(num_vertices(graph), false);
    is_element_computed_cache_property_map =
      boost::make_iterator_property_map(is_element_computed_cache.begin(),
        get(boost::vertex_index, graph));
  }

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

  // delete the first removable element from the graph
  // start search from "lowest_priority_to_check_iterator"
  bool remove_lowest_value_vertex()
  {
    typename std::list<Vertex>::iterator value_element_it;
    typename std::list<Vertex>::iterator value_element_end;

    for (Priority_iterator sorted_element_end = sorted_elements.end();
      lowest_priority_to_check_iterator != sorted_element_end; lowest_priority_to_check_iterator++)
    {
      std::list<Vertex>& value_elements = lowest_priority_to_check_iterator->second;

      for (value_element_it = value_elements.begin(), value_element_end = value_elements.end();
        value_element_it != value_element_end; ++value_element_it)
      {
        Vertex vertex = *value_element_it;
        // cheack if already computed that the vertex is not removable
        if (get(is_element_computed_cache_property_map, vertex))
          continue;
        if (is_vertex_removable(vertex))
        {
          // update the start of search (lowest_priority_to_check_iterator) to the neighbor with
          // lowest priority,
          // also set next_to_hole_property_map to true for all neighbors,
          // also remove the cached removable property for all neighbors
          const Priority_value current_vertex_priority = lowest_priority_to_check_iterator->first;
          Priority_value lowest_neighbor_priority = current_vertex_priority;
          for (auto out_edge : boost::make_iterator_range(out_edges(vertex, graph)))
          {
            Vertex neighbor_vertex = target(out_edge, graph);
            put(next_to_hole_property_map, neighbor_vertex, true);
            put(is_element_computed_cache_property_map, neighbor_vertex, false);
            const Priority_value& neighbor_priority =
              get(priority_value_property_map, neighbor_vertex);
            if (neighbor_priority < lowest_neighbor_priority)
                lowest_neighbor_priority = neighbor_priority;
          }
          // erase from graph
          clear_vertex(vertex, graph);
          remove_vertex(vertex, graph);
          // erase from priority map
          value_elements.erase(value_element_it);
          if (value_elements.empty())
            lowest_priority_to_check_iterator =
              sorted_elements.erase(lowest_priority_to_check_iterator);
          if (lowest_neighbor_priority < current_vertex_priority)
            lowest_priority_to_check_iterator =
              sorted_elements.find(lowest_neighbor_priority);
          return true;
        }
        else
          put(is_element_computed_cache_property_map, vertex, true);
      }
    }
    // there are no vertex left to remove
    return false;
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
    initialize();
  }

  void run()
  {
    bool deleted_simple = true;
    while (deleted_simple)
    {
      deleted_simple = remove_lowest_value_vertex();
    }
  }
};


// thins the graph using a priority based on values: lower values are deleted first.
// PriorityValuePropertyMap returns a priority value for each graph element
// IsthmusProtectedPropertyMap returns true iff the graph element should be protected
//   when it is isthmus
// NextToHolePropertyMap assigns true if the element is next to a deleted element (i.e. a )
// [TODO] make unit test to prove that it works because it is hard to digest.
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
  Graph_thinner<Graph,
                PriorityValuePropertyMap, IsthmusProtectedPropertyMap, ProtectedPropertyMap,
                NextToHolePropertyMap>
    thinner(graph,
            priority_value_property_map, isthmus_protected_property_map, protected_vertices,
            next_to_hole_property_map);
  thinner.run();
}

} /* namespace internal */

} /* namespace Feature_graph */

} /* namespace CGAL */


#endif // CGAL_FEATURE_GRAPH_INTERNAL_GRAPH_THINNING_H