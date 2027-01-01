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

#ifndef CGAL_FEATURE_GRAPH_INTERNAL_REMOVE_BORDER_ELEMENTS_H
#define CGAL_FEATURE_GRAPH_INTERNAL_REMOVE_BORDER_ELEMENTS_H

#include <CGAL/license/Feature_graph.h>

#include <CGAL/Feature_graph/internal/boost_utils.h>
#include <CGAL/assertions.h>

#include <set>
#include <unordered_map>

#include <boost/graph/graph_traits.hpp>
#include <boost/graph/properties.hpp>
#include <boost/property_map/vector_property_map.hpp>
#include <boost/range/iterator_range.hpp>

namespace CGAL
{
namespace Feature_graph
{
namespace internal
{

// Cuts border elements and paste to another graph.
// Duplicate corners on border and adjacent to a non-border vertex
template <typename InputGraph, typename InputPointMap, typename IsBorderMap,
          typename OutputGraph, typename OutputPointMap>
void remove_border_elements(
  InputGraph& input_graph,
  const InputPointMap& input_point_map,
  const IsBorderMap& is_border_map,
  OutputGraph& output_border_graph,
  const OutputPointMap& output_point_map,
  std::size_t& next_vertex_index)
{
  using Input_vertex = typename boost::graph_traits<InputGraph>::vertex_descriptor;
  using Output_vertex = typename boost::graph_traits<OutputGraph>::vertex_descriptor;

  auto input_vertex_index_map = get(boost::vertex_index, input_graph);
  std::unordered_map<Input_vertex, Output_vertex> input_vertex_to_output_vertex_map;
  auto output_vertex_to_input_vertex_map =
    boost::make_vector_property_map<Input_vertex>(get(boost::vertex_index, output_border_graph));
  std::set<Input_vertex> output_corner_to_keep;
  // Copy border vertices to the output graph
  for (auto input_vertex : boost::make_iterator_range(vertices(input_graph)))
  {
    if (!get(is_border_map, input_vertex))
      continue;
    // Copy the border vertex to the output graph
    auto output_vertex = add_vertex(next_vertex_index++, output_border_graph);
    put(output_point_map, output_vertex, get(input_point_map, input_vertex));
    put(output_vertex_to_input_vertex_map, output_vertex, input_vertex);
    input_vertex_to_output_vertex_map[input_vertex] = output_vertex;
    // Keep corner adjacent to a non-border vertex
    if (out_degree(input_vertex, input_graph) == 2)
      continue;
    for (auto edge : boost::make_iterator_range(out_edges(input_vertex, input_graph)))
    {
      auto target_vertex = target(edge, input_graph);
      if (!get(is_border_map, target_vertex))
      {
        output_corner_to_keep.insert(output_vertex);
        break;
      }
    }
  }
  // Add edges between copied border vertices in the output graph
  for (auto output_vertex : boost::make_iterator_range(vertices(output_border_graph)))
  {
    auto input_vertex = get(output_vertex_to_input_vertex_map, output_vertex);
    auto input_vertex_index = get(input_vertex_index_map, input_vertex);
    for (auto edge : boost::make_iterator_range(out_edges(input_vertex, input_graph)))
    {
      auto target_vertex = target(edge, input_graph);
      if (input_vertex_index <= get(input_vertex_index_map, target_vertex))
        continue;
      if (get(is_border_map, target_vertex))
      {
        auto output_target_vertex = input_vertex_to_output_vertex_map[target_vertex];
        add_edge(output_vertex, output_target_vertex, output_border_graph);
      }
    }
  }
  CGAL_expensive_assertion_msg(graph_has_unique_edges(output_border_graph),
                                "Error constructing border graph: duplicate edges detected");
  // Remove border elements
  for (auto output_vertex : boost::make_iterator_range(vertices(output_border_graph)))
  {
    if (output_corner_to_keep.count(output_vertex) != 0)
      continue;
    auto input_vertex = get(output_vertex_to_input_vertex_map, output_vertex);
    clear_vertex(input_vertex, input_graph);
    remove_vertex(input_vertex, input_graph);
  }
}

} /* namespace internal */

} /* namespace Feature_graph */

} /* namespace CGAL */


#endif // CGAL_FEATURE_GRAPH_INTERNAL_REMOVE_BORDER_ELEMENTS_H