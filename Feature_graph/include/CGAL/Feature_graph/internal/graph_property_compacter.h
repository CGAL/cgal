// Copyright (c) 2026 GeometryFactory
// All rights reserved.
//
// This file is part of CGAL (www.cgal.org).
//
// $URL$
// $Id$
// SPDX-License-Identifier: GPL-3.0-or-later OR LicenseRef-Commercial
//
// Author(s)     : Ange Clement

#ifndef CGAL_FEATURE_GRAPH_INTERNAL_GRAPH_PROPERTY_COMPACTER_H
#define CGAL_FEATURE_GRAPH_INTERNAL_GRAPH_PROPERTY_COMPACTER_H

#include <CGAL/license/Feature_graph.h>

#include <boost/graph/graph_traits.hpp>
#include <boost/graph/properties.hpp>
#include <boost/property_map/vector_property_map.hpp>

#include <CGAL/Feature_graph/internal/boost_utils.h>

namespace CGAL
{
namespace Feature_graph
{
namespace internal
{

namespace detail {

template <typename Graph, std::size_t... Is, typename... PropertyMaps>
void compact_impl(Graph& graph, std::index_sequence<Is...>, PropertyMaps&... prop_maps) {
    auto index_map = boost::get(boost::vertex_index, graph);
    const std::size_t num_vertices_graph = boost::num_vertices(graph);

    // Copy into new compacted property maps
    auto new_maps = std::make_tuple(
        make_vector_property_map<typename PropertyMaps::value_type>(num_vertices_graph, index_map)...
    );

    std::size_t new_idx = 0;
    for (auto v : boost::make_iterator_range(boost::vertices(graph))) {
        auto old_vals = std::make_tuple(std::move(prop_maps[v])...);
        boost::put(index_map, v, new_idx++);
        ((std::get<Is>(new_maps)[v] = std::move(std::get<Is>(old_vals))), ...);
    }

    ((prop_maps = std::move(std::get<Is>(new_maps))), ...);
}

} // namespace detail

// Compacts the graph by reindexing vertices and updating associated property maps accordingly.
// PropertyMaps is a variadic list of ``boost::vector_property_map` associated with the graph vertex indices.
template <typename Graph, typename... PropertyMaps>
void compact_graph_and_property(Graph& graph, PropertyMaps&... prop_maps)
{
  detail::compact_impl(graph, std::index_sequence_for<PropertyMaps...>{}, prop_maps...);
}


struct Index_property_builder
{
  template <typename InputGraph, typename OutputGraph>
  auto operator()(const InputGraph&, const OutputGraph& output_graph, const typename boost::graph_traits<InputGraph>::vertex_descriptor&) const
  {
    return num_vertices(output_graph);
  }
};

// // Copy and compacts the graph and properties by removing unused vertices and updating property maps accordingly.
// // OutputGraphBundledPropertyBuilder constructs the bundled property for a new vertex in the output graph, defining:
// //   `template <typename InputGraph, typename OutputGraph, typename OutputGraphBundledPropertyBuilder>
// //   InputGraphVertexproperty operator()(const InputGraph&, const OutputGraph&, const typename boost::graph_traits<InputGraph>::vertex_descriptor&)`
// // where `InputGraphVertexproperty` is the type of the bundled property for the input graph's vertex.
// // PropertyMapPairs is a pair of property maps for the input and output graphs.
// template <typename InputGraph, typename OutputGraph, typename OutputGraphBundledPropertyBuilder, typename... PropertyMapPairs>
// void copy_and_compact_graph_and_properties(const InputGraph& input_graph, OutputGraph& output_graph,
//   const OutputGraphBundledPropertyBuilder& output_graph_bundled_property_builder, PropertyMapPairs&... property_map_pairs)
// {
//   using Input_vertex = typename boost::graph_traits<InputGraph>::vertex_descriptor;
//   using Output_vertex = typename boost::graph_traits<OutputGraph>::vertex_descriptor;
//   auto vertex_mapping = boost::make_vector_property_map<Output_vertex>(get(boost::vertex_index, input_graph));
//   // copy the vertices and their properties
//   for (auto v : boost::make_iterator_range(vertices(input_graph))) {
//     Output_vertex new_v = add_vertex(output_graph, output_graph_bundled_property_builder(input_graph, output_graph, v));
//     put(vertex_mapping, v, new_v);
//     for (auto& property_map_pair : {property_map_pairs...})
//     {
//       auto& input_property_map = property_map_pair.first;
//       auto& output_property_map = property_map_pair.second;
//       put(output_property_map, new_v, get(input_property_map, v));
//     }
//   }
//   // copy edges
//   for (auto e : boost::make_iterator_range(edges(input_graph))) {
//     auto src = source(e, input_graph);
//     auto tgt = target(e, input_graph);
//     add_edge(get(vertex_mapping, src), get(vertex_mapping, tgt), output_graph);
//   }
// }

// // Copy the graph and compact properties by removing unused vertices.
// // PropertyMapTuples is a pack of tuples containing the property maps for the input and output graphs.
// // This tuple may have a third element, which is a callable used to transfer the property from the input graph to the output graph, defining:
// //   `template <typename InputGraph, typename OutputGraph, typename OutputGraphBundledPropertyBuilder>
// //   InputGraphVertexProperty operator()(const InputGraph&, const OutputGraph&, const typename boost::graph_traits<InputGraph>::vertex_descriptor&)`
// // where `InputGraphVertexProperty` is the type of the bundled property for the input graph's vertex.
// template <typename InputGraph, typename OutputGraph, typename... PropertyMapTuples>
// void copy_and_compact_graph_and_properties(const InputGraph& input_graph, OutputGraph& output_graph, PropertyMapTuples&... property_map_tuples)
// {
//   using Input_vertex = typename boost::graph_traits<InputGraph>::vertex_descriptor;
//   using Output_vertex = typename boost::graph_traits<OutputGraph>::vertex_descriptor;
//   // called for each vertex during the copy to transfer properties
//   auto vertex_copier = [&](const Input_vertex& v, const Output_vertex& new_v) {
//     for (auto& property_map_tuple : {property_map_tuples...})
//     {
//       auto& input_property_map = std::get<0>(property_map_tuple);
//       auto& output_property_map = std::get<1>(property_map_tuple);
//       if (std::tuple_size<decltype(property_map_tuple)>::value > 2)
//       {
//         auto& copier = std::get<2>(property_map_tuple);
//         put(output_property_map, new_v, copier(input_graph, output_graph, get(input_property_map, v), v));
//       }
//       else
//       {
//         put(output_property_map, new_v, get(input_property_map, v));
//       }
//     }
//   };
//   if (&input_graph == &output_graph)
//   {
//     // If the input and output graphs are the same, process only properties and return early.
//     for (auto v : boost::make_iterator_range(vertices(input_graph)))
//       vertex_copier(v, v);
//     return;
//   }
//   boost::copy_graph(input_graph, output_graph, boost::vertex_copy(vertex_copier));
// }

} // namespace internal
} // namespace Feature_graph
} // namespace CGAL

#endif // CGAL_FEATURE_GRAPH_INTERNAL_GRAPH_PROPERTY_COMPACTER_H