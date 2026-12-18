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

} // namespace internal
} // namespace Feature_graph
} // namespace CGAL

#endif // CGAL_FEATURE_GRAPH_INTERNAL_GRAPH_PROPERTY_COMPACTER_H