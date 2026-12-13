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

#ifndef CGAL_FEATURE_GRAPH_INTERNAL_BOOST_UTILS_H
#define CGAL_FEATURE_GRAPH_INTERNAL_BOOST_UTILS_H

#include <CGAL/license/Feature_graph.h>

#include <cstddef>
#include <functional>
#include <map>
#include <set>
#include <utility>
#include <boost/graph/breadth_first_search.hpp>
#include <boost/graph/graph_traits.hpp>
#include <boost/pending/queue.hpp>
#include <boost/property_map/property_map.hpp>
#include <boost/property_map/vector_property_map.hpp>
#include <boost/range/iterator_range.hpp>

namespace CGAL
{
namespace Feature_graph
{
namespace internal
{

template <typename Vertex, typename VertexPredicate, typename OutputIterator>
struct Predicate_bfs_visitor : boost::default_bfs_visitor
{
  const VertexPredicate& predicate;
  std::map<Vertex, boost::default_color_type>& colors;
  OutputIterator output;

  Predicate_bfs_visitor(const VertexPredicate& predicate,
                        std::map<Vertex, boost::default_color_type>& colors,
                        OutputIterator output)
    : predicate(predicate), colors(colors), output(output)
  {}

  template <typename Graph>
  void discover_vertex(Vertex vertex, const Graph&)
  {
    *output++ = vertex;
  }

  template <typename Edge, typename Graph>
  void examine_edge(Edge edge, const Graph& graph)
  {
    const Vertex vertex = target(edge, graph);
    auto& color = colors[vertex];
    if (color == boost::white_color && !predicate(vertex))
      color = boost::black_color;
  }
};

template <typename Graph, typename VertexPredicate, typename OutputIterator>
void connected_vertices_in_predicate(
  const Graph& graph,
  typename boost::graph_traits<Graph>::vertex_descriptor start,
  const VertexPredicate& predicate, OutputIterator output)
{
  using Vertex = typename boost::graph_traits<Graph>::vertex_descriptor;
  std::map<Vertex, boost::default_color_type> colors;
  boost::queue<Vertex> queue;
  boost::breadth_first_visit(
    graph, start, queue,
    Predicate_bfs_visitor(predicate, colors, output),
    boost::make_assoc_property_map(colors));
}

template <typename Graph, typename VertexPredicate>
std::size_t count_connected_vertices_in_predicate(
  const Graph& graph,
  typename boost::graph_traits<Graph>::vertex_descriptor start,
  const VertexPredicate& predicate)
{
  using Vertex = typename boost::graph_traits<Graph>::vertex_descriptor;
  std::map<Vertex, boost::default_color_type> colors;
  boost::queue<Vertex> queue;
  std::size_t count = 0;
  auto counting_output = boost::make_function_output_iterator([&count](Vertex) { ++count; });
  boost::breadth_first_visit(
    graph, start, queue,
    Predicate_bfs_visitor(predicate, colors, counting_output),
    boost::make_assoc_property_map(colors));
  return count;
}

template<typename T, typename IndexMap>
boost::vector_property_map<T, IndexMap>
make_vector_property_map(std::size_t initial_size, IndexMap index)
{
    return boost::vector_property_map<T, IndexMap>(initial_size, index);
}

template <typename Graph>
bool graph_has_unique_edges(const Graph& graph)
{
  using Vertex = typename boost::graph_traits<Graph>::vertex_descriptor;
  std::set<std::pair<Vertex, Vertex>> vertex_pairs;
  for (const auto& edge : boost::make_iterator_range(edges(graph)))
  {
    Vertex a = source(edge, graph);
    Vertex b = target(edge, graph);
    if (std::less<Vertex>()(b, a))
      std::swap(a, b);
    if (!vertex_pairs.emplace(a, b).second)
      return false;
  }
  return true;
}

} // namespace internal
} // namespace Feature_graph
} // namespace CGAL

#endif // CGAL_FEATURE_GRAPH_INTERNAL_BOOST_UTILS_H
