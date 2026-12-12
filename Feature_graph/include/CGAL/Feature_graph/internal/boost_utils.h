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

template <typename FaceVertex, typename VertexPredicate, typename OutputIterator>
struct Face_bfs_visitor : boost::default_bfs_visitor
{
  const VertexPredicate& predicate;
  std::map<FaceVertex, boost::default_color_type>& colors;
  OutputIterator output;

  Face_bfs_visitor(const VertexPredicate& predicate,
                   std::map<FaceVertex, boost::default_color_type>& colors,
                   OutputIterator output)
    : predicate(predicate), colors(colors), output(output)
  {}

  template <typename Graph>
  void discover_vertex(FaceVertex vertex, const Graph&)
  {
    *output++ = vertex;
  }

  template <typename Edge, typename Graph>
  void examine_edge(Edge edge, const Graph& graph)
  {
    const FaceVertex vertex = target(edge, graph);
    auto& color = colors[vertex];
    if (color == boost::white_color && !predicate(vertex))
      color = boost::black_color;
  }
};

template <typename FaceGraph, typename VertexPredicate, typename OutputIterator>
void breadth_first_visit_faces(
  const FaceGraph& face_graph,
  typename boost::graph_traits<FaceGraph>::vertex_descriptor start,
  const VertexPredicate& predicate, OutputIterator output)
{
  using Face_vertex = typename boost::graph_traits<FaceGraph>::vertex_descriptor;
  std::map<Face_vertex, boost::default_color_type> colors;
  boost::queue<Face_vertex> queue;
  boost::breadth_first_visit(
    face_graph, start, queue,
    Face_bfs_visitor<Face_vertex, VertexPredicate, OutputIterator>(predicate, colors, output),
    boost::make_assoc_property_map(colors));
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
