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
#include <boost/iterator/function_output_iterator.hpp>

namespace CGAL
{
namespace Feature_graph
{
namespace internal
{

// an associative property map that provides default values for missing keys
template <typename AssociativeContainer>
class Default_associative_property_map
    : public boost::put_get_helper<
          typename AssociativeContainer::mapped_type&,
          Default_associative_property_map<AssociativeContainer>> {
public:
    using key_type = typename AssociativeContainer::key_type;
    using value_type = typename AssociativeContainer::mapped_type;
    using reference = value_type&;
    using category = boost::lvalue_property_map_tag;
    Default_associative_property_map(
      AssociativeContainer& c, const value_type& default_val = value_type{})
        : container_(&c), default_val_(default_val) {}
    reference operator[](const key_type& k) const {
        return container_->try_emplace(k, default_val_).first->second;
    }
private:
    AssociativeContainer* container_;
    value_type default_val_;
};

template <class AssociativeContainer>
Default_associative_property_map<AssociativeContainer>
make_default_assoc_property_map(
  AssociativeContainer& c, const typename AssociativeContainer::mapped_type& default_val)
{
  return Default_associative_property_map<AssociativeContainer>(c, default_val);
}

template <typename Vertex, typename VertexSelectionPredicate, typename OutputIterator>
struct Predicate_bfs_visitor : boost::default_bfs_visitor
{
  const VertexSelectionPredicate& selection_predicate;
  std::map<Vertex, boost::default_color_type>& colors;
  OutputIterator output;

  Predicate_bfs_visitor(const VertexSelectionPredicate& selection_predicate,
                        std::map<Vertex, boost::default_color_type>& colors,
                        OutputIterator output)
    : selection_predicate(selection_predicate), colors(colors), output(output)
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
    if (color == boost::white_color && !selection_predicate(vertex))
      color = boost::black_color;
  }
};

template <typename Graph, typename VertexSelectionPredicate, typename OutputIterator>
void connected_vertices_in_predicate(
  const Graph& graph,
  typename boost::graph_traits<Graph>::vertex_descriptor start,
  const VertexSelectionPredicate& selection_predicate, OutputIterator output)
{
  using Vertex = typename boost::graph_traits<Graph>::vertex_descriptor;
  std::map<Vertex, boost::default_color_type> colors;
  boost::queue<Vertex> queue;
  boost::breadth_first_visit(
    graph, start, queue,
    Predicate_bfs_visitor(selection_predicate, colors, output),
    make_default_assoc_property_map(colors, boost::white_color));
}

template <typename Graph, typename VertexSelectionPredicate>
std::size_t count_connected_vertices_in_predicate(
  const Graph& graph,
  typename boost::graph_traits<Graph>::vertex_descriptor start,
  const VertexSelectionPredicate& selection_predicate)
{
  using Vertex = typename boost::graph_traits<Graph>::vertex_descriptor;
  std::map<Vertex, boost::default_color_type> colors;
  boost::queue<Vertex> queue;
  std::size_t count = 0;
  auto counting_output = boost::make_function_output_iterator([&count](Vertex) { ++count; });
  boost::breadth_first_visit(
    graph, start, queue,
    Predicate_bfs_visitor(selection_predicate, colors, counting_output),
    make_default_assoc_property_map(colors, boost::white_color));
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
