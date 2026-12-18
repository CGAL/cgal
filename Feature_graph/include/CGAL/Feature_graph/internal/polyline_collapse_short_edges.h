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

#ifndef CGAL_FEATURE_GRAPH_INTERNAL_POLYLINE_COLLAPSE_SHORT_EDGES_H
#define CGAL_FEATURE_GRAPH_INTERNAL_POLYLINE_COLLAPSE_SHORT_EDGES_H

#include <CGAL/license/Feature_graph.h>

#include <CGAL/Feature_graph/internal/feature_graph_definitions.h>
#include <CGAL/Feature_graph/internal/polyline_regularizer.h>
#include <CGAL/assertions.h>
#include <CGAL/squared_distance_3.h>

#include <cstddef>
#include <iterator>
#include <set>
#include <utility>
#include <vector>

#include <boost/graph/graph_traits.hpp>
#include <boost/property_map/property_map.hpp>
#include <boost/range/iterator_range.hpp>

namespace CGAL
{
namespace Feature_graph
{
namespace internal
{

// Class to collapse short edges in a polyline feature graph.
// Border elements are preserved during edge collapse.
template <typename FT, typename FeatureGraph, typename PointMap, typename Lines, typename BorderMap>
class Polyline_edge_collapser
{
  using Feature_vertex = typename boost::graph_traits<FeatureGraph>::vertex_descriptor;
  using Vertex_line = Line<Feature_vertex>;
  using Corner_map = Corner_to_lines<Feature_vertex>;

  FeatureGraph& graph_;
  const PointMap& points_;
  Lines& lines_;
  Corner_map& corners_;
  const BorderMap& border_;
  FT squared_distance_limit_;

  bool is_short(Feature_vertex a, Feature_vertex b) const
  {
    return CGAL::squared_distance(get(points_, a), get(points_, b)) < squared_distance_limit_;
  }

  void remove_line_corners(std::size_t line_index)
  {
    const Vertex_line& line = lines_[line_index];
    corners_.at(line.front()).erase(line_index);
    if (line.front() != line.back())
      corners_.at(line.back()).erase(line_index);
  }

  void add_line_corners(std::size_t line_index)
  {
    const Vertex_line& line = lines_[line_index];
    corners_[line.front()].insert(line_index);
    if (line.front() != line.back())
      corners_[line.back()].insert(line_index);
  }

  void remove_isolated_vertex(Feature_vertex vertex)
  {
    if (out_degree(vertex, graph_) == 0)
    {
      CGAL_assertion(corners_.at(vertex).empty());
      // corners_.erase(vertex);
      remove_vertex(vertex, graph_);
    }
  }

  // Remove isolated vertex, turn a two-edge loop into its single surviving edge,
  // remove duplicate edges.
  void normalize_line(std::size_t line_index)
  {
    Vertex_line& line = lines_[line_index];
    if (line.empty())
      return;
    // remove single-vertex
    if (line.size() == 1 || (line.size() == 2 && line.front() == line.back()))
    {
      const Feature_vertex vertex = line.front();
      if (line.size() == 2)
        remove_edge(vertex, vertex, graph_);
      remove_line_corners(line_index);
      line.clear();
      remove_isolated_vertex(vertex);
      return;
    }
    // remove two-edge loop [A,B,A]
    if (line.size() == 3 && line.front() == line.back())
    {
      line.pop_back();
      corners_[line.back()].insert(line_index);
    }
    // remove other lines duplicates
    if (line.size() == 2)
    {
      for (std::size_t other_index : corners_.at(line.front()))
      {
        const Vertex_line& other = lines_[other_index];
        if (other_index != line_index && other.size() == 2 &&
            ((other.front() == line.front() && other.back() == line.back()) ||
             (other.front() == line.back() && other.back() == line.front())))
        {
          remove_line_corners(line_index);
          line.clear();
          break;
        }
      }
    }
  }

  void remove_interior_vertex(Vertex_line& line, typename Vertex_line::iterator it)
  {
    const Feature_vertex previous = *std::prev(it);
    const Feature_vertex vertex = *it;
    const Feature_vertex next = *std::next(it);
    clear_vertex(vertex, graph_);
    remove_vertex(vertex, graph_);
    line.erase(it);
    if (previous != next && !edge(previous, next, graph_).second)
      add_edge(previous, next, graph_);
  }

  void collapse_line_interior(std::size_t line_index)
  {
    Vertex_line& line = lines_[line_index];
    auto current = line.begin();
    while (line.size() > 2 && std::next(current) != std::prev(line.end()))
    {
      auto next = std::next(current);
      if (is_short(*current, *next) && !get(border_, *next))
      {
        remove_interior_vertex(line, next);
        normalize_line(line_index);
        if (line.size() <= 2)
          return;
      }
      else
        current = next;
    }
    // remove short edge at the end of the line
    while (line.size() > 2 &&
           is_short(*std::prev(line.end(), 2), line.back()) &&
           !get(border_, *std::prev(line.end(), 2)))
    {
      remove_interior_vertex(line, std::prev(line.end(), 2));
      normalize_line(line_index);
    }
  }

  // Keep the endpoint which is on the border.
  void collapse_endpoints(std::size_t line_index)
  {
    Vertex_line& line = lines_[line_index];
    Feature_vertex front = line.front();
    Feature_vertex back = line.back();
    if (!get(border_, front) && get(border_, back))
      std::swap(front, back);
    std::set<std::size_t> adjacent = corners_.at(front);
    adjacent.insert(corners_.at(back).begin(), corners_.at(back).end());
    adjacent.erase(line_index);
    remove_line_corners(line_index);
    line.clear();

    std::vector<Feature_vertex> neighbors;
    for (auto e : boost::make_iterator_range(out_edges(back, graph_)))
    {
      const Feature_vertex neighbor = target(e, graph_);
      if (neighbor != front)
        neighbors.push_back(neighbor);
    }
    for (Feature_vertex neighbor : neighbors)
      if (!edge(front, neighbor, graph_).second)
        add_edge(front, neighbor, graph_);

    std::set<Feature_vertex> two_vertex_neighbors;
    for (std::size_t adjacent_index : adjacent)
    {
      Vertex_line& adjacent_line = lines_[adjacent_index];
      remove_line_corners(adjacent_index);
      if (adjacent_line.front() == back)
        adjacent_line.front() = front;
      if (adjacent_line.back() == back)
        adjacent_line.back() = front;
      // remove single-vertex line [A,A]
      if (adjacent_line.size() == 2 && adjacent_line.front() == adjacent_line.back())
      {
        adjacent_line.clear();
        continue;
      }
      // transform three-vertex loop [A,B,A] into two-vertex line [A,B]
      if (adjacent_line.size() == 3 && adjacent_line.front() == adjacent_line.back())
        adjacent_line.pop_back();
      // remove duplicates
      if (adjacent_line.size() == 2)
      {
        const Feature_vertex neighbor =
          adjacent_line.front() == front ? adjacent_line.back() : adjacent_line.front();
        if (!two_vertex_neighbors.insert(neighbor).second)
        {
          adjacent_line.clear();
          continue;
        }
      }
      add_line_corners(adjacent_index);
    }

    clear_vertex(back, graph_);
    CGAL_assertion(corners_.at(back).empty());
    remove_vertex(back, graph_);
    remove_isolated_vertex(front);
  }

public:
  Polyline_edge_collapser(FT distance, FeatureGraph& graph, const PointMap& points,
                          Lines& lines, Corner_map& corners, const BorderMap& border)
    : graph_(graph), points_(points), lines_(lines), corners_(corners),
      border_(border), squared_distance_limit_(distance * distance)
  {}

  void run()
  {
    for (std::size_t line_index = 0; line_index < lines_.size(); ++line_index)
    {
      normalize_line(line_index);
      Vertex_line& line = lines_[line_index];
      if (line.size() > 2)
        collapse_line_interior(line_index);
      if (line.size() == 2 && is_short(line.front(), line.back()))
        collapse_endpoints(line_index);
    }
  }
};

// Collapse short edges and isolated vertices, updating the lines and corner map.
// At zero distance, only isolated vertices are removed and degenerate lines normalized.
// Erasing a line element and removing a vertex must preserve other iterators and descriptors.
template <typename FT, typename FeatureGraph, typename PointMap, typename Lines, typename BorderMap>
void collapse_short_edges(
  FT distance, FeatureGraph& feature_graph, const PointMap& points,
  Lines& lines,
  Corner_to_lines<typename boost::graph_traits<FeatureGraph>::vertex_descriptor>& corner_to_lines,
  const BorderMap& border)
{
  Polyline_edge_collapser<FT, FeatureGraph, PointMap, Lines, BorderMap>(
    distance, feature_graph, points, lines, corner_to_lines, border).run();
}

} // namespace internal
} // namespace Feature_graph
} // namespace CGAL

#endif // CGAL_FEATURE_GRAPH_INTERNAL_POLYLINE_COLLAPSE_SHORT_EDGES_H
