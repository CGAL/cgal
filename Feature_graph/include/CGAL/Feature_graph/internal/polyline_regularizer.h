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

#ifndef CGAL_FEATURE_GRAPH_INTERNAL_POLYLINE_REGULARIZER_H
#define CGAL_FEATURE_GRAPH_INTERNAL_POLYLINE_REGULARIZER_H

#include <CGAL/license/Feature_graph.h>

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <iterator>
#include <limits>
#include <map>
#include <set>
#include <utility>
#include <vector>

#include <boost/graph/graph_traits.hpp>
#include <boost/graph/adjacency_list.hpp>
#include <boost/property_map/property_map.hpp>
#include <boost/range/iterator_range.hpp>

#include <CGAL/assertions.h>
#include <CGAL/boost/graph/split_graph_into_polylines.h>
#include <CGAL/Kernel/global_functions_3.h>
#include <CGAL/squared_distance_3.h>
#include <CGAL/number_utils.h>

#include <CGAL/Feature_graph/internal/feature_graph_definitions.h>
#include <CGAL/Feature_graph/internal/graph_thinning.h>

namespace CGAL
{
namespace Feature_graph
{
namespace internal
{

template <typename Vertex>
using Corner_to_lines = std::map<Vertex, std::set<std::size_t> >;

using Line_adjacency_graph =
  boost::adjacency_list<boost::setS, boost::vecS, boost::undirectedS>;

enum class Line_status
{
  not_selected,
  isthmus,
  simple,
  other
};

template <typename FT>
struct Constant_line_distance_threshold
{
  FT distance;

  explicit Constant_line_distance_threshold(FT distance)
    : distance(distance)
  {
    CGAL_assertion(distance > 0);
    CGAL_assertion(std::isfinite(distance * distance));
  }

  template <typename Vertex>
  FT operator()(const Vertex&, Line_status) const
  {
    return distance;
  }

  template <typename Vertex>
  FT maximum_threshold(const Vertex&) const
  {
    return distance;
  }
};

// Returns the vertex of the line closest to the given 3D point.
template <typename K, typename PointMap, typename Vertex>
Vertex closest_vertex_to_point(const Line<Vertex>& line,
                              const PointMap& points,
                              const typename K::Point_3& query)
{
  CGAL_precondition(!line.empty());
  if (line.size() == 1)
    return line.front();
  auto closest_it = line.begin();
  typename K::FT min_distance = CGAL::squared_distance(query, get(points, *closest_it));
  for (auto it = std::next(line.begin()); it != line.end(); ++it)
  {
    typename K::FT distance = CGAL::squared_distance(query, get(points, *it));
    if (distance < min_distance)
    {
      min_distance = distance;
      closest_it = it;
    }
  }
  return *closest_it;
}

// loop lines return one endpoint only
template <typename Vertex>
std::vector<Vertex> extract_endpoints(const Line<Vertex>& line)
{
  CGAL_precondition(!line.empty());
  std::vector<Vertex> endpoints_to_check;
  endpoints_to_check.reserve(2);
  endpoints_to_check.push_back(line.front());
  if (line.size() > 1 && line.front() != line.back())
    endpoints_to_check.push_back(line.back());
  return endpoints_to_check;
}

// Select a protected corner if one exists,
// otherwise select the closest vertex to the midpoint of the line's endpoints
template <typename K, typename PointMap, typename Vertex, typename ProtectedPropertyMap>
Vertex select_collapse_point(const Line<Vertex>& line,
                              const PointMap& points,
                              const ProtectedPropertyMap& protected_property_map)
{
  CGAL_precondition(!line.empty());
  auto corners = extract_endpoints(line);
  for (auto vertex : corners)
    if (get(protected_property_map, vertex))
      return vertex;
  return closest_vertex_to_point<K>(line, points, CGAL::midpoint(get(points, corners.front()), get(points, corners.back())));
}

/*!
\brief Selects short or geometrically duplicated polylines.

A line is selected if its length is at most the configured threshold, or if every
vertex of the line is within its threshold of another line. The distance test is
directed: it measures this line against each other line, not vice versa.

The regularizer also calls `collect_potentially_updated_lines()` after a line
changes or is removed. The selector must write every other line index whose
selection result could have changed to the supplied output iterator; it need not
write the changed line's own index. `should_delete_line()` receives the
topological status of the line.
*/
template <typename K, typename ThresholdProvider = Constant_line_distance_threshold<typename K::FT>>
class Double_line_selector
{
  using FT = typename K::FT;
  ThresholdProvider threshold_provider_;

  template <typename Vertex>
  FT threshold(const Vertex& vertex, Line_status status) const
  {
    return threshold_provider_(vertex, status);
  }

  // The relaxed threshold avoids missing candidates near the selection boundary.
  // TODO: Replace this fixed tolerance with a scale-aware comparison.
  template <typename Vertex>
  FT update_threshold_squared(const Vertex& vertex) const
  {
    const FT value = threshold_provider_.maximum_threshold(vertex);
    return value * value * FT(1 + 1.e-3);
  }

  template <typename FT, typename PointMap, typename Vertex>
  FT line_length(const Line<Vertex>& line, const PointMap& points, FT stop_after = std::numeric_limits<FT>::max()) const
  {
    FT length = 0.;
    auto prev_it = line.begin();
    for (auto it = std::next(line.begin()); it != line.end(); ++it)
    {
      length += CGAL::sqrt(CGAL::squared_distance(get(points, *prev_it), get(points, *it)));
      if (length > stop_after)
        return length;
      prev_it = it;
    }
    return length;
  }

  template <typename PointMap, typename Vertex>
  FT point_to_line_squared_distance(const Vertex& point,
                                        const Line<Vertex>& line,
                                        const PointMap& points) const
  {
    const auto& query = get(points, point);
    if (line.size() == 1)
      return CGAL::squared_distance(query, get(points, line.front()));

    FT min_distance = (std::numeric_limits<FT>::max)();
    auto prev_it = line.begin();
    for (auto it = std::next(line.begin()); it != line.end(); ++it)
    {
      typename K::Segment_3 segment(get(points, *prev_it), get(points, *it));
      min_distance = (std::min)(min_distance,
        CGAL::squared_distance(query, segment));
      prev_it = it;
    }
    return min_distance;
  }

  // true if every vertex of the line is within its threshold of another line.
  // The distance test is directed: it measures this line against each other line, not vice versa.
  template <typename PointMap, typename Vertex>
  bool is_double_line_against_other_line(const Line<Vertex>& line,
                                         const Line<Vertex>& other_line,
                                         const PointMap& points,
                                         Line_status status) const
  {
    if (line.empty() || other_line.empty())
      return false;
    for (const Vertex& point : line)
    {
      const FT distance_threshold = threshold(point, status);
      CGAL_precondition(distance_threshold >= 0);
      if (point_to_line_squared_distance(point, other_line, points) >
          distance_threshold * distance_threshold)
        return false;
    }
    return true;
  }

public:
  explicit Double_line_selector(ThresholdProvider threshold_provider)
    : threshold_provider_(std::move(threshold_provider))
  {}

  template <typename Graph, typename PointMap, typename Vertex>
  bool should_delete_line(const Graph&,
                          std::size_t line_index,
                          const Polyline<Vertex>& lines,
                          Line_status status,
                          const PointMap& point_map) const
  {
    const Line<Vertex>& line = lines[line_index];
    if (line.empty())
      return false;

    FT minimum_threshold = (std::numeric_limits<FT>::max)();
    for (const Vertex& vertex : line)
    {
      const FT distance_threshold = threshold(vertex, status);
      CGAL_precondition(distance_threshold >= 0);
      minimum_threshold = (std::min)(minimum_threshold, distance_threshold);
    }
    if (line_length(line, point_map, minimum_threshold) <= minimum_threshold)
      return true;

    for (std::size_t other_line_index = 0; other_line_index < lines.size(); ++other_line_index)
      if (other_line_index != line_index &&
          is_double_line_against_other_line(
            line, lines[other_line_index], point_map, status))
        return true;
    return false;
  }

  // computes the lines that may be updated after removing the input line.
  // TODO: Use a spatial acceleration structure to avoid scanning all lines.
  template <typename PointMap, typename Vertex, typename OutputIterator>
  void collect_potentially_updated_lines(std::size_t line_index,
                                         const Polyline<Vertex>& lines,
                                         const PointMap& point_map,
                                         OutputIterator output) const
  {
    if (lines[line_index].empty())
      return;

    for (std::size_t other_line_index = 0; other_line_index < lines.size(); ++other_line_index)
    {
      if (other_line_index == line_index || lines[other_line_index].empty())
        continue;
      bool potentially_double = true;
      for (const Vertex& point : lines[other_line_index])
        if (point_to_line_squared_distance(point, lines[line_index], point_map) >
            update_threshold_squared(point))
        {
          potentially_double = false;
          break;
        }
      if (potentially_double)
        *output++ = other_line_index;
    }
  }
};

template <typename Graph>
struct Polyline_vertex_collector
{
  using Vertex = typename boost::graph_traits<Graph>::vertex_descriptor;

  Polyline<Vertex>& lines;

  Polyline_vertex_collector(Polyline<Vertex>& polylines)
    : lines(polylines)
  {}

  void start_new_polyline()
  {
    lines.emplace_back();
  }

  void add_node(Vertex vertex)
  {
    lines.back().push_back(vertex);
  }

  void end_polyline() {}
};

template <typename Graph>
Polyline<typename boost::graph_traits<Graph>::vertex_descriptor>
extract_polylines(const Graph& graph)
{
  using Vertex = typename boost::graph_traits<Graph>::vertex_descriptor;
  Polyline<Vertex> lines;
  Polyline_vertex_collector<Graph> collector(lines);
  // specify the vertex ordering based on the vertex index map for deterministic behavior
  auto vertex_index_map = get(boost::vertex_index, graph);
  auto less = [&](Vertex v1, Vertex v2) {
    return get(vertex_index_map, v1) < get(vertex_index_map, v2);
  };
  CGAL::split_graph_into_polylines(graph, collector, CGAL::internal::IsTerminalDefault(), less);
  return lines;
}

// Create lines with only protected elements, split lines on isolated protected vertices,
// and shift floating loops (loops with degree 2 corner) into its protected vertex
template <typename Graph, typename ProtectedPropertyMap>
Polyline<typename boost::graph_traits<Graph>::vertex_descriptor>
extract_polylines_with_protection(const Graph& graph,
                                  const ProtectedPropertyMap& protected_property_map)
{
  using Vertex = typename boost::graph_traits<Graph>::vertex_descriptor;
  Polyline<Vertex> lines = extract_polylines(graph);
  // for each line, search for a protected vertex that is not a corner
  for (std::size_t line_index = 0; line_index < lines.size(); ++line_index)
  {
    Line<Vertex>& line = lines[line_index];
    CGAL_assertion(!line.empty());
    if (line.size() <= 2)
      continue;
    // on floating loops, shift the line endpoint on the protected vertex
    if (line.front() == line.back() && out_degree(line.front(), graph) == 2)
    {
      auto it = std::find_if(line.begin(), line.end(), [&](Vertex v) {
        return get(protected_property_map, v);
      });
      // transforms (front, A*, it, B*, back) into (it, B*, front, A*, it)
      if (it != line.end() && it != line.begin())
      {
        CGAL_assertion(it != std::prev(line.end()));
        line.pop_back();
        std::rotate(line.begin(), it, line.end());
        line.push_back(line.front());
      }
    }
    // split the line when the protection status of vertices changes along the line
    bool should_be_fully_protected =
      get(protected_property_map, line.front()) &&
      get(protected_property_map, *std::next(line.begin()));
    auto last_it = std::prev(line.end());
    for (auto it = std::next(line.begin()); it != last_it; ++it)
    {
      Vertex vertex = *it;
      if (should_be_fully_protected != get(protected_property_map, vertex))
      {
        // split the line at this protected vertex
        auto new_corner_it = should_be_fully_protected ? std::prev(it) : it;
        Line<Vertex> new_line(new_corner_it, line.end());
        line.erase(std::next(new_corner_it), line.end());
        // push the new line, it will be handled in subsequent iterations.
        lines.push_back(std::move(new_line)); // may invalidates iterators to `line`
        break;
      }
    }
  }
  return lines;
}

// returns a map that associates a vector of adjacent lines (index of line in `lines`) for each corner
template <typename Vertex>
Corner_to_lines<Vertex> make_corner_to_lines(const Polyline<Vertex>& lines)
{
  Corner_to_lines<Vertex> corner_to_lines;
  for (std::size_t line_index = 0; line_index < lines.size(); ++line_index)
  {
    const Line<Vertex>& line = lines[line_index];
    if (line.empty())
      continue;
    corner_to_lines[line.front()].insert(line_index);
    if (line.size() > 1 && line.front() != line.back())
      corner_to_lines[line.back()].insert(line_index);
  }
  return corner_to_lines;
}

// Constructs the line adjacency graph where each line is a vertex and edges exist between lines sharing a corner.
template <typename Vertex>
Line_adjacency_graph make_line_adjacency(
  const Corner_to_lines<Vertex>& corner_to_lines,
  std::size_t number_of_lines)
{
  Line_adjacency_graph line_adjacency(number_of_lines);
  for (const auto& entry : corner_to_lines)
  {
    const std::set<std::size_t>& lines_at_corner = entry.second;
    for (auto it = lines_at_corner.begin(); it != lines_at_corner.end(); ++it)
      for (auto jt = std::next(it); jt != lines_at_corner.end(); ++jt)
        add_edge(*it, *jt, line_adjacency);
  }
  return line_adjacency;
}

// true iff one corner is incident to this line only (floating loops are considered isthmuses)
template <typename Vertex>
bool is_line_isthmus(std::size_t line_index,
                     const Polyline<Vertex>& lines,
                     const Corner_to_lines<Vertex>& corner_to_lines)
{
  const Line<Vertex>& line = lines[line_index];
  if (line.size() < 2)
    return true;
  return corner_to_lines.at(line.front()).size() == 1 ||
         corner_to_lines.at(line.back()).size() == 1;
}

inline bool is_line_simple(std::size_t line_index,
                           const Line_adjacency_graph& line_adjacency)
{
  using Vertex = typename boost::graph_traits<Line_adjacency_graph>::vertex_descriptor;
  return is_vertex_locally_connected(static_cast<Vertex>(line_index), line_adjacency);
}

// returns true for
//  - simple lines with protected non-corner vertices (or with only two endpoints that are protected)
//  - non-simple lines that have two protected corners
//  - isthmus lines with a protected isthmus corner (degree 1)
//    - includes floating loop (same corner of degree 2) with one protected endpoint
// assumes lines are either fully protected, or may contain protected endpoints only
template <typename Vertex, typename ProtectedPropertyMap>
bool is_line_protected(
  std::size_t line_index,
  const Polyline<Vertex>& lines,
  const Corner_to_lines<Vertex>& corner_to_lines,
  const Line_status& status,
  const ProtectedPropertyMap& protected_property_map)
{
  const Line<Vertex>& line = lines[line_index];
  if (line.empty())
    return false;
  // TODO: protect two corner simple lines only if they were originally protected
  if (status == Line_status::simple && line.size() > 2)
    return get(protected_property_map, *std::next(line.begin())); // lines are either fully protected or not
  auto endpoints = extract_endpoints(line);
  std::size_t num_protected_endpoints = 0;
  std::size_t num_protected_isthmus_endpoints = 0;
  for (const auto& extremities : endpoints)
  {
    if (!get(protected_property_map, extremities))
      continue;
    ++num_protected_endpoints;
    if (corner_to_lines.at(extremities).size() == 1)
      ++num_protected_isthmus_endpoints;
  }
  return num_protected_endpoints == 2 || num_protected_isthmus_endpoints > 0;
}

template <typename LineSelector, typename Graph, typename PointMap, typename Vertex,
          typename ProtectedPropertyMap>
Line_status compute_line_status(
  std::size_t line_index,
  const Polyline<Vertex>& lines,
  const Corner_to_lines<Vertex>& corner_to_lines,
  const Line_adjacency_graph& line_adjacency,
  const LineSelector& line_selector,
  const Graph& graph,
  const PointMap& point_map,
  const ProtectedPropertyMap& protected_property_map)
{
  Line_status status;
  if (is_line_isthmus(line_index, lines, corner_to_lines))
    status = Line_status::isthmus;
  else if (is_line_simple(line_index, line_adjacency))
    status = Line_status::simple;
  else
    status = Line_status::other;

  if (is_line_protected(line_index, lines, corner_to_lines, status, protected_property_map))
    return Line_status::not_selected;
  if (!line_selector.should_delete_line(graph, line_index, lines, status, point_map))
    return Line_status::not_selected;
  return status;
}

// returns indices of adjacent lines
template <typename Vertex>
std::set<std::size_t> get_line_adjacent_lines(
  std::size_t line_index,
  const Polyline<Vertex>& lines,
  const Corner_to_lines<Vertex>& corner_to_lines)
{
  std::set<std::size_t> adjacent_lines;
  const Line<Vertex>& line = lines[line_index];
  if (line.empty())
    return {};
  const auto front = corner_to_lines.find(line.front());
  if (front != corner_to_lines.end())
    adjacent_lines.insert(front->second.begin(), front->second.end());
  const auto back = corner_to_lines.find(line.back());
  if (back != corner_to_lines.end())
    adjacent_lines.insert(back->second.begin(), back->second.end());
  return adjacent_lines;
}

// move elements of `line_to_push` to `line_container`,
// deletes `line_to_push`.
template <typename Vertex>
void merge_lines_following_order(
  std::size_t line_container_index,
  bool reverse_line_container,
  std::size_t line_to_push_index,
  bool reverse_line_to_push,
  Polyline<Vertex>& lines,
  Corner_to_lines<Vertex>& corner_to_lines,
  Line_adjacency_graph& line_adjacency,
  std::set<std::size_t>& lines_updated_by_merge,
  std::vector<Line_status>& lines_status)
{
  Line<Vertex>& line_container = lines[line_container_index];
  Line<Vertex>& line_to_push = lines[line_to_push_index];
  if (reverse_line_container)
    std::reverse(line_container.begin(), line_container.end());
  if (reverse_line_to_push)
    std::reverse(line_to_push.begin(), line_to_push.end());

  const Vertex common_corner = line_container.back();
  CGAL_assertion(common_corner == line_to_push.front());

  // move vertices and delete line.
  corner_to_lines[common_corner].clear();
  const Vertex other_corner = line_to_push.back();
  std::set<std::size_t>& lines_at_other_corner = corner_to_lines[other_corner];
  lines_at_other_corner.erase(line_to_push_index);
  if (other_corner != line_container.front())
    lines_at_other_corner.insert(line_container_index);
  line_container.insert(line_container.end(), std::next(line_to_push.begin()), line_to_push.end());
  line_to_push.clear();

  // update the dual graph: add all neighbors of the line to push to the line container,
  // and disconnect the line to push
  using Dual_vertex = typename boost::graph_traits<Line_adjacency_graph>::vertex_descriptor;
  const Dual_vertex container = static_cast<Dual_vertex>(line_container_index);
  const Dual_vertex pushed = static_cast<Dual_vertex>(line_to_push_index);
  for (auto edge : boost::make_iterator_range(out_edges(pushed, line_adjacency)))
  {
    const Dual_vertex neighbor = target(edge, line_adjacency);
    if (neighbor != container)
      add_edge(container, neighbor, line_adjacency);
  }
  clear_vertex(pushed, line_adjacency);
  lines_updated_by_merge.insert(line_container_index);
  lines_updated_by_merge.insert(line_to_push_index);
  lines_status[line_to_push_index] = Line_status::not_selected;
}

// merges `line_a` and `line_b` around the shared corner `corner`
template <typename Vertex>
void merge_lines_on_corner(
  std::size_t line_index_a,
  std::size_t line_index_b,
  const Vertex& corner,
  Polyline<Vertex>& lines,
  Corner_to_lines<Vertex>& corner_to_lines,
  Line_adjacency_graph& line_adjacency,
  std::set<std::size_t>& lines_updated_by_merge,
  std::vector<Line_status>& lines_status)
{
  if (line_index_a == line_index_b)
    return;
  Line<Vertex>& line_a = lines[line_index_a];
  Line<Vertex>& line_b = lines[line_index_b];
  // do not merge loops (or isolated lines)
  if (line_a.size() < 2 || line_b.size() < 2 ||
      line_a.front() == line_a.back() || line_b.front() == line_b.back())
    return;

  // four way of merging depending on the orientation of A and B.
  if (line_a.front() == corner)
  {
    if (line_b.front() == corner)
    {
      // ( line_A.back() ) --<-- ( line_A.front() [corner_index] line_B.front() ) -->-- ( line_B.back() )
      // take the reverse of line_A and push line_B
      // result: ( line_A.front() ) ----- > ----- ( line_A.back() )
      merge_lines_following_order(line_index_a, true, line_index_b, false, lines,
        corner_to_lines, line_adjacency, lines_updated_by_merge, lines_status);
    }
    else if (line_b.back() == corner)
    {
      // ( line_A.back() ) --<-- ( line_A.front() [corner_index] line_B.back() ) --<-- ( line_B.front() )
      // take line_B and push line_A
      // result: ( line_B.back() ) ----- < ----- ( line_B.front() )
      merge_lines_following_order(line_index_b, false, line_index_a, false, lines,
        corner_to_lines, line_adjacency, lines_updated_by_merge, lines_status);
    }
  }
  else if (line_a.back() == corner)
  {
    if (line_b.front() == corner)
    {
      // ( line_A.front() ) -->-- ( line_A.back() [corner_index] line_B.front() ) -->-- ( line_B.back() )
      // take line_A and push line_B
      // result: ( line_A.front() ) ----- > ----- ( line_A.back() )
      merge_lines_following_order(line_index_a, false, line_index_b, false, lines,
        corner_to_lines, line_adjacency, lines_updated_by_merge, lines_status);
    }
    else if (line_b.back() == corner)
    {
      // ( line_A.front() ) -->-- ( line_A.back() [corner_index] line_B.back() ) --<-- ( line_B.front() )
      // take line_A and push the reverse of line_B
      // result: ( line_A.front() ) ----- > ----- ( line_A.back() )
      merge_lines_following_order(line_index_a, false, line_index_b, true, lines,
        corner_to_lines, line_adjacency, lines_updated_by_merge, lines_status);
    }
  }
}

template <typename Graph, typename Vertex>
void erase_vertex(Graph& graph, const Vertex& vertex)
{
  clear_vertex(vertex, graph);
  remove_vertex(vertex, graph);
}

template <typename Graph, typename Vertex, typename ProtectedPropertyMap>
void remove_graph_path(Graph& graph, const Line<Vertex>& line, const ProtectedPropertyMap& protected_property_map)
{
  if (line.empty())
    return;

  if (line.size() > 2)
  {
    auto last_it = std::prev(line.end());
    for (auto it = std::next(line.begin()); it != last_it; ++it)
      erase_vertex(graph, *it);
  }
  else if (line.size() == 2)
  {
    remove_edge(line.front(), line.back(), graph);
  }

  for (const Vertex& endpoint : extract_endpoints(line))
    if (degree(endpoint, graph) == 0 && !get(protected_property_map, endpoint))
      erase_vertex(graph, endpoint);
}

// assumes `middle` is in `line`
template <typename Graph, typename Vertex>
void collapse_graph_path_to_middle(Graph& graph, const Line<Vertex>& line, const Vertex& middle)
{
  if (line.empty())
    return;

  if (line.size() > 2)
  {
    // erase all vertices except the first, last, and middle
    for (auto it = std::next(line.begin()); it != std::prev(line.end()); ++it)
    {
      const Vertex& vertex = *it;
      if (vertex != middle)
        erase_vertex(graph, vertex);
    }
  }

  std::set<Vertex> endpoints; // loop lines have one endpoint
  endpoints.insert(line.front());
  endpoints.insert(line.back());

  std::set<Vertex> middle_neighbors;
  for (const Vertex& endpoint : endpoints)
    for (auto edge : boost::make_iterator_range(out_edges(endpoint, graph)))
    {
      const Vertex neighbor = target(edge, graph);
      if (neighbor != middle)
        middle_neighbors.insert(neighbor);
    }

  // connect middle to the neighbors of endpoints (if middle is not an endpoint, the edge cannot already exist)
  if (endpoints.count(middle) != 0)
  {
    for (const Vertex& neighbor : middle_neighbors)
      if (!edge(middle, neighbor, graph).second)
        add_edge(middle, neighbor, graph);
  }
  else
  {
    for (const Vertex& neighbor : middle_neighbors)
    {
      CGAL_assertion(!edge(middle, neighbor, graph).second);
      add_edge(middle, neighbor, graph);
    }
  }

  for (const Vertex& endpoint : endpoints)
    if (endpoint != middle)
      erase_vertex(graph, endpoint);
}

// remove from graph, clears `lines[line_index]`,
// also merges adjacent lines if necessary
template <typename Graph, typename Vertex, typename ProtectedPropertyMap>
void remove_line(
  Graph& graph,
  std::size_t line_index,
  Polyline<Vertex>& lines,
  Corner_to_lines<Vertex>& corner_to_lines,
  Line_adjacency_graph& line_adjacency,
  std::set<std::size_t>& lines_updated_by_merge,
  std::vector<Line_status>& lines_status,
  const ProtectedPropertyMap& protected_property_map)
{
  Line<Vertex>& line = lines[line_index];
  if (line.size() < 2)
  {
    remove_graph_path(graph, line, protected_property_map);
    line.clear();
    lines_status[line_index] = Line_status::not_selected;
    return;
  }

  const Vertex front_corner = line.front();
  const Vertex back_corner = line.back();
  std::set<std::size_t>& front_neighbors = corner_to_lines[front_corner];
  front_neighbors.erase(line_index);
  std::set<std::size_t>& back_neighbors = corner_to_lines[back_corner];
  back_neighbors.erase(line_index);

  // Merging occurs only if the corner disappears (2 neighboring lines and the corner is not protected)
  if (front_neighbors.size() == 2 && !get(protected_property_map, front_corner))
    merge_lines_on_corner(*(front_neighbors.begin()), *(std::next(front_neighbors.begin())), front_corner,
      lines, corner_to_lines, line_adjacency, lines_updated_by_merge, lines_status);

  if (back_neighbors.size() == 2 && !get(protected_property_map, back_corner))
    merge_lines_on_corner(*(back_neighbors.begin()), *(std::next(back_neighbors.begin())), back_corner,
      lines, corner_to_lines, line_adjacency, lines_updated_by_merge, lines_status);

  remove_graph_path(graph, line, protected_property_map);
  line.clear();
  using Dual_vertex = typename boost::graph_traits<Line_adjacency_graph>::vertex_descriptor;
  clear_vertex(static_cast<Dual_vertex>(line_index), line_adjacency);
  lines_status[line_index] = Line_status::not_selected;
}

template <typename K, typename Graph, typename Vertex, typename PointMap, typename ProtectedPropertyMap>
void collapse_line_to_middle(
  Graph& graph,
  std::size_t line_index,
  Polyline<Vertex>& lines,
  Corner_to_lines<Vertex>& corner_to_lines,
  Line_adjacency_graph& line_adjacency,
  std::vector<Line_status>& lines_status,
  const PointMap& point_map,
  const ProtectedPropertyMap& protected_property_map)
{
  Line<Vertex>& line = lines[line_index];
  if (line.size() < 2)
    return;
  CGAL_precondition(!get(protected_property_map, line.front()) || !get(protected_property_map, line.back()));

  const Vertex front_corner = line.front();
  const Vertex back_corner = line.back();
  const Vertex middle = select_collapse_point<K>(line, point_map, protected_property_map);
  std::set<std::size_t>& middle_neighbors = corner_to_lines[middle];
  std::set<std::size_t>& front_neighbors = corner_to_lines[front_corner];
  std::set<std::size_t>& back_neighbors = corner_to_lines[back_corner];
  if (!(middle == front_corner || middle == back_corner))
    middle_neighbors.clear();

  middle_neighbors.insert(front_neighbors.begin(), front_neighbors.end());
  middle_neighbors.insert(back_neighbors.begin(), back_neighbors.end());
  middle_neighbors.erase(line_index);
  if (middle != front_corner)
    front_neighbors.clear();
  if (middle != back_corner)
    back_neighbors.clear();

  for (std::size_t adjacent_line_index : middle_neighbors)
  {
    Line<Vertex>& adjacent_line = lines[adjacent_line_index];
    if (adjacent_line.empty())
      continue;
    if (adjacent_line.front() == front_corner || adjacent_line.front() == back_corner)
      adjacent_line.front() = middle;
    if (adjacent_line.back() == front_corner || adjacent_line.back() == back_corner)
      adjacent_line.back() = middle;
  }

  using Dual_vertex = typename boost::graph_traits<Line_adjacency_graph>::vertex_descriptor;
  const Dual_vertex collapsed = static_cast<Dual_vertex>(line_index);
  // assumes that the iterators given by `out_edges` of `collapsed` are not invalidated
  // by `add_edge` on two other vertices.
  for (auto [edge_iterator, edge_end] = out_edges(collapsed, line_adjacency);
      edge_iterator != edge_end; edge_iterator++)
    for (auto next_edge_iterator = std::next(edge_iterator);
        next_edge_iterator != edge_end; next_edge_iterator++)
    {
      Dual_vertex first_neighbor = target(*edge_iterator, line_adjacency);
      Dual_vertex second_neighbor = target(*next_edge_iterator, line_adjacency);
      if (first_neighbor != collapsed && second_neighbor != collapsed)
        add_edge(first_neighbor, second_neighbor, line_adjacency);
    }
  clear_vertex(collapsed, line_adjacency);

  lines_status[line_index] = Line_status::not_selected;
  collapse_graph_path_to_middle(graph, line, middle);
  line.clear();
}

/*!
\brief Regularizes the polylines of a thinned feature graph using a line selector.

The method extracts the polylines once, then updates their stored paths and
adjacency as lines are removed, merged, or collapsed. It prioritizes isthmus
lines, then simple lines, then other selected lines.

\tparam LineSelector a model of the line-selection policy. It provides:
\code
template <typename Graph, typename PointMap, typename Vertex>
bool should_delete_line(const Graph&, std::size_t,
                        const Polyline<Vertex>&,
                        Line_status, const PointMap&) const;

template <typename PointMap, typename Vertex, typename OutputIterator>
void collect_potentially_updated_lines(std::size_t,
                                      const Polyline<Vertex>&,
                                      const PointMap&, OutputIterator) const;
\endcode
The second method must output every line index whose selection result may
change after the specified line is changed or removed.

\param graph the feature graph, modified in place
\param point_map a readable property map assigning a point to each graph vertex;
                 it must remain valid while the graph is modified
\param line_selector the policy that selects lines for removal
\param protected_property_map a readable property map indicating which vertices are protected;
                              it must remain valid while the graph is modified

\pre `Graph` must preserve the descriptors and vertex iterators of remaining
vertices when `remove_vertex()` is called.
*/
template <typename K, typename LineSelector, typename PointMap, typename ProtectedPropertyMap>
void regularize_lines(Construction_feature_graph& graph,
                      const PointMap& point_map,
                      const LineSelector& line_selector,
                      const ProtectedPropertyMap& protected_property_map)
{
  using Graph = Construction_feature_graph;
  using Vertex = typename boost::graph_traits<Graph>::vertex_descriptor;

  // extract lines from graph for faster search and deletion
  //    also assigns an index for each line that is kept:
  //      line deletion empties the line or
  //      line merging moves line elements
  // With protection, lines can be splited on vertices of degree 2
  Polyline<Vertex> lines = extract_polylines_with_protection(graph, protected_property_map);
  // map that associates a vector of adjacent lines (index of line in `lines`) for each corner.
  // Updated when `lines` updates
  Corner_to_lines<Vertex> corner_to_lines =
    make_corner_to_lines(lines);
  // dual graph of lines to check the simple property on lines. Updated when `lines` updates
  Line_adjacency_graph line_adjacency =
    make_line_adjacency(corner_to_lines, lines.size());
  // cache the status of lines (not selected, isthmus, simple, or other), which changes when an
  // adjacent or close line is removed
  std::vector<Line_status> line_status(lines.size(), Line_status::not_selected);
  for (std::size_t i = 0; i < lines.size(); ++i)
    line_status[i] = compute_line_status(
      i, lines, corner_to_lines, line_adjacency, line_selector, graph, point_map, protected_property_map);

  // containers defined outside of the loop to reuse allocated memory.
  std::vector<std::size_t> isthmus_lines;
  std::vector<std::size_t> simple_lines;
  std::vector<std::size_t> other_lines;
  std::set<std::size_t> lines_to_delete;
  std::set<std::size_t> lines_to_update_status;
  std::set<std::size_t> lines_updated_by_merge;
  std::set<std::size_t> adjacent_lines;

  for (;;)
  {
    // fill lines with priority (other lines are not pushed if there is a simple line, and simple
    // lines are not pushed if there are isthmus lines)
    isthmus_lines.clear();
    simple_lines.clear();
    other_lines.clear();
    for (std::size_t line_index = 0; line_index < line_status.size(); ++line_index)
    {
      const Line_status& current_status = line_status[line_index];
      if (current_status == Line_status::isthmus)
        isthmus_lines.push_back(line_index);
      else if (isthmus_lines.empty() && current_status == Line_status::simple)
        simple_lines.push_back(line_index);
      else if (isthmus_lines.empty() && simple_lines.empty() &&
               current_status == Line_status::other)
        other_lines.push_back(line_index);
    }

    // select the lines to remove this iteration by their status.
    //    select in order: isthmus (all lines), simple (longest line), or any other line
    lines_to_delete.clear();
    Line_status deletion_status;
    if (!isthmus_lines.empty())
    {
      deletion_status = Line_status::isthmus;
      lines_to_delete.insert(isthmus_lines.begin(), isthmus_lines.end());
    }
    else if (!simple_lines.empty())
    {
      deletion_status = Line_status::simple;
      std::size_t longest_line = simple_lines.front();
      for (std::size_t line_index : simple_lines)
        if (lines[line_index].size() > lines[longest_line].size())
          longest_line = line_index;
      lines_to_delete.insert(longest_line);
    }
    else if (!other_lines.empty())
    {
      deletion_status = Line_status::other;
      lines_to_delete.insert(other_lines.front());
    }
    else
      break; // the loop ends here when there are no more lines to delete

    // collapse lines
    lines_to_update_status.clear();
    lines_updated_by_merge.clear();
    adjacent_lines.clear();
    // Collect adjacent and selector-dependent lines whose statuses may change.
    for (std::size_t line_index : lines_to_delete)
    {
      const std::set<std::size_t> adjacent =
        get_line_adjacent_lines(line_index, lines, corner_to_lines);
      adjacent_lines.insert(adjacent.begin(), adjacent.end());
      lines_to_update_status.insert(adjacent.begin(), adjacent.end());
      line_selector.collect_potentially_updated_lines(
        line_index, lines, point_map,
        std::inserter(lines_to_update_status, lines_to_update_status.end()));
    }
    if (deletion_status == Line_status::other)
    {
      // since other lines are collapsed, another other line may become simple
      // we need to check the second order adjacent lines to update their status accordingly
      for (std::size_t line_index : adjacent_lines)
      {
        const std::set<std::size_t> adjacent =
          get_line_adjacent_lines(line_index, lines, corner_to_lines);
        lines_to_update_status.insert(adjacent.begin(), adjacent.end());
      }
    }
    // apply line collapses depending of the status.
    // Updates `lines`, `corner_to_lines`, `line_adjacency`, and `lines_status`.
    //  also marks the lines updated or deleted by the merge operation
    if (deletion_status == Line_status::isthmus)
    {
      // remove any line
      auto lines_to_delete_it = lines_to_delete.begin();
      remove_line(graph, *lines_to_delete_it, lines, corner_to_lines,
            line_adjacency, lines_updated_by_merge, line_status, protected_property_map);
      // then remove all lines that are far from other lines (not in `lines_to_update_status`)
      lines_to_delete_it++;
      for (;lines_to_delete_it != lines_to_delete.end(); ++lines_to_delete_it)
      {
        std::size_t line_index = *lines_to_delete_it;
        if (lines_updated_by_merge.count(line_index) == 0 && lines_to_update_status.count(line_index) == 0)
          remove_line(graph, line_index, lines, corner_to_lines,
            line_adjacency, lines_updated_by_merge, line_status, protected_property_map);
      }
    }
    else if (deletion_status == Line_status::simple)
      remove_line(graph, *lines_to_delete.begin(), lines, corner_to_lines,
        line_adjacency, lines_updated_by_merge, line_status, protected_property_map);
    else
      collapse_line_to_middle<K>(graph, *lines_to_delete.begin(), lines,
        corner_to_lines, line_adjacency, line_status, point_map, protected_property_map);

    // update line status for:
    //   - lines adjacent to a deleted line (already collected)
    //   - lines that are double because of a deleted line (already collected)
    //   - lines that are double because of an adjacent line (occurs following the merge operation)
    // Collect lines whose selection may have changed because an adjacent line was merged.
    for (std::size_t adjacent_line_index : adjacent_lines)
    {
      if (lines[adjacent_line_index].empty())
        continue;
      line_selector.collect_potentially_updated_lines(
        adjacent_line_index, lines, point_map,
        std::inserter(lines_to_update_status, lines_to_update_status.end()));
    }
    // then update status
    for (std::size_t line_index : lines_to_update_status)
    {
      if (lines[line_index].empty() || lines_to_delete.count(line_index) != 0)
        continue;
      line_status[line_index] = compute_line_status(
        line_index, lines, corner_to_lines, line_adjacency, line_selector, graph, point_map,
        protected_property_map);
    }

  }

  // finally, remove isolated vertices
  for (auto [vertex_iterator, vertex_end] = vertices(graph);
      vertex_iterator != vertex_end;)
  {
    const Vertex vertex = *vertex_iterator++; // increment iterator before erasing
    if (degree(vertex, graph) == 0 && !get(protected_property_map, vertex))
      erase_vertex(graph, vertex);
  }
}

/*!
\brief Regularizes short and geometrically duplicated lines.

This convenience overload invokes `regularize_lines()` with a
\ref CGAL::Feature_graph::Double_line_selector.

\param graph the feature graph, modified in place
\param point_map a readable property map assigning a point to each graph vertex
\param collapse_double_lines_distance the maximum line length and directed
       vertex-to-polyline distance used by the selector; must be positive
*/
template <typename K, typename PointMap, typename ProtectedPropertyMap>
void regularize_double_lines(Construction_feature_graph& graph,
                             const PointMap& point_map,
                             typename K::FT collapse_double_lines_distance,
                             const ProtectedPropertyMap& protected_property_map)
{
  regularize_lines<K>(
    graph, point_map, Double_line_selector<K>(
      Constant_line_distance_threshold<typename K::FT>(collapse_double_lines_distance)),
    protected_property_map);
}

} // namespace internal
} // namespace Feature_graph
} // namespace CGAL

#endif // CGAL_FEATURE_GRAPH_INTERNAL_POLYLINE_REGULARIZER_H
