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

#ifndef CGAL_FEATURE_GRAPH_INTERNAL_GRAPH_SNAPPER_H
#define CGAL_FEATURE_GRAPH_INTERNAL_GRAPH_SNAPPER_H

#include <CGAL/license/Feature_graph.h>

#include <boost/iterator/function_output_iterator.hpp>

#include <CGAL/Distance_3/Segment_3_Segment_3.h>
#include <CGAL/assertions.h>
#include <CGAL/number_utils.h>
#include <CGAL/squared_distance_3.h>
#include <CGAL/iterator.h>

#include <algorithm>
#include <cstddef>
#include <functional>
#include <limits>
#include <map>
#include <set>
#include <utility>
#include <vector>

#include <boost/property_map/property_map.hpp>
#include <boost/range/iterator_range.hpp>

namespace CGAL
{
namespace Feature_graph
{
namespace internal
{

struct Default_snap_line_visitor
{
  template <typename Vertex>
  void new_vertex(Vertex) {}
};

template <typename K, typename PointMap, typename NewVerticesOutputIterator = Emptyset_iterator>
class Graph_snapper
{
  using Graph = Construction_feature_graph;
  using Vertex = typename boost::graph_traits<Graph>::vertex_descriptor;
  using Point = typename K::Point_3;
  using Segment = typename K::Segment_3;
  using FT = typename K::FT;
  using Edge_key = std::pair<Vertex, Vertex>;

  struct Edge_less
  {
    bool operator()(const Edge_key& a, const Edge_key& b) const
    {
      const std::less<Vertex> less;
      return less(a.first, b.first) ||
             (!less(b.first, a.first) && less(a.second, b.second));
    }
  };

  struct Work_edge
  {
    Edge_key endpoints;
    std::size_t generation;
  };

  Graph& graph_;
  PointMap& points_;
  std::size_t& next_index_;
  NewVerticesOutputIterator new_vertices_output_iterator_;
  FT squared_distance_;
  // Maps active edges to their generation in the work_edges_ vector
  std::map<Edge_key, std::size_t, Edge_less> active_edges_;
  std::vector<Work_edge> work_edges_; // tmp could be a list? --> and remove active_edges_, generation, Work_edge ? --> requires using storing iterators instead of Vertex

  Edge_key key(Vertex a, Vertex b) const
  {
    if (std::less<Vertex>()(b, a))
      std::swap(a, b);
    return {a, b};
  }

  void record_edge(Vertex a, Vertex b)
  {
    const Edge_key endpoints = key(a, b);
    const std::size_t generation = work_edges_.size();
    active_edges_.emplace(endpoints, generation);
    work_edges_.push_back({endpoints, generation});
  }

  void add_graph_edge(Vertex a, Vertex b)
  {
    if (a == b || edge(a, b, graph_).second)
      return;
    add_edge(a, b, graph_);
    record_edge(a, b);
  }

  void remove_graph_edge(Vertex a, Vertex b)
  {
    active_edges_.erase(key(a, b));
    remove_edge(a, b, graph_);
  }

  bool active(const Work_edge& work) const
  {
    auto it = active_edges_.find(work.endpoints);
    return it != active_edges_.end() && it->second == work.generation;
  }

  // Redirect all incident edges, retaining the position of `keep`.
  void merge_vertices(Vertex keep, Vertex remove)
  {
    if (keep == remove)
      return;
    std::vector<Vertex> neighbors;
    for (auto e : boost::make_iterator_range(out_edges(remove, graph_)))
      neighbors.push_back(target(e, graph_));
    for (Vertex neighbor : neighbors)
    {
      remove_graph_edge(remove, neighbor);
      if (neighbor != keep)
        add_graph_edge(keep, neighbor);
    }
    remove_vertex(remove, graph_);
  }

  // Splits an edge by inserting a new corner vertex in between
  // a and b are the endpoints of the edge being split
  // does not project the corner onto the edge
  void split_edge(Vertex a, Vertex b, Vertex corner)
  {
    remove_graph_edge(a, b);
    add_graph_edge(a, corner);
    add_graph_edge(corner, b);
  }

  void snap_corners(std::vector<Vertex>& corners)
  {
    std::set<Vertex> removed;
    for (std::size_t i = 0; i < corners.size(); ++i)
    {
      Vertex corner = corners[i];
      if (removed.count(corner))
        continue;
      const Point point = get(points_, corner);
      for (std::size_t j = i + 1; j < corners.size(); ++j)
      {
        Vertex other = corners[j];
        if (!removed.count(other) &&
            CGAL::squared_distance(point, get(points_, other)) < squared_distance_)
        {
          merge_vertices(corner, other);
          removed.insert(other);
        }
      }
      corners.erase(std::remove_if(corners.begin(), corners.end(),
                                  [&](Vertex corner) { return removed.count(corner) != 0; }),
                    corners.end());
    }
  }

  // Snaps corners to nearby edges
  // Splits edges instead of projecting corners
  void snap_corners_to_edges(const std::vector<Vertex>& corners)
  {
    for (Vertex corner : corners)
    {
      const Point point = get(points_, corner);
      std::vector<Edge_key> edges_to_check;
      for (auto e : boost::make_iterator_range(edges(graph_)))
        edges_to_check.push_back({source(e, graph_), target(e, graph_)});
      for (const Edge_key& endpoints : edges_to_check)
      {
        const Vertex a = endpoints.first, b = endpoints.second;
        if (a == corner || b == corner)
          continue;
        const Segment segment(get(points_, a), get(points_, b));
        if (CGAL::squared_distance(point, segment) < squared_distance_)
          split_edge(a, b, corner);
      }
    }
  }

  // Snap edges at their closest points, reusing endpoints when possible.
  void snap_edges()
  {
    const K kernel;
    for (std::size_t i = 0; i < work_edges_.size(); ++i)
    {
      const Work_edge first = work_edges_[i];
      if (!active(first))
        continue;
      for (std::size_t j = i + 1; j < work_edges_.size(); ++j)
      {
        const Work_edge second = work_edges_[j];
        if (!active(second))
          continue;
        const Vertex a = first.endpoints.first, b = first.endpoints.second;
        const Vertex c = second.endpoints.first, d = second.endpoints.second;
        // Skip adjacent edges
        if (a == c || a == d || b == c || b == d)
          continue;

        const Segment s1(get(points_, a), get(points_, b));
        const Segment s2(get(points_, c), get(points_, d));
        const auto closest = CGAL::Distance_3::internal::squared_distance(s1, s2, kernel);
        if (closest.squared_distance >= squared_distance_)
          continue;

        const bool is_closest_first_endpoint = closest.x == FT(0) || closest.x == FT(1);
        const bool is_closest_second_endpoint = closest.y == FT(0) || closest.y == FT(1);
        // The first edge remains active when its endpoint is retained.
        if (is_closest_first_endpoint && is_closest_second_endpoint)
        {
          merge_vertices(closest.x == FT(0) ? a : b, closest.y == FT(0) ? c : d);
          continue;
        }
        if (is_closest_first_endpoint)
        {
          split_edge(c, d, closest.x == FT(0) ? a : b);
          continue;
        }
        if (is_closest_second_endpoint)
        {
          split_edge(a, b, closest.y == FT(0) ? c : d);
          break;
        }

        const Point point = s1.squared_length() >= s2.squared_length()
          ? s1.source() + closest.x * s1.to_vector()
          : s2.source() + closest.y * s2.to_vector();
        CGAL_precondition(next_index_ != (std::numeric_limits<std::size_t>::max)());
        const Vertex corner = add_vertex(next_index_++, graph_);
        put(points_, corner, point);
        split_edge(a, b, corner);
        split_edge(c, d, corner);
        *new_vertices_output_iterator_++ = corner;

        // Absorb endpoints close to the newly created corner.
        const Vertex adjacent[] = {a, b, c, d};
        for (Vertex vertex : adjacent)
          if (CGAL::squared_distance(point, get(points_, vertex)) < squared_distance_)
            merge_vertices(corner, vertex);
        break;
      }
    }
  }

public:
  Graph_snapper(FT distance, Graph& graph, PointMap& points, std::size_t& next_index,
                NewVerticesOutputIterator new_vertices_output_iterator = NewVerticesOutputIterator())
    : graph_(graph), points_(points), next_index_(next_index),
      squared_distance_(distance * distance), new_vertices_output_iterator_(new_vertices_output_iterator)
  {}

  void run()
  {
    std::vector<Vertex> corners;
    for (auto v : boost::make_iterator_range(vertices(graph_)))
      if (out_degree(v, graph_) != 2)
        corners.push_back(v);

    for (auto e : boost::make_iterator_range(edges(graph_)))
    {
      const Vertex a = source(e, graph_), b = target(e, graph_);
      CGAL_precondition(a != b && active_edges_.count(key(a, b)) == 0);
      record_edge(a, b);
    }
    snap_corners(corners);
    snap_corners_to_edges(corners);
    snap_edges();
  }
};

// Snap corners, corners to edges, then edges to edges; finally regularize
// short and duplicated lines. The graph contains the input graphs' union and
// must be simple and have no self edges. Snapping uses a strict distance test;
// zero distance leaves the graph unchanged.
// Vertex indices must be unique. `next_vertex_index` must exceed every index
// ever assigned to the graph: new vertices receive successive indices and are
// written to the point map.
// Other vertex property maps, if needed later, must be initialized by the caller.
// new vertices are reported through the NewVerticesOutputIterator
template <typename K, typename PointMap, typename NewVerticesOutputIterator = Emptyset_iterator>
void snap_lines(typename K::FT distance, Construction_feature_graph& graph,
                PointMap& point_map, std::size_t& next_vertex_index,
                NewVerticesOutputIterator new_vertices_output_iterator = NewVerticesOutputIterator())
{
  CGAL_precondition(distance >= 0);
  CGAL_precondition(CGAL::is_finite(distance * distance));
  auto indices = get(boost::vertex_index, graph);
  for (auto vertex : boost::make_iterator_range(vertices(graph)))
    CGAL_precondition(get(indices, vertex) < next_vertex_index);
  if (distance == 0)
    return;

  Graph_snapper<K, PointMap, NewVerticesOutputIterator>(distance, graph, point_map, next_vertex_index, new_vertices_output_iterator).run();
  regularize_double_lines<K>(graph, point_map, distance,
                             boost::static_property_map<bool>(false));
}

} // namespace internal
} // namespace Feature_graph
} // namespace CGAL

#endif // CGAL_FEATURE_GRAPH_INTERNAL_GRAPH_SNAPPER_H