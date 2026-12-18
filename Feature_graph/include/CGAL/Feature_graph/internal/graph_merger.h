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

#ifndef CGAL_FEATURE_GRAPH_INTERNAL_GRAPH_MERGER_H
#define CGAL_FEATURE_GRAPH_INTERNAL_GRAPH_MERGER_H

#include <CGAL/license/Feature_graph.h>

#include <CGAL/Bbox_3.h>
#include <CGAL/Box_intersection_d/Box_with_info_d.h>
#include <CGAL/assertions.h>
#include <CGAL/box_intersection_d.h>
#include <CGAL/number_utils.h>
#include <CGAL/squared_distance_3.h>

#include <boost/graph/graph_traits.hpp>
#include <boost/property_map/property_map.hpp>
#include <boost/range/iterator_range.hpp>

#include <cmath>
#include <cstddef>
#include <limits>
#include <map>
#include <utility>
#include <vector>

namespace CGAL
{
namespace Feature_graph
{
namespace internal
{

// Imports `other_graph` into `merging_graph` and snaps the original content of
// `merging_graph` (the "first graph") to it (the "second graph").
//
//  - Every vertex and edge of the second graph is added to `merging_graph` and is never
//    modified: positions are kept, no edge is split or removed.
//  - A first-graph edge is "covered" when it lies closer than `distance` (strict) to a
//    second-graph edge; it is then removed. If several second-graph edges are in range, the
//    nearest one is used (so the result does not depend on any processing order).
//  - Both endpoints of a covered edge are merged into the endpoint of the covering
//    second-graph edge that is closest to them: the other, non-covered first-graph edges
//    that were incident to them are reconnected to that second-graph vertex.
//  - Edges that become self loops or duplicates are dropped.
//  - First-graph edges that are not covered, and are not incident to a vertex of a
//    covered edge, are left untouched.
//
// Requirements
//  - `MergeGraph` is a simple undirected boost::adjacency_list with listS as vertex
//    container (removing a vertex must not invalidate other descriptors) and an interior,
//    writable vertex_index_t property. Both graphs have no self loops.
//  - Vertex indices of `merging_graph` are unique and < `next_vertex_index`; imported
//    vertices receive successive indices from `next_vertex_index`.
//  - `merging_graph_points` is a read/write map on `merging_graph` vertices,
//    `other_graph_points` a readable map on `other_graph` vertices (value type convertible
//    to K::Point_3). `other_graph` vertex descriptors must be comparable with operator<.
//  - A zero distance only imports the second graph (plain union).
//
// Complexity: O((n + m) log n + k) where k is the number of pairs of edges whose
// (distance-enlarged) bounding boxes intersect, using CGAL::box_intersection_d.
template <typename K, typename MergeGraph, typename MergeGraphPointMap,
          typename OtherGraph, typename OtherGraphPointMap>
void merge_graphs_with_distance_snapping(typename K::FT distance,
                                         MergeGraph& merging_graph,
                                         MergeGraphPointMap& merging_graph_points,
                                         const OtherGraph& other_graph,
                                         const OtherGraphPointMap& other_graph_points,
                                         std::size_t& next_vertex_index)
{
  using Vertex = typename boost::graph_traits<MergeGraph>::vertex_descriptor;
  using Other_vertex = typename boost::graph_traits<OtherGraph>::vertex_descriptor;
  using Vertex_pair = std::pair<Vertex, Vertex>;
  using FT = typename K::FT;
  using Point = typename K::Point_3;
  using Segment = typename K::Segment_3;
  using Box = CGAL::Box_intersection_d::Box_with_info_d<double, 3, std::size_t>;

  CGAL_precondition(distance >= 0);
  CGAL_precondition(CGAL::is_finite(distance * distance));

  auto index_map = get(boost::vertex_index, merging_graph);
  for (auto v : boost::make_iterator_range(vertices(merging_graph)))
    CGAL_precondition(get(index_map, v) < next_vertex_index);

  // 1. Snapshot of the first graph's edges.
  std::vector<Vertex_pair> first_edges;
  for (auto e : boost::make_iterator_range(edges(merging_graph)))
  {
    const Vertex a = source(e, merging_graph), b = target(e, merging_graph);
    CGAL_precondition(a != b);
    first_edges.emplace_back(a, b);
  }

  // 2. Import the second graph.
  std::vector<Vertex_pair> second_edges;
  {
    std::map<Other_vertex, Vertex> to_merged;
    for (auto v : boost::make_iterator_range(vertices(other_graph)))
    {
      CGAL_precondition(next_vertex_index != (std::numeric_limits<std::size_t>::max)());
      const Vertex nv = add_vertex(merging_graph);
      put(index_map, nv, next_vertex_index++);
      put(merging_graph_points, nv, Point(get(other_graph_points, v)));
      to_merged.emplace(v, nv);
    }
    for (auto e : boost::make_iterator_range(edges(other_graph)))
    {
      const Vertex a = to_merged.at(source(e, other_graph));
      const Vertex b = to_merged.at(target(e, other_graph));
      CGAL_precondition(a != b);
      if (a == b || edge(a, b, merging_graph).second)
        continue;
      add_edge(a, b, merging_graph);
      second_edges.emplace_back(a, b);
    }
  }

  if (distance == 0 || first_edges.empty() || second_edges.empty())
    return;

  const FT squared_limit = distance * distance;
  const std::size_t none = (std::numeric_limits<std::size_t>::max)();

  // 3. For each first edge, find the nearest second edge closer than `distance`.
  auto make_segments = [&](const std::vector<Vertex_pair>& pairs)
  {
    std::vector<Segment> segments;
    segments.reserve(pairs.size());
    for (const Vertex_pair& p : pairs)
      segments.emplace_back(get(merging_graph_points, p.first), get(merging_graph_points, p.second));
    return segments;
  };
  const std::vector<Segment> first_segments = make_segments(first_edges);
  const std::vector<Segment> second_segments = make_segments(second_edges);

  // Boxes are padded by one ulp more than needed, so rounding can only add candidates.
  const double infinity = std::numeric_limits<double>::infinity();
  auto make_boxes = [&](const std::vector<Segment>& segments, double pad)
  {
    std::vector<Box> boxes;
    boxes.reserve(segments.size());
    for (std::size_t i = 0; i < segments.size(); ++i)
    {
      const CGAL::Bbox_3 b = segments[i].bbox();
      boxes.emplace_back(CGAL::Bbox_3(std::nextafter(b.xmin() - pad, -infinity),
                                      std::nextafter(b.ymin() - pad, -infinity),
                                      std::nextafter(b.zmin() - pad, -infinity),
                                      std::nextafter(b.xmax() + pad, infinity),
                                      std::nextafter(b.ymax() + pad, infinity),
                                      std::nextafter(b.zmax() + pad, infinity)), i);
    }
    return boxes;
  };
  std::vector<Box> first_boxes = make_boxes(first_segments, CGAL::to_double(distance));
  std::vector<Box> second_boxes = make_boxes(second_segments, 0.);

  std::vector<std::size_t> covering(first_edges.size(), none);
  std::vector<FT> covering_squared_distance(first_edges.size());
  CGAL::box_intersection_d(first_boxes.begin(), first_boxes.end(),
                           second_boxes.begin(), second_boxes.end(),
                           [&](const Box& first_box, const Box& second_box)
  {
    const std::size_t i = first_box.info(), j = second_box.info();
    const FT d2 = CGAL::squared_distance(first_segments[i], second_segments[j]);
    if (d2 < squared_limit &&
        (covering[i] == none || d2 < covering_squared_distance[i] ||
         (d2 == covering_squared_distance[i] && j < covering[i])))
    {
      covering[i] = j;
      covering_squared_distance[i] = d2;
    }
  });

  // 4. Each endpoint of a covered edge is sent to the closest endpoint of its covering edge(s).
  std::map<Vertex, std::pair<Vertex, FT>> destination;
  for (std::size_t i = 0; i < first_edges.size(); ++i)
  {
    if (covering[i] == none)
      continue;
    const Vertex_pair& second = second_edges[covering[i]];
    for (Vertex u : {first_edges[i].first, first_edges[i].second})
    {
      const Point pu = get(merging_graph_points, u);
      for (Vertex s : {second.first, second.second})
      {
        const FT d2 = CGAL::squared_distance(pu, get(merging_graph_points, s));
        auto it = destination.find(u);
        if (it == destination.end())
          destination.emplace(u, std::make_pair(s, d2));
        else if (d2 < it->second.second)
          it->second = std::make_pair(s, d2);
      }
    }
  }
  if (destination.empty())
    return;

  // 5. Edges that must be reconnected: not covered, with at least one endpoint relocated.
  std::vector<Vertex_pair> edges_to_add;
  for (std::size_t i = 0; i < first_edges.size(); ++i)
  {
    if (covering[i] != none)
      continue;
    const auto ia = destination.find(first_edges[i].first);
    const auto ib = destination.find(first_edges[i].second);
    if (ia == destination.end() && ib == destination.end())
      continue;
    const Vertex na = ia == destination.end() ? first_edges[i].first : ia->second.first;
    const Vertex nb = ib == destination.end() ? first_edges[i].second : ib->second.first;
    if (na != nb)
      edges_to_add.emplace_back(na, nb);
  }

  // 6. Apply: remove relocated vertices (and with them all their edges), then add edges.
  for (const auto& entry : destination)
  {
    clear_vertex(entry.first, merging_graph);
    remove_vertex(entry.first, merging_graph);
  }
  for (const Vertex_pair& e : edges_to_add)
    if (!edge(e.first, e.second, merging_graph).second)
      add_edge(e.first, e.second, merging_graph);
}

} // namespace internal
} // namespace Feature_graph
} // namespace CGAL

#endif // CGAL_FEATURE_GRAPH_INTERNAL_GRAPH_MERGER_H
