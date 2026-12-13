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

#ifndef CGAL_FEATURE_GRAPH_INTERNAL_NORMAL_SHARPENING_H
#define CGAL_FEATURE_GRAPH_INTERNAL_NORMAL_SHARPENING_H

#include <CGAL/license/Feature_graph.h>
#include <CGAL/Kernel_traits.h>
#include <CGAL/assertions.h>
#include <CGAL/number_utils.h>

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <functional>
#include <limits>
#include <unordered_map>
#include <optional>
#include <set>
#include <utility>
#include <vector>

#include <boost/graph/adjacency_list.hpp>
#include <boost/graph/breadth_first_search.hpp>
#include <boost/graph/filtered_graph.hpp>
#include <boost/graph/graph_traits.hpp>
#include <boost/pending/queue.hpp>
#include <boost/property_map/property_map.hpp>
#include <boost/range/iterator_range.hpp>

#include <CGAL/Feature_graph/internal/boost_utils.h>

namespace CGAL
{
namespace Feature_graph
{
namespace internal
{

// Selects edge for normal sharpening.
// An edge is selected if both its vertices are non-frontier, or if it connects
// a frontier vertex to its selected neighbor.
template <typename FaceGraph, typename IsFrontierMap, typename SelectedNeighborMap>
struct Sharpening_edge_predicate
{
  using Vertex = typename boost::graph_traits<FaceGraph>::vertex_descriptor;
  using Edge = typename boost::graph_traits<FaceGraph>::edge_descriptor;
  const FaceGraph* graph = nullptr;
  const IsFrontierMap* is_frontier_map = nullptr;
  const SelectedNeighborMap* selected_neighbor_map = nullptr;

  bool operator()(const Edge& edge) const
  {
    const FaceGraph& g = *graph;
    const IsFrontierMap& is_frontier = *is_frontier_map;
    const SelectedNeighborMap& selected_neighbor = *selected_neighbor_map;
    const Vertex a = source(edge, g);
    const Vertex b = target(edge, g);
    if (!get(is_frontier, a) && !get(is_frontier, b))
      return true;
    const auto selected_a = get(selected_neighbor, a);
    const auto selected_b = get(selected_neighbor, b);
    return (selected_a.has_value() && selected_a.value() == b) ||
           (selected_b.has_value() && selected_b.value() == a);
  }
};

template <typename Vertex>
struct Sharpening_vertex_predicate
{
  const std::unordered_set<Vertex>* selected = nullptr;

  bool operator()(Vertex vertex) const { return selected->count(vertex) != 0; }
};

// Visitor for connected components that check if any vertex has a non-selected neighbor.
template <typename Vertex, typename Graph>
struct Sharpening_component_visitor : boost::default_bfs_visitor
{
  const Graph& graph;
  const std::unordered_set<Vertex>& selected;
  std::vector<Vertex>& vertices;
  bool& has_fixed_neighbor;

  Sharpening_component_visitor(const Graph& graph, const std::unordered_set<Vertex>& selected,
                               std::vector<Vertex>& vertices, bool& has_fixed_neighbor)
    : graph(graph), selected(selected), vertices(vertices),
      has_fixed_neighbor(has_fixed_neighbor)
  {}

  template <typename TraversalGraph>
  void discover_vertex(Vertex vertex, const TraversalGraph&) const
  {
    vertices.push_back(vertex);
    if (!has_fixed_neighbor)
      for (Vertex neighbor : boost::make_iterator_range(boost::adjacent_vertices(vertex, graph)))
        if (selected.count(neighbor) == 0)
          has_fixed_neighbor = true;
  }
};

// Track a component's farthest face while computing its frontier distances.
template <typename Vertex, typename IndexMap>
struct Sharpening_distance_visitor : boost::default_bfs_visitor
{
  std::unordered_map<Vertex, std::size_t>& distances;
  const IndexMap& index;
  std::optional<Vertex>& farthest;

  Sharpening_distance_visitor(std::unordered_map<Vertex, std::size_t>& distances,
                              const IndexMap& index, std::optional<Vertex>& farthest)
    : distances(distances), index(index), farthest(farthest)
  {}

  template <typename Edge, typename Graph>
  void tree_edge(const Edge& edge, const Graph& graph) const
  {
    distances.emplace(target(edge, graph), distances.at(source(edge, graph)) + 1);
  }

  template <typename Graph>
  void discover_vertex(Vertex vertex, const Graph&) const
  {
    const std::size_t distance = distances.at(vertex);
    if (!farthest.has_value() || distance > distances.at(farthest.value()) ||
        (distance == distances.at(farthest.value()) && get(index, vertex) < get(index, farthest.value())))
      farthest = vertex;
  }
};

// Diffuse fixed normals on the face graph, preventing diffusion across the frontier.
// Each frontier face keeps its most similar non-frontier neighbor, or its most
// similar frontier neighbor if no non-frontier neighbor exists.
// Only normals of faces to sharpen are returned
template <typename Vector, typename FaceGraph, typename NormalMap>
std::unordered_map<typename boost::graph_traits<FaceGraph>::vertex_descriptor, Vector>
sharpen_face_normals(
  const std::unordered_set<typename boost::graph_traits<FaceGraph>::vertex_descriptor>& faces_to_sharpen,
  const std::set<typename boost::graph_traits<FaceGraph>::vertex_descriptor>& frontier_faces,
  const FaceGraph& face_graph, const NormalMap& normals,
  std::size_t maximum_iterations = 1000, double minimum_value_change = 1.e-3)
{
  using Vertex = typename boost::graph_traits<FaceGraph>::vertex_descriptor;
  using FT = typename CGAL::Kernel_traits<Vector>::Kernel::FT;
  CGAL_precondition(std::isfinite(minimum_value_change) && minimum_value_change >= 0.);
  CGAL_expensive_precondition_msg(graph_has_unique_edges(face_graph),
                                  "The face graph must not contain duplicate edges");

  // To determine the patch of frontier faces, the most similar neighbor is selected.
  // Non-frontier neighbors are preferred.
  // std::unordered_map<Vertex, Vertex> selected_neighbors;
  std::vector<bool> is_frontier_face(num_vertices(face_graph), false);
  std::vector<std::optional<Vertex>> selected_neighbors(num_vertices(face_graph), std::nullopt);
  auto is_frontier_face_map =
    boost::make_iterator_property_map(is_frontier_face.begin(), get(boost::vertex_index, face_graph));
  auto selected_neighbor_map =
    boost::make_iterator_property_map(selected_neighbors.begin(), get(boost::vertex_index, face_graph));
  for (Vertex vertex : frontier_faces)
  {
    put(is_frontier_face_map, vertex, true);
    std::optional<Vertex> closest, closest_frontier;
    double best = 0., best_frontier = 0.;
    for (Vertex neighbor : boost::make_iterator_range(boost::adjacent_vertices(vertex, face_graph)))
    {
      const double cos_angle = CGAL::to_double(get(normals, vertex) * get(normals, neighbor));
      const bool neighbor_is_frontier = frontier_faces.count(neighbor) != 0;
      auto& candidate = neighbor_is_frontier ? closest_frontier : closest;
      double& best_dot = neighbor_is_frontier ? best_frontier : best;
      if (!candidate || cos_angle > best_dot ||
          (cos_angle == best_dot && std::less<Vertex>()(neighbor, *candidate)))
      {
        candidate = neighbor;
        best_dot = cos_angle;
      }
    }
    if (closest.has_value())
      put(selected_neighbor_map, vertex, closest.value());
    else if (closest_frontier.has_value())
      put(selected_neighbor_map, vertex, closest_frontier.value());
  }

  // Traverse only affected faces, but retain the edge-filtered graph to find fixed neighbors.
  // construct view `patch_graph` without frontier edges according to the predicate.
  using Edge_predicate = Sharpening_edge_predicate<FaceGraph, decltype(is_frontier_face_map), decltype(selected_neighbor_map)>;
  const Edge_predicate predicate{&face_graph, &is_frontier_face_map, &selected_neighbor_map};
  const boost::filtered_graph<const FaceGraph, Edge_predicate> patch_graph(face_graph, predicate);
  // construct view `patch_to_sharpen_graph` that filter `graph` to include only the vertices to sharpen.
  const Sharpening_vertex_predicate<Vertex> vertex_predicate{&faces_to_sharpen};
  const boost::filtered_graph<const FaceGraph, Edge_predicate,
                              Sharpening_vertex_predicate<Vertex>>
    patch_to_sharpen_graph(face_graph, predicate, vertex_predicate);
  const auto index = get(boost::vertex_index, face_graph);

  // Seed both sides of the frontier using the original, unfiltered adjacency.
  std::unordered_map<Vertex, std::size_t> distance_seeds;
  for (Vertex vertex : frontier_faces)
    if (faces_to_sharpen.count(vertex) > 0)
      distance_seeds.emplace(vertex, 0);
  for (Vertex vertex : frontier_faces)
    for (Vertex neighbor : boost::make_iterator_range(boost::adjacent_vertices(vertex, face_graph)))
      if (frontier_faces.count(neighbor) == 0 && faces_to_sharpen.count(neighbor) > 0)
        distance_seeds.emplace(neighbor, 1);

  // A selected component needs an anchor only if it has no fixed neighbor.
  std::unordered_map<Vertex, boost::default_color_type> component_colors;
  std::unordered_set<Vertex> added_constraints;
  for (Vertex root : faces_to_sharpen)
  {
    if (component_colors[root] != boost::white_color)
      continue;
    std::vector<Vertex> face_to_sharpen_group;
    bool has_fixed_neighbor = false;
    boost::queue<Vertex> queue;
    boost::breadth_first_visit(
      patch_to_sharpen_graph, root, queue,
      Sharpening_component_visitor<Vertex, decltype(patch_graph)>(
        patch_graph, faces_to_sharpen, face_to_sharpen_group, has_fixed_neighbor),
      boost::make_assoc_property_map(component_colors));
    if (face_to_sharpen_group.size() <= 1 || has_fixed_neighbor)
      continue;
    // There is no fixed neighbor in this component. Find the anchor that is the farthest from the frontier.

    std::vector<Vertex> sources;
    std::unordered_map<Vertex, std::size_t> distances;
    std::unordered_map<Vertex, boost::default_color_type> colors;
    // Keep the distance-zero sources before the distance-one sources.
    for (std::size_t initial_distance = 0; initial_distance <= 1; ++initial_distance)
      for (Vertex vertex : face_to_sharpen_group)
      {
        const auto seed = distance_seeds.find(vertex);
        if (seed != distance_seeds.end() && seed->second == initial_distance)
        {
          distances.emplace(vertex, initial_distance);
          sources.push_back(vertex);
        }
      }

    std::optional<Vertex> farthest;
    if (!sources.empty())
    {
      boost::queue<Vertex> distance_queue;
      boost::breadth_first_visit(
        patch_to_sharpen_graph, sources.begin(), sources.end(), distance_queue,
        Sharpening_distance_visitor<Vertex, decltype(index)>(distances, index, farthest),
        boost::make_assoc_property_map(colors));
    }
    // Components without a frontier retain the first vertex as their anchor.
    if (!farthest)
      farthest = root;
    added_constraints.insert(*farthest);
  }

  // Initialize only affected faces and their fixed neighbors.
  std::vector<std::optional<Vector>> values_storage(num_vertices(patch_graph));
  auto values_map = boost::make_iterator_property_map(
    values_storage.begin(),
    get(boost::vertex_index, patch_graph));
  std::vector<Vertex> to_fill;
  for (Vertex vertex : faces_to_sharpen)
  {
    if (added_constraints.count(vertex) > 0)
      put(values_map, vertex, get(normals, vertex));
    else
    {
      put(values_map, vertex, std::nullopt);
      to_fill.push_back(vertex);
      // add fixed normal neighbors
      for (Vertex neighbor : boost::make_iterator_range(boost::adjacent_vertices(vertex, patch_graph)))
        if (faces_to_sharpen.count(neighbor) == 0)
          put(values_map, neighbor, get(normals, neighbor));
    }
  }

  // Iteratively fill in the normals for the vertices to be sharpened
  // The normals are the average of the neighboring vertices' normals that are already known.
  std::size_t previous_filled = 0;
  std::size_t iteration = 0;
  for (; iteration < maximum_iterations;)
  {
    std::size_t filled = 0;
    double maximum_change = 0.;
    for (Vertex vertex : to_fill)
    {
      Vector sum(FT(0), FT(0), FT(0));
      std::size_t count = 0;
      for (Vertex neighbor : boost::make_iterator_range(boost::adjacent_vertices(vertex, patch_graph)))
      {
        std::optional<Vector> neighbor_value = get(values_map, neighbor);
        if (neighbor_value.has_value())
        {
          sum = sum + neighbor_value.value();
          ++count;
        }
      }
      if (count == 0)
        continue;
      const Vector average = sum / FT(count);
      auto& value = get(values_map, vertex);
      if (!value)
        maximum_change = (std::numeric_limits<double>::max)();
      else
        for (int i = 0; i < 3; ++i)
          maximum_change = (std::max)(maximum_change,
            std::abs(CGAL::to_double((*value)[i] - average[i])));
      value = average;
      ++filled;
    }
    // iteration is incremented when the number of modified vertices does not increase
    // meaning that all reachable vertices have been updated at least once
    if (filled == previous_filled)
      ++iteration;
    previous_filled = filled;
    if (maximum_change < minimum_value_change)
      break;
  }
  // DEBUG
  std::cout << "Normal sharpening completed in " << iteration << " / " << maximum_iterations << " iterations." << std::endl;

  std::unordered_map<Vertex, Vector> result;
  for (Vertex vertex : faces_to_sharpen)
  {
    // Isolated unconstrained faces have no value to propagate.
    const auto& value = get(values_map, vertex);
    if (!value)
      continue;
    Vector normal = *value;
    const double squared_length = CGAL::to_double(normal.squared_length());
    if (squared_length != 0.)
      normal = normal / FT(std::sqrt(squared_length));
    result.emplace(vertex, normal);
  }

  return result;
}

} // namespace internal
} // namespace Feature_graph
} // namespace CGAL

#endif // CGAL_FEATURE_GRAPH_INTERNAL_NORMAL_SHARPENING_H
