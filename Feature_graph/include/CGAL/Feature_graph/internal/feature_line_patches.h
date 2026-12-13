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

#ifndef CGAL_FEATURE_GRAPH_INTERNAL_FEATURE_LINE_PATCHES_H
#define CGAL_FEATURE_GRAPH_INTERNAL_FEATURE_LINE_PATCHES_H

#include <CGAL/license/Feature_graph.h>

#include <CGAL/Feature_graph/internal/boost_utils.h>
#include <CGAL/Feature_graph/internal/feature_graph_definitions.h>
#include <CGAL/Feature_graph/internal/normal_sharpening.h>
#include <CGAL/Dimension.h>
#include <CGAL/Kernel/global_functions_3.h>
#include <CGAL/assertions.h>
#include <CGAL/number_utils.h>
#include <CGAL/squared_distance_3.h>

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <iterator>
#include <limits>
#include <map>
#include <memory>
#include <set>
#include <unordered_map>
#include <utility>
#include <vector>

#include <boost/graph/astar_search.hpp>
#include <boost/graph/breadth_first_search.hpp>
#include <boost/graph/graph_traits.hpp>
#include <boost/pending/queue.hpp>
#include <boost/property_map/property_map.hpp>
#include <boost/range/iterator_range.hpp>
#include <boost/tuple/tuple.hpp>

namespace CGAL
{
namespace Feature_graph
{
namespace internal
{

template <typename Graph>
using Graph_vertex = typename boost::graph_traits<Graph>::vertex_descriptor;

template <typename FaceGraph>
using Patch = std::set<Graph_vertex<FaceGraph>>;

template <typename FaceGraph>
using Patch_group = std::vector<Patch<FaceGraph>>;

template <typename K>
using Plane_group = std::vector<typename K::Plane_3>;

struct Frontier_goal_reached {};

template <typename FT, typename FaceVertex>
struct Frontier_astar_visitor : boost::default_astar_visitor
{
  FaceVertex goal;
  Frontier_astar_visitor(FaceVertex goal)
    : goal(goal)
  {}

  // vertex popped from queue. Exits early if goal reached
  template <typename Graph>
  void examine_vertex(FaceVertex vertex, const Graph&) const
  {
    if (vertex == goal)
      throw Frontier_goal_reached();
  }
};

// an associative property map that provides default values for missing keys
template <typename AssociativeContainer>
class default_associative_property_map
    : public boost::put_get_helper<
          typename AssociativeContainer::mapped_type&,
          default_associative_property_map<AssociativeContainer>> {
public:
    using key_type = typename AssociativeContainer::key_type;
    using value_type = typename AssociativeContainer::mapped_type;
    using reference = value_type&;
    using category = boost::lvalue_property_map_tag;
    default_associative_property_map(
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
default_associative_property_map<AssociativeContainer>
make_default_assoc_property_map(
  AssociativeContainer& c, const typename AssociativeContainer::mapped_type& default_val)
{
  return default_associative_property_map<AssociativeContainer>(c, default_val);
}

// Connect the mapped vertex faces with shortest edge-adjacent face paths.
template <typename FT, typename FeatureVertex, typename FeatureFaceMap, typename FaceGraph,
          typename Centroids>
std::vector<std::set<Graph_vertex<FaceGraph>> >
make_feature_line_frontiers(
  const Polyline<FeatureVertex>& lines,
  const FeatureFaceMap& feature_vertex_face,
  const FaceGraph& face_graph, const Centroids& centroids)
{
  using Face_vertex = Graph_vertex<FaceGraph>;
  using Edge_data = typename FaceGraph::edge_bundled;
  std::vector<std::set<Face_vertex> > frontiers(lines.size());

  std::unordered_map<Face_vertex, FT> distances;
  std::unordered_map<Face_vertex, FT> costs;
  std::unordered_map<Face_vertex, Face_vertex> predecessor;
  std::unordered_map<Face_vertex, boost::default_color_type> colors;

  auto frontier_distance_combine = [](FT a, FT b) { return a + b; };

  for (std::size_t line_index = 0; line_index < lines.size(); ++line_index)
  {
    const Line<FeatureVertex>& line = lines[line_index];
    if (line.empty())
      continue;
    std::set<Face_vertex>& frontier = frontiers[line_index];
    // the mapping of vertices to faces is already known
    // start_vertex is updated for each segment.
    Face_vertex start_vertex = get(feature_vertex_face, line.front());
    frontier.insert(start_vertex);
    for (auto it = std::next(line.begin()); it != line.end(); ++it)
    {
      // find shortest path between the start and goal faces
      const Face_vertex goal_vertex = get(feature_vertex_face, *it);
      if (start_vertex == goal_vertex)
        continue;

      distances.clear();
      costs.clear();
      predecessor.clear();
      colors.clear();
      // Triangle inequality makes the direct centroid distance a lower bound.
      const auto heuristic = [&](Face_vertex vertex)
      {
        return CGAL::sqrt(CGAL::squared_distance(get(centroids, vertex),
                                                 get(centroids, goal_vertex)));
      };
      distances.emplace(start_vertex, 0.);
      costs.emplace(start_vertex, heuristic(start_vertex));
      bool reached_goal = false;
      try
      {
        // Stop when the goal is settled, without initializing every mesh face.
        boost::astar_search_no_init(
          face_graph, start_vertex, heuristic,
          boost::weight_map(get(&Edge_data::distance, face_graph))
            .visitor(Frontier_astar_visitor<FT,Face_vertex>(goal_vertex))
            .predecessor_map(boost::make_assoc_property_map(predecessor))
            .rank_map(boost::make_assoc_property_map(costs))
            .distance_map(make_default_assoc_property_map(distances, (std::numeric_limits<FT>::max)()))
            .color_map(make_default_assoc_property_map(colors, boost::white_color))
            .distance_combine(frontier_distance_combine));
      }
      catch (const Frontier_goal_reached&)
      {
        reached_goal = true;
      }

      if (!reached_goal)
      {
        // If the goal face was not reached, fall back to adding it to the frontier and continue with the next segment.
        frontier.insert(goal_vertex);
        start_vertex = goal_vertex;
        continue;
      }

      for (Face_vertex current = goal_vertex; current != start_vertex;
           current = predecessor.at(current))
        frontier.insert(current);
      start_vertex = goal_vertex;
    }
  }
  return frontiers;
}

template <typename FaceVertex>
bool patches_intersect(const std::set<FaceVertex>& first,
                       const std::set<FaceVertex>& second)
{
  auto a = first.begin();
  auto b = second.begin();
  while (a != first.end() && b != second.end())
  {
    if (*a < *b)
      ++a;
    else if (*b < *a)
      ++b;
    else
      return true;
  }
  return false;
}

// within a line, for each frontier face with more than 2 patches,
// remove patches that don't intersect with neighbors
template <typename Graph>
void prune_line_patches(
  const Graph& graph, const std::set<Graph_vertex<Graph>>& corners,
  std::map<Graph_vertex<Graph>, Patch_group<Graph> >& group_map)
{
  using Face_vertex = Graph_vertex<Graph>;
  bool changed = true;
  while (changed)
  {
    changed = false;
    for (auto& entry : group_map)
    {
      if (corners.count(entry.first) != 0 || entry.second.size() <= 2)
        continue;
      // the current entry is a line face with multiple patches
      // find line face neighbor and check intersections
      for (Face_vertex neighbor : boost::make_iterator_range(boost::adjacent_vertices(entry.first, graph)))
      {
        const auto neighbor_groups = group_map.find(neighbor);
        if (neighbor_groups == group_map.end())
          continue;
        // the current neighbor is a line face
        // remove patches not intersecting neighbors' patches
        auto patch = entry.second.begin();
        while (patch != entry.second.end() && entry.second.size() > 2)
        {
          const bool shared = std::any_of(
            neighbor_groups->second.begin(), neighbor_groups->second.end(),
            [&](const std::set<Face_vertex>& other) { return patches_intersect(*patch, other); });
          if (shared)
            ++patch;
          else
          {
            patch = entry.second.erase(patch);
            changed = true;
          }
        }
        if (entry.second.size() <= 2)
          break;
      }
    }
  }
}

template <typename CentroidMap, typename GraphVertex, typename FT>
struct Distance_vertex_predicate
{
  const CentroidMap& centroids;
  GraphVertex start_vertex{};
  FT squared_distance_limit = 0.;

  Distance_vertex_predicate() = default;

  Distance_vertex_predicate(
    const CentroidMap& centroids, GraphVertex start_vertex,
    FT squared_distance_limit)
    : centroids(centroids),
      start_vertex(start_vertex),
      squared_distance_limit(squared_distance_limit)
  {}

  bool operator()(GraphVertex vertex) const
  {
    return vertex == start_vertex ||
      CGAL::squared_distance(
        get(centroids, start_vertex),
        get(centroids, vertex)) < squared_distance_limit;
  }
};

template <typename FT, typename GraphVertex, typename CentroidMap>
struct Patch_vertex_predicate
{
  Distance_vertex_predicate<CentroidMap, GraphVertex, FT> distance_predicate;
  const std::set<GraphVertex>& frontier_faces;

  Patch_vertex_predicate() = default;

  Patch_vertex_predicate(
    const CentroidMap& centroids, GraphVertex start_vertex,
    const std::set<GraphVertex>& frontier_faces, FT squared_distance_limit)
    : distance_predicate(centroids, start_vertex, squared_distance_limit),
      frontier_faces(frontier_faces)
  {}

  bool operator()(GraphVertex vertex) const
  {
    return frontier_faces.count(vertex) == 0 && distance_predicate(vertex);
  }
};

// get locally connected faces within distance
template <typename FT, typename FaceVertex, typename CentroidMap, typename FaceGraph,
          typename OutputIterator>
void get_faces_within_distance(
  FaceVertex start_vertex, FT squared_distance_limit,
  const FaceGraph& face_graph,
  const CentroidMap& centroids,
  OutputIterator output)
{
  Distance_vertex_predicate<CentroidMap, FaceVertex, FT> predicate(
    centroids, start_vertex, squared_distance_limit
  );
  connected_vertices_in_predicate(face_graph, start_vertex, predicate, output);
}

// get locally connected faces within distance, stopping at frontier
// starts at start_vertex and check distance to frontier_vertex
template <typename FT, typename FaceGraph, typename CentroidMap,
          typename OutputIterator>
void get_patch(
  Graph_vertex<FaceGraph> start_vertex,
  Graph_vertex<FaceGraph> frontier_vertex,
  const std::set<Graph_vertex<FaceGraph>>& frontier_faces,
  FT squared_distance_limit,
  const FaceGraph& face_graph,
  const CentroidMap& centroids,
  OutputIterator output)
{
  using Face_vertex = Graph_vertex<FaceGraph>;
  Patch_vertex_predicate<FT, Face_vertex, CentroidMap> predicate(
    centroids, frontier_vertex, frontier_faces, squared_distance_limit
  );
  connected_vertices_in_predicate(face_graph, start_vertex, predicate, output);
}

// detect patches around `frontier_face`
template <typename FT, typename FaceGraph, typename CentroidMap,
          typename OutputIterator>
void get_frontier_patches(
  FT plane_detection_distance,
  Graph_vertex<FaceGraph> frontier_face,
  const std::set<Graph_vertex<FaceGraph>>& all_frontier_faces,
  const FaceGraph& face_graph, const CentroidMap& centroids,
  OutputIterator output)
{
  using Face_vertex = Graph_vertex<FaceGraph>;
  const FT close_distance_squared = plane_detection_distance * plane_detection_distance;
  std::vector<Face_vertex> close_faces;
  get_faces_within_distance(
    frontier_face, close_distance_squared, face_graph, centroids, std::back_inserter(close_faces));
  std::set<Face_vertex> grouped_faces;
  for (Face_vertex close_face : close_faces)
  {
    if (all_frontier_faces.count(close_face) != 0 || grouped_faces.count(close_face) != 0)
      continue;
    Patch<FaceGraph> patch;
    get_patch(close_face, frontier_face, all_frontier_faces, close_distance_squared,
              face_graph, centroids, std::inserter(patch, patch.end()));
    grouped_faces.insert(patch.begin(), patch.end());
    if (patch.size() <= 1)
      continue;
    *output++ = std::move(patch);
  }
}

// add planes for each patch into a single point in the kd_tree
template <typename K, typename FaceGraph,
          typename CentroidMap, typename NormalMap, typename KD_tree>
void add_patch_planes(
  Graph_vertex<FaceGraph> frontier_face,
  const Patch_group<FaceGraph>& patches,
  const std::unordered_map<Graph_vertex<FaceGraph>,
                  typename K::Vector_3>& sharpened_normals,
  const CentroidMap& centroids, const NormalMap& normals,
  std::vector<Plane_group<K>>& planes, KD_tree& kd_tree)
{
  using Vector_3 = typename K::Vector_3;
  using Point_3 = typename K::Point_3;
  using Plane_3 = typename K::Plane_3;
  using Face_vertex = Graph_vertex<FaceGraph>;
  Plane_group<K> local_planes;
  for (const auto& patch : patches)
  {
    if (patch.size() == 0)
      continue;

    Vector_3 centroid_sum(0, 0, 0);
    Vector_3 normal_sum(0, 0, 0);
    for (Face_vertex patch_face : patch)
    {
      centroid_sum += Vector_3(CGAL::ORIGIN, get(centroids, patch_face));
      const auto sharpened_normal = sharpened_normals.find(patch_face);
      normal_sum += sharpened_normal == sharpened_normals.end()
        ? get(normals, patch_face) : sharpened_normal->second;
    }

    const typename K::FT inverse_size =
      typename K::FT(1) / static_cast<typename K::FT>(patch.size());
    const Point_3 centroid = CGAL::ORIGIN + centroid_sum * inverse_size;
    Vector_3 normal = normal_sum * inverse_size;
    if (CGAL::is_zero(normal.squared_length()))
    {
      normal = get(normals, *patch.begin());
      if (CGAL::is_zero(normal.squared_length()))
        continue;
    }
    local_planes.emplace_back(centroid, normal);
  }
  if (local_planes.empty())
    return;
  const std::size_t plane_index = planes.size();
  planes.push_back(std::move(local_planes));
  kd_tree.insert(boost::make_tuple(get(centroids, frontier_face), plane_index));
}

// make plane patches separated by frontier faces
// assigns planes to each line or corner frontier faces
template <typename K, typename FeatureVertex, typename FeatureFaceMap, typename FaceGraph,
          typename CentroidMap, typename NormalMap, typename KD_tree>
void make_plane_patches(
  const Polyline<FeatureVertex>& lines,
  const FeatureFaceMap& feature_vertex_face, // polyline vertex to face graph vertex
  const typename K::FT plane_detection_distance,
  const typename K::FT normal_refinement_distance,
  const FaceGraph& face_graph,
  const CentroidMap& centroids,
  const NormalMap& normals,
  const std::vector<typename boost::graph_traits<FaceGraph>::vertex_descriptor>& border_faces,
  std::vector<Plane_group<K>>& planes,
  KD_tree& corners_kd_tree,
  std::vector<std::unique_ptr<KD_tree>>& lines_kd_trees)
{
  using FT = typename K::FT;
  using Vector_3 = typename K::Vector_3;
  using Face_vertex = Graph_vertex<FaceGraph>;
  using Frontier_group = std::set<Face_vertex>;
  using Face_patch_group = Patch_group<FaceGraph>;

  CGAL_precondition(std::isfinite(plane_detection_distance) &&
                    plane_detection_distance >= 0);
  CGAL_precondition(std::isfinite(normal_refinement_distance) &&
                    normal_refinement_distance >= 0);

  planes.clear();
  corners_kd_tree.clear();
  lines_kd_trees.clear();

  // Collect frontier face for corners and lines
  Frontier_group all_frontier_faces;
  const std::vector<Frontier_group> line_frontier_faces = make_feature_line_frontiers<FT>(
    lines, feature_vertex_face, face_graph, centroids);
  Frontier_group corner_frontier_faces;
  for (std::size_t line_index = 0; line_index < lines.size(); ++line_index)
  {
    const Line<FeatureVertex>& line = lines[line_index];
    if (line.empty())
      continue;
    all_frontier_faces.insert(line_frontier_faces[line_index].begin(),
                              line_frontier_faces[line_index].end());
    for (const FeatureVertex& corner : { line.front(), line.back() })
      corner_frontier_faces.insert(get(feature_vertex_face, corner));
  }

  // Sharpen normals around frontier faces and border faces
  std::unordered_set<Face_vertex> faces_to_sharpen;
  const FT refinement_distance_squared = normal_refinement_distance * normal_refinement_distance;
  for (Face_vertex frontier_face : all_frontier_faces)
    get_faces_within_distance(
      frontier_face, refinement_distance_squared, face_graph, centroids,
      std::inserter(faces_to_sharpen, faces_to_sharpen.end()));
  for (Face_vertex border_face : border_faces)
    get_faces_within_distance(
      border_face, refinement_distance_squared, face_graph, centroids,
      std::inserter(faces_to_sharpen, faces_to_sharpen.end()));
  const std::unordered_map<Face_vertex, Vector_3> sharpened_normals =
    sharpen_face_normals<Vector_3>(faces_to_sharpen, all_frontier_faces, face_graph, normals);

  // Setup planes for each corners and lines frontier face
  std::map<Face_vertex, Face_patch_group> patch_cache;
  const auto get_or_create_patch_group_for = [&](Face_vertex frontier_face) -> const Face_patch_group&
  {
    auto found = patch_cache.find(frontier_face);
    if (found == patch_cache.end())
    {
      Face_patch_group patches;
      get_frontier_patches(
        plane_detection_distance, frontier_face, all_frontier_faces, face_graph, centroids,
        std::inserter(patches, patches.end())
      );
      found = patch_cache.emplace(frontier_face, std::move(patches)).first;
    }
    return found->second;
  };
  for (Face_vertex corner : corner_frontier_faces)
    add_patch_planes<K, FaceGraph>(
      corner, get_or_create_patch_group_for(corner), sharpened_normals, centroids, normals,
      planes, corners_kd_tree
    );
  lines_kd_trees.reserve(lines.size());
  for (const Frontier_group& frontier_faces : line_frontier_faces)
  {
    lines_kd_trees.emplace_back(std::make_unique<KD_tree>());
    // get initial patches for line faces
    std::map<Face_vertex, Face_patch_group> line_patches;
    for (Face_vertex frontier_face : frontier_faces)
    {
      if (corner_frontier_faces.count(frontier_face) != 0)
        continue;
      line_patches.emplace(frontier_face, get_or_create_patch_group_for(frontier_face));
    }
    // fix any wrong line faces before adding planes
    prune_line_patches(face_graph, corner_frontier_faces, line_patches);
    for (const auto& entry : line_patches)
      add_patch_planes<K, FaceGraph>(
        entry.first, entry.second, sharpened_normals, centroids, normals,
        planes, *lines_kd_trees.back()
      );
  }
}

} // namespace internal
} // namespace Feature_graph
} // namespace CGAL

#endif // CGAL_FEATURE_GRAPH_INTERNAL_FEATURE_LINE_PATCHES_H
