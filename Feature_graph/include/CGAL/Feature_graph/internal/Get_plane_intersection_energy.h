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

#ifndef CGAL_FEATURE_GRAPH_INTERNAL_GET_PLANE_INTERSECTION_ENERGY_H
#define CGAL_FEATURE_GRAPH_INTERNAL_GET_PLANE_INTERSECTION_ENERGY_H

#include <CGAL/license/Feature_graph.h>

#include <CGAL/Feature_graph/internal/feature_line_patches.h>

#include <CGAL/Intersections_3/Plane_3_Plane_3.h>
#include <CGAL/Intersections_3/Plane_3_Plane_3_Plane_3.h>
#include <CGAL/Orthogonal_k_neighbor_search.h>
#include <CGAL/Search_traits_3.h>
#include <CGAL/Search_traits_adapter.h>
#include <CGAL/assertions.h>
#include <CGAL/number_utils.h>
#include <CGAL/squared_distance_3.h>

#include <cmath>
#include <cstddef>
#include <memory>
#include <variant>
#include <vector>

#include <boost/tuple/tuple.hpp>

namespace CGAL
{
namespace Feature_graph
{
namespace internal
{

// Evaluates distance to the locally estimated plane intersections of a feature line.
// At creation, extract frontier faces that crosses the feature graph,
// and precompute planes on those faces.
// To get the energy, query the closest frontier face and its planes,
// then compute distance to the point projected on the plane intersection.
template <typename K>
class Get_plane_intersection_energy
{
public:
  using FT = typename K::FT;
  using Point_3 = typename K::Point_3;
  using Vector_3 = typename K::Vector_3;
  using Plane_3 = typename K::Plane_3;
  using Planes = std::vector<Plane_3>;
  // Kd-tree types
  // Future work supposition: when queries are on the surface, and the energy computation done at each iteration,
  // initializing kd-trees may be too much work as the query point's underlying face is already close to a frontier with the planes computed.
  using Search_point = boost::tuple<Point_3, std::size_t>;
  using Search_traits = CGAL::Search_traits_adapter<
    Search_point, CGAL::Nth_of_tuple_property_map<0, Search_point>,
    CGAL::Search_traits_3<K> >;
  using K_neighbor_search = CGAL::Orthogonal_k_neighbor_search<Search_traits>;
  using KD_tree = typename K_neighbor_search::Tree;

private:

  const FT nearby_plane_distance_limit_;

  // Planes and their spatial index.
  std::vector<Planes> planes_;
  KD_tree corners_kd_tree_;
  std::vector<std::unique_ptr<KD_tree> > lines_kd_trees_;

public:
  // The adjacency and lines must describe pmesh and outlive this energy.
  // surface_faces maps feature vertices to their current supporting mesh faces.
  template <typename FeatureVertex, typename FeatureFaceMap, typename FaceGraph,
            typename Centroids, typename Normals>
  Get_plane_intersection_energy(
    const Polyline<FeatureVertex>& lines,
    const FeatureFaceMap& feature_vertex_face,
    const FaceGraph& face_graph,
    const Centroids& centroids,
    const Normals& normals,
    FT plane_detection_distance, FT normal_refinement_distance,
    const std::vector<typename boost::graph_traits<FaceGraph>::vertex_descriptor>& border_faces)
    : nearby_plane_distance_limit_(plane_detection_distance)
  {
    make_plane_patches<K>(
      /*In */ lines, feature_vertex_face, plane_detection_distance, normal_refinement_distance,
              face_graph, centroids, normals, border_faces,
      /*Out*/ planes_, corners_kd_tree_, lines_kd_trees_
    );
  }

  // Evaluate against corner planes or the selected line's planes.
  // An empty kd-tree falls back to the other category. No nearby plane yields zero.
  double operator()(const Point_3& point, bool is_corner, std::size_t line_index) const
  {
    // choose kd tree based on type
    const KD_tree* kd_tree = nullptr;
    if (is_corner)
      kd_tree = &corners_kd_tree_;
    else if (line_index < lines_kd_trees_.size())
      kd_tree = lines_kd_trees_[line_index].get();
    if (kd_tree == nullptr || kd_tree->empty())
    {
      if (is_corner && line_index < lines_kd_trees_.size())
        kd_tree = lines_kd_trees_[line_index].get();
      else
        kd_tree = &corners_kd_tree_;
    }

    const std::vector<const Planes*> nearby = nearby_planes(*kd_tree, point);
    if (nearby.empty())
      return 0.;
    Vector_3 projection_sum(0, 0, 0);
    for (const Planes* plane : nearby)
      projection_sum += project_to_plane_intersection(point, *plane);
    const Point_3 projection =
      CGAL::ORIGIN + projection_sum / static_cast<typename K::FT>(nearby.size());

    return CGAL::to_double(CGAL::sqrt(CGAL::squared_distance(point, projection)));
  }

private:

  // collect nearby planes
  std::vector<const Planes*> nearby_planes(
    const KD_tree& kd_tree, const Point_3& point) const
  {
    // find the closest plane
    constexpr std::size_t maximum_number_of_plane_group = 1;
    std::vector<const Planes*> nearby;
    if (kd_tree.empty())
      return nearby;

    K_neighbor_search search(
      kd_tree, point, maximum_number_of_plane_group, typename K::FT(0),
      true, typename K_neighbor_search::Distance(), true);
    auto iterator = search.begin();
    if (iterator == search.end())
      return nearby;

    for (; iterator != search.end(); ++iterator)
    {
      const std::size_t plane_index = boost::get<1>(iterator->first);
      nearby.push_back(&planes_[plane_index]);
    }
    return nearby;
  }

  Vector_3 project_to_plane_intersection(
    const Point_3& point, const std::vector<Plane_3>& planes) const
  {
    using Line_3 = typename K::Line_3;

    if (planes.size() == 1)
      return Vector_3(CGAL::ORIGIN, planes.front().projection(point));

    if (planes.size() == 2)
    {
      auto result = CGAL::intersection(planes[0], planes[1]);
      if (!result)
        return weak_project_to_plane_intersection(point, planes);
      if (const Line_3* line = std::get_if<Line_3>(&*result))
      {
        const Point_3 projected_point = line->projection(point);
        // fallback to weak projection if the projected point is too far from the original point
        if (CGAL::squared_distance(point, projected_point) > nearby_plane_distance_limit_ * nearby_plane_distance_limit_)
          return weak_project_to_plane_intersection(point, planes);
        return Vector_3(CGAL::ORIGIN, projected_point);
      }
      else
      {
        // fallback to weak projection if intersection is not a line
        return weak_project_to_plane_intersection(point, planes);
      }
    }

    if (planes.size() == 3)
    {
      auto result = CGAL::intersection(planes[0], planes[1], planes[2]);
      if (!result)
        return weak_project_to_plane_intersection(point, planes);
      if (const Point_3* intersection_point = std::get_if<Point_3>(&*result))
      {
        // fallback to weak projection if the projected point is too far from the original point
        if (CGAL::squared_distance(point, *intersection_point) > nearby_plane_distance_limit_ * nearby_plane_distance_limit_)
          return weak_project_to_plane_intersection(point, planes);
        return Vector_3(CGAL::ORIGIN, *intersection_point);
      }
      else
      {
        // fallback to weak projection if intersection is not a point
        return weak_project_to_plane_intersection(point, planes);
      }
    }
    return weak_project_to_plane_intersection(point, planes);
  }

  // projection to plane intersection, weak as it iteratively averages projections to each plane
  // stop when the squared update is below 0.001 * `nearby_plane_distance_limit_`, or 64 iterations reached
  Vector_3 weak_project_to_plane_intersection(
    const Point_3& point, const std::vector<Plane_3>& planes) const
  {
    FT min_distance_update = 1e-3 * nearby_plane_distance_limit_;
    FT min_distance_update_squared = min_distance_update*min_distance_update;
    std::size_t max_iterations = 64;

    Point_3 current_point = point;
    Point_3 previous_point = current_point;
    const typename K::FT inverse_count =
      static_cast<typename K::FT>(1) / static_cast<typename K::FT>(planes.size());
    std::size_t iteration = 0;
    for (; iteration < max_iterations; ++iteration)
    {
      Vector_3 projected_sum(0, 0, 0);
      for (const Plane_3& plane : planes)
        projected_sum += Vector_3(CGAL::ORIGIN, plane.projection(current_point));
      current_point = CGAL::ORIGIN + projected_sum * inverse_count;
      if (CGAL::squared_distance(current_point, previous_point) < min_distance_update_squared)
        break;
      previous_point = current_point;
    }

    return Vector_3(CGAL::ORIGIN, current_point);
  }
};

} // namespace internal
} // namespace Feature_graph
} // namespace CGAL

#endif // CGAL_FEATURE_GRAPH_INTERNAL_GET_PLANE_INTERSECTION_ENERGY_H
