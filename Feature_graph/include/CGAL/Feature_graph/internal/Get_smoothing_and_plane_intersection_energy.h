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

#ifndef CGAL_FEATURE_GRAPH_INTERNAL_GET_SMOOTHING_AND_PLANE_INTERSECTION_ENERGY_H
#define CGAL_FEATURE_GRAPH_INTERNAL_GET_SMOOTHING_AND_PLANE_INTERSECTION_ENERGY_H

#include <CGAL/license/Feature_graph.h>

#include <CGAL/Feature_graph/internal/Get_plane_intersection_energy.h>

#include <CGAL/number_utils.h>
#include <CGAL/squared_distance_3.h>

#include <cstddef>

namespace CGAL
{
namespace Feature_graph
{
namespace internal
{

template <typename PlaneIntersectionEnergy>
class Get_smoothing_and_plane_intersection_energy
{
public:
  using Point_3 = typename PlaneIntersectionEnergy::Point_3;

private:
  const PlaneIntersectionEnergy& plane_intersection_energy_;
  const Point_3& goal_point_;
  double smooth_factor_;
  bool is_corner_;
  std::size_t line_index_;

public:
  Get_smoothing_and_plane_intersection_energy(
    const PlaneIntersectionEnergy& plane_intersection_energy,
    const Point_3& goal_point, double smooth_factor,
    bool is_corner, std::size_t line_index)
    : plane_intersection_energy_(plane_intersection_energy),
      goal_point_(goal_point), smooth_factor_(smooth_factor),
      is_corner_(is_corner), line_index_(line_index)
  {}

  double operator()(const Point_3& point) const
  {
    const double plane_energy =
      plane_intersection_energy_(point, is_corner_, line_index_);
    const double smoothing_energy =
      std::sqrt(CGAL::to_double(CGAL::squared_distance(point, goal_point_)));
    return plane_energy + smooth_factor_ * smoothing_energy;
  }
};

} // namespace internal
} // namespace Feature_graph
} // namespace CGAL

#endif // CGAL_FEATURE_GRAPH_INTERNAL_GET_SMOOTHING_AND_PLANE_INTERSECTION_ENERGY_H
