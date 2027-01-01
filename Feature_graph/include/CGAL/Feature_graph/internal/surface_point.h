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

#ifndef CGAL_FEATURE_GRAPH_INTERNAL_SURFACE_POINT_H
#define CGAL_FEATURE_GRAPH_INTERNAL_SURFACE_POINT_H

#include <CGAL/license/Feature_graph.h>

#include <CGAL/Feature_graph/internal/boost_utils.h>
#include <CGAL/Polygon_2.h>
#include <CGAL/Kernel/global_functions_3.h>
#include <CGAL/assertions.h>
#include <CGAL/number_utils.h>
#include <CGAL/squared_distance_3.h>
#include <CGAL/boost/graph/helpers.h>

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <limits>
#include <memory>
#include <queue>
#include <set>
#include <utility>
#include <vector>

#include <boost/graph/graph_traits.hpp>
#include <boost/iterator/function_output_iterator.hpp>

namespace CGAL
{
namespace Feature_graph
{
namespace internal
{

// The mesh normal map contains geometric (not estimated) face normals.
// Unconstrained points are stored on a nondegenerate face.
template <typename K, typename PolygonMesh, typename MeshPointMap, typename MeshNormalMap>
class Surface_point
{
public:
  using Point_2 = typename K::Point_2;
  using Vector_2 = typename K::Vector_2;
  using Point_3 = typename K::Point_3;
  using Vector_3 = typename K::Vector_3;
  using Mesh_vertex = typename boost::graph_traits<PolygonMesh>::vertex_descriptor;
  using Mesh_halfedge = typename boost::graph_traits<PolygonMesh>::halfedge_descriptor;
  using Mesh_face = typename boost::graph_traits<PolygonMesh>::face_descriptor;
  using FT = typename K::FT;

  static constexpr double tolerance = 1e-10; // approximate rotations and numerical comparisons

private:

  struct Face_frame
  {
    Point_3 origin;
    Vector_3 u;
    Vector_3 v;
    Vector_3 normal;
    FT uu;
    FT uv;
    FT vv;
    FT determinant;

    Face_frame(
      const Point_3& origin, const Vector_3& u, const Vector_3& v,
      const Vector_3& normal, const FT& uu, const FT& uv,
      const FT& vv, const FT& determinant)
      : origin(origin), u(u), v(v), normal(normal),
        uu(uu), uv(uv), vv(vv), determinant(determinant)
    {}

    Face_frame() = default;

    Point_2 to_2d(const Point_3& point) const
    {
      const Vector_2 coordinates = to_2d(Vector_3(origin, point));
      return Point_2(coordinates.x(), coordinates.y());
    }

    Vector_2 to_2d(const Vector_3& vector) const
    {
      // The inverse Gram matrix converts world vectors to the non-orthogonal edge basis.
      const FT du = vector * u;
      const FT dv = vector * v;
      return Vector_2(
        (du * vv - dv * uv) / determinant,
        (dv * uu - du * uv) / determinant);
    }

    Point_3 to_3d(const Point_2& point) const
    {
      return origin + to_3d_vector(Vector_2(point.x(), point.y()));
    }

    Vector_3 to_3d_vector(const Vector_2& vector) const
    {
      return u * vector.x() + v * vector.y();
    }
  };

protected:
  const PolygonMesh& pmesh_;
  const MeshPointMap& mesh_points_;
  const MeshNormalMap& mesh_normals_;
  Point_3 point_;
  Mesh_face face_;
  Point_2 coordinates_; // For border points, x is the border halfedge parameter.

  Surface_point(const PolygonMesh& pmesh, const MeshPointMap& mesh_points,
                const MeshNormalMap& mesh_normals, const Mesh_face& face, const Point_3& point)
    : pmesh_(pmesh), mesh_points_(mesh_points), mesh_normals_(mesh_normals),
      point_(point), face_(face), coordinates_()
  {
    CGAL_precondition(face_ != boost::graph_traits<PolygonMesh>::null_face());
  }

private:
  bool make_face_frame(const Mesh_face& face, Face_frame& frame) const
  {
    const Mesh_halfedge start = halfedge(face, pmesh_);
    Mesh_halfedge current = start;
    const Vector_3 face_normal = get(mesh_normals_, face);
    if (face_normal.squared_length() == FT(0))
      return false;

    // find two non-collinear edges to define the local frame
    current = start;
    do
    {
      const Mesh_halfedge next_halfedge = next(current, pmesh_);
      const Point_3 previous_point = get(mesh_points_, source(current, pmesh_));
      const Point_3 origin = get(mesh_points_, target(current, pmesh_));
      const Point_3 next_point = get(mesh_points_, target(next_halfedge, pmesh_));
      const Vector_3 u(previous_point, origin);
      const Vector_3 v(origin, next_point);
      const FT uu = u.squared_length();
      const FT uv = u * v;
      const FT vv = v.squared_length();
      const FT determinant = uu * vv - uv * uv;
      if (determinant != FT(0))
      {
        frame = Face_frame(origin, u, v, face_normal, uu, uv, vv, determinant);
        return true;
      }
      current = next(current, pmesh_);
    } while (current != start);
    return false;
  }

  Polygon_2<K> make_polygon_from_face(const Mesh_face& face, const Face_frame& frame) const
  {
    Polygon_2<K> polygon;
    const Mesh_halfedge start = halfedge(face, pmesh_);
    Mesh_halfedge current = start;
    do
    {
      polygon.push_back(frame.to_2d(get(mesh_points_, source(current, pmesh_))));
      current = next(current, pmesh_);
    } while (current != start);
    CGAL_precondition(polygon.is_convex());
    return polygon;
  }

  Point_3 project_onto_face(const Mesh_face& face, const Face_frame& frame,
                            const Point_3& point) const
  {
    // project on plane defined by the face frame and check if it lies within the face polygon
    const Point_2 coordinates = frame.to_2d(point);
    const Point_3 projected = frame.to_3d(coordinates);
    Polygon_2<K> polygon = make_polygon_from_face(face, frame);
    const Mesh_halfedge start = halfedge(face, pmesh_);
    // If the projected point is outside the face, find the closest point on the polygon edges.
    if (polygon.bounded_side(coordinates) == CGAL::ON_UNBOUNDED_SIDE)
    {
      FT best_distance;
      Point_3 closest = projected;
      bool found = false;
      Mesh_halfedge current = start;
      do
      {
        const Point_3 a = get(mesh_points_, source(current, pmesh_));
        const Point_3 b = get(mesh_points_, target(current, pmesh_));
        const Vector_3 edge(a, b);
        const FT squared_length = edge.squared_length();
        if (!CGAL::is_zero(squared_length))
        {
          // project on edge using dot product
          FT parameter = (Vector_3(a, projected) * edge) / squared_length;
          parameter = (std::max)(FT(0), (std::min)(FT(1), parameter));
          const Point_3 candidate = a + edge * parameter;
          const FT distance = Vector_3(candidate, projected).squared_length();
          if (!found || distance < best_distance)
          {
            closest = candidate;
            best_distance = distance;
            found = true;
          }
        }
        current = next(current, pmesh_);
      } while (current != start);
      if (!found)
      {
        // degenerate face or area 0: get any point on the face as the closest point
        closest = get(mesh_points_, source(current, pmesh_));
      }
      return closest;
    }
    return projected;
  }

protected:
  FT squared_distance_to_face(const Mesh_face& face, const Point_3& point) const
  {
    Face_frame frame;
    if (make_face_frame(face, frame))
      return CGAL::squared_distance(point, project_onto_face(face, frame, point));

    const Mesh_halfedge start = halfedge(face, pmesh_);
    Mesh_halfedge current = start;
    FT best_distance;
    bool found = false;
    do
    {
      const Point_3 edge_source = get(mesh_points_, source(current, pmesh_));
      const Point_3 edge_target = get(mesh_points_, target(current, pmesh_));
      const FT distance = CGAL::squared_distance(point, typename K::Segment_3(edge_source, edge_target));
      if (!found || distance < best_distance)
      {
        found = true;
        best_distance = distance;
      }
      current = next(current, pmesh_);
    } while (current != start);
    CGAL_assertion(found);
    return best_distance;
  }

private:
  // find the nearest reachable nondegenerate face and make a frame on it
  // uses point_ and face_, updates point_ and face_
  template <typename FaceGraph, typename FaceToVertexMap, typename FaceByVertexMap>
  void move_on_nondegenerate_face(const FaceGraph& face_graph,
                                  const FaceToVertexMap& face_to_vertex,
                                  const FaceByVertexMap& face_by_vertex)
  {
    // Only cross degenerate faces; choose the nearest reachable valid face.
    using Face_vertex = typename boost::graph_traits<FaceGraph>::vertex_descriptor;
    bool found = false;
    FT best_distance = FT(0);
    Mesh_face best_face = face_;
    Face_frame best_frame;
    const auto is_degenerate_or_collect_closest = [&](Face_vertex vertex)
    {
      const Mesh_face candidate = get(face_by_vertex, vertex);
      Face_frame candidate_frame;
      if (!make_face_frame(candidate, candidate_frame))
        return true;
      const Point_3 projected = project_onto_face(candidate, candidate_frame, point_);
      const FT distance = CGAL::squared_distance(point_, projected);
      if (!found || distance < best_distance)
      {
        found = true;
        best_distance = distance;
        best_face = candidate;
        best_frame = candidate_frame;
        return false;
      }
      return true; // stop the search for vertices that are not closer
    };
    const Face_vertex start = get(face_to_vertex, face_);
    if (is_degenerate_or_collect_closest(start))
      connected_vertices_in_predicate(
        face_graph, start, is_degenerate_or_collect_closest,
        boost::make_function_output_iterator([](Face_vertex) {}));
    if (!found)
      CGAL_error_msg("Surface point has no reachable nondegenerate face");
    face_ = best_face;
    point_ = project_onto_face(face_, best_frame, point_);
    coordinates_ = best_frame.to_2d(point_);
  }

  static FT cross_2d(const FT& ax, const FT& ay, const FT& bx, const FT& by)
  {
    return ax * by - ay * bx;
  }

  // Rotate a movement vector to an adjacent face across a shared edge.
  // Follow the angle between the old and new face normals around the shared edge.
  Vector_3 rotate_to_adjacent_face(
    const Vector_3& movement, const Face_frame& old_frame,
    const Face_frame& new_frame, const Mesh_halfedge& crossing_halfedge) const
  {
    const double old_normal_length =
      std::sqrt(CGAL::to_double(old_frame.normal.squared_length()));
    const double new_normal_length =
      std::sqrt(CGAL::to_double(new_frame.normal.squared_length()));
    const Vector_3 edge_vector(
      get(mesh_points_, source(crossing_halfedge, pmesh_)),
      get(mesh_points_, target(crossing_halfedge, pmesh_)));
    const double edge_length =
      std::sqrt(CGAL::to_double(edge_vector.squared_length()));
    if (CGAL::is_zero(old_normal_length) || CGAL::is_zero(new_normal_length) || CGAL::is_zero(edge_length))
    {
      CGAL_error_msg("Cannot unfold movement across a degenerate mesh edge");
      return movement;
    }

    const Vector_3 old_normal = old_frame.normal / FT(old_normal_length);
    const Vector_3 new_normal = new_frame.normal / FT(new_normal_length);
    const Vector_3 axis = edge_vector / FT(edge_length);
    const double cosine = CGAL::to_double(old_normal * new_normal);
    const double sine = CGAL::to_double(
      axis * CGAL::cross_product(old_normal, new_normal)); // sine is used for its sign
    const double angle = std::atan2(sine, cosine);
    const double rotation_cosine = std::cos(angle);
    const double rotation_sine = std::sin(angle);
    // Rodrigues rotation formula
    return movement * FT(rotation_cosine) +
      CGAL::cross_product(axis, movement) * FT(rotation_sine) +
      axis * FT(CGAL::to_double(axis * movement) * (1. - rotation_cosine));
  }

  // Find the first intersection with an edge at or after minimum_parameter, using a tolerance.
  // return true if an intersection is found, false otherwise
  // the edge may be degenerate or colinear with the movement
  bool find_edge_minimum_intersection(
    Mesh_halfedge edge, const Point_2& origin, const Vector_2& movement,
    const Vector_3& displacement, const Face_frame& frame,
    double minimum_parameter, double& parameter) const
  {
    // first, compute the intersection of the movement with the edge in 2D
    const Point_3 edge_start = get(mesh_points_, source(edge, pmesh_));
    const Point_3 edge_end = get(mesh_points_, target(edge, pmesh_));
    const Point_2 projected_start = frame.to_2d(edge_start);
    const Point_2 projected_end = frame.to_2d(edge_end);
    const Vector_2 projected_edge(projected_start, projected_end);
    const Vector_2 offset(origin, projected_start);
    const FT denominator = cross_2d(movement.x(), movement.y(), projected_edge.x(), projected_edge.y());
    if (!CGAL::is_zero(denominator))
    {
      // movement and projected_edge are not colinear, compute intersection parameter
      parameter =
        CGAL::to_double(cross_2d(offset.x(), offset.y(), projected_edge.x(), projected_edge.y()) /
                        denominator);
      const double edge_parameter = CGAL::to_double(
        cross_2d(offset.x(), offset.y(), movement.x(), movement.y()) / denominator);
      // Check if the intersection occurs within the edge segment
      if (edge_parameter < -tolerance || edge_parameter > 1. + tolerance)
        return false;
    }
    else
    {
      // movement and projected_edge are colinear, check for overlap with the edge segment
      if (!CGAL::is_zero(cross_2d(offset.x(), offset.y(), movement.x(), movement.y())))
        return false;
      const double squared_length = CGAL::to_double(movement.squared_length());
      const double first = CGAL::to_double(offset * movement) / squared_length;
      const double second = CGAL::to_double(Vector_2(origin, projected_end) * movement) / squared_length;
      parameter = (std::max)(minimum_parameter, (std::min)(first, second));
      // Check if the overlap occurs within the edge segment
      if (parameter > (std::max)(first, second) + tolerance)
        return false;
    }
    // Check if the computed parameter is within the valid range for the movement
    if (parameter < minimum_parameter - tolerance || parameter > 1. + tolerance)
      return false;
    parameter = (std::max)(minimum_parameter, (std::min)(1., parameter));

    // A projected intersection is usable only if it is also on the 3D edge.
    const Point_3 crossing = frame.to_3d(origin + movement * FT(parameter));
    const double edge_error = CGAL::to_double(CGAL::squared_distance(
      crossing, typename K::Segment_3(edge_start, edge_end)));
    const double scale = 1. + CGAL::to_double(displacement.squared_length()) +
      CGAL::to_double(CGAL::squared_distance(edge_start, edge_end));
    return edge_error <= tolerance * tolerance * scale;
  }

  // Folds a displacement vector over an edge,
  // considering the adjacent face's frame and the edge intersection parameter.
  // returns true if the displacement was successfully folded over the edge, false otherwise.
  // the edge may be degenerate or not properly aligned with the face frame.
  bool fold_displacement_over_edge(
    Mesh_halfedge edge, const Vector_3& displacement, double parameter,
    const Face_frame& frame, const Face_frame& adjacent_frame,
    Vector_3& rotated) const
  {
    const Vector_3 opposite_edge_axis(get(mesh_points_, target(edge, pmesh_)),
                                      get(mesh_points_, source(edge, pmesh_)));
    const double edge_length_squared = CGAL::to_double(opposite_edge_axis.squared_length());
    const double normal_length_squared = CGAL::to_double(frame.normal.squared_length());
    const double normal_component = CGAL::to_double(opposite_edge_axis * frame.normal);
    // the edge should be within the frame
    if (CGAL::is_zero(edge_length_squared) ||
        normal_component * normal_component > tolerance * tolerance *
          edge_length_squared * normal_length_squared)
      return false;
    rotated = rotate_to_adjacent_face(
      displacement * FT(1. - parameter), frame, adjacent_frame, edge);
    return CGAL::cross_product(opposite_edge_axis, rotated) * adjacent_frame.normal >= FT(0);
  }

  // Traverse collapsed faces in the last valid frame. A state is an entry
  // halfedge and its parameter along the remaining displacement.
  // Returns true if a non-degenerate face is found along the displacement, false otherwise.
  bool cross_degenerate_faces(
    Mesh_halfedge entry, const Point_3& origin, const Vector_3& displacement,
    const Face_frame& frame, Mesh_face& result_face, Face_frame& result_frame,
    Point_3& result_point, Vector_3& result_movement) const
  {
    // `parameter` is the distance along the displacement vector until the intersection
    struct Edge_intersection { Mesh_halfedge edge; double parameter; std::size_t order; };
    const auto later = [](const Edge_intersection& a, const Edge_intersection& b)
    {
      if (a.parameter != b.parameter)
        return a.parameter > b.parameter;
      return a.order > b.order;
    };
    // on degenerate faces, multiple edges may intersect the movement vector at the same parameter.
    // so we use a priority queue to process intersections in order of their parameter along the displacement.
    std::priority_queue<Edge_intersection, std::vector<Edge_intersection>, decltype(later)>
      pending_intersections(later);
    std::size_t next_order = 0;
    pending_intersections.push({entry, 0., next_order++});
    std::set<Mesh_halfedge> visited_edges;
    const Point_2 origin_in_frame = frame.to_2d(origin);
    const Vector_2 displacement_in_frame = frame.to_2d(displacement);
    if (CGAL::is_zero(displacement_in_frame.squared_length()))
      return false;
    bool found = false;
    double best_parameter = 2.;
    // search for the next non-degenerate face along the displacement
    while (!pending_intersections.empty())
    {
      const Edge_intersection intersection = pending_intersections.top();
      pending_intersections.pop();
      if (intersection.parameter > best_parameter || !visited_edges.insert(intersection.edge).second)
        continue;
      const Mesh_face current_face = face(intersection.edge, pmesh_);
      const Mesh_halfedge start = halfedge(current_face, pmesh_);
      Mesh_halfedge next_edge = start;
      // find the next edge that intersects the movement in the current face
      do
      {
        if (next_edge == intersection.edge)
        {
          next_edge = next(next_edge, pmesh_);
          continue;
        }
        double next_parameter;
        if (!find_edge_minimum_intersection(
              next_edge, origin_in_frame, displacement_in_frame, displacement, frame,
              intersection.parameter, next_parameter))
        {
          next_edge = next(next_edge, pmesh_);
          continue;
        }
        const Mesh_halfedge opposite_halfedge = opposite(next_edge, pmesh_);
        if (!CGAL::is_border(opposite_halfedge, pmesh_))
        {
          const Mesh_face next_face = face(opposite_halfedge, pmesh_);
          Face_frame next_frame;
          if (!make_face_frame(next_face, next_frame))
            pending_intersections.push({opposite_halfedge, next_parameter, next_order++});
          else if (next_parameter <= best_parameter)
          {
            Vector_3 rotated(FT(0), FT(0), FT(0));
            if (fold_displacement_over_edge(
                  next_edge, displacement, next_parameter, frame, next_frame, rotated))
            {
              found = true;
              best_parameter = next_parameter;
              result_face = next_face;
              result_frame = next_frame;
              result_point = frame.to_3d(origin_in_frame + displacement_in_frame * FT(next_parameter));
              result_movement = rotated;
            }
          }
        }
        next_edge = next(next_edge, pmesh_);
      } while (next_edge != start);
    }
    return found;
  }

  Point_3 walk(const Vector_2& initial_movement, Face_frame frame)
  {
    Point_2 current = coordinates_;
    Vector_2 movement = initial_movement;
    std::set<Mesh_face> zero_progress_faces;
    bool boundary_projection_pending = false;
    // Walk across the mesh, constraining movement along boundary edges when necessary.
    for (;;)
    {
      const Point_2 destination = current + movement;
      Polygon_2<K> polygon = make_polygon_from_face(face_, frame);
      if (polygon.bounded_side(destination) != CGAL::ON_UNBOUNDED_SIDE)
      {
        coordinates_ = destination;
        point_ = frame.to_3d(coordinates_);
        return point_;
      }
      // Here, the destination is outside the current face's polygon.
      // Find and cross the edge of the polygon that the movement vector intersects.

      // parameters are the distance along the movement vector where the crossing occurs.
      double crossing_parameter = (std::numeric_limits<double>::max)();
      FT crossing_edge_distance = FT(0);
      Mesh_halfedge crossing_halfedge = Mesh_halfedge();
      Mesh_vertex crossing_vertex = Mesh_vertex();
      bool found_crossing = false;
      bool crossing_is_vertex = false;
      const auto orientation = polygon.orientation();
      const Point_3 start_point = frame.to_3d(current);
      const Mesh_halfedge start = halfedge(face_, pmesh_);
      Mesh_halfedge edge_halfedge = start;
      do
      {
        const Point_3 edge_start = get(mesh_points_, source(edge_halfedge, pmesh_));
        const Point_3 edge_end = get(mesh_points_, target(edge_halfedge, pmesh_));
        const Point_2 source_point = frame.to_2d(edge_start);
        const Point_2 target_point = frame.to_2d(edge_end);
        const Vector_2 offset(current, source_point);
        const Vector_2 edge_in_frame(source_point, target_point);
        const FT denominator = cross_2d(movement.x(), movement.y(), edge_in_frame.x(), edge_in_frame.y());
        const bool exits_edge = orientation == CGAL::COUNTERCLOCKWISE
          ? denominator > FT(0) : denominator < FT(0);
        if (!exits_edge)
        {
          edge_halfedge = next(edge_halfedge, pmesh_);
          continue;
        }
        const double next_parameter = CGAL::to_double(cross_2d(offset.x(), offset.y(), edge_in_frame.x(), edge_in_frame.y()) / denominator);
        const double edge_parameter =
          CGAL::to_double(cross_2d(offset.x(), offset.y(), movement.x(), movement.y()) / denominator);
        // Check if the intersection parameters are within the valid range considering the tolerance.
        if (next_parameter < -tolerance || next_parameter > 1. + tolerance ||
          edge_parameter < -tolerance || edge_parameter > 1. + tolerance)
        {
          edge_halfedge = next(edge_halfedge, pmesh_);
          continue;
        }
        const double bounded_parameter = (std::max)(0., (std::min)(1., next_parameter));
        const FT distance = CGAL::squared_distance(
          start_point, typename K::Segment_3(edge_start, edge_end));
        bool same_corner = false;
        // Check if the intersection is at the same corner as a previously found crossing.
        // uses a smaller tolerance since we are checking for proximity to a previously found crossing.
        if (found_crossing &&
            std::abs(bounded_parameter - crossing_parameter) <= tolerance * .5)
        {
          const Mesh_vertex source_vertex = source(edge_halfedge, pmesh_);
          const Mesh_vertex target_vertex = target(edge_halfedge, pmesh_);
          const Mesh_vertex other_source = source(crossing_halfedge, pmesh_);
          const Mesh_vertex other_target = target(crossing_halfedge, pmesh_);
          if (std::abs(edge_parameter) <= tolerance &&
              (source_vertex == other_source || source_vertex == other_target))
          {
            same_corner = true;
            crossing_vertex = source_vertex;
          }
          else if (std::abs(edge_parameter - 1.) <= tolerance &&
                    (target_vertex == other_source || target_vertex == other_target))
          {
            same_corner = true;
            crossing_vertex = target_vertex;
          }
        }
        if (same_corner)
          crossing_is_vertex = true;
        if (!found_crossing ||
            (!same_corner && bounded_parameter < crossing_parameter) ||
            (same_corner && distance < crossing_edge_distance))
        {
          if (!same_corner)
            crossing_is_vertex = false;
          crossing_parameter = bounded_parameter;
          crossing_edge_distance = distance;
          crossing_halfedge = edge_halfedge;
          found_crossing = true;
        }
        edge_halfedge = next(edge_halfedge, pmesh_);
      } while (edge_halfedge != start);

      if (!found_crossing)
      {
        CGAL_error_msg("Surface walk could not locate the crossed face edge");
        point_ = frame.to_3d(current);
        coordinates_ = current;
        return point_;
      }
      // The crossing edge and parameter is found

      // guard against infinite loops by checking if the crossing occurs at the start of the movement vector.
      if (crossing_parameter == 0.)
      {
        if (!boundary_projection_pending && !zero_progress_faces.insert(face_).second)
          CGAL_error_msg("Surface walk cannot resolve a crossing at a mesh vertex");
      }
      else
        zero_progress_faces.clear();
      boundary_projection_pending = false;

      const Point_2 crossing = crossing_is_vertex
        ? frame.to_2d(get(mesh_points_, crossing_vertex))
        : Point_2(current.x() + movement.x() * FT(crossing_parameter),
                  current.y() + movement.y() * FT(crossing_parameter));
      const Point_3 crossing_point = crossing_is_vertex
        ? get(mesh_points_, crossing_vertex) : frame.to_3d(crossing);
      const Vector_2 remaining_2d = movement * FT(1. - crossing_parameter);
      const Vector_3 remaining_3d = frame.to_3d_vector(remaining_2d);
      const Mesh_halfedge opposite_halfedge = opposite(crossing_halfedge, pmesh_);
      // On borders, the movement is constrained to the edge.
      if (CGAL::is_border(opposite_halfedge, pmesh_))
      {
        // Keep the remaining tangential displacement on the border edge.
        const Point_3 edge_start = get(mesh_points_, source(crossing_halfedge, pmesh_));
        const Point_3 edge_end = get(mesh_points_, target(crossing_halfedge, pmesh_));
        const Vector_3 edge(edge_start, edge_end);
        const FT edge_squared_length = edge.squared_length();
        if (CGAL::is_zero(edge_squared_length))
          CGAL_error_msg("Surface walk reached a degenerate border edge"); // todo consider an adjacent edge
        const FT crossing_edge_parameter = Vector_3(edge_start, crossing_point) * edge / edge_squared_length;
        const FT destination_parameter = crossing_edge_parameter + remaining_3d * edge / edge_squared_length;
        const FT bounded_parameter = (std::max)(FT(0), (std::min)(FT(1), destination_parameter));
        point_ = edge_start + edge * bounded_parameter;
        coordinates_ = frame.to_2d(point_);
        if (bounded_parameter == destination_parameter)
          return point_;

        // Continue from the endpoint with the unused tangential displacement.
        if (bounded_parameter != crossing_edge_parameter)
          zero_progress_faces.clear();
        else
          boundary_projection_pending = true;
        current = coordinates_;
        movement = frame.to_2d(edge * (destination_parameter - bounded_parameter));
        continue;
      }
      // Move the point and movement across the crossing halfedge.
      Mesh_face adjacent_face = face(opposite_halfedge, pmesh_);
      Face_frame adjacent_frame;
      Point_3 next_point = crossing_point;
      Vector_3 next_movement = remaining_3d;
      if (!make_face_frame(adjacent_face, adjacent_frame))
      {
        if (!cross_degenerate_faces(opposite_halfedge, crossing_point, remaining_3d,
                                    frame, adjacent_face, adjacent_frame,
                                    next_point, next_movement))
        {
          // No usable exit: retain the last point on a nondegenerate face.
          point_ = crossing_point;
          coordinates_ = crossing;
          return point_;
        }
      }
      else
        next_movement = rotate_to_adjacent_face(
          remaining_3d, frame, adjacent_frame, crossing_halfedge);
      face_ = adjacent_face;
      frame = adjacent_frame;
      current = frame.to_2d(next_point);
      movement = frame.to_2d(next_movement);
      coordinates_ = current;
      point_ = next_point;
    }
  }

public:
  // The dual graph and its face maps are used only during construction.
  template <typename FaceGraph, typename FaceToVertexMap, typename FaceByVertexMap>
  Surface_point(
    const PolygonMesh& pmesh, const MeshPointMap& mesh_points,
    const MeshNormalMap& mesh_normals, const Mesh_face& face, const Point_3& point,
    const FaceGraph& face_graph, const FaceToVertexMap& face_to_vertex,
    const FaceByVertexMap& face_by_vertex)
    : Surface_point(pmesh, mesh_points, mesh_normals, face, point)
  {
    move_on_nondegenerate_face(face_graph, face_to_vertex, face_by_vertex);
  }

  virtual ~Surface_point() = default;

  virtual std::unique_ptr<Surface_point> clone() const
  {
    return std::make_unique<Surface_point>(*this);
  }

  Mesh_face mesh_face() const
  {
    return face_;
  }

  // Initial directions for surface walks; the walks fold them across mesh edges.
  // Returns an orthonormal tangent basis at the surface point.
  virtual std::pair<Vector_3, Vector_3> tangent_basis() const
  {
    Face_frame frame;
    if (!make_face_frame(face_, frame))
      CGAL_error_msg("Surface point is on a degenerate face");
    const double u_length = std::sqrt(CGAL::to_double(frame.u.squared_length()));
    const double normal_length =
      std::sqrt(CGAL::to_double(frame.normal.squared_length()));
    const Vector_3 u = frame.u / FT(u_length);
    const Vector_3 normal = frame.normal / FT(normal_length);
    return std::make_pair(u, CGAL::cross_product(normal, u));
  }

  const Point_3& point() const { return point_; }

  Point_3 move(const Vector_3& movement, double maximum_length)
  {
    return walk(movement, maximum_length);
  }

protected:
  virtual Point_3 walk(const Vector_3& movement, double maximum_length)
  {
    Face_frame frame;
    if (!make_face_frame(face_, frame))
    {
      CGAL_error_msg("Surface point is on a degenerate face");
      return point_;
    }

    Vector_3 projected_movement =
      frame.to_3d_vector(frame.to_2d(movement));
    const double squared_length =
      CGAL::to_double(projected_movement.squared_length());
    if (squared_length > maximum_length * maximum_length)
      projected_movement = projected_movement *
        FT(maximum_length / std::sqrt(squared_length));

    return walk(frame.to_2d(projected_movement), frame);
  }
};

// A surface point constrained to lie on the border of the mesh.
template <typename K, typename PolygonMesh, typename MeshPointMap, typename MeshNormalMap>
class Border_surface_point : public Surface_point<K, PolygonMesh, MeshPointMap, MeshNormalMap>
{
  using Base = Surface_point<K, PolygonMesh, MeshPointMap, MeshNormalMap>;
  using typename Base::FT;
  using typename Base::Point_2;
  using typename Base::Point_3;
  using typename Base::Vector_3;
  using typename Base::Mesh_face;
  using typename Base::Mesh_halfedge;

  // Is on the border side of the mesh (meaning that `next` or `prev` edges are also on the border).
  Mesh_halfedge border_halfedge_;

  // uses point_, face_
  // updates point_, face_, border_halfedge_, coordinates_
  template <typename FaceGraph, typename FaceToVertexMap, typename FaceByVertexMap>
  void move_to_nearest_local_border(const FaceGraph& face_graph,
                                    const FaceToVertexMap& face_to_vertex,
                                    const FaceByVertexMap& face_by_vertex)
  {
    using Face_vertex = typename boost::graph_traits<FaceGraph>::vertex_descriptor;
    bool found = false;
    FT best_squared_distance = FT(0);
    FT best_parameter = FT(0);
    Point_3 closest = this->point_;
    const auto collect_border_edges = [&](Face_vertex vertex)
    {
      const Mesh_face candidate = get(face_by_vertex, vertex);
      // No edge of a face can be closer than the face itself.
      if (found && this->squared_distance_to_face(candidate, this->point_) > best_squared_distance)
        return false;
      const Mesh_halfedge start = halfedge(candidate, this->pmesh_);
      Mesh_halfedge current = start;
      do
      {
        const Mesh_halfedge boundary = opposite(current, this->pmesh_);
        if (CGAL::is_border(boundary, this->pmesh_))
        {
          const Point_3 edge_source = get(this->mesh_points_, source(boundary, this->pmesh_));
          const Point_3 edge_target = get(this->mesh_points_, target(boundary, this->pmesh_));
          const Vector_3 edge(edge_source, edge_target);
          const FT length = edge.squared_length();
          if (length != FT(0))
          {
            const FT parameter = (std::clamp)((Vector_3(edge_source, this->point_) * edge) / length,
                                              FT(0), FT(1));
            const Point_3 projected = parameter == FT(0) ? edge_source :
                                     (parameter == FT(1) ? edge_target : edge_source + edge * parameter);
            const FT distance = CGAL::squared_distance(this->point_, projected);
            if (!found || distance < best_squared_distance)
            {
              found = true;
              best_squared_distance = distance;
              best_parameter = parameter;
              closest = projected;
              border_halfedge_ = boundary;
            }
          }
        }
        current = next(current, this->pmesh_);
      } while (current != start);
      return true;
    };
    const Face_vertex start = get(face_to_vertex, this->face_);
    collect_border_edges(start);
    connected_vertices_in_predicate(
      face_graph, start, collect_border_edges,
      boost::make_function_output_iterator([](Face_vertex) {}));
    if (!found)
      CGAL_error_msg("Border surface point has no reachable nonzero border edge");
    this->point_ = closest;
    this->coordinates_ = Point_2(best_parameter, FT(0));
    this->face_ = face(opposite(border_halfedge_, this->pmesh_), this->pmesh_);
  }

public:
  template <typename FaceGraph, typename FaceToVertexMap, typename FaceByVertexMap>
  Border_surface_point(const PolygonMesh& pmesh, const MeshPointMap& mesh_points,
                       const MeshNormalMap& mesh_normals, const Mesh_face& face,
                       const Point_3& point, const FaceGraph& face_graph,
                       const FaceToVertexMap& face_to_vertex, const FaceByVertexMap& face_by_vertex)
    : Base(pmesh, mesh_points, mesh_normals, face, point),
      border_halfedge_(boost::graph_traits<PolygonMesh>::null_halfedge())
  {
    move_to_nearest_local_border(face_graph, face_to_vertex, face_by_vertex);
  }

  std::unique_ptr<Base> clone() const override
  {
    return std::make_unique<Border_surface_point>(*this);
  }

  // On border, the tangent basis is aligned with the border edge.
  std::pair<Vector_3, Vector_3> tangent_basis() const override
  {
    const Point_3 edge_source = get(this->mesh_points_, source(border_halfedge_, this->pmesh_));
    const Point_3 edge_target = get(this->mesh_points_, target(border_halfedge_, this->pmesh_));
    const Vector_3 edge(edge_source, edge_target);
    const Vector_3 u = edge / FT(std::sqrt(CGAL::to_double(edge.squared_length())));
    Vector_3 v = CGAL::cross_product(get(this->mesh_normals_, this->face_), u);
    const FT position = this->coordinates_.x();
    // Consistent orientation on a vertex: align v with its outgoing edge.
    if (position == FT(0) || position == FT(1))
    {
      const bool at_source = position == FT(0);
      const Mesh_halfedge adjacent = at_source ? prev(border_halfedge_, this->pmesh_)
                                                : next(border_halfedge_, this->pmesh_);
      const Point_3 other = get(this->mesh_points_, at_source ? source(adjacent, this->pmesh_)
                                                               : target(adjacent, this->pmesh_));
      const Vector_3 outgoing(this->point_, other);
      const Vector_3 orthogonal = outgoing - u * (outgoing * u);
      if (orthogonal.squared_length() != FT(0))
        v = orthogonal;
    }
    if (v.squared_length() == FT(0))
    {
      const Vector_3 axis = u.x() == FT(0) && u.y() == FT(0)
                              ? Vector_3(1, 0, 0) : Vector_3(0, 0, 1);
      v = CGAL::cross_product(axis, u);
    }
    return std::make_pair(u, v / FT(std::sqrt(CGAL::to_double(v.squared_length()))));
  }

protected:
  Point_3 walk(const Vector_3& displacement, double maximum_length) override
  {
    Vector_3 movement = displacement;
    const double length = std::sqrt(CGAL::to_double(movement.squared_length()));
    if (length == 0.)
      return this->point_;
    if (length > maximum_length)
      movement = movement * FT(maximum_length / length);
    std::set<Mesh_halfedge> zero_progress;
    bool forward = true;
    for (;;)
    {
      const Point_3 edge_source = get(this->mesh_points_, source(border_halfedge_, this->pmesh_));
      const Point_3 edge_target = get(this->mesh_points_, target(border_halfedge_, this->pmesh_));
      const Vector_3 edge(edge_source, edge_target);
      const FT squared_length = edge.squared_length();
      if (squared_length == FT(0))
      {
        if (!zero_progress.insert(border_halfedge_).second)
          CGAL_error_msg("Surface walk cannot traverse zero-length border edges");
        border_halfedge_ = forward ? next(border_halfedge_, this->pmesh_)
                                   : prev(border_halfedge_, this->pmesh_);
        this->coordinates_ = Point_2(forward ? FT(0) : FT(1), FT(0));
        this->face_ = face(opposite(border_halfedge_, this->pmesh_), this->pmesh_);
        continue;
      }
      const FT position = this->coordinates_.x();
      const FT step = (movement * edge) / squared_length;
      // If the point is exactly at the boundary vertex, we may need to consider the adjacent edge.
      if (position == FT(0) || position == FT(1))
      {
        const bool at_source = position == FT(0);
        const Mesh_halfedge adjacent = at_source ? prev(border_halfedge_, this->pmesh_)
                                                  : next(border_halfedge_, this->pmesh_);
        const Point_3 other = get(this->mesh_points_, at_source ? source(adjacent, this->pmesh_)
                                                                 : target(adjacent, this->pmesh_));
        const Vector_3 outgoing(this->point_, other);
        const FT outgoing_length = outgoing.squared_length();
        const FT outgoing_dot = movement * outgoing;
        const FT current_dot = at_source ? movement * edge : -(movement * edge);
        const bool use_adjacent =
          outgoing_length == FT(0) ? current_dot <= FT(0) :
          outgoing_dot > FT(0) &&
          (current_dot <= FT(0) ||
           outgoing_dot * outgoing_dot * squared_length >
             current_dot * current_dot * outgoing_length);
        if (use_adjacent)
        {
          if (!zero_progress.insert(border_halfedge_).second)
            CGAL_error_msg("Surface walk cannot resolve a border vertex");
          forward = !at_source;
          border_halfedge_ = adjacent;
          this->coordinates_ = Point_2(forward ? FT(0) : FT(1), FT(0));
          this->face_ = face(opposite(border_halfedge_, this->pmesh_), this->pmesh_);
          continue;
        }
        // Reached a boundary vertex and movement is directed away from its incident edges
        if (current_dot <= FT(0))
          return this->point_;
      }
      if (step == FT(0))
        return this->point_;
      const FT destination = position + step;
      // If the destination is within the edge, move the point along the edge.
      if (destination >= FT(0) && destination <= FT(1))
      {
        this->coordinates_ = Point_2(destination, FT(0));
        this->point_ = destination == FT(0) ? edge_source : destination == FT(1) ? edge_target : edge_source + edge * destination;
        return this->point_;
      }
      // Else, snap to the next vertex, the next iteration will continue the movement from there.
      const FT end = step > FT(0) ? FT(1) : FT(0);
      const FT fraction = (end - position) / step;
      this->coordinates_ = Point_2(end, FT(0));
      this->point_ = end == FT(0) ? edge_source : edge_target;
      movement = movement * (FT(1) - fraction);
      zero_progress.clear();
    }
  }
};

} // namespace internal
} // namespace Feature_graph
} // namespace CGAL

#endif // CGAL_FEATURE_GRAPH_INTERNAL_SURFACE_POINT_H
