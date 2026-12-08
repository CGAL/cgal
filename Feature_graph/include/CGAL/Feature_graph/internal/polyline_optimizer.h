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

#ifndef CGAL_FEATURE_GRAPH_INTERNAL_POLYLINE_OPTIMIZER_H
#define CGAL_FEATURE_GRAPH_INTERNAL_POLYLINE_OPTIMIZER_H

#include <CGAL/license/Feature_graph.h>

#include <CGAL/Feature_graph/internal/Get_smoothing_and_plane_intersection_energy.h>
#include <CGAL/Feature_graph/internal/surface_point.h>

#include <CGAL/assertions.h>
#include <CGAL/boost/graph/helpers.h>
#include <CGAL/number_utils.h>

#include <cmath>
#include <cstddef>
#include <fstream>
#include <iterator>
#include <limits>
#include <map>
#include <memory>
#include <set>
#include <string>
#include <variant>
#include <vector>

#include <boost/graph/adjacency_list.hpp>
#include <boost/graph/graph_traits.hpp>
#include <boost/property_map/property_map.hpp>
#include <boost/range/iterator_range.hpp>

#include <CGAL/Feature_graph/internal/polyline_regularizer.h>
#include <CGAL/Feature_graph/internal/boost_utils.h>

namespace CGAL
{
namespace Feature_graph
{
namespace internal
{

template <typename FT>
struct Edge_data { FT distance; };

template <typename FT>
using Face_dual_graph = boost::adjacency_list<boost::vecS, boost::vecS, boost::undirectedS,
                        boost::no_property, Edge_data<FT>>;

template <typename FT>
using Face_dual_vertex = typename boost::graph_traits<Face_dual_graph<FT>>::vertex_descriptor;

template <typename K, typename PolygonMesh, typename MeshPointMap,
          typename NormalEstimator, typename Translator,
          typename MeshFaceToVertexPropertyMap, typename FaceByVertexPropertyMap,
          typename CentroidsPropertyMap, typename NormalsPropertyMap,
          typename MeshNormalsPropertyMap>
void build_face_graph(
  const PolygonMesh& mesh, const MeshPointMap& mesh_points,
  const NormalEstimator& normal_estimator, const Translator& translator,
  Face_dual_graph<typename K::FT>& face_graph,
  // mesh property
  MeshFaceToVertexPropertyMap& mesh_face_to_dual_vertex,
  // face graph properties
  FaceByVertexPropertyMap& face_by_vertex,
  CentroidsPropertyMap& centroids,
  NormalsPropertyMap& estimated_normals,
  MeshNormalsPropertyMap& mesh_normals)
{
  using FT = typename K::FT;
  using Point_3 = typename K::Point_3;
  using Vector_3 = typename K::Vector_3;
  using Face_graph = Face_dual_graph<FT>;
  using Face_vertex = Face_dual_vertex<FT>;
  using Mesh_face = typename boost::graph_traits<PolygonMesh>::face_descriptor;
  const auto domain = translator.translate_domain(mesh);
  for (const Mesh_face& mesh_face : faces(mesh))
  {
    const Face_vertex face_vertex = add_vertex(face_graph);
    put(mesh_face_to_dual_vertex, mesh_face, face_vertex);
    put(face_by_vertex, face_vertex, mesh_face);
    // compute centroid
    const auto start = halfedge(mesh_face, mesh);
    auto current = start;
    Vector_3 centroid_vector(0, 0, 0);
    Vector_3 mesh_normal(0, 0, 0);
    const Point_3 reference = get(mesh_points, source(start, mesh));
    std::size_t number_of_vertices = 0;
    do
    {
      centroid_vector += Vector_3(CGAL::ORIGIN, get(mesh_points, source(current, mesh)));
      mesh_normal += CGAL::cross_product(
        Vector_3(reference, get(mesh_points, source(current, mesh))),
        Vector_3(reference, get(mesh_points, target(current, mesh))));
      ++number_of_vertices;
      current = next(current, mesh);
    } while (current != start);
    CGAL_assertion(number_of_vertices > 0);
    put(centroids, face_vertex,
      CGAL::ORIGIN + centroid_vector / static_cast<typename K::FT>(number_of_vertices));
    put(mesh_normals, mesh_face, mesh_normal);
    // compute normal
    const auto element =
      translator.translate_face_element(mesh_face, mesh, mesh_points);
    const Vector_3 normal =
      normal_estimator.template operator()<CGAL::Dimension_tag<2>>(element, domain);
    put(estimated_normals, face_vertex, normal);
  }
  for (const Mesh_face& mesh_face : faces(mesh))
  {
    const auto start = halfedge(mesh_face, mesh);
    auto current = start;
    do
    {
      const auto opposite_halfedge = opposite(current, mesh);
      if (!CGAL::is_border(opposite_halfedge, mesh))
      {
        const Face_vertex from = get(mesh_face_to_dual_vertex, mesh_face);
        const Face_vertex to = get(mesh_face_to_dual_vertex, face(opposite_halfedge, mesh));
        if (from < to)
          add_edge(from, to, Edge_data<FT>{
            CGAL::sqrt(CGAL::squared_distance(get(centroids, from), get(centroids, to)))}, face_graph);
      }
      current = next(current, mesh);
    } while (current != start);
  }
}

template <typename FT, typename FeatureGraph, typename PointMap, typename Lines>
class Polyline_edge_collapser
{
  using Feature_vertex = typename boost::graph_traits<FeatureGraph>::vertex_descriptor;
  using Vertex_line = Line<Feature_vertex>;
  using Corner_map = Corner_to_lines<Feature_vertex>;

  FeatureGraph& graph_;
  const PointMap& points_;
  Lines& lines_;
  Corner_map& corners_;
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

  // Turn a two-edge loop into its single surviving edge.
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
      if (is_short(*current, *next))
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
           is_short(*std::prev(line.end(), 2), line.back()))
    {
      remove_interior_vertex(line, std::prev(line.end(), 2));
      normalize_line(line_index);
    }
  }

  // collapses line.back() into line.front()
  void collapse_endpoints(std::size_t line_index)
  {
    Vertex_line& line = lines_[line_index];
    const Feature_vertex front = line.front();
    const Feature_vertex back = line.back();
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
    // corners_.erase(back);
    remove_vertex(back, graph_);
    remove_isolated_vertex(front);
  }

public:
  Polyline_edge_collapser(FT distance, FeatureGraph& graph, const PointMap& points,
                          Lines& lines, Corner_map& corners)
    : graph_(graph), points_(points), lines_(lines), corners_(corners),
      squared_distance_limit_(distance * distance)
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
template <typename FT, typename FeatureGraph, typename PointMap, typename Lines>
void collapse_short_edges(
  FT distance, FeatureGraph& feature_graph, const PointMap& points,
  Lines& lines,
  Corner_to_lines<typename boost::graph_traits<FeatureGraph>::vertex_descriptor>& corner_to_lines)
{
  Polyline_edge_collapser<FT, FeatureGraph, PointMap, Lines>(
    distance, feature_graph, points, lines, corner_to_lines).run();
}

template <typename K, typename SurfacePoint, typename Energy>
typename K::Vector_3 minimizing_surface_gradient(
  const SurfacePoint& surface_point, typename K::FT step_size, const Energy& energy)
{
  using Vector_3 = typename K::Vector_3;
  CGAL_precondition(step_size > 0);
  // Sample with world-length steps in an orthonormal frame on the current face.
  const auto basis = surface_point.tangent_basis();
  auto evaluate = [&](const Vector_3& direction)
  {
    SurfacePoint sample(surface_point);
    return energy(sample.move(direction * step_size, step_size));
  };
  const double du = (evaluate(-basis.first) - evaluate(basis.first)) / (2 * step_size);
  const double dv = (evaluate(-basis.second) - evaluate(basis.second)) / (2 * step_size);
  return basis.first * du + basis.second * dv;
}

// Choose an incident face before constructing a surface point.
template <typename PolygonMesh, typename Element>
typename boost::graph_traits<PolygonMesh>::face_descriptor
incident_mesh_face(const PolygonMesh& mesh, const Element& element, char dimension)
{
  using Traits = boost::graph_traits<PolygonMesh>;
  using Mesh_halfedge = typename Traits::halfedge_descriptor;
  CGAL_precondition(dimension >= 0 && dimension <= 2);
  CGAL_precondition(element.index() == static_cast<std::size_t>(dimension));
  if (dimension == 2)
    return std::get<2>(element);
  if (dimension == 1)
  {
    Mesh_halfedge h = std::get<1>(element);
    if (CGAL::is_border(h, mesh))
      h = opposite(h, mesh);
    if (!CGAL::is_border(h, mesh))
      return face(h, mesh);
  }
  else
  {
    const auto vertex = std::get<0>(element);
    if (halfedge(vertex, mesh) != Traits::null_halfedge())
      for (Mesh_halfedge h : CGAL::halfedges_around_target(vertex, mesh))
        if (!CGAL::is_border(h, mesh))
          return face(h, mesh);
  }
  CGAL_error_msg("Surface point has no incident face");
  return Traits::null_face();
}

// moves the feature graph points on the surface toward the intersection of adjacent planes
// The mesh point map supplies fixed source geometry; feature points are updated in place.
// The initial dimension and element maps are used only to choose an incident face.
// surface_faces is replaced with the current supporting face of each remaining vertex.
// assumes FeatureGraph remove_vertex does not invalidate vertex descriptors
template <typename K, typename FeatureGraph, typename FeaturePointMap, typename FeatureMeshFaceMap,
          typename PolygonMesh, typename MeshPointMap,
          typename DimensionMap, typename MeshElementMap,
          typename ElementAndDomainTranslator, typename NormalEstimator>
void optimize_feature_graph_on_plane_intersection(
  // in/out
  FeatureGraph& feature_graph, FeaturePointMap& feature_points,
  FeatureMeshFaceMap& feature_face_map,
  // in
  const PolygonMesh& pmesh, const MeshPointMap& mesh_points,
  const DimensionMap& dimensions, const MeshElementMap& mesh_elements,
  const std::size_t& maximum_iteration,
  const double& min_energy_delta,
  const typename K::FT& start_step_size, const typename K::FT& end_step_size,
  const typename K::FT& collapse_distance, const double& smooth_factor,
  const typename K::FT& normal_refinement_distance, const typename K::FT& plane_detection_distance,
  const ElementAndDomainTranslator& translator,
  const NormalEstimator& normal_estimator)
{
  using FT = typename K::FT;
  using Point_3 = typename K::Point_3;
  using Vector_3 = typename K::Vector_3;
  using Feature_vertex = typename boost::graph_traits<FeatureGraph>::vertex_descriptor;
  using Mesh_face = typename boost::graph_traits<PolygonMesh>::face_descriptor;
  using Face_graph = Face_dual_graph<FT>;
  using Face_vertex = Face_dual_vertex<FT>;
  using Plane_energy = Get_plane_intersection_energy<K>;
  using Plane_and_smoothing_energy = Get_smoothing_and_plane_intersection_energy<Plane_energy>;
  using Corner_to_lines = CGAL::Feature_graph::internal::Corner_to_lines<Feature_vertex>;

  CGAL_precondition(std::isfinite(min_energy_delta) && min_energy_delta >= 0);
  CGAL_precondition(std::isfinite(start_step_size) && start_step_size > 0);
  CGAL_precondition(std::isfinite(end_step_size) && end_step_size > 0);
  CGAL_precondition(end_step_size < start_step_size);
  CGAL_precondition(std::isfinite(collapse_distance) && collapse_distance >= 0);
  CGAL_precondition(std::isfinite(smooth_factor) && smooth_factor >= 0);
  CGAL_precondition(std::isfinite(normal_refinement_distance) && normal_refinement_distance >= 0);
  CGAL_precondition(std::isfinite(plane_detection_distance) && plane_detection_distance >= 0);
  // initialize dual graph of faces
  Face_graph face_graph;
  // mesh property
  auto face_to_dual_vertex = make_vector_property_map<Face_vertex>(num_faces(pmesh), get(CGAL::face_index, pmesh));
  auto mesh_normals = make_vector_property_map<Vector_3>(num_faces(pmesh), get(CGAL::face_index, pmesh));
  // face graph properties
  auto graph_vertex_index_map = get(boost::vertex_index, face_graph);
  auto face_by_vertex = boost::make_vector_property_map<Mesh_face>(graph_vertex_index_map);
  auto centroids = boost::make_vector_property_map<Point_3>(graph_vertex_index_map);
  auto estimated_normals = boost::make_vector_property_map<Vector_3>(graph_vertex_index_map);
  build_face_graph<K>(
    pmesh, mesh_points, normal_estimator, translator,
    face_graph, face_to_dual_vertex, face_by_vertex, centroids, estimated_normals, mesh_normals
  );
  using Surface_point = Surface_point<K, PolygonMesh, MeshPointMap, decltype(mesh_normals)>;
  // initialize surface points
  // vector_property_map requires default-constructible, assignable values.
  auto surface_points_map = make_vector_property_map<std::shared_ptr<Surface_point> >(
    num_vertices(feature_graph), get(boost::vertex_index, feature_graph)
  );
  for (const Feature_vertex& vertex : boost::make_iterator_range(vertices(feature_graph)))
  {
    const auto& element = get(mesh_elements, vertex); // any variant of MeshVertex, MeshEdge, or MeshFace
    const Mesh_face mesh_face = incident_mesh_face(pmesh, element, get(dimensions, vertex));
    put(surface_points_map, vertex,
        std::make_shared<Surface_point>(pmesh, mesh_points, mesh_normals, mesh_face,
                                        get(feature_points, vertex), face_graph,
                                        face_to_dual_vertex, face_by_vertex));
    const Surface_point& surface_point = *get(surface_points_map, vertex);
    put(feature_face_map, vertex, surface_point.mesh_face());
    if (surface_point.mesh_face() != mesh_face)
      put(feature_points, vertex, surface_point.point());
  }
  if (maximum_iteration == 0)
    return;

  // initialize lines
  //    update lines when short edges are collapsed
  //    update feature_vertex_to_face when feature vertex moves
  Polyline<Feature_vertex> lines = extract_polylines(feature_graph);
  Corner_to_lines corner_to_lines = make_corner_to_lines(lines);
  auto feature_vertex_to_face = make_vector_property_map<Face_vertex>(
    num_vertices(feature_graph), get(boost::vertex_index, feature_graph)
  );
  for (const auto& feature_vertex : boost::make_iterator_range(vertices(feature_graph)))
    put(feature_vertex_to_face, feature_vertex,
        get(face_to_dual_vertex, get(feature_face_map, feature_vertex)));
  // initialize step size and energy
  // From parameters: s_start * (s_factor)^iteration = s_end
  // Solve for s_factor: s_factor = (s_end / s_start)^(1 / maximum_iteration)
  FT step_size_factor =
    std::pow(end_step_size / start_step_size, 1.0 / static_cast<double>(maximum_iteration));
  CGAL_assertion(std::isfinite(step_size_factor) && step_size_factor > 0 && step_size_factor <= 1);
  FT step_size = start_step_size;
  double previous_system_energy = (std::numeric_limits<double>::max)();
  double system_energy_delta = (std::numeric_limits<double>::max)();

  // after the maximum_iteration, allow a few extra iterations to stabilize the system energy
  // on each extra iteration, the step_size is divided by two
  std::size_t total_iterations = maximum_iteration + 4;

  for (std::size_t iteration = 0;
        iteration < total_iterations && std::abs(system_energy_delta) > min_energy_delta;
        ++iteration)
  {
    double system_energy = 0.;
    const FT step_size_squared = step_size * step_size;
    std::set<Feature_vertex> processed_corners;
    // initialize distance-to-plane-intersection energy, performs normal sharpening
    const Plane_energy plane_energy(
      lines, feature_vertex_to_face, face_graph, centroids, estimated_normals,
      plane_detection_distance, normal_refinement_distance
    );

    // for each graph vertex in the lines
    for (std::size_t line_index = 0; line_index < lines.size(); ++line_index)
    {
      const Line<Feature_vertex>& line = lines[line_index];
      for (auto point_it = line.begin(); point_it != line.end(); ++point_it)
      {
        const Feature_vertex vertex = *point_it;
        const bool is_corner = point_it == line.begin() || std::next(point_it) == line.end();
        if (is_corner && !processed_corners.insert(vertex).second)
          continue;

        const Point_3 point = get(feature_points, vertex);
        // initialize smoothing and plane intersection energy
        Point_3 goal_point = point;
        double point_smooth_factor = 0.;
        if (!is_corner)
        {
          goal_point = CGAL::midpoint(
            get(feature_points, *std::prev(point_it)),
            get(feature_points, *std::next(point_it)));
          point_smooth_factor = smooth_factor;
        }
        const Plane_and_smoothing_energy energy(
          plane_energy, goal_point, point_smooth_factor, is_corner, line_index);

        Surface_point& surface_point = *get(surface_points_map, vertex);
        // compute energy gradient
        Vector_3 gradient =
          minimizing_surface_gradient<K>(surface_point, step_size, energy);
        const FT gradient_squared_length = gradient.squared_length();
        // move point on surface
        const Point_3 updated_point =
          gradient_squared_length == 0. ? surface_point.point() :
          surface_point.move(gradient, step_size);
        put(feature_face_map, vertex, surface_point.mesh_face());
        put(feature_vertex_to_face, vertex, get(face_to_dual_vertex, surface_point.mesh_face()));
        put(feature_points, vertex, updated_point);
        system_energy += energy(updated_point);
      }
    }

    collapse_short_edges(collapse_distance, feature_graph, feature_points, lines, corner_to_lines);
    system_energy_delta = system_energy - previous_system_energy;
    previous_system_energy = system_energy;
    if (iteration >= maximum_iteration)
      step_size *= 0.5;
    else
      step_size *= step_size_factor;
  }
}

} // namespace internal
} // namespace Feature_graph
} // namespace CGAL

#endif // CGAL_FEATURE_GRAPH_INTERNAL_POLYLINE_OPTIMIZER_H
