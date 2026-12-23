// Copyright (c) 2026 GeometryFactory
// All rights reserved.
//
// This file is part of CGAL (www.cgal.org).
//
// $URL$
// $Id$
// SPDX-License-Identifier: GPL-3.0-or-later OR LicenseRef-Commercial
//
//
// Author(s)     : Ange Clement

#ifndef CGAL_FEATURE_GRAPH_DETECT_SHARP_FEATURES_H
#define CGAL_FEATURE_GRAPH_DETECT_SHARP_FEATURES_H

#include <CGAL/license/Feature_graph.h>

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <iostream>
#include <map>
#include <string>
#include <type_traits>
#include <variant>
#include <vector>

#include <boost/graph/adjacency_list.hpp>
#include <boost/graph/copy.hpp>
#include <boost/property_map/property_map.hpp>
#include <boost/property_map/vector_property_map.hpp>
#include <boost/range/iterator_range.hpp>

#include <CGAL/Named_function_parameters.h>
#include <CGAL/Dimension.h>
#include <CGAL/Surface_mesh/Surface_mesh.h>
#include <CGAL/assertions.h>
#include <CGAL/number_utils.h>
#include <CGAL/property_map.h>
#include <CGAL/Kd_tree.h>
#include <CGAL/Search_traits_3.h>

#ifdef CGAL_FEATURE_GRAPH_DEBUG_OUTPUT_FILES
  #include <fstream>
  #include <CGAL/boost/graph/IO/OFF.h>
#endif
#ifdef CGAL_FEATURE_GRAPH_BENCHMARK
  #include <CGAL/Timer.h>
#endif

#include <CGAL/Feature_graph/internal/feature_graph_definitions.h>
#include <CGAL/Feature_graph/internal/initial_feature_graph.h>
#include <CGAL/Feature_graph/internal/graph_thinning.h>
#include <CGAL/Feature_graph/internal/remove_border_elements.h>
#include <CGAL/Feature_graph/internal/polyline_regularizer.h>
#include <CGAL/Feature_graph/internal/polyline_optimizer.h>
#ifdef CGAL_DGTAL_ENABLED
#include <CGAL/Feature_graph/Image_AmbrosioTortorelli.h>
#endif
#include <CGAL/Feature_graph/internal/image_Khalimsky_coordinates.h>
#include <CGAL/Feature_graph/internal/convert_image_to_surface_mesh.h>
#include <CGAL/Feature_graph/internal/graph_snapper.h>
#include <CGAL/Feature_graph/internal/graph_property_compacter.h>

#include <CGAL/Feature_graph/internal/debugging_methods.h>

namespace CGAL
{
namespace Feature_graph
{
namespace internal
{

// translates mesh elements to image indices on the Khalimsky grid
// used to obtain information computed on images, such as sharpness or normals, from mesh elements
template <typename K, typename PolygonMesh, typename Image>
struct Mesh_element_to_image_Khalimsky_index_translator
{
  using Point_3 = typename K::Point_3;
  using Vector_3 = typename K::Vector_3;
  using vertex_descriptor = typename boost::graph_traits<PolygonMesh>::vertex_descriptor;
  using halfedge_descriptor = typename boost::graph_traits<PolygonMesh>::halfedge_descriptor;
  using face_descriptor = typename boost::graph_traits<PolygonMesh>::face_descriptor;

  const Image& image;
  const Point_3 image_origin;
  const Point_3 voxel_size;

  Mesh_element_to_image_Khalimsky_index_translator(const Image& image)
    : image(image), image_origin(image.tx(), image.ty(), image.tz()),
      voxel_size(image.vx(), image.vy(), image.vz())
  { }

  std::size_t get_Khalimsky_index(const Point_3& point) const
  {
    return get_Khalimsky_index_from_world_coordinates(
      image_origin, voxel_size, image.xdim(), image.ydim(), point);
  }

  template <typename PointPropertyMap>
  std::size_t translate_vertex_element(
    const vertex_descriptor& vertex,
    const PolygonMesh& /*pmesh*/,
    const PointPropertyMap& points) const
  {
    return get_Khalimsky_index(get(points, vertex));
  }

  template <typename PointPropertyMap>
  std::size_t translate_halfedge_element(
    const halfedge_descriptor& edge,
    const PolygonMesh& pmesh,
    const PointPropertyMap& points) const
  {
    Point_3 midpoint =
      CGAL::midpoint(get(points, source(edge, pmesh)), get(points, target(edge, pmesh)));
    return get_Khalimsky_index(midpoint);
  }

  template <typename PointPropertyMap>
  std::size_t translate_face_element(
    const face_descriptor& face, const PolygonMesh& pmesh, const PointPropertyMap& points) const
  {
    Vector_3 barycenter(0,0,0);
    int number_of_edges = 0;
    halfedge_descriptor start_he = halfedge(face, pmesh);
    halfedge_descriptor he = start_he;
    do
    {
      barycenter += Vector_3(CGAL::ORIGIN, get(points, source(he, pmesh)));
      number_of_edges++;
      he = next(he, pmesh);
    } while (he != start_he);
    if (number_of_edges != 0)
      barycenter /= number_of_edges;
    return get_Khalimsky_index(CGAL::ORIGIN + barycenter);
  }

  Image translate_domain(const PolygonMesh& /*pmesh*/) const
  {
    return image;
  }
};

template <bool IsthmusThresholdSpecified, bool SimpleThresholdSpecified,
          bool CornerThresholdSpecified, typename BaselineThreshold,
          typename IsthmusThreshold, typename SimpleThreshold, typename CornerThreshold>
struct Line_regularization_parameters
{
  typedef BaselineThreshold Baseline_threshold_type;
  typedef IsthmusThreshold Isthmus_threshold_type;
  typedef SimpleThreshold Simple_threshold_type;
  typedef CornerThreshold Corner_threshold_type;
  static constexpr bool isthmus_threshold_specified = IsthmusThresholdSpecified;
  static constexpr bool simple_threshold_specified = SimpleThresholdSpecified;
  static constexpr bool corner_threshold_specified = CornerThresholdSpecified;

  const BaselineThreshold& line_distance_threshold;
  const IsthmusThreshold& isthmus_line_distance_threshold;
  const SimpleThreshold& simple_line_distance_threshold;
  const CornerThreshold& corner_line_distance_threshold;

  Line_regularization_parameters(
    const BaselineThreshold& line_distance_threshold,
    const IsthmusThreshold& isthmus_line_distance_threshold,
    const SimpleThreshold& simple_line_distance_threshold,
    const CornerThreshold& corner_line_distance_threshold)
    : line_distance_threshold(line_distance_threshold),
      isthmus_line_distance_threshold(isthmus_line_distance_threshold),
      simple_line_distance_threshold(simple_line_distance_threshold),
      corner_line_distance_threshold(corner_line_distance_threshold)
    { }
};

struct Line_optimization_parameters
{
  bool do_optimize;
  std::size_t maximum_iteration;
  double min_energy_delta;
  double start_step_size;
  double end_step_size;
  double collapse_distance;
  double smooth_factor;
  double normal_refinement_distance;
  double plane_detection_distance;

  Line_optimization_parameters(
    bool do_optimize,
    std::size_t maximum_iteration,
    double min_energy_delta, double start_step_size, double end_step_size,
    double collapse_distance, double smooth_factor,
    double normal_refinement_distance, double plane_detection_distance)
    : do_optimize(do_optimize), maximum_iteration(maximum_iteration), min_energy_delta(min_energy_delta),
      start_step_size(start_step_size), end_step_size(end_step_size),
      collapse_distance(collapse_distance), smooth_factor(smooth_factor),
      normal_refinement_distance(normal_refinement_distance),
      plane_detection_distance(plane_detection_distance)
  { }
};

template <typename PolygonMesh, typename MeshPointPropertyMap, typename ElementAndDomainTranslator,
          typename VertexPointMap, typename VertexDimensionMap, typename VertexToMeshElementMap,
          typename Domain, typename FT, typename Field>
struct Field_evaluator
{
  using Descriptor_variant = Face_list_graph_descriptor_holder<PolygonMesh>;

  const Field& field;
  const PolygonMesh& pmesh;
  const MeshPointPropertyMap& mesh_points;
  const ElementAndDomainTranslator& translator;
  const VertexPointMap& vertex_points;
  const VertexDimensionMap& vertex_dimensions;
  const VertexToMeshElementMap& vertex_to_mesh_element;
  const Domain& domain;

  Field_evaluator(const Field_evaluator& other)
    : field(other.field), pmesh(other.pmesh), mesh_points(other.mesh_points),
      translator(other.translator), vertex_points(other.vertex_points),
      vertex_dimensions(other.vertex_dimensions),
      vertex_to_mesh_element(other.vertex_to_mesh_element), domain(other.domain)
  { }

  Field_evaluator(const Field& field, const PolygonMesh& pmesh,
                  const MeshPointPropertyMap& mesh_points,
                  const ElementAndDomainTranslator& translator, const VertexPointMap& vertex_points,
                  const VertexDimensionMap& vertex_dimensions,
                  const VertexToMeshElementMap& vertex_to_mesh_element, const Domain& domain)
    : field(field), pmesh(pmesh), mesh_points(mesh_points), translator(translator),
      vertex_points(vertex_points), vertex_dimensions(vertex_dimensions),
      vertex_to_mesh_element(vertex_to_mesh_element), domain(domain)
  { }

  template <typename Vertex>
  FT operator()(const Vertex& vertex) const
  {
    const auto& element_holder = get(vertex_to_mesh_element, vertex);
    const Descriptor_variant& descriptor =
      static_cast<const Descriptor_variant&>(element_holder);
    const char dimension = get(vertex_dimensions, vertex);
    const auto& point = get(vertex_points, vertex);
    if (dimension == 0)
      return field.template operator()<CGAL::Dimension_tag<0>>(
        point,
        translator.translate_vertex_element(std::get<0>(descriptor), pmesh, mesh_points),
        domain);
    if (dimension == 1)
      return field.template operator()<CGAL::Dimension_tag<1>>(
        point,
        translator.translate_halfedge_element(std::get<1>(descriptor), pmesh, mesh_points),
        domain);
    CGAL_assertion(dimension == 2);
    return field.template operator()<CGAL::Dimension_tag<2>>(
      point,
      translator.translate_face_element(std::get<2>(descriptor), pmesh, mesh_points),
      domain);
  }
};

template <typename FT>
struct Constant_field_evaluator
{
  const FT value;

  Constant_field_evaluator(const Constant_field_evaluator& other)
    : value(other.value)
  { }

  Constant_field_evaluator(const FT& value)
    : value(value)
  {}
  template <typename Vertex>
  FT operator()(const Vertex& vertex) const
  {
    return value;
  }
};

template <typename PolygonMesh, typename MeshPointPropertyMap, typename ElementAndDomainTranslator,
          typename VertexPointMap, typename VertexDimensionMap, typename VertexToMeshElementMap,
          typename Domain, typename FT, typename Field, typename Enable = void>
struct Get_field_evaluator
{
  typedef Field_evaluator<PolygonMesh, MeshPointPropertyMap, ElementAndDomainTranslator,
                          VertexPointMap, VertexDimensionMap, VertexToMeshElementMap,
                          Domain, FT, Field> type;
  static type get( const Field& field, const PolygonMesh& pmesh,
    const MeshPointPropertyMap& mesh_points, const ElementAndDomainTranslator& translator,
    const VertexPointMap& vertex_points, const VertexDimensionMap& vertex_dimensions,
    const VertexToMeshElementMap& vertex_to_mesh_element, const Domain& domain)
  {
    return type(
      field, pmesh, mesh_points, translator,
      vertex_points, vertex_dimensions, vertex_to_mesh_element,
      domain
    );
  }
};

// Variant if the typename Field is convertible to typename FT
template <typename PolygonMesh, typename MeshPointPropertyMap, typename ElementAndDomainTranslator,
          typename VertexPointMap, typename VertexDimensionMap, typename VertexToMeshElementMap,
          typename Domain, typename FT, typename Field>
struct Get_field_evaluator<PolygonMesh, MeshPointPropertyMap, ElementAndDomainTranslator,
                          VertexPointMap, VertexDimensionMap, VertexToMeshElementMap,
                          Domain, FT, Field, std::enable_if_t<std::is_convertible_v<Field, FT>>>
{
  typedef Constant_field_evaluator<FT> type;
  static type get(
    const FT& value,
    const PolygonMesh& /*pmesh*/,
    const MeshPointPropertyMap& /*mesh_points*/,
    const ElementAndDomainTranslator& /*translator*/,
    const VertexPointMap& /*vertex_points*/,
    const VertexDimensionMap& /*vertex_dimensions*/,
    const VertexToMeshElementMap& /*vertex_to_mesh_element*/,
    const Domain& /*domain*/)
  {
    return type(value);
  }
};

template <typename K, typename PolygonMesh, typename MeshPointPropertyMap,
          typename ElementAndDomainTranslator, typename VertexPointMap,
          typename VertexDimensionMap, typename VertexToMeshElementMap, typename Domain,
          typename RegularizationParameters>
class Line_distance_threshold_provider
{
  using FT = typename K::FT;
  using Baseline_get_field_evaluator =
    Get_field_evaluator<PolygonMesh, MeshPointPropertyMap, ElementAndDomainTranslator,
      VertexPointMap, VertexDimensionMap, VertexToMeshElementMap,
      Domain, FT, typename RegularizationParameters::Baseline_threshold_type>;
  using Isthmus_get_field_evaluator =
    Get_field_evaluator<PolygonMesh, MeshPointPropertyMap, ElementAndDomainTranslator,
      VertexPointMap, VertexDimensionMap, VertexToMeshElementMap,
      Domain, FT, typename RegularizationParameters::Isthmus_threshold_type>;
  using Simple_get_field_evaluator =
    Get_field_evaluator<PolygonMesh, MeshPointPropertyMap, ElementAndDomainTranslator,
      VertexPointMap, VertexDimensionMap, VertexToMeshElementMap,
      Domain, FT, typename RegularizationParameters::Simple_threshold_type>;
  using Corner_get_field_evaluator =
    Get_field_evaluator<PolygonMesh, MeshPointPropertyMap, ElementAndDomainTranslator,
      VertexPointMap, VertexDimensionMap, VertexToMeshElementMap,
      Domain, FT, typename RegularizationParameters::Corner_threshold_type>;

  using Baseline_field_evaluator = typename Baseline_get_field_evaluator::type;
  using Isthmus_field_evaluator = typename Isthmus_get_field_evaluator::type;
  using Simple_field_evaluator = typename Simple_get_field_evaluator::type;
  using Corner_field_evaluator = typename Corner_get_field_evaluator::type;

  const Baseline_field_evaluator baseline_field_evaluator_;
  const Isthmus_field_evaluator isthmus_field_evaluator_;
  const Simple_field_evaluator simple_field_evaluator_;
  const Corner_field_evaluator corner_field_evaluator_;


  template <bool ThresholdSpecified, typename Threshold, typename Vertex>
  double effective_threshold(const Threshold& threshold, const Vertex& vertex) const
  {
    double value;
    if constexpr (ThresholdSpecified)
    {
      const double override_value = threshold.operator()(vertex);
      value = override_value < 0
        ? baseline_field_evaluator_.operator()(vertex)
        : override_value;
    }
    else
      value = baseline_field_evaluator_.operator()(vertex);
    CGAL_precondition(value >= 0 && std::isfinite(value));
    return value;
  }

public:
  Line_distance_threshold_provider(
    const PolygonMesh& pmesh, const MeshPointPropertyMap& mesh_points,
    const ElementAndDomainTranslator& translator,
    const VertexPointMap& vertex_points, const VertexDimensionMap& vertex_dimensions,
    const VertexToMeshElementMap& vertex_to_mesh_element, const Domain& domain,
    const RegularizationParameters& regularization_parameters)
    : baseline_field_evaluator_(Baseline_get_field_evaluator::get(regularization_parameters.line_distance_threshold, pmesh, mesh_points, translator, vertex_points, vertex_dimensions, vertex_to_mesh_element, domain)),
      isthmus_field_evaluator_(Isthmus_get_field_evaluator::get(regularization_parameters.isthmus_line_distance_threshold, pmesh, mesh_points, translator, vertex_points, vertex_dimensions, vertex_to_mesh_element, domain)),
      simple_field_evaluator_(Simple_get_field_evaluator::get(regularization_parameters.simple_line_distance_threshold, pmesh, mesh_points, translator, vertex_points, vertex_dimensions, vertex_to_mesh_element, domain)),
      corner_field_evaluator_(Corner_get_field_evaluator::get(regularization_parameters.corner_line_distance_threshold, pmesh, mesh_points, translator, vertex_points, vertex_dimensions, vertex_to_mesh_element, domain))
  { }

  template <typename Vertex>
  double operator()(const Vertex& vertex, Line_status status) const
  {
    if (status == Line_status::isthmus)
      return effective_threshold<
        RegularizationParameters::isthmus_threshold_specified>(
          isthmus_field_evaluator_, vertex);
    if (status == Line_status::simple)
      return effective_threshold<
        RegularizationParameters::simple_threshold_specified>(
          simple_field_evaluator_, vertex);
    CGAL_assertion(status == Line_status::other);
    return effective_threshold<
      RegularizationParameters::corner_threshold_specified>(
        corner_field_evaluator_, vertex);
  }

  template <typename Vertex>
  double maximum_threshold(const Vertex& vertex) const
  {
    return (std::max)({
      (*this)(vertex, Line_status::isthmus),
      (*this)(vertex, Line_status::simple),
      (*this)(vertex, Line_status::other)
    });
  }
};

template <typename PolygonMesh>
typename boost::graph_traits<PolygonMesh>::face_descriptor
get_face_from_element_variant(const PolygonMesh& pmesh, const Face_list_graph_descriptor_holder<PolygonMesh>& mesh_element)
{
  using Mesh_vertex = typename boost::graph_traits<PolygonMesh>::vertex_descriptor;
  using Mesh_halfedge = typename boost::graph_traits<PolygonMesh>::halfedge_descriptor;
  using Mesh_face = typename boost::graph_traits<PolygonMesh>::face_descriptor;
  if (const Mesh_face* input_mesh_face = std::get_if<Mesh_face>(&mesh_element))
    return *input_mesh_face;
  else if (const Mesh_halfedge* input_mesh_halfedge = std::get_if<Mesh_halfedge>(&mesh_element))
    return face(*input_mesh_halfedge, pmesh);
  else if (const Mesh_vertex* input_mesh_vertex = std::get_if<Mesh_vertex>(&mesh_element))
    return face(halfedge(*input_mesh_vertex, pmesh), pmesh);
  else
    CGAL_error_msg("Unsupported mesh element type");
  return Mesh_face();
}

// Associates newly added graph vertices with the closest mesh face based on centroid proximity using a KD-tree.
template <typename K, typename PolygonMesh, typename MeshPointPropertyMap,
          typename Graph, typename GraphPoints, typename VertexToMeshElementMap>
void put_mesh_face_to_added_vertices(
  const std::vector<typename boost::graph_traits<Graph>::vertex_descriptor>& newly_added_vertices,
  const PolygonMesh& pmesh,
  const MeshPointPropertyMap& points,
  const Graph& graph,
  const GraphPoints& graph_points,
  VertexToMeshElementMap& vertex_to_mesh_element_map)
{
  using Point_3 = typename K::Point_3;
  using Vector_3 = typename K::Vector_3;
  using Mesh_face = typename boost::graph_traits<PolygonMesh>::face_descriptor;
  using Graph_vertex = typename boost::graph_traits<Graph>::vertex_descriptor;
  using Mesh_element = Face_list_graph_descriptor_holder<PolygonMesh>;

  // Helper lambda to compute face centroid
  auto get_face_centroid = [&](Mesh_face f) -> Point_3
  {
    Vector_3 sum(0, 0, 0);
    std::size_t count = 0;
    auto he = halfedge(f, pmesh);
    auto start = he;
    do
    {
      sum = sum + Vector_3(CGAL::ORIGIN, get(points, source(he, pmesh)));
      ++count;
      he = next(he, pmesh);
    } while (he != start);
    return Point_3(CGAL::ORIGIN) + sum / count;
  };

  // 1. Construct KDtree of centroid to mesh face
  using Point_and_face = std::pair<Point_3, Mesh_face>;
  using Traits_base = CGAL::Search_traits_3<K>;
  using Traits = CGAL::Search_traits_adapter<Point_and_face,
    CGAL::First_of_pair_property_map<Point_and_face>,
    Traits_base>;
  using K_neighbor_search = CGAL::Orthogonal_k_neighbor_search<Traits>;
  using KD_tree = K_neighbor_search::Tree;

  KD_tree kdtree;
  kdtree.reserve(faces(pmesh).size());

  for (Mesh_face face : faces(pmesh))
    kdtree.insert(std::make_pair(get_face_centroid(face), face));


  // 2. For each graph vertex newly added, find the corresponding mesh face and update the map
  for (const Graph_vertex& new_feature_vertex : newly_added_vertices)
  {
    const Point_3& new_feature_vertex_point = get(graph_points, new_feature_vertex);
    // Query KDtree for nearest neighbor
    K_neighbor_search search(kdtree, new_feature_vertex_point, 1);
    assert(search.begin() != search.end());
    const Point_and_face& closest = search.begin()->first;
    const Mesh_face& closest_face = closest.second;
    put(vertex_to_mesh_element_map, new_feature_vertex, closest_face);
  }
}

// Returns true if any vertices were removed, false otherwise
// On `Graph`, edit operations (such as `remove_vertex` or `clear_vertex`)
// should not invalidate descriptors and property maps
template <typename Graph, typename BooleanVertexProperty>
bool remove_connected_components_without_property(
  Graph& graph,
  const BooleanVertexProperty& property)
{
  using vertex_descriptor = typename boost::graph_traits<Graph>::vertex_descriptor;
  std::unordered_set<vertex_descriptor> vertices_to_remove;
  auto explored_vertices = make_vector_property_map<bool>(boost::num_vertices(graph), get(boost::vertex_index, graph));
  std::vector<vertex_descriptor> connected_vertices;
  bool removed_vertices = false;
  for (auto vertex : boost::make_iterator_range(boost::vertices(graph)))
  {
    if (get(explored_vertices, vertex))
      continue;
    bool patch_contains_property = false;
    auto detect_property_selection_predicate = [&](vertex_descriptor v)
    {
      if (get(property, v))
        patch_contains_property = true;
      return true; // select all vertices
    };
    connected_vertices.clear();
    connected_vertices_in_predicate(
      graph, vertex, detect_property_selection_predicate, std::back_inserter(connected_vertices)
    );
    if (patch_contains_property)
      for (auto v : connected_vertices)
        put(explored_vertices, v, true);
    else
    {
      removed_vertices = true;
      for (auto v : connected_vertices)
      {
        put(explored_vertices, v, true);
        vertices_to_remove.insert(v);
      }
    }
  }
  for (auto v : vertices_to_remove)
  {
    clear_vertex(v, graph);
    remove_vertex(v, graph);
  }
  return removed_vertices;
}

// returns a feature graph extracted from the surface
// PolygonMesh is a model of FaceListGraph
// MeshPointPropertyMap holds the points of the mesh
// ElementAndDomainTranslator is used to:
//   - translate an element descriptor of the mesh to an element descriptor of the sharpness estimator
//   - translate the mesh to the domain of the sharpness estimator
template <typename K,
  typename PolygonMesh, typename MeshPointPropertyMap, typename MeshIsNonManifoldVertexMap,
  typename SharpnessEstimator, typename MeshElementToSharpnessIndexTranslator, typename NormalEstimator,
  typename RegularizationParameters, typename OptimizationParameters,
  typename BorderVertexPointMap, typename VertexToMeshElementMap>
Feature_graph<K> detect_sharp_features(
  const PolygonMesh& pmesh, const MeshPointPropertyMap& points, const MeshIsNonManifoldVertexMap& is_non_manifold_vertex_map,
  const SharpnessEstimator& sharpness_estimator,
  const MeshElementToSharpnessIndexTranslator& element_to_index_translator,
  const NormalEstimator& normal_estimator,
  const RegularizationParameters& regularization_parameters,
  const OptimizationParameters& optimization_parameters,
  Construction_feature_graph& border_feature_graph,
  const BorderVertexPointMap& border_vertex_point_map,
  VertexToMeshElementMap& output_vertex_to_mesh_element_map)
{
  using Point_3 = typename K::Point_3;
  using Feature_graph = Feature_graph<K>;
  using Mesh_vertex = typename boost::graph_traits<PolygonMesh>::vertex_descriptor;
  using Mesh_halfedge = typename boost::graph_traits<PolygonMesh>::halfedge_descriptor;
  using Mesh_face = typename boost::graph_traits<PolygonMesh>::face_descriptor;
  using Mesh_element = Face_list_graph_descriptor_holder<PolygonMesh>;
  using Sharpness_number_type = typename SharpnessEstimator::Sharpness_number_type;

#ifdef CGAL_FEATURE_GRAPH_DEBUG_OUTPUT_FILES
  debug::output_sharpness_on_surface_elements<K>(
    debug::debug_output_file_prefix + "surface_sharpness.ply", pmesh, points, sharpness_estimator,
    element_to_index_translator, normal_estimator);
  auto sharpness_estimator_domain = element_to_index_translator.translate_domain(pmesh);
  auto values = boost::make_function_property_map<Mesh_face>([&] (const Mesh_face& f) {
    return sharpness_estimator.template operator()<Dimension_tag<2>>(
        element_to_index_translator.translate_face_element(f, pmesh, points),
        sharpness_estimator_domain);
  });
  debug::write_mesh_with_heat_map_as_ply<Point_3>(
    debug::debug_output_file_prefix + "surface_sharpness_heat_map.ply",
    pmesh, points, boost::make_static_property_map<Mesh_face>(true), values, true);
  auto selected = boost::make_function_property_map<Mesh_face>([&] (const Mesh_face& f) {
    return get(values, f) > 0;
  });
  debug::write_mesh_with_heat_map_as_ply<Point_3>(
    debug::debug_output_file_prefix + "surface_sharpness_heat_map_selected.ply",
    pmesh, points, selected, values, true);
#endif

#ifdef CGAL_FEATURE_GRAPH_BENCHMARK
  CGAL::Timer timer;
  timer.start();
  double total_time = 0;
#endif

  // make initial feature graph containing all sharp elements,
  // with nodes on vertices, edges and faces
  Construction_feature_graph construction_feature_graph;
  auto index_map = get(boost::vertex_index, construction_feature_graph);
  auto vertex_point_map = boost::make_vector_property_map<Point_3>(index_map);
  auto vertex_dimension_map = boost::make_vector_property_map<char>(index_map);
  auto vertex_to_mesh_element_map =
    boost::make_vector_property_map<Mesh_element>(
      index_map);
  auto vertex_sharpness_map =
    boost::make_vector_property_map<Sharpness_number_type>(index_map);
  auto vertex_is_next_to_hole_map = boost::make_vector_property_map<bool>(index_map);
  auto vertex_is_border_map = boost::make_vector_property_map<bool>(index_map);
  make_selected_mesh_element_graph<K>(pmesh, points, is_non_manifold_vertex_map,
    sharpness_estimator, element_to_index_translator,
    construction_feature_graph, vertex_point_map, vertex_dimension_map, vertex_to_mesh_element_map,
    vertex_sharpness_map, vertex_is_next_to_hole_map, vertex_is_border_map);
  // remove connected components with zero elements next to a hole
  bool removed_vertices =
    remove_connected_components_without_property(construction_feature_graph, vertex_is_next_to_hole_map);
  if (removed_vertices)
  {
    // as elements are deleted, re-index the graph and associated property maps
    compact_graph_and_property(construction_feature_graph,
      vertex_point_map, vertex_dimension_map, vertex_is_border_map, vertex_to_mesh_element_map,
      vertex_sharpness_map, vertex_is_next_to_hole_map);
  }

#ifdef CGAL_FEATURE_GRAPH_BENCHMARK
  {
    double time = timer.time();
    total_time += time;
    std::cout << "Initial feature graph construction time: " << time << " s." << std::endl;
  }
#endif
#ifdef CGAL_FEATURE_GRAPH_DEBUG_OUTPUT_FILES
  debug::output_feature_graph_properties(
    debug::debug_output_file_prefix + "initial_graph", construction_feature_graph, vertex_point_map,
    vertex_dimension_map, vertex_sharpness_map, vertex_is_next_to_hole_map,
    debug::ScaleOperator(.5));
  debug::output_feature_graph_properties(
    debug::debug_output_file_prefix + "initial_graph_border", construction_feature_graph, vertex_point_map,
    vertex_dimension_map, vertex_sharpness_map, vertex_is_border_map,
    debug::ScaleOperator(.5));
#endif
#ifdef CGAL_FEATURE_GRAPH_BENCHMARK
  timer.reset();
#endif

  // thin the feature graph to lines (pointel isthmus are protected)
  std::vector<bool> vertex_is_isthmus_protected(num_vertices(construction_feature_graph));
  auto vertex_is_isthmus_protected_map =
    boost::make_iterator_property_map(vertex_is_isthmus_protected.begin(),
      get(boost::vertex_index, construction_feature_graph));
  for (auto vertex : boost::make_iterator_range(vertices(construction_feature_graph)))
    put(vertex_is_isthmus_protected_map, vertex, get(vertex_dimension_map, vertex) == 0);
  thin_feature_graph_with_priority(
    vertex_sharpness_map, vertex_is_isthmus_protected_map, vertex_is_border_map,
    construction_feature_graph, vertex_is_next_to_hole_map);
  // as elements are deleted, re-index the graph and associated property maps
  compact_graph_and_property(construction_feature_graph,
    vertex_point_map, vertex_dimension_map, vertex_is_border_map, vertex_to_mesh_element_map);

#ifdef CGAL_FEATURE_GRAPH_BENCHMARK
  {
    double time = timer.time();
    total_time += time;
    std::cout << "Feature graph thinning time: " << time << " s." << std::endl;
  }
#endif
#ifdef CGAL_FEATURE_GRAPH_DEBUG_OUTPUT_FILES
  auto empty_property_map = boost::make_static_property_map<int>(0);
  debug::output_feature_graph_properties(
    debug::debug_output_file_prefix + "thinned_graph", construction_feature_graph, vertex_point_map,
    vertex_dimension_map, empty_property_map, empty_property_map,
    debug::ScaleOperator(.5));
#endif
#ifdef CGAL_FEATURE_GRAPH_BENCHMARK
  timer.reset();
#endif

  // regularize: remove small or duplicated lines, protect border elements
  const auto regularization_domain = element_to_index_translator.translate_domain(pmesh);
  Line_distance_threshold_provider<K, PolygonMesh, MeshPointPropertyMap,
    MeshElementToSharpnessIndexTranslator, decltype(vertex_point_map), decltype(vertex_dimension_map),
    decltype(vertex_to_mesh_element_map), decltype(regularization_domain),
    RegularizationParameters> threshold_provider(
      pmesh, points, element_to_index_translator, vertex_point_map, vertex_dimension_map,
      vertex_to_mesh_element_map, regularization_domain, regularization_parameters);
  Double_line_selector<K, decltype(threshold_provider)> line_selector(threshold_provider);
  regularize_lines<K>(construction_feature_graph, vertex_point_map, line_selector, vertex_is_border_map);
  // as elements are deleted, re-index the graph and associated property maps
  compact_graph_and_property(construction_feature_graph,
    vertex_point_map, vertex_dimension_map, vertex_is_border_map, vertex_to_mesh_element_map);

#ifdef CGAL_FEATURE_GRAPH_BENCHMARK
  {
    double time = timer.time();
    total_time += time;
    std::cout << "Feature graph regularization time: " << time << " s." << std::endl;
  }
#endif
#ifdef CGAL_FEATURE_GRAPH_DEBUG_OUTPUT_FILES
  debug::output_feature_graph_properties(
    debug::debug_output_file_prefix + "regularized_graph", construction_feature_graph, vertex_point_map,
    vertex_dimension_map, empty_property_map, empty_property_map,
    debug::ScaleOperator(.5));
#endif
#ifdef CGAL_FEATURE_GRAPH_BENCHMARK
  timer.reset();
#endif

  // remove border elements and paste to another graph. Later, they will be merged with other patches
  // `num_vertices` assumes that border_feature_graph is correctly indexed with compacted properties
  std::size_t border_next_vertex_index = num_vertices(border_feature_graph);
  remove_border_elements(
    construction_feature_graph, vertex_point_map, vertex_is_border_map,
    border_feature_graph, border_vertex_point_map, border_next_vertex_index);
  // as elements are deleted, re-index the graph and associated property maps
  compact_graph_and_property(construction_feature_graph,
    vertex_point_map, vertex_dimension_map, vertex_is_border_map, vertex_to_mesh_element_map);

#ifdef CGAL_FEATURE_GRAPH_BENCHMARK
  {
    double time = timer.time();
    total_time += time;
    std::cout << "Border elements removal time: " << time << " s." << std::endl;
  }
#endif
#ifdef CGAL_FEATURE_GRAPH_DEBUG_OUTPUT_FILES
  debug::output_feature_graph_properties(
    debug::debug_output_file_prefix + "border_graph", border_feature_graph, border_vertex_point_map,
    vertex_dimension_map, empty_property_map, empty_property_map,
    debug::ScaleOperator(.5));
  debug::output_feature_graph_properties(
    debug::debug_output_file_prefix + "optimization_init_graph", construction_feature_graph, vertex_point_map,
    vertex_dimension_map, empty_property_map, empty_property_map,
    debug::ScaleOperator(.5));
#endif
#ifdef CGAL_FEATURE_GRAPH_BENCHMARK
  timer.reset();
#endif

  // optimize: move feature graph vertices toward the intersection of adjacent planes.
  if (optimization_parameters.do_optimize)
  {
    // TODO: set border faces as added frontier for graph patches
    auto optimized_vertex_faces = make_vector_property_map<Mesh_face>(
      num_vertices(construction_feature_graph), get(boost::vertex_index, construction_feature_graph));
    optimize_feature_graph_on_plane_intersection<K>(
      construction_feature_graph, vertex_point_map, optimized_vertex_faces,
      pmesh, points,
      vertex_dimension_map, vertex_to_mesh_element_map,
      optimization_parameters.maximum_iteration,
      optimization_parameters.min_energy_delta, optimization_parameters.start_step_size, optimization_parameters.end_step_size,
      optimization_parameters.collapse_distance, optimization_parameters.smooth_factor,
      optimization_parameters.normal_refinement_distance, optimization_parameters.plane_detection_distance,
      element_to_index_translator, normal_estimator, vertex_is_border_map);
    // copy optimized_vertex_faces into vertex_to_mesh_element_map
    for (auto v : boost::make_iterator_range(vertices(construction_feature_graph)))
      put(vertex_to_mesh_element_map, v, get(optimized_vertex_faces, v));
    if (optimization_parameters.collapse_distance > typename K::FT(0))
    {
      // as elements are deleted, re-index the graph and associated property maps
      compact_graph_and_property(construction_feature_graph,
        vertex_point_map, vertex_to_mesh_element_map);
    }
  }

#ifdef CGAL_FEATURE_GRAPH_BENCHMARK
  {
    double time = timer.time();
    total_time += time;
    std::cout << "Feature graph optimization time: " << time << " s." << std::endl;
  }
#endif
#ifdef CGAL_FEATURE_GRAPH_DEBUG_OUTPUT_FILES
  {
    debug::output_feature_graph_properties(
      debug::debug_output_file_prefix + "optimized_graph", construction_feature_graph, vertex_point_map);
  }
#endif
#ifdef CGAL_FEATURE_GRAPH_BENCHMARK
  timer.reset();
#endif

if (optimization_parameters.do_optimize)
{
  using Construction_feature_vertex = typename boost::graph_traits<internal::Construction_feature_graph>::vertex_descriptor;
  // merge lines with as the optimization may collapse multiple lines in the same area
  // since the graph has been re-indexed, num_vertices correctly gives the next available vertex index.
  std::size_t construction_feature_graph_next_vertex_index = num_vertices(construction_feature_graph);
  std::vector<Construction_feature_vertex> newly_added_vertices;
  // the snapping distance must be smaller than the collapse distance
  snap_lines<K>(
    optimization_parameters.collapse_distance * .5, construction_feature_graph,
    vertex_point_map, construction_feature_graph_next_vertex_index,
    std::back_inserter(newly_added_vertices));
  // update property maps for newly added vertices
  put_mesh_face_to_added_vertices<K>(newly_added_vertices, pmesh, points, construction_feature_graph, vertex_point_map, vertex_to_mesh_element_map);
  // as elements are deleted, re-index the graph and associated property maps
  compact_graph_and_property(construction_feature_graph,
    vertex_point_map, vertex_to_mesh_element_map);
}

#ifdef CGAL_FEATURE_GRAPH_BENCHMARK
  {
    double time = timer.time();
    total_time += time;
    std::cout << "Snap lines time: " << time << " s." << std::endl;
    std::cout << "Detect feature on surface time: " << total_time << " s." << std::endl;
    timer.stop();
  }
#endif
#ifdef CGAL_FEATURE_GRAPH_DEBUG_OUTPUT_FILES
  debug::output_feature_graph_properties(
    debug::debug_output_file_prefix + "snapped_lines", construction_feature_graph, vertex_point_map);
#endif

  // make output feature_graph
  internal::Feature_graph<K> output_feature_graph;
  auto output_vertex_point_map = boost::get(boost::vertex_bundle, output_feature_graph);
  auto copy_property_maps = [&](const auto& construction_vertex, const auto& output_vertex) {
    put(output_vertex_point_map, output_vertex, get(vertex_point_map, construction_vertex));
    Mesh_element mesh_element = get(vertex_to_mesh_element_map, construction_vertex);
    // Convert mesh_element to mesh::face_descriptor (select any face if not a face)
    Mesh_face mesh_face = get_face_from_element_variant(pmesh, mesh_element);
    // then translate face_descriptor to index
    auto output_mesh_face = element_to_index_translator.translate_face_element(mesh_face, pmesh, points);
    put(output_vertex_to_mesh_element_map, output_vertex, output_mesh_face);
  };
  boost::copy_graph(construction_feature_graph, output_feature_graph,
    boost::vertex_copy(copy_property_maps));

  return output_feature_graph;
}

} /* namespace internal */

// returns a feature graph extracted from the surface
// Surface_graph is a model of FaceListGraph
template <typename K, typename SurfaceGraph, typename CGAL_NP_TEMPLATE_PARAMETERS>
internal::Feature_graph<K> detect_sharp_features(
  const SurfaceGraph& surface, const CGAL_NP_CLASS& np = parameters::default_values())
{
  // do nothing for now
  return internal::Feature_graph<K>();
}

template <typename K>
struct Detect_sharp_features_on_labeled_image
{
  typedef typename K::Point_3 Point_3;
  typedef std::size_t Size;
  typedef typename K::FT FT;

  typedef internal::Feature_graph<K> Feature_graph;

  template <typename Image, typename CGAL_NP_TEMPLATE_PARAMETERS>
  Feature_graph operator()(
    const Image& image, const CGAL_NP_CLASS& np = parameters::default_values()) const
  {
    using Mesh = Surface_mesh<Point_3>;
    using vertex_descriptor = typename boost::graph_traits<Mesh>::vertex_descriptor;
    using face_descriptor = typename boost::graph_traits<Mesh>::face_descriptor;
    using Feature_vertex = typename boost::graph_traits<Feature_graph>::vertex_descriptor;
    using Construction_feature_vertex = typename boost::graph_traits<internal::Construction_feature_graph>::vertex_descriptor;

    using parameters::get_parameter;
    using parameters::get_parameter_reference;
    using parameters::choose_parameter;

    auto value_outside = choose_parameter(get_parameter(np, internal_np::voxel_value), 0);
    // sharpness and normal estimators
    using Sharpness_estimator =
      typename internal_np::Lookup_named_param_def<internal_np::sharpness_estimator_t,
        CGAL_NP_CLASS,
        CGAL::Default>::type;
    using Normal_estimator =
      typename internal_np::Lookup_named_param_def<internal_np::normal_estimator_t,
        CGAL_NP_CLASS,
        CGAL::Default>::type;
    using Isthmus_line_threshold =
      typename internal_np::Lookup_named_param_def<internal_np::isthmus_line_distance_threshold_t,
        CGAL_NP_CLASS, CGAL::Default>::type;
    using Simple_line_threshold =
      typename internal_np::Lookup_named_param_def<internal_np::simple_line_distance_threshold_t,
        CGAL_NP_CLASS, CGAL::Default>::type;
    using Corner_line_threshold =
      typename internal_np::Lookup_named_param_def<internal_np::corner_line_distance_threshold_t,
        CGAL_NP_CLASS, CGAL::Default>::type;

#ifdef CGAL_DGTAL_ENABLED

    //  initialize the default estimator only if one (or more) estimator is not given
    Image_AmbrosioTortorelli<K::Vector_3> default_estimator;
    if constexpr (std::is_same<Sharpness_estimator, CGAL::Default>::value ||
                  std::is_same<Normal_estimator, CGAL::Default>::value)
    {
#ifdef CGAL_FEATURE_GRAPH_BENCHMARK
      CGAL::Timer timer;
      timer.start();
#endif
      default_estimator = Image_AmbrosioTortorelli<K::Vector_3>(image,
        Image_AmbrosioTortorelli<K::Vector_3>::default_selection_threshold, value_outside);
#ifdef CGAL_FEATURE_GRAPH_BENCHMARK
      timer.stop();
      std::cout << "Default estimator initialization time: " << timer.time() << " s." << std::endl;
#endif
    }
    auto sharpness_estimator =
      choose_parameter(get_parameter(np, internal_np::sharpness_estimator),
        default_estimator.sharpness_estimator());
    auto normal_estimator =
      choose_parameter(get_parameter(np, internal_np::normal_estimator),
        default_estimator.normal_estimator());
#else // CGAL_DGTAL_ENABLED is false
    static_assert(!std::is_same<Sharpness_estimator, CGAL::Default>::value,
                  "DGtal is not enabled and no sharpness estimator is provided. Please enable DGtal or provide an estimator");
    static_assert(!std::is_same<Normal_estimator, CGAL::Default>::value,
                  "DGtal is not enabled and no normal estimator is provided. Please enable DGtal or provide an estimator");
    auto sharpness_estimator =
      choose_parameter(get_parameter(np, internal_np::sharpness_estimator),
        Dummy_sharpness_estimator());
    auto normal_estimator =
      choose_parameter(get_parameter(np, internal_np::normal_estimator),
        Dummy_normal_estimator());
#endif // endif CGAL_DGTAL_ENABLED

    // regularization parameters
    auto distance_factor = std::max(std::max(image.vx(), image.vy()), image.vz());
    auto line_distance_threshold =
      choose_parameter(get_parameter(np, internal_np::line_distance_threshold), FT(4.0 * distance_factor));
    auto isthmus_line_distance_threshold =
      choose_parameter(get_parameter(np, internal_np::isthmus_line_distance_threshold), FT(-1.0));
    auto simple_line_distance_threshold =
      choose_parameter(get_parameter(np, internal_np::simple_line_distance_threshold), FT(-1.0));
    auto corner_line_distance_threshold =
      choose_parameter(get_parameter(np, internal_np::corner_line_distance_threshold), FT(-1.0));
    constexpr bool has_isthmus_line_threshold =
      !std::is_same<Isthmus_line_threshold, CGAL::Default>::value;
    constexpr bool has_simple_line_threshold =
      !std::is_same<Simple_line_threshold, CGAL::Default>::value;
    constexpr bool has_corner_line_threshold =
      !std::is_same<Corner_line_threshold, CGAL::Default>::value;
    using Regularization_parameters =
      internal::Line_regularization_parameters<has_isthmus_line_threshold,
        has_simple_line_threshold, has_corner_line_threshold,
        decltype(line_distance_threshold), decltype(isthmus_line_distance_threshold),
        decltype(simple_line_distance_threshold), decltype(corner_line_distance_threshold)>;
    const Regularization_parameters regularization_parameters = {
      line_distance_threshold, isthmus_line_distance_threshold,
      simple_line_distance_threshold, corner_line_distance_threshold
    };

    // optimization parameters
    bool do_optimize = static_cast<bool>(choose_parameter(get_parameter(np, internal_np::do_optimize), true));
    std::size_t maximum_iteration = static_cast<std::size_t>(choose_parameter(get_parameter(np, internal_np::maximum_number_of_iterations), 20));
    double min_energy_delta = static_cast<double>(choose_parameter(get_parameter(np, internal_np::minimum_energy_delta), 1.e-4*distance_factor));
    double start_step_size = static_cast<double>(choose_parameter(get_parameter(np, internal_np::start_step_size), 1.0*distance_factor));
    double end_step_size = static_cast<double>(choose_parameter(get_parameter(np, internal_np::end_step_size), .125*distance_factor));
    double collapse_distance = static_cast<double>(choose_parameter(get_parameter(np, internal_np::collapse_distance), 0.5*distance_factor));
    double smooth_factor = static_cast<double>(choose_parameter(get_parameter(np, internal_np::smoothing_factor), 1.0));
    double normal_refinement_distance = static_cast<double>(choose_parameter(get_parameter(np, internal_np::normal_refinement_distance), 4.0*distance_factor));
    double plane_detection_distance = static_cast<double>(choose_parameter(get_parameter(np, internal_np::plane_detection_distance), 4.0*distance_factor));
    using Optimization_parameters = internal::Line_optimization_parameters;
    const Optimization_parameters optimization_parameters(
      do_optimize, maximum_iteration, min_energy_delta, start_step_size, end_step_size,
      collapse_distance, smooth_factor, normal_refinement_distance, plane_detection_distance
    );

    // output parameters
    auto point_to_element_output_map =
      choose_parameter(get_parameter(np, internal_np::point_to_element_output_map), boost::dummy_property_map{});

#ifdef CGAL_FEATURE_GRAPH_BENCHMARK
    CGAL::Timer timer;
    timer.start();
#endif

    // make a surface graph for each surface of the labeled image
    std::vector<Mesh> meshes;
    std::vector<std::array<float,2>> mesh_domains;
    std::vector<std::set<vertex_descriptor>> non_manifold_vertices;
    internal::convert_labelled_image_to_face_graphs<K>(
        image, meshes, mesh_domains, non_manifold_vertices,
        internal::Get_surface_mesh_domains_and_orientations(),
        value_outside);

#ifdef CGAL_FEATURE_GRAPH_BENCHMARK
    std::cout << "Convert labeled image to face graphs time: " << timer.time() << " s." << std::endl;
#endif
#ifdef CGAL_FEATURE_GRAPH_DEBUG_OUTPUT_FILES
    for (std::size_t mesh_index = 0; mesh_index < meshes.size(); mesh_index++)
    {
      const Mesh& mesh = meshes[mesh_index];
      std::ofstream mesh_file(internal::debug::debug_output_file_prefix + "mesh_" + std::to_string(mesh_index) + ".off");
      CGAL::IO::write_OFF(mesh_file, mesh);
    }
    std::string base_debug_output_file_prefix = internal::debug::debug_output_file_prefix;
#endif
#ifdef CGAL_FEATURE_GRAPH_BENCHMARK
    timer.reset();
#endif

    // call detect_sharp_features for each mesh
    internal::Mesh_element_to_image_Khalimsky_index_translator<K, Mesh, Image> image_translator(image);
    std::vector<Feature_graph> sharp_features_for_meshes;
    std::vector<boost::vector_property_map<std::size_t>> vertex_to_mesh_element_maps; // maps vertices to  Khalimsky indices
    // std::vector<Construction_feature_graph> border_feature_graphs;
    // std::vector<boost::vector_property_map<Point_3>> border_vertex_point_maps;
    sharp_features_for_meshes.resize(meshes.size());
    vertex_to_mesh_element_maps.resize(meshes.size());
    // border_feature_graphs.resize(meshes.size());
    // border_vertex_point_maps.resize(meshes.size());
    for (std::size_t mesh_index = 0, number_of_mesh = meshes.size();
      mesh_index < number_of_mesh; mesh_index++)
    {
#ifdef CGAL_FEATURE_GRAPH_DEBUG_OUTPUT_FILES
      internal::debug::debug_output_file_prefix = base_debug_output_file_prefix + "mesh_" + std::to_string(mesh_index) + "_";
#endif
      const Mesh& mesh = meshes[mesh_index];
      // internal::Construction_feature_graph& border_feature_graph = border_feature_graphs[mesh_index];
      // auto& border_vertex_point_map = border_vertex_point_maps[mesh_index];
      // border_vertex_point_map = boost::make_vector_property_map<Point_3>(get(boost::vertex_index, border_feature_graph));
      internal::Construction_feature_graph border_feature_graph;
      auto border_vertex_point_map = boost::make_vector_property_map<Point_3>(get(boost::vertex_index, border_feature_graph));
      sharp_features_for_meshes[mesh_index] =
        detect_sharp_features<K>(mesh, mesh.points(), CGAL::make_boolean_property_map(non_manifold_vertices[mesh_index]),
          sharpness_estimator, image_translator, normal_estimator,
          regularization_parameters, optimization_parameters,
          border_feature_graph, border_vertex_point_map,
          vertex_to_mesh_element_maps[mesh_index]);
    }

#ifdef CGAL_FEATURE_GRAPH_DEBUG_OUTPUT_FILES
    internal::debug::debug_output_file_prefix = base_debug_output_file_prefix;
#endif
#ifdef CGAL_FEATURE_GRAPH_BENCHMARK
    std::cout << "Detect sharp features on meshes time: " << timer.time() << " s." << std::endl;
    timer.reset();
#endif

    // merge and snap the feature graphs
    internal::Construction_feature_graph output_construction_feature_graph;
    auto output_construction_vertex_index_map = get(boost::vertex_index, output_construction_feature_graph);
    auto output_construction_vertex_point_map =
      boost::make_vector_property_map<Point_3>(output_construction_vertex_index_map);
    auto output_construction_vertex_to_mesh_element_map =
      boost::make_vector_property_map<std::size_t>(output_construction_vertex_index_map);
    std::size_t output_next_vertex_index = 0;
    for (std::size_t mesh_index = 0, number_of_mesh = meshes.size();
      mesh_index < number_of_mesh; mesh_index++)
    {
      Feature_graph& sharp_feature_graph = sharp_features_for_meshes[mesh_index];
      auto& vertex_to_mesh_element_map = vertex_to_mesh_element_maps[mesh_index];
      auto vertex_point_map = get(boost::vertex_bundle, sharp_feature_graph);
      auto copy_vertex_to_mesh_property = [&](const Feature_vertex& v1, const Construction_feature_vertex& v2)
      {
        put(output_construction_vertex_index_map, v2, output_next_vertex_index++);
        put(output_construction_vertex_point_map, v2, get(vertex_point_map, v1));
        put(output_construction_vertex_to_mesh_element_map, v2, get(vertex_to_mesh_element_map, v1));
      };
      boost::copy_graph(sharp_feature_graph, output_construction_feature_graph,
                        boost::vertex_copy(copy_vertex_to_mesh_property));
    }
    if (optimization_parameters.collapse_distance > 0)
    {
      // the snapping distance must be smaller than the collapse distance
      std::vector<Construction_feature_vertex> newly_added_vertices;
      internal::snap_lines<K>(
        optimization_parameters.collapse_distance * .5, output_construction_feature_graph,
        output_construction_vertex_point_map, output_next_vertex_index,
        std::back_inserter(newly_added_vertices));
      // update property maps for newly added vertices
      for (const Construction_feature_vertex& newly_added_vertex : newly_added_vertices)
      {
        const Point_3& newly_added_point = get(output_construction_vertex_point_map, newly_added_vertex);
        const std::size_t newly_added_point_khalimsky_index =
          internal::get_Khalimsky_index_from_world_coordinates(
            Point_3(image.tx(), image.ty(), image.tz()),
            Point_3(image.vx(), image.vy(), image.vz()),
            image.xdim(), image.ydim(), newly_added_point);
        put(output_construction_vertex_to_mesh_element_map, newly_added_vertex, newly_added_point_khalimsky_index);
      }
      // as elements are deleted, re-index the graph and associated property maps
      internal::compact_graph_and_property(output_construction_feature_graph,
        output_construction_vertex_point_map, output_construction_vertex_to_mesh_element_map);
    }
    // Finally copy into the output feature graph
    internal::Feature_graph<K> output_feature_graph;
    auto output_vertex_point_map = boost::get(boost::vertex_bundle, output_feature_graph);
    // CGAL images are centered on voxel and has the surface clamped within the image bounds
    // This is done after feature extraction as to ensure correct Khalimsky grid alignment
    auto snap_point_to_image_surface = [&](Point_3& point)
    {
      FT image_point_x = (point.x() - image.tx()) / image.vx() - .5;
      FT image_point_y = (point.y() - image.ty()) / image.vy() - .5;
      FT image_point_z = (point.z() - image.tz()) / image.vz() - .5;
      if (image_point_x < 0) image_point_x = 0;
      if (image_point_x >= image.xdim()) image_point_x = image.xdim();
      if (image_point_y < 0) image_point_y = 0;
      if (image_point_y >= image.ydim()) image_point_y = image.ydim();
      if (image_point_z < 0) image_point_z = 0;
      if (image_point_z >= image.zdim()) image_point_z = image.zdim();
      point = Point_3(
        image_point_x * image.vx() + image.tx(),
        image_point_y * image.vy() + image.ty(),
        image_point_z * image.vz() + image.tz()
      );
    };
    auto copy_property_maps = [&]
      (const Construction_feature_vertex& construction_vertex,
        const Feature_vertex& output_vertex)
      {
        Point_3 point = get(output_construction_vertex_point_map, construction_vertex);
        snap_point_to_image_surface(point);
        put(output_vertex_point_map, output_vertex, point);
        put(point_to_element_output_map, output_vertex, get(output_construction_vertex_to_mesh_element_map, construction_vertex));
      };
    boost::copy_graph(output_construction_feature_graph, output_feature_graph,
      boost::vertex_copy(copy_property_maps));

#ifdef CGAL_FEATURE_GRAPH_BENCHMARK
    std::cout << "Merge and snap time: " << timer.time() << " s." << std::endl;
#endif
#ifdef CGAL_FEATURE_GRAPH_DEBUG_OUTPUT_FILES
    internal::debug::output_feature_graph_properties(
      internal::debug::debug_output_file_prefix + "final_merged_lines", output_feature_graph, output_vertex_point_map);
#endif

    return output_feature_graph;
  }
};

} /* namespace Feature_graph */

} /* namespace CGAL */

#endif // CGAL_FEATURE_GRAPH_DETECT_SHARP_FEATURES_H