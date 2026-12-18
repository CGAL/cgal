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

#ifndef CGAL_FEATURE_GRAPH_INTERNAL_DEBUGGING_METHODS_H
#define CGAL_FEATURE_GRAPH_INTERNAL_DEBUGGING_METHODS_H

#include <CGAL/license/Feature_graph.h>

#include <algorithm>
#include <cstddef>
#include <fstream>
#include <set>
#include <string>
#include <vector>

#include <boost/graph/graph_traits.hpp>
#include <boost/range/iterator_range.hpp>
#include <boost/property_map/property_map.hpp>

#include <CGAL/Dimension.h>
#include <CGAL/Kernel/global_functions_3.h>

namespace CGAL
{

namespace Feature_graph
{

namespace internal
{

namespace debug
{

inline std::string debug_output_file_prefix = "output_files/";

template <typename K,
  typename PolygonMesh, typename MeshPointPropertyMap,
  typename SharpnessEstimator, typename ElementAndDomainTranslator,
  typename NormalEstimator>
void output_sharpness_on_surface_elements(
  const std::string& filename,
  const PolygonMesh& pmesh, const MeshPointPropertyMap& points,
  const SharpnessEstimator& sharpness_estimator,
  const ElementAndDomainTranslator& element_and_domain_translator,
  const NormalEstimator& normal_estimator)
{
  using Point_3 = typename K::Point_3;
  using Vector_3 = typename K::Vector_3;
  using vertex_descriptor = typename boost::graph_traits<PolygonMesh>::vertex_descriptor;
  using halfedge_descriptor = typename boost::graph_traits<PolygonMesh>::halfedge_descriptor;
  using edge_descriptor = typename boost::graph_traits<PolygonMesh>::edge_descriptor;
  using face_descriptor = typename boost::graph_traits<PolygonMesh>::face_descriptor;
  auto sharpness_estimator_domain = element_and_domain_translator.translate_domain(pmesh);
  std::vector<Point_3> out_points;
  std::vector<double> out_sharpness;
  double min_sharpness = 0;
  double max_sharpness = 0;
  std::set<vertex_descriptor> inserted_vertices;
  std::set<edge_descriptor> inserted_edges;
  for (const face_descriptor& face : faces(pmesh))
  {
    halfedge_descriptor face_edge = halfedge(face, pmesh);
    auto face_element_sharpness =
      sharpness_estimator.template operator()<Dimension_tag<2>>(
        element_and_domain_translator.translate_face_element(face, pmesh, points),
        sharpness_estimator_domain);
    if (face_element_sharpness < min_sharpness)
      min_sharpness = face_element_sharpness;
    if (face_element_sharpness > max_sharpness)
      max_sharpness = face_element_sharpness;
    Vector_3 barycenter(0,0,0);
    int number_of_edges = 0;
    halfedge_descriptor current_face_edge = face_edge;
    do
    {
      vertex_descriptor source_vertex = source(current_face_edge, pmesh);
      bool is_source_vertex_inserted = inserted_vertices.insert(source_vertex).second;
      if (is_source_vertex_inserted)
      {
        auto source_vertex_sharpness =
          sharpness_estimator.template operator()<Dimension_tag<0>>(
            element_and_domain_translator.translate_vertex_element(source_vertex, pmesh, points),
            sharpness_estimator_domain);
        out_points.push_back(get(points, source_vertex));
        out_sharpness.push_back(source_vertex_sharpness);
        if (source_vertex_sharpness < min_sharpness)
          min_sharpness = source_vertex_sharpness;
        if (source_vertex_sharpness > max_sharpness)
          max_sharpness = source_vertex_sharpness;
      }
      edge_descriptor current_as_edge = edge(current_face_edge, pmesh);
      bool is_edge_inserted = inserted_edges.insert(current_as_edge).second;
      if (is_edge_inserted)
      {
        Point_3 edge_point =
          CGAL::midpoint(get(points, source_vertex), get(points, target(current_face_edge, pmesh)));
        auto edge_sharpness =
          sharpness_estimator.template operator()<Dimension_tag<1>>(
            element_and_domain_translator.translate_halfedge_element(current_face_edge, pmesh, points),
            sharpness_estimator_domain);
        out_points.push_back(edge_point);
        out_sharpness.push_back(edge_sharpness);
        if (edge_sharpness < min_sharpness)
          min_sharpness = edge_sharpness;
        if (edge_sharpness > max_sharpness)
          max_sharpness = edge_sharpness;
      }
      barycenter += Vector_3(CGAL::ORIGIN, get(points, source_vertex));
      number_of_edges++;
      current_face_edge = next(current_face_edge, pmesh);
    } while (current_face_edge != face_edge);
    if (number_of_edges != 0)
      barycenter /= number_of_edges;
    out_points.push_back(CGAL::ORIGIN + barycenter);
    out_sharpness.push_back(face_element_sharpness);
  }
  std::ofstream points_output(filename);
  points_output << "ply\nformat ascii 1.0\n"
                    << "element vertex " << out_points.size() << "\n"
                    << "property double x\nproperty double y\nproperty double z\n"
                    << "property uchar red\nproperty uchar green\nproperty uchar blue\n"
                    << "end_header\n";
  for (std::size_t i = 0; i < out_points.size(); i++)
  {
    const double& cur_sharpness = out_sharpness[i];
    if (cur_sharpness >= 0)
    {
      double scaled_sharpness = cur_sharpness;
      if (max_sharpness != 0)
        scaled_sharpness /= max_sharpness;
      int sharpness = static_cast<int>(scaled_sharpness * 255.0);
      sharpness = (std::clamp)(sharpness, 0, 255);
      points_output << out_points[i] << " " << sharpness << " 0 0" << std::endl;
    }
    else
    {
      double scaled_sharpness = cur_sharpness;
      if (min_sharpness != 0)
        scaled_sharpness /= min_sharpness;
      int sharpness = static_cast<int>(scaled_sharpness * 255.0);
      sharpness = (std::clamp)(sharpness, 0, 255);
      points_output << out_points[i] << " " << "0 0 " << sharpness << std::endl;
    }
  }
  points_output.close();
}

struct ToDoubleOperator
{
  template <typename T>
  double operator()(const T& value) const
  {
    return static_cast<double>(value);
  }
};

struct ScaleOperator
{
  double scale;
  ScaleOperator(double s) : scale(s) {}
  template <typename T>
  double operator()(const T& value) const
  {
    return static_cast<double>(value) * scale;
  }
};

// Outputs the feature graph as a point set, with properties red, green, and blue color values (from 0 to 1)
template <typename FeatureGraph, typename VertexPointMap,
          typename VertexRedMap = boost::static_property_map<int>,
          typename VertexGreenMap = boost::static_property_map<int>,
          typename VertexBlueMap = boost::static_property_map<int>,
          typename RedOperator = ToDoubleOperator, typename GreenOperator = ToDoubleOperator, typename BlueOperator = ToDoubleOperator>
void output_feature_graph_properties(
  const std::string& filename,
  const FeatureGraph& graph,
  const VertexPointMap& vertex_point_map,
  const VertexRedMap& vertex_red_map = VertexRedMap(0),
  const VertexGreenMap& vertex_green_map = VertexGreenMap(0),
  const VertexBlueMap& vertex_blue_map = VertexBlueMap(0),
  const RedOperator& red_operator = RedOperator(),
  const GreenOperator& green_operator = GreenOperator(),
  const BlueOperator& blue_operator = BlueOperator()
)
{
  // [TODO] create single ply with points and edges (when CGAL-Lab can display them)
  using vertex_descriptor = typename boost::graph_traits<FeatureGraph>::vertex_descriptor;
  std::ofstream points_output(filename+"_points.ply");
  std::ofstream edges_output(filename+"_edges.polylines.txt");
  points_output << "ply\nformat ascii 1.0\n"
                   << "element vertex " << num_vertices(graph) << "\n"
                   << "property double x\nproperty double y\nproperty double z\n"
                   << "property uchar red\nproperty uchar green\nproperty uchar blue\n"
                   << "end_header\n";
  for (auto vertex : boost::make_iterator_range(vertices(graph)))
  {
    int red = static_cast<int>(red_operator(get(vertex_red_map, vertex)) * 255.0);
    red = (std::clamp)(red, 0, 255);
    int green =static_cast<int>(green_operator(get(vertex_green_map, vertex)) * 255.0);
    green = (std::clamp)(green, 0, 255);
    int blue = static_cast<int>(blue_operator(get(vertex_blue_map, vertex)) * 255.0);
    blue = (std::clamp)(blue, 0, 255);
    points_output << get(vertex_point_map, vertex) << " " <<
      red << " " << green << " " << blue << std::endl;
  }
  for (auto edge : boost::make_iterator_range(edges(graph)))
    edges_output << "2 " << get(vertex_point_map, source(edge, graph)) << " " <<
      get(vertex_point_map, target(edge, graph)) << std::endl;
  points_output.close();
  edges_output.close();
}

} /* namespace debug */

} /* namespace internal */

} /* namespace Feature_graph */

} /* namespace CGAL */

#endif // CGAL_FEATURE_GRAPH_INTERNAL_DEBUGGING_METHODS_H