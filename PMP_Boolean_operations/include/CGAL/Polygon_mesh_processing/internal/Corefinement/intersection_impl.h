// Copyright (c) 2016, 2026 GeometryFactory (France).
// All rights reserved.
//
// This file is part of CGAL (www.cgal.org).
//
// $URL$
// $Id$
// SPDX-License-Identifier: GPL-3.0-or-later OR LicenseRef-Commercial
//
//
// Author(s)     : Sebastien Loriot, Léo Valque

#ifndef CGAL_POLYGON_MESH_PROCESSING_INTERNAL_COREFINEMENT_INTERSECTION_IMPL_H
#define CGAL_POLYGON_MESH_PROCESSING_INTERNAL_COREFINEMENT_INTERSECTION_IMPL_H

#include <CGAL/license/Polygon_mesh_processing/corefinement.h>

#include <CGAL/Polygon_mesh_processing/internal/Corefinement/Filter_intersections.h>
#include <CGAL/Polygon_mesh_processing/internal/Corefinement/Intersection_graph.h>
#include <CGAL/Polygon_mesh_processing/internal/soup_and_face_graph_tree_helper.h>
#include <CGAL/Polygon_mesh_processing/bbox.h>
#include <CGAL/AABB_trees/intersection.h>
#include <CGAL/parallel_if_available_for.h>
#include <CGAL/Kernel_traits.h>
#include <CGAL/tags.h>

#include <boost/graph/graph_traits.hpp>

#ifdef CGAL_LINKED_WITH_TBB
#include <tbb/parallel_for.h>
#include <tbb/task_group.h>
#include <tbb/concurrent_vector.h>
#endif

#include <CGAL/Real_timer.h>

#include <algorithm>
#include <iterator>
#include <boost/container/small_vector.hpp>
#include <utility>
#include <vector>

namespace CGAL {
namespace Polygon_mesh_processing {
namespace Corefinement {

// Visitor computing only the intersections and the corresponding graph (no corefinement)
template <class TriangleMesh, bool doing_autorefinement = false>
struct Default_surface_intersection_visitor
{
  void start_filtering_intersections() const {}
  void end_filtering_intersections() const {}
  void start_handling_edge_face_intersections(std::size_t) const {}
  void end_handling_edge_face_intersections() const {}
  void start_new_polyline(std::size_t, std::size_t) {}
  void add_node_to_polyline(std::size_t) {}
  template <class Graph, class VPM1, class VPM2>
  void finalize(const Graph&, const TriangleMesh&, const TriangleMesh&, const VPM1&, const VPM2&) {}
};

// Computes the intersection graph of two triangle meshes:
//  1. `filter_intersections()`:   AABB trees, pairs of faces with overlapping bounding boxes,
//                                 classification of each pair by `Filter_intersections`;
//  2. `compute_all_nodes()`:      one node per element of the ranges of `Filter_intersections`;
//  3. `compute_all_constraints()`: the intersection segments;
//  4. `compute_polylines()`:      the segments chained into polylines.

// TODO: coplanar configurations, borders, non-manifold features, self-intersections, autorefinement, do_not_modify.
template <class TriangleMesh,
          class VertexPointMap1,
          class VertexPointMap2,
          class Visitor = Default_surface_intersection_visitor<TriangleMesh>,
          class ConcurrencyTag = Sequential_tag>
class Intersection_of_triangle_meshes
{
public:
  using GT = boost::graph_traits<TriangleMesh>;
  using vertex_descriptor = typename GT::vertex_descriptor;
  using halfedge_descriptor = typename GT::halfedge_descriptor;
  using edge_descriptor = typename GT::edge_descriptor;
  using face_descriptor = typename GT::face_descriptor;

  using Point_3 = typename boost::property_traits<VertexPointMap1>::value_type;
  using IK = typename Kernel_traits<Point_3>::Kernel;

  using Filter = Filter_intersections<IK, TriangleMesh, VertexPointMap1, VertexPointMap2, ConcurrencyTag>;
  using Graph = Intersection_graph<TriangleMesh, VertexPointMap1, VertexPointMap2, Exact_predicates_inexact_constructions_kernel, ConcurrencyTag>;
  using Node_id = typename Graph::Node_id;

private:
  const TriangleMesh& m_tm1;
  const TriangleMesh& m_tm2;
  VertexPointMap1 m_vpm1;
  VertexPointMap2 m_vpm2;
  Filter m_filter;
  Graph m_graph;
  Visitor m_visitor;

public:
  Intersection_of_triangle_meshes(const TriangleMesh& tm1, const TriangleMesh& tm2,
                                  const VertexPointMap1& vpm1, const VertexPointMap2& vpm2,
                                  const Visitor& v = Visitor(),
                                  TriangleMesh* const_mesh_ptr = nullptr)
    : m_tm1(tm1), m_tm2(tm2), m_vpm1(vpm1), m_vpm2(vpm2)
    , m_filter(tm1, tm2, m_vpm1, m_vpm2)
    , m_graph(tm1, tm2, vpm1, vpm2)
    , m_visitor(v)
  {
    CGAL_USE(const_mesh_ptr);
  }

  // non-manifold features are not handled yet
  template <class NonManifoldFeatureMap>
  void set_non_manifold_feature_map_1(const NonManifoldFeatureMap&) {}
  template <class NonManifoldFeatureMap>
  void set_non_manifold_feature_map_2(const NonManifoldFeatureMap&) {}

  // `output` receives the polylines as `std::vector<Point_3>` (rounded points) if `build_polylines` is true
  template <class OutputIterator>
  OutputIterator operator()(OutputIterator output,
                            bool throw_on_self_intersection,
                            bool build_polylines)
  {
    CGAL_USE(throw_on_self_intersection); // self-intersections are not detected yet

    m_visitor.start_filtering_intersections();
    filter_intersections();
    m_visitor.end_filtering_intersections();
    compute_all_nodes();
    compute_all_constraints();

    if (build_polylines)
    {
      std::vector<std::vector<Node_id> > polylines;
      compute_polylines_of_nodes(std::back_inserter(polylines));
      for (const std::vector<Node_id>& polyline : polylines)
      {
        m_visitor.start_new_polyline(polyline[0], polyline[1]);
        for (std::size_t k = 2; k < polyline.size(); ++k)
          m_visitor.add_node_to_polyline(polyline[k]);

        std::vector<Point_3> points;
        points.reserve(polyline.size());
        for (Node_id n : polyline) points.push_back(m_graph.point(n));
        *output++ = std::move(points);
      }
    }

    m_visitor.finalize(m_graph, m_tm1, m_tm2, m_vpm1, m_vpm2);
    return output;
  }

  void filter_intersections()
  {
    using AABB_tree_helper_1 = internal::AABB_tree_graph_helper<TriangleMesh, IK, VertexPointMap1>;
    using AABB_tree_helper_2 = internal::AABB_tree_graph_helper<TriangleMesh, IK, VertexPointMap2>;

    const Bbox_3 tm1_bb = bbox(m_tm1, parameters::vertex_point_map(m_vpm1)),
                 tm2_bb = bbox(m_tm2, parameters::vertex_point_map(m_vpm2));
    if (!do_overlap(tm1_bb, tm2_bb))
      return;

    // only faces in the intersection of the two bounding boxes are put in the trees
    const Bbox_3 bb12((std::max)(tm1_bb.xmin(), tm2_bb.xmin()), (std::max)(tm1_bb.ymin(), tm2_bb.ymin()), (std::max)(tm1_bb.zmin(), tm2_bb.zmin()),
                      (std::min)(tm1_bb.xmax(), tm2_bb.xmax()), (std::min)(tm1_bb.ymax(), tm2_bb.ymax()), (std::min)(tm1_bb.zmax(), tm2_bb.zmax()));

    AABB_tree_helper_1 helper_1;
    AABB_tree_helper_2 helper_2;
    typename AABB_tree_helper_1::Tree tree1;
    typename AABB_tree_helper_2::Tree tree2;
#ifdef CGAL_LINKED_WITH_TBB
    if constexpr (ConcurrencyTag::is_parallel)
    {
      tbb::task_group tg;
      tg.run([&]{ helper_1.template build<ConcurrencyTag>(bb12, tree1, m_tm1, m_vpm1); });
                  helper_2.template build<ConcurrencyTag>(bb12, tree2, m_tm2, m_vpm2);
      tg.wait();
    }
    else
#endif
    {
      helper_1.build(bb12, tree1, m_tm1, m_vpm1);
      helper_2.build(bb12, tree2, m_tm2, m_vpm2);
    }

#ifdef CGAL_LINKED_WITH_TBB
    using Face_pair_range = std::conditional_t<ConcurrencyTag::is_parallel,
                                               tbb::concurrent_vector<std::pair<face_descriptor, face_descriptor> >,
                                               std::vector<std::pair<face_descriptor, face_descriptor> > >;
#else
    using Face_pair_range = std::vector<std::pair<face_descriptor, face_descriptor> >;
#endif
    Face_pair_range pairs;
    AABB_trees::all_pairs_of_primitives_with_overlapping_bbox(tree1, tree2, std::back_inserter(pairs),
                                                              parameters::concurrency_tag(ConcurrencyTag()));

    parallel_if_available_for<ConcurrencyTag>(pairs.size(), [&](std::size_t k)
    {
      const auto& [f1, f2] = pairs[k];
      m_filter(f1, f2);
    });
  }

  void compute_all_nodes()
  {
    const Filter& f = m_filter;

    // Count the number of nodes and the offsets
    std::size_t nb_nodes = f.common_vertices.size();
    std::vector<std::size_t> tm1_edge_offset;
    std::vector<std::size_t> tm2_edge_offset;
    tm1_edge_offset.reserve(f.tm1_intersecting_edges.size());
    tm2_edge_offset.reserve(f.tm2_intersecting_edges.size());
    for(std::size_t k = 0; k < f.tm1_intersecting_edges.size(); ++k)
    {
      edge_descriptor e = f.tm1_intersecting_edges[k];
      tm1_edge_offset.push_back(nb_nodes);
      nb_nodes += get(f.tm1_edge_to_tm2_vertices, e)->size() + get(f.tm1_edge_to_tm2_faces, e)->size();
    }
    for(std::size_t k = 0; k < f.tm2_intersecting_edges.size(); ++k)
    {
      edge_descriptor e = f.tm2_intersecting_edges[k];
      tm2_edge_offset.push_back(nb_nodes);
      nb_nodes += get(f.tm2_edge_to_tm1_vertices, e)->size() + get(f.tm2_edge_to_tm1_faces, e)->size();
    }
    std::vector<std::size_t> tm1_face_offset;
    std::vector<std::size_t> tm2_face_offset;
    tm1_face_offset.reserve(f.tm1_faces_with_vertices.size());
    tm2_face_offset.reserve(f.tm2_faces_with_vertices.size());
    for (std::size_t k = 0; k < f.tm1_faces_with_vertices.size(); ++k)
    {
      face_descriptor face = f.tm1_faces_with_vertices[k];
      tm1_face_offset.push_back(nb_nodes);
      nb_nodes += get(f.tm1_face_to_tm2_vertices, face)->size();
    }
    for (std::size_t k = 0; k < f.tm2_faces_with_vertices.size(); ++k)
    {
      face_descriptor face = f.tm2_faces_with_vertices[k];
      tm2_face_offset.push_back(nb_nodes);
      nb_nodes += get(f.tm2_face_to_tm1_vertices, face)->size();
    }

    // EE nodes
    const std::size_t ee_offset = nb_nodes;
    nb_nodes += f.pairs_of_intersecting_edges.size();

    m_graph.resize(nb_nodes);
    m_visitor.start_handling_edge_face_intersections(nb_nodes);

    parallel_if_available_for<ConcurrencyTag>(f.common_vertices.size(), [&](std::size_t k)
    {
      m_graph.set_vertex_vertex_node(k, f.common_vertices[k].first, f.common_vertices[k].second);
    });

    parallel_if_available_for<ConcurrencyTag>(f.tm1_intersecting_edges.size(), [&](std::size_t k)
    {
      edge_descriptor e = f.tm1_intersecting_edges[k];
      Node_id n = tm1_edge_offset[k];
      for (vertex_descriptor v : *get(f.tm1_edge_to_tm2_vertices, e))
        m_graph.set_vertex_edge_node(n++, 1, v, e);
      for (face_descriptor f : *get(f.tm1_edge_to_tm2_faces, e))
        m_graph.set_edge_face_node(n++, 0, e, f);
      CGAL_assertion(k==tm1_edge_offset.size()-1 || n == tm1_edge_offset[k + 1]);
    });

    parallel_if_available_for<ConcurrencyTag>(f.tm2_intersecting_edges.size(), [&](std::size_t k)
    {
      edge_descriptor e = f.tm2_intersecting_edges[k];
      Node_id n = tm2_edge_offset[k];
      for (vertex_descriptor v : *get(f.tm2_edge_to_tm1_vertices, e))
        m_graph.set_vertex_edge_node(n++, 0, v, e);
      for (face_descriptor f : *get(f.tm2_edge_to_tm1_faces, e))
        m_graph.set_edge_face_node(n++, 1, e, f);
      CGAL_assertion(k==tm2_edge_offset.size()-1 || n == tm2_edge_offset[k + 1]);
    });

    parallel_if_available_for<ConcurrencyTag>(f.tm1_faces_with_vertices.size(), [&](std::size_t k)
    {
      face_descriptor fd = f.tm1_faces_with_vertices[k];
      Node_id n = tm1_face_offset[k];
      for (vertex_descriptor v : *get(f.tm1_face_to_tm2_vertices, fd))
        m_graph.set_vertex_face_node(n++, 1, v, fd);
    });

    parallel_if_available_for<ConcurrencyTag>(f.tm2_faces_with_vertices.size(), [&](std::size_t k)
    {
      face_descriptor fd = f.tm2_faces_with_vertices[k];
      Node_id n = tm2_face_offset[k];
      for (vertex_descriptor v : *get(f.tm2_face_to_tm1_vertices, fd))
        m_graph.set_vertex_face_node(n++, 0, v, fd);
    });

    parallel_if_available_for<ConcurrencyTag>(f.pairs_of_intersecting_edges.size(), [&](std::size_t k)
    {
      const auto& [e1, e2] = f.pairs_of_intersecting_edges[k];
      m_graph.set_edge_edge_node(ee_offset + k, e1, e2);
    });
    m_visitor.end_handling_edge_face_intersections();
  }

  void compute_all_constraints()
  {
    const std::vector<face_descriptor> faces = m_graph.all_faces_with_nodes_in_closure(0);
    parallel_if_available_for<ConcurrencyTag>(faces.size(), [&](std::size_t k)
    {
      m_graph.compute_constraints_on_a_face(faces[k]);
    });
  }

  template <class OutputIterator>
  OutputIterator compute_polylines_of_nodes(OutputIterator out) const
  {
    const std::size_t nb_nodes = m_graph.number_of_nodes();
    // visited[n][k]: the constraint between n and its k-th neighbor has been visited
    std::vector<boost::container::small_vector<bool, 2> > visited(nb_nodes);
    for (Node_id n = 0; n < nb_nodes; ++n)
      visited[n].assign(m_graph.degree(n), false);

    auto mark = [&](Node_id a, std::size_t k)
    {
      const Node_id b = m_graph.neighbors(a)[k];
      visited[a][k] = true;
      const auto& nb = m_graph.neighbors(b);
      visited[b][std::find(nb.begin(), nb.end(), a) - nb.begin()] = true;
    };

    // walk along nodes while their degree are 2 (or loop)
    auto walk = [&](Node_id n, std::size_t k)
    {
      std::vector<Node_id> polyline(1, n);
      while (true)
      {
        mark(n, k);
        const Node_id prev = n;
        n = m_graph.neighbors(n)[k];
        polyline.push_back(n);
        if (m_graph.degree(n) != 2) break;
        k = (m_graph.neighbors(n)[0] == prev) ? 1 : 0;
        if (visited[n][k]) break; // closed polyline
      }
      *out++ = std::move(polyline);
    };

    // Start from singularities
    for (Node_id n = 0; n < nb_nodes; ++n)
      if (m_graph.degree(n) != 2)
        for (std::size_t k = 0; k < m_graph.degree(n); ++k)
          if (!visited[n][k]) walk(n, k);
    // Get isolated loops
    for (Node_id n = 0; n < nb_nodes; ++n)
      for (std::size_t k = 0; k < m_graph.degree(n); ++k)
        if (!visited[n][k]) walk(n, k);
    return out;
  }

  // Same as `compute_polylines_of_nodes()`, `out` receives `std::vector<Point_3>` (rounded points).
  template <class OutputIterator>
  OutputIterator compute_polylines(OutputIterator out) const
  {
    std::vector<std::vector<Node_id> > polylines;
    compute_polylines_of_nodes(std::back_inserter(polylines));
    for (const std::vector<Node_id>& polyline : polylines)
    {
      std::vector<Point_3> points;
      points.reserve(polyline.size());
      for (Node_id n : polyline) points.push_back(m_graph.point(n));
      *out++ = std::move(points);
    }
    return out;
  }
};

} } } // CGAL::Polygon_mesh_processing::Corefinement

#endif // CGAL_POLYGON_MESH_PROCESSING_INTERNAL_COREFINEMENT_INTERSECTION_IMPL_H