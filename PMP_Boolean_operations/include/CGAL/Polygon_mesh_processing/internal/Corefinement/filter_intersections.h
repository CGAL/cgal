// Copyright (c) 2026 GeometryFactory (France).
// All rights reserved.
//
// This file is part of CGAL (www.cgal.org).
//
// $URL$
// $Id$
// SPDX-License-Identifier: GPL-3.0-or-later OR LicenseRef-Commercial
//
// Author(s)     : Léo Valque

#ifndef CGAL_POLYGON_MESH_PROCESSING_INTERNAL_COREFINEMENT_FILTER_INTERSECTIONS_H
#define CGAL_POLYGON_MESH_PROCESSING_INTERNAL_COREFINEMENT_FILTER_INTERSECTIONS_H

#include <CGAL/license/Polygon_mesh_processing/corefinement.h>

#include <CGAL/property_map.h>
#include <boost/graph/graph_traits.hpp>

namespace CGAL {
namespace Polygon_mesh_processing {
namespace Corefinement {

template <class GeomTraits,
          class TriangleMesh,
          class VertexPointMap1,
          class VertexPointMap2,
          class Concurrency_tag = CGAL::Sequential_tag>
struct Filter_intersections
{
  using GT = boost::graph_traits<TriangleMesh>;
  using face_descriptor = typename GT::face_descriptor;
  using halfedge_descriptor = typename GT::halfedge_descriptor;
  using vertex_descriptor = typename GT::vertex_descriptor;
  using edge_descriptor = typename GT::edge_descriptor;

  using Point = typename GeomTraits::Point_3;

  const TriangleMesh& tm1;
  const TriangleMesh& tm2;
  const VertexPointMap1& vpm1;
  const VertexPointMap2& vpm2;

#ifdef CGAL_LINKED_WITH_TBB
  constexpr static std::size_t NUM_MUTEXES = 2048;
  std::array<std::mutex, NUM_MUTEXES> mutexes;

  using Vertex_pair_range = std::conditional_t< Concurrency_tag::is_parallel,
                              tbb::concurrent_vector<std::pair<vertex_descriptor, vertex_descriptor>>,
                              std::vector<std::pair<vertex_descriptor, vertex_descriptor>>>;
  using Faces_pair_range = std::conditional_t< Concurrency_tag::is_parallel,
                              tbb::concurrent_vector<std::pair<face_descriptor, face_descriptor>>,
                              std::vector<std::pair<face_descriptor, face_descriptor>>>;
  using Edges_pair_range = std::conditional_t< Concurrency_tag::is_parallel,
                              tbb::concurrent_vector<std::pair<edge_descriptor, edge_descriptor>>,
                              std::vector<std::pair<edge_descriptor, edge_descriptor>>>;
  using Edge_range = std::conditional_t< Concurrency_tag::is_parallel,
                              tbb::concurrent_vector<edge_descriptor>,
                              std::vector<edge_descriptor>>;
#else
  using Vertex_pair_range = std::vector<std::pair<vertex_descriptor, vertex_descriptor>>;
  using Faces_pair_range = std::vector<std::pair<face_descriptor, face_descriptor>>;
  using Edges_pair_range = std::vector<std::pair<edge_descriptor, edge_descriptor>>;
  using Edge_range = std::vector<edge_descriptor>;
#endif

  using Face_range = std::vector<face_descriptor>;
  using Edge_face_range_ptr_tag = typename CGAL::dynamic_edge_property_t< std::unique_ptr<Face_range> >;
  using Edge_to_faces = typename boost::property_map<TriangleMesh, Edge_face_range_ptr_tag>::const_type;

  using Vertex_range = std::vector<vertex_descriptor>;
  using Edge_vertex_range_ptr_tag = typename CGAL::dynamic_edge_property_t< std::unique_ptr<Vertex_range> >;
  using Edge_to_vertices = typename boost::property_map<TriangleMesh, Edge_vertex_range_ptr_tag>::const_type;

  using Face_vertex_range_ptr_tag = typename CGAL::dynamic_face_property_t< std::unique_ptr<Vertex_range> >;
  using Face_to_vertices = typename boost::property_map<TriangleMesh, Face_vertex_range_ptr_tag>::const_type;

  Faces_pair_range coplanar_faces;
  Edges_pair_range pairs_of_intersecting_edges;
  Vertex_pair_range common_vertices;

  Edge_to_faces tm1_edge_to_tm2_faces;
  Edge_to_faces tm2_edge_to_tm1_faces;

  Edge_to_vertices tm1_edge_to_tm2_vertices;
  Edge_to_vertices tm2_edge_to_tm1_vertices;

  Face_to_vertices tm1_face_to_tm2_vertices;
  Face_to_vertices tm2_face_to_tm1_vertices;

  Edge_range tm1_intersecting_edges;
  Edge_range tm2_intersecting_edges;

  Filter_intersections(const TriangleMesh& tm1, const TriangleMesh& tm2,
                       const VertexPointMap1& vpm1, const VertexPointMap2& vpm2)
    : tm1(tm1), tm2(tm2), vpm1(vpm1), vpm2(vpm2),
      tm1_edge_to_tm2_faces(get(Edge_face_range_ptr_tag(), tm1)),
      tm2_edge_to_tm1_faces(get(Edge_face_range_ptr_tag(), tm2)),
      tm1_edge_to_tm2_vertices(get(Edge_vertex_range_ptr_tag(), tm1)),
      tm2_edge_to_tm1_vertices(get(Edge_vertex_range_ptr_tag(), tm2)),
      tm1_face_to_tm2_vertices(get(Face_vertex_range_ptr_tag(), tm1)),
      tm2_face_to_tm1_vertices(get(Face_vertex_range_ptr_tag(), tm2))
  {}

  // Functions used to process a pair vertex/edge, vertex/face or edge/edge only once.
  static bool vertex_unicity(vertex_descriptor v, halfedge_descriptor h, const TriangleMesh& tm)
  {
    return halfedge(v, tm) == h || halfedge(v, tm) == opposite(h, tm);
  }

  static bool edge_unicity(halfedge_descriptor h, const TriangleMesh& tm)
  {
    return h < opposite(h, tm) || is_border_edge(h, tm);
  }

  void edge_face_intersection(const Point& p, const Point& q, // segment
                              const Point& a, const Point& b, const Point& c, // Triangle
                              halfedge_descriptor h, face_descriptor f,
                              bool h_is_from_tm1,
                              Orientation abcp, Orientation abcq)
  {
    auto orientation = GeomTraits().orientation_3_object();
    auto orientations_with_common_edge = GeomTraits().orientations_with_common_edge_3_object();

    const TriangleMesh& tm_h = h_is_from_tm1 ? tm1 : tm2;
    const TriangleMesh& tm_f = h_is_from_tm1 ? tm2 : tm1;

    auto& tmh_to_tmf = h_is_from_tm1 ? tm1_edge_to_tm2_faces : tm2_edge_to_tm1_faces;
    auto& tmh_to_tmf_vertices = h_is_from_tm1 ? tm1_edge_to_tm2_vertices : tm2_edge_to_tm1_vertices;
    auto& tmf_to_tmh_vertices = h_is_from_tm1 ? tm2_face_to_tm1_vertices : tm1_face_to_tm2_vertices;
    auto& tmh_intersecting_edges = h_is_from_tm1 ? tm1_intersecting_edges : tm2_intersecting_edges;

    auto insert_f_on_edge = [&](edge_descriptor e, face_descriptor f)
    {
#ifdef CGAL_LINKED_WITH_TBB
      CGAL_SCOPED_LOCK(mutexes[e % NUM_MUTEXES]);
#endif
      auto& faces_ptr = get(tmh_to_tmf, e);
      if(!faces_ptr)
      {
        auto& vertices_ptr = get(tmh_to_tmf_vertices, e);
        CGAL_assertion(!vertices_ptr);
        faces_ptr = std::make_unique<Face_range>();
        vertices_ptr = std::make_unique<Vertex_range>();
        tmh_intersecting_edges.push_back(e);
      }
      faces_ptr->push_back(f);
    };

    auto insert_v_on_edge = [&](edge_descriptor e, vertex_descriptor v)
    {
#ifdef CGAL_LINKED_WITH_TBB
      CGAL_SCOPED_LOCK(mutexes[e % NUM_MUTEXES]);
#endif
      auto& vertices_ptr = get(tmh_to_tmf_vertices, e);
      if(!vertices_ptr)
      {
        auto& faces_ptr = get(tmh_to_tmf, e);
        CGAL_assertion(!faces_ptr);
        faces_ptr = std::make_unique<Face_range>();
        vertices_ptr = std::make_unique<Vertex_range>();
        tmh_intersecting_edges.push_back(e);
      }
      vertices_ptr->push_back(v);
    };

    auto insert_on_face = [&](face_descriptor f, vertex_descriptor v)
    {
#ifdef CGAL_LINKED_WITH_TBB
      CGAL_SCOPED_LOCK(mutexes[f % NUM_MUTEXES]);
#endif
      auto& range_ptr = get(tmf_to_tmh_vertices, f);
      if(!range_ptr)
        range_ptr = std::make_unique<Vertex_range>();
      range_ptr->push_back(v);
    };

    bool is_src_coplanar = (abcp == COPLANAR);
    bool is_tgt_coplanar = (abcq == COPLANAR);

    if (is_src_coplanar && is_tgt_coplanar)
    {
      if (::CGAL::Intersections::internal::do_intersect_coplanar(a, b, c, p, q, GeomTraits()))
      {
        std::cout << "TODO Coplanar edge/face not implemented yet" << std::endl;
        exit(1);
      }
      return;
    }

    // No intersection.
    if (abcp == abcq) return;

    auto [ab, bc, ca] = orientations_with_common_edge(p, q, a, b, c);

    bool cut_in_clockwise = (abcp == POSITIVE || (abcp == COPLANAR && abcq == NEGATIVE));
    if (( cut_in_clockwise && (ab == POSITIVE || bc == POSITIVE || ca == POSITIVE)) ||
        (!cut_in_clockwise && (ab == NEGATIVE || bc == NEGATIVE || ca == NEGATIVE)))
    {
      // No intersection.
        return;
    }

    int nb_coplanar = (ab == COPLANAR ? 1 : 0)
                    + (bc == COPLANAR ? 1 : 0)
                    + (ca == COPLANAR ? 1 : 0);

    if (nb_coplanar == 0)
    {
      auto vertex_face_intersection = [&](vertex_descriptor v, face_descriptor f)
      {
        if (vertex_unicity(v, h, tm_h))
          insert_on_face(f, v);
      };

      if (is_src_coplanar)
        vertex_face_intersection(source(h, tm_h), f);
      else if (is_tgt_coplanar)
        vertex_face_intersection(target(h, tm_h), f);
      else
        insert_f_on_edge(edge(h, tm_h), f);
    }
    else if (nb_coplanar == 1)
    {
      auto vertex_edge_intersection = [&](vertex_descriptor v, halfedge_descriptor h2)
      {
        if(vertex_unicity(v, h, tm_h))
          insert_v_on_edge(edge(h2, tm_h), v);
      };

      halfedge_descriptor h2 = halfedge(f, tm_f);

      if (bc == COPLANAR)
        h2 = next(h2, tm_f);
      else if (ca == COPLANAR)
        h2 = next(next(h2, tm_f), tm_f);

      if (is_src_coplanar)
        vertex_edge_intersection(source(h, tm_h), h2);
      else if (is_tgt_coplanar)
        vertex_edge_intersection(target(h, tm_h), h2);

      // All edge-edge cases are caught in the tm1_edge -> tm2_face branch.
      if (h_is_from_tm1 && edge_unicity(h2, tm2))
      {
        pairs_of_intersecting_edges.emplace_back(edge(h, tm1), edge(h2, tm2));
        if(!get(tm1_edge_to_tm2_faces, edge(h, tm1)))
        {
          put(tm1_edge_to_tm2_faces, edge(h, tm1), std::move(std::make_unique<Face_range>()));
          put(tm1_edge_to_tm2_vertices, edge(h, tm1), std::move(std::make_unique<Vertex_range>()));
          tm1_intersecting_edges.push_back(edge(h, tm1));
        }
        if(!get(tm2_edge_to_tm1_faces, edge(h2, tm2)))
        {
          put(tm2_edge_to_tm1_faces, edge(h2, tm2), std::move(std::make_unique<Face_range>()));
          put(tm2_edge_to_tm1_vertices, edge(h2, tm2), std::move(std::make_unique<Vertex_range>()));
          tm2_intersecting_edges.push_back(edge(h2, tm2));
        }
      }
    }
    else
    {
      CGAL_assertion(nb_coplanar == 2);

      // A vertex on an edge, all caught in the tm1_edge -> tm2_face branch.
      if (!h_is_from_tm1) return;

      if (is_src_coplanar || is_tgt_coplanar)
      {
        vertex_descriptor v1 = is_src_coplanar ? source(h, tm1) : target(h, tm1);

        halfedge_descriptor h2 = halfedge(f, tm_f);
        vertex_descriptor v2 = target(h2, tm2);
        if (bc != COPLANAR)
        {
          h2 = prev(h2, tm2);
          v2 = target(h2, tm2);
        }
        else if (ab != COPLANAR)
        {
          h2 = next(h2, tm2);
          v2 = target(h2, tm2);
        }

        if (vertex_unicity(v1, h, tm1) && vertex_unicity(v2, h2, tm2))
          common_vertices.emplace_back(v1, v2);
      }
    }
  }

  // Degenerate faces are already handled
  void operator()(face_descriptor f1, face_descriptor f2)
  {
    // This callback is invoked when the bounding boxes of two faces are found to intersect.
    const std::array<const Point, 3> tr1{{
      get(vpm1, source(halfedge(f1, tm1), tm1)),
      get(vpm1, target(halfedge(f1, tm1), tm1)),
      get(vpm1, target(next(halfedge(f1, tm1), tm1), tm1))
    }};

    const std::array<const Point, 3> tr2{{
      get(vpm2, source(halfedge(f2, tm2), tm2)),
      get(vpm2, target(halfedge(f2, tm2), tm2)),
      get(vpm2, target(next(halfedge(f2, tm2), tm2), tm2))
    }};

    auto orientation = GeomTraits().orientation_3_object();
    const std::array<Orientation, 3> ori1 = orientation(tr2[0], tr2[1], tr2[2], tr1[0], tr1[1], tr1[2]);
    if (ori1[0] == COPLANAR && ori1[1] == COPLANAR && ori1[2] == COPLANAR)
    {
      // Test if they intersect in the coplanar case.
      std::cout << "Coplanar faces detected: " << f1 << " and " << f2 << std::endl;
      exit(1);
      coplanar_faces.emplace_back(f1, f2);
      return; // No further processing needed for coplanar faces?
    }

    // Test edges of f1.
    halfedge_descriptor h = halfedge(f1, tm1);
    for (int i = 0; i < 3; ++i)
    {
      if (edge_unicity(h, tm1))
        edge_face_intersection(tr1[i], tr1[(i+1)%3],
                               tr2[0], tr2[1], tr2[2],
                               h, f2, true,
                               ori1[i], ori1[(i+1)%3]);
      h = next(h, tm1);
    }

    const std::array<Orientation, 3> ori2 = orientation(tr1[0], tr1[1], tr1[2], tr2[0], tr2[1], tr2[2]);
    // Test edges of f2.
    h = halfedge(f2, tm2);
    for (int i = 0; i < 3; ++i)
    {
      if (edge_unicity(h, tm2))
        edge_face_intersection(tr2[i], tr2[(i+1)%3],
                               tr1[0], tr1[1], tr1[2],
                               h, f1, false,
                               ori2[i], ori2[(i+1)%3]);
      h = next(h, tm2);
    }
  }
};

} } } // CGAL::Polygon_mesh_processing::Corefinement

#endif // CGAL_POLYGON_MESH_PROCESSING_INTERNAL_COREFINEMENT_INTERSECTION_CALLBACK_H