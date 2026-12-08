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

#include <CGAL/tags.h>

#include <boost/graph/graph_traits.hpp>

#include <array>
#include <tuple>
#include <type_traits>
#include <utility>
#include <vector>

#ifdef CGAL_LINKED_WITH_TBB
#include <tbb/concurrent_vector.h>
#include <tbb/enumerable_thread_specific.h>
#endif

namespace CGAL {
namespace Polygon_mesh_processing {
namespace Corefinement {

// For each pair of faces (f1, f2) whose bounding boxes overlap, `operator()` classifies
// every intersection of f1 and f2 according to its topological nature, and records it
// exactly once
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

  struct Records
  {
    std::vector<std::pair<vertex_descriptor, vertex_descriptor> > vertex_vertex;
    std::vector<std::tuple<int, vertex_descriptor, edge_descriptor> > vertex_edge;
    std::vector<std::tuple<int, vertex_descriptor, face_descriptor> > vertex_face;
    std::vector<std::pair<edge_descriptor, edge_descriptor> > edge_edge;
    std::vector<std::tuple<int, edge_descriptor, face_descriptor> > edge_face;

    std::size_t size() const
    {
      return vertex_vertex.size() + vertex_edge.size() + vertex_face.size() + edge_edge.size() + edge_face.size();
    }
  };

#ifdef CGAL_LINKED_WITH_TBB
  template <class T>
  using Range = std::conditional_t< Concurrency_tag::is_parallel,
                                    tbb::concurrent_vector<T>,
                                    std::vector<T> >;
  using Thread_records = std::conditional_t< Concurrency_tag::is_parallel,
                                             tbb::enumerable_thread_specific<Records>,
                                             std::array<Records, 1> >;
#else
  template <class T>
  using Range = std::vector<T>;
  using Thread_records = std::array<Records, 1>;
#endif

  // coplanar configurations (not handled yet)
  Range<std::pair<face_descriptor, face_descriptor> > coplanar_faces;

  // one `Records` per thread, iterable
  Thread_records records;

  Filter_intersections(const TriangleMesh& tm1, const TriangleMesh& tm2,
                       const VertexPointMap1& vpm1, const VertexPointMap2& vpm2)
    : tm1(tm1), tm2(tm2), vpm1(vpm1), vpm2(vpm2)
  {}

  Records& local_records()
  {
#ifdef CGAL_LINKED_WITH_TBB
    if constexpr (Concurrency_tag::is_parallel)
      return records.local();
    else
#endif
      return records[0];
  }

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
                              Orientation abcp, Orientation abcq,
                              Records& r)
  {
    auto orientations_with_common_edge = GeomTraits().orientations_with_common_edge_3_object();

    const TriangleMesh& tm_h = h_is_from_tm1 ? tm1 : tm2;
    const TriangleMesh& tm_f = h_is_from_tm1 ? tm2 : tm1;

    const int ih = h_is_from_tm1 ? 0 : 1;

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
          r.vertex_face.emplace_back(ih, v, f);
      };

      if (is_src_coplanar)
        vertex_face_intersection(source(h, tm_h), f);
      else if (is_tgt_coplanar)
        vertex_face_intersection(target(h, tm_h), f);
      else
        r.edge_face.emplace_back(ih, edge(h, tm_h), f);
    }
    else if (nb_coplanar == 1)
    {
      auto vertex_edge_intersection = [&](vertex_descriptor v, halfedge_descriptor h2)
      {
        if(vertex_unicity(v, h, tm_h) && edge_unicity(h2, tm_f))
          r.vertex_edge.emplace_back(ih, v, edge(h2, tm_f));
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
        r.edge_edge.emplace_back(edge(h, tm1), edge(h2, tm2));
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
          r.vertex_vertex.emplace_back(v1, v2);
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

    auto orientations_with_common_triangles = GeomTraits().orientation_3_object();
    const std::array<Orientation, 3> ori1 = orientations_with_common_triangles(tr2[0], tr2[1], tr2[2], tr1[0], tr1[1], tr1[2]);
    if (ori1[0] == COPLANAR && ori1[1] == COPLANAR && ori1[2] == COPLANAR)
    {
      // Test if they intersect in the coplanar case.
      std::cout << "Coplanar faces detected: " << f1 << " and " << f2 << std::endl;
      exit(1);
      coplanar_faces.emplace_back(f1, f2);
      return; // No further processing needed for coplanar faces?
    }

    Records& r = local_records();

    // Test edges of f1.
    halfedge_descriptor h = halfedge(f1, tm1);
    for (int i = 0; i < 3; ++i)
    {
      if (edge_unicity(h, tm1))
        edge_face_intersection(tr1[i], tr1[(i+1)%3],
                               tr2[0], tr2[1], tr2[2],
                               h, f2, true,
                               ori1[i], ori1[(i+1)%3], r);
      h = next(h, tm1);
    }

    const std::array<Orientation, 3> ori2 = orientations_with_common_triangles(tr1[0], tr1[1], tr1[2], tr2[0], tr2[1], tr2[2]);
    // Test edges of f2.
    h = halfedge(f2, tm2);
    for (int i = 0; i < 3; ++i)
    {
      if (edge_unicity(h, tm2))
        edge_face_intersection(tr2[i], tr2[(i+1)%3],
                               tr1[0], tr1[1], tr1[2],
                               h, f1, false,
                               ori2[i], ori2[(i+1)%3], r);
      h = next(h, tm2);
    }
  }

  void operator()(const std::pair<face_descriptor, face_descriptor>& fp)
  {
    operator()(fp.first, fp.second);
  }
};

} } } // CGAL::Polygon_mesh_processing::Corefinement

#endif // CGAL_POLYGON_MESH_PROCESSING_INTERNAL_COREFINEMENT_FILTER_INTERSECTIONS_H
