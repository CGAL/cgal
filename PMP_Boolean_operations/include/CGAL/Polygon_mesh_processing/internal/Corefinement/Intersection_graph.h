// Copyright (c) 2026 GeometryFactory (France).
// All rights reserved.
//
// This file is part of CGAL (www.cgal.org).
//
// $URL$
// $Id$
// SPDX-License-Identifier: GPL-3.0-or-later OR LicenseRef-Commercial
//
//
// Author(s)     : Léo Valque

#ifndef CGAL_POLYGON_MESH_PROCESSING_INTERNAL_COREFINEMENT_INTERSECTION_GRAPH_H
#define CGAL_POLYGON_MESH_PROCESSING_INTERNAL_COREFINEMENT_INTERSECTION_GRAPH_H

#include <CGAL/license/Polygon_mesh_processing/corefinement.h>

#include <CGAL/Exact_predicates_exact_constructions_kernel.h>
#include <CGAL/Cartesian_converter.h>
#include <CGAL/Kernel_traits.h>
#include <CGAL/Iterator_range.h>
#include <CGAL/Dynamic_property_map.h>
#include <CGAL/boost/graph/iterator.h>
#include <CGAL/boost/graph/helpers.h>
#include <CGAL/tags.h>

#include <boost/graph/graph_traits.hpp>
#include <boost/container/small_vector.hpp>

#include <algorithm>
#include <array>
#include <limits>
#include <memory>
#include <type_traits>
#include <utility>
#include <vector>

#ifdef CGAL_LINKED_WITH_TBB
#include <CGAL/mutex.h>
#include <tbb/concurrent_vector.h>
#endif

namespace CGAL {
namespace Polygon_mesh_processing {
namespace Corefinement {

// The intersection graph of triangle meshes:
//
// Meshes are indexed by 0 (tm1) and 1 (tm2). (TODO more than two meshes)
// The incidence maps are features of the input meshes incident to nodes
//
template <class TriangleMesh,
          class VertexPointMap1,
          class VertexPointMap2,
          class ExactKernel = Exact_predicates_exact_constructions_kernel, // TODO custom kernel for iterate cases
          class ConcurrencyTag = Sequential_tag>
class Intersection_graph
{
public:
  using GT = boost::graph_traits<TriangleMesh>;
  using vertex_descriptor = typename GT::vertex_descriptor;
  using halfedge_descriptor = typename GT::halfedge_descriptor;
  using edge_descriptor = typename GT::edge_descriptor;
  using face_descriptor = typename GT::face_descriptor;

  using Point_3 = typename boost::property_traits<VertexPointMap1>::value_type;
  using IK = typename Kernel_traits<Point_3>::Kernel;
  using EK = ExactKernel;
  using EPoint_3 = typename EK::Point_3;

  using Node_id = std::size_t;
  using Neighbors = boost::container::small_vector<Node_id, 2>;

  static_assert(std::is_same_v<Point_3, typename boost::property_traits<VertexPointMap2>::value_type>);

  static constexpr Node_id NO_NODE = (std::numeric_limits<Node_id>::max)();

  // The lowest-dimensional simplex of a mesh containing a node:
  // dim 0: target(h), dim 1: edge(h), dim 2: face(h).
  struct Simplex
  {
    halfedge_descriptor h;
    int dim;
  };

private:
#ifdef CGAL_LINKED_WITH_TBB
  template <class T>
  using Range = std::conditional_t<ConcurrencyTag::is_parallel, tbb::concurrent_vector<T>, std::vector<T> >;
  constexpr static std::size_t NUM_MUTEXES = 2048;
  std::array<CGAL_MUTEX, NUM_MUTEXES> mutexes;
#else
  template <class T>
  using Range = std::vector<T>;
#endif

  using Node_ids = std::vector<Node_id>;
  using Vertex_to_node_map = typename boost::property_map<TriangleMesh, CGAL::dynamic_vertex_property_t<Node_id> >::const_type;
  using Edge_to_nodes_map = typename boost::property_map<TriangleMesh, CGAL::dynamic_edge_property_t<std::unique_ptr<Node_ids> > >::const_type;
  using Face_to_nodes_map = typename boost::property_map<TriangleMesh, CGAL::dynamic_face_property_t<std::unique_ptr<Node_ids> > >::const_type;

  // simplex -> nodes, for one mesh
  struct Incidences
  {
    Vertex_to_node_map vertex_node;  // NO_NODE if no node
    Edge_to_nodes_map edge_nodes;    // nodes inside the edge, null if none
    Face_to_nodes_map face_nodes;    // nodes inside the face, null if none
    Range<edge_descriptor> edges; // edges with a non-null list
    Range<face_descriptor> faces; // faces with a non-null list

    explicit Incidences(const TriangleMesh& tm)
      : vertex_node(get(CGAL::dynamic_vertex_property_t<Node_id>(), tm, NO_NODE))
      , edge_nodes(get(CGAL::dynamic_edge_property_t<std::unique_ptr<Node_ids> >(), tm))
      , face_nodes(get(CGAL::dynamic_face_property_t<std::unique_ptr<Node_ids> >(), tm))
    {}
  };

  const TriangleMesh& m_tm1;
  const TriangleMesh& m_tm2;
  VertexPointMap1 m_vpm1;
  VertexPointMap2 m_vpm2;

  // per node
  std::vector<EPoint_3> m_points;
  std::vector<std::array<Simplex, 2> > m_supports;
  std::array<Incidences, 2> m_incidences;

  // constraints: neighbors of each node
  std::vector<Neighbors> m_adjacency;

public:
  Intersection_graph(const TriangleMesh& tm1, const TriangleMesh& tm2,
                     const VertexPointMap1& vpm1, const VertexPointMap2& vpm2)
    : m_tm1(tm1), m_tm2(tm2), m_vpm1(vpm1), m_vpm2(vpm2)
    , m_incidences{{Incidences(tm1), Incidences(tm2)}}
  {}

  const TriangleMesh& mesh(int i) const { return i == 0 ? m_tm1 : m_tm2; }

  EPoint_3 to_exact(const Point_3& p) const { return Cartesian_converter<IK, EK>()(p); }
  Point_3 from_exact(const EPoint_3& p) const { return Cartesian_converter<EK, IK>()(p); }

  EPoint_3 exact_input_point(int i, vertex_descriptor v) const { return i == 0 ? to_exact(get(m_vpm1, v)) : to_exact(get(m_vpm2, v)); }

  std::size_t number_of_nodes() const { return m_points.size(); }
  const EPoint_3& exact_point(Node_id n) const { return m_points[n]; }
  Point_3 point(Node_id n) const { return from_exact(m_points[n]); }
  const Simplex& support(Node_id n, int i) const { return m_supports[n][i]; }

  using Exact_kernel = EK;
  std::size_t size() const { return m_points.size(); }
  const EPoint_3& exact_node(Node_id n) const { return m_points[n]; }

  // node at the vertex v of mesh i, NO_NODE if none
  Node_id node_of_vertex(int i, vertex_descriptor v) const { return get(m_incidences[i].vertex_node, v); }

  // nodes in the interior of the edge e / face f of mesh i (unsorted)
  const Node_ids& nodes_on_edge(int i, edge_descriptor e) const
  {
    const std::unique_ptr<Node_ids>& ids = get(m_incidences[i].edge_nodes, e);
    return ids ? *ids : no_nodes();
  }

  const Node_ids& nodes_in_face(int i, face_descriptor f) const
  {
    const std::unique_ptr<Node_ids>& ids = get(m_incidences[i].face_nodes, f);
    return ids ? *ids : no_nodes();
  }

private:
  static const Node_ids& no_nodes()
  {
    static const Node_ids empty;
    return empty;
  }

public:

  const Range<edge_descriptor>& edges_with_nodes(int i) const { return m_incidences[i].edges; }
  const Range<face_descriptor>& faces_with_nodes(int i) const { return m_incidences[i].faces; }

  // constraints
  const Neighbors& neighbors(Node_id n) const { return m_adjacency[n]; }
  std::size_t degree(Node_id n) const { return m_adjacency[n].size(); }
  std::size_t number_of_constraints() const
  {
    std::size_t nb = 0;
    for (const Neighbors& nbs : m_adjacency) nb += nbs.size();
    return nb / 2;
  }

  Simplex vertex_simplex(int i, vertex_descriptor v) const { return {halfedge(v, mesh(i)), 0}; }
  Simplex edge_simplex(int i, edge_descriptor e) const { return {halfedge(e, mesh(i)), 1}; }
  Simplex face_simplex(int i, face_descriptor f) const { return {halfedge(f, mesh(i)), 2}; }

  // faces of mesh i having at least one node in their closure
  std::vector<face_descriptor> all_faces_with_nodes_in_closure(int i) const
  {
    const Incidences& incidences = m_incidences[i];
    const TriangleMesh& tm = mesh(i);

    auto face_tags = get(CGAL::dynamic_face_property_t<bool>(), tm, false);
    std::vector<face_descriptor> res;
    auto add_face = [&](face_descriptor f)
    {
      if (!get(face_tags, f))
      {
        put(face_tags, f, true);
        res.push_back(f);
      }
    };

    for (face_descriptor f : incidences.faces)
    {
      put(face_tags, f, true);
      res.push_back(f);
    }
    for (edge_descriptor e : incidences.edges)
    {
      halfedge_descriptor h = halfedge(e, tm);
      if (!is_border(h, tm))
        add_face(face(h, tm));
      if (!is_border(opposite(h, tm), tm))
        add_face(face(opposite(h, tm), tm));
    }

    // TODO for now, faces are triangle so constraint imply a node on an edge or inside the face
    // for (Node_id n = 0; n < m_points.size(); ++n)
    //   if (m_supports[n][i].dim == 0)
    //     for (halfedge_descriptor h : halfedges_around_target(m_supports[n][i].h, tm))
    //       if (!is_border(h, tm))
    //         add_face(face(h, tm));
    return res;
  }

  void resize(std::size_t nb_nodes)
  {
    m_points.resize(nb_nodes);
    m_supports.resize(nb_nodes);
    m_adjacency.resize(nb_nodes);
  }

private:
  // Append n to the list of the edge e / face f of mesh i.
  void add_node_on_edge(Node_id n, int i, edge_descriptor e)
  {
    Incidences& inc = m_incidences[i];
#ifdef CGAL_LINKED_WITH_TBB
    CGAL_SCOPED_LOCK(mutexes[static_cast<std::size_t>(e) % NUM_MUTEXES]);
#endif
    std::unique_ptr<Node_ids>& ids = get(inc.edge_nodes, e);
    if (!ids)
    {
      ids = std::make_unique<Node_ids>();
      inc.edges.push_back(e);
    }
    ids->push_back(n);
  }

  void add_node_in_face(Node_id n, int i, face_descriptor f)
  {
    Incidences& inc = m_incidences[i];
#ifdef CGAL_LINKED_WITH_TBB
    CGAL_SCOPED_LOCK(mutexes[static_cast<std::size_t>(f) % NUM_MUTEXES]);
#endif
    std::unique_ptr<Node_ids>& ids = get(inc.face_nodes, f);
    if (!ids)
    {
      ids = std::make_unique<Node_ids>();
      inc.faces.push_back(f);
    }
    ids->push_back(n);
  }

  // Intersection of the line through the edge `he` of mesh `ie` with the plane of the face `hf` of the other mesh.
  EPoint_3 edge_face_point(int ie, halfedge_descriptor he, halfedge_descriptor hf) const
  {
    const int jf = 1 - ie;
    const TriangleMesh& tme = mesh(ie);
    const TriangleMesh& tmf = mesh(jf);
    return typename EK::Construct_plane_line_intersection_point_3()(
      exact_input_point(jf, source(hf, tmf)),
      exact_input_point(jf, target(hf, tmf)),
      exact_input_point(jf, target(next(hf, tmf), tmf)),
      exact_input_point(ie, source(he, tme)),
      exact_input_point(ie, target(he, tme)));
  }

public:
  // v1 == v2
  void set_vertex_vertex_node(Node_id n, vertex_descriptor v1, vertex_descriptor v2)
  {
    m_points[n] = to_exact(get(m_vpm1, v1));
    m_supports[n] = {{vertex_simplex(0, v1), vertex_simplex(1, v2)}};
    put(m_incidences[0].vertex_node, v1, n);
    put(m_incidences[1].vertex_node, v2, n);
  }

  // the vertex v of mesh iv is inside the edge e of the other mesh
  void set_vertex_edge_node(Node_id n, int iv, vertex_descriptor v, edge_descriptor e)
  {
    const int ie = 1 - iv;
    m_points[n] = exact_input_point(iv, v);
    m_supports[n][iv] = vertex_simplex(iv, v);
    m_supports[n][ie] = edge_simplex(ie, e);
    put(m_incidences[iv].vertex_node, v, n);
    add_node_on_edge(n, ie, e);
  }

  // the vertex v of mesh iv is inside the face f of the other mesh
  void set_vertex_face_node(Node_id n, int iv, vertex_descriptor v, face_descriptor f)
  {
    const int jf = 1 - iv;
    m_points[n] = exact_input_point(iv, v);
    m_supports[n][iv] = vertex_simplex(iv, v);
    m_supports[n][jf] = face_simplex(jf, f);
    put(m_incidences[iv].vertex_node, v, n);
    add_node_in_face(n, jf, f);
  }

  // the edge e1 of tm1 crosses the edge e2 of tm2 (interiors)
  void set_edge_edge_node(Node_id n, edge_descriptor e1, edge_descriptor e2)
  {
    // intersection of the line of e1 with the plane of a face incident to e2 not containing e1
    halfedge_descriptor h1 = halfedge(e1, m_tm1);
    halfedge_descriptor h2 = halfedge(e2, m_tm2);
    m_points[n] = edge_face_point(0, h1, h2);
    m_supports[n] = {{edge_simplex(0, e1), edge_simplex(1, e2)}};
    add_node_on_edge(n, 0, e1);
    add_node_on_edge(n, 1, e2);
  }

  // the edge e of mesh ie crosses the interior of the face f of the other mesh
  void set_edge_face_node(Node_id n, int ie, edge_descriptor e, face_descriptor f)
  {
    const int jf = 1 - ie;
    m_points[n] = edge_face_point(ie, halfedge(e, mesh(ie)), halfedge(f, mesh(jf)));
    m_supports[n][ie] = edge_simplex(ie, e);
    m_supports[n][jf] = face_simplex(jf, f);
    add_node_on_edge(n, ie, e);
    add_node_in_face(n, jf, f);
  }

public:
  // Compute the adjacency constraints for all nodes in the closure of a face f1 of tm1
  void compute_constraints_on_a_face(face_descriptor f1)
  {
    auto add_neighbor=[this](Node_id a, Node_id b)
    {
#ifdef CGAL_LINKED_WITH_TBB
      CGAL_SCOPED_LOCK(mutexes[a % NUM_MUTEXES]);
#endif
      m_adjacency[a].push_back(b);
    };

    std::vector<std::pair<face_descriptor, Node_id> > pairs;
    auto adjacent_faces = [&](Node_id n, const Simplex& s)
    {
      switch(s.dim)
      {
        case 0:
          // All faces incident to the vertex s.h in tm2
          for (halfedge_descriptor h : halfedges_around_target(s.h, m_tm2))
            if (!is_border(h, m_tm2)) pairs.emplace_back(face(h, m_tm2), n);
          break;
        case 1:
          // The two faces incident to the edge s.h in tm2
          if (!is_border(s.h, m_tm2)) pairs.emplace_back(face(s.h, m_tm2), n);
          if (!is_border(opposite(s.h, m_tm2), m_tm2)) pairs.emplace_back(face(opposite(s.h, m_tm2), m_tm2), n);
          break;
        default:
          pairs.emplace_back(face(s.h, m_tm2), n);
      }
    };

    // Get all nodes in the closure of the face f1 and their adjacent faces in tm2
    for (Node_id n : nodes_in_face(0, f1))
      adjacent_faces(n, m_supports[n][1]);
    for (halfedge_descriptor h : halfedges_around_face(halfedge(f1, m_tm1), m_tm1))
    {
      for (Node_id n : nodes_on_edge(0, edge(h, m_tm1)))
        adjacent_faces(n, m_supports[n][1]);
      Node_id n = node_of_vertex(0, target(h, m_tm1));
      if (n != NO_NODE) adjacent_faces(n, m_supports[n][1]);
    }

    // Sort the pairs to group them by the face of tm2
    std::sort(pairs.begin(), pairs.end());
    for (std::size_t i = 0; i < pairs.size(); )
    {
      // Get all nodes with the same face
      std::size_t j = i + 1;
      while (j < pairs.size() && pairs[j].first == pairs[i].first) ++j;

      // TODO for now, a face may not appear more than twice in the adjacency list
      CGAL_assertion(j - i <= 2);
      if (j - i == 2)
      {
        const Node_id a = pairs[i].second, b = pairs[i + 1].second;
        add_neighbor(a, b);
        add_neighbor(b, a);
      }
      i = j;
    }
  }
};

} } } // CGAL::Polygon_mesh_processing::Corefinement

#endif // CGAL_POLYGON_MESH_PROCESSING_INTERNAL_COREFINEMENT_INTERSECTION_GRAPH_H