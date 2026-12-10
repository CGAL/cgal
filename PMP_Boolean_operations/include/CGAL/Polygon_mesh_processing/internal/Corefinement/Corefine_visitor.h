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

#ifndef CGAL_POLYGON_MESH_PROCESSING_INTERNAL_COREFINEMENT_COREFINE_VISITOR_H
#define CGAL_POLYGON_MESH_PROCESSING_INTERNAL_COREFINEMENT_COREFINE_VISITOR_H

#include <CGAL/license/Polygon_mesh_processing/corefinement.h>

#include <CGAL/Polygon_mesh_processing/internal/Corefinement/Intersection_graph.h>
#include <CGAL/Polygon_mesh_processing/internal/Corefinement/face_graph_utils.h>

#include <CGAL/Projection_traits_3.h>
#include <CGAL/Constrained_Delaunay_triangulation_2.h>
#include <CGAL/Triangulation_vertex_base_with_info_2.h>
#include <CGAL/Triangulation_face_base_with_info_2.h>
#include <CGAL/Constrained_triangulation_face_base_2.h>
#include <CGAL/boost/graph/Euler_operations.h>
#include <CGAL/boost/graph/helpers.h>
#include <CGAL/boost/graph/iterator.h>
#include <CGAL/Dynamic_property_map.h>
#include <CGAL/property_map.h>
#include <CGAL/Real_timer.h>
#include <CGAL/Surface_mesh/Surface_mesh_fwd.h>

#include <boost/dynamic_bitset.hpp>

#include <algorithm>
#include <array>
#include <iostream>
#include <optional>
#include <tuple>
#include <type_traits>
#include <utility>
#include <vector>

namespace CGAL {
namespace Polygon_mesh_processing {
namespace Corefinement {


//binds two edge constrained pmaps
template <class G, class CstMap1, class CstMap2, class MarkMap1, class MarkMap2>
struct Edge_properties_for_input
{
  G& g1;
  CstMap1 edge_cst_map1;
  MarkMap1 edge_mark_map1;
  G& g2;
  CstMap2 edge_cst_map2;
  MarkMap2 edge_mark_map2;

  Edge_properties_for_input(G& g1, G& g2,
                            CstMap1 edge_cst_map1, CstMap2 edge_cst_map2,
                            MarkMap1 edge_mark_map1, MarkMap2 edge_mark_map2)
  : g1(g1), edge_cst_map1(edge_cst_map1), edge_mark_map1(edge_mark_map1)
  , g2(g2), edge_cst_map2(edge_cst_map2), edge_mark_map2(edge_mark_map2)
  {}

  template<class NP1, class NP2>
  Edge_properties_for_input(G& g1, G& g2, const NP1& np1, const NP2& np2)
    : Edge_properties_for_input(g1, g2,
                                parameters::choose_parameter<No_mark<G>>(parameters::get_parameter(np1, internal_np::edge_is_constrained)),
                                parameters::choose_parameter<No_mark<G>>(parameters::get_parameter(np2, internal_np::edge_is_constrained)),
                                parameters::choose_parameter<No_mark<G>>(parameters::get_parameter(np1, internal_np::edge_is_marked_map)),
                                parameters::choose_parameter<No_mark<G>>(parameters::get_parameter(np2, internal_np::edge_is_marked_map)))
  {}

  typedef typename boost::graph_traits<G>::edge_descriptor edge_descriptor;

  void update_on_intersection_status_for_all_edges(bool b)
  {
    if constexpr (!std::is_same_v<MarkMap1, No_mark<G>>)
      for (edge_descriptor e : edges(g1)) put(edge_mark_map1, e, b);
    if constexpr (!std::is_same_v<MarkMap2, No_mark<G>>)
      for (edge_descriptor e : edges(g2)) put(edge_mark_map2, e, b);
  }

  bool is_constrained(G&g, edge_descriptor e) const
  {
    if constexpr (std::is_same_v<CstMap1, No_mark<G>> && std::is_same_v<CstMap2, No_mark<G>>) return false;
    if ( &g==&g1 )
      return get(edge_cst_map1,e);
    CGAL_assertion( &g==&g2 );
    return get(edge_cst_map2,e);
  }
  void set_constrained(G&g, edge_descriptor e) const
  {
    if constexpr (std::is_same_v<CstMap1, No_mark<G>> && std::is_same_v<CstMap2, No_mark<G>>) return;
    if ( &g==&g1 )
      put(edge_cst_map1,e,true);
    else
    {
      CGAL_assertion( &g==&g2 );
      put(edge_cst_map2,e,true);
    }
  }
  void set_on_intersection(G&g, edge_descriptor e) const
  {
    if constexpr (std::is_same_v<MarkMap1, No_mark<G>> && std::is_same_v<MarkMap2, No_mark<G>>) return;
    if ( &g==&g1 )
      put(edge_mark_map1,e,true);
    else
    {
      CGAL_assertion( &g==&g2 );
      put(edge_mark_map2,e,true);
    }
  }
  template<class EdgeRange>
  void set_on_intersection(G&g, const EdgeRange& edge_range) const
  {
    if constexpr (std::is_same_v<MarkMap1, No_mark<G>> && std::is_same_v<MarkMap2, No_mark<G>>) return;
    if ( &g==&g1 )
      for (edge_descriptor e : edge_range)
        put(edge_mark_map1,e,true);
    else
    {
      CGAL_assertion( &g==&g2 );
      for (edge_descriptor e : edge_range)
        put(edge_mark_map2,e,true);
    }
  }

  template<class EdgeRange>
  void reset_on_intersection(G&g, const EdgeRange& edge_range) const
  {
    if constexpr (std::is_same_v<MarkMap1, No_mark<G>> && std::is_same_v<MarkMap2, No_mark<G>>) return;
    if ( &g==&g1 )
      for (edge_descriptor e : edge_range)
        put(edge_mark_map1,e,false);
    else
    {
      CGAL_assertion( &g==&g2 );
      for (edge_descriptor e : edge_range)
        put(edge_mark_map2,e,false);
    }
  }
};

template <class G>
struct Edge_properties_for_input<G, No_mark<G>, No_mark<G>, No_mark<G>, No_mark<G> >
{
  No_mark<G> edge_cst_map1, edge_cst_map2, edge_mark_map1, edge_mark_map2;
  template<class NP1, class NP2>
  Edge_properties_for_input(G&, G&, const NP1&, const NP2&){}
  typedef typename boost::graph_traits<G>::edge_descriptor edge_descriptor;
  constexpr void set_constrained(G&, edge_descriptor) const {}
  constexpr void set_on_intersection(G&, edge_descriptor) const {}
  template<class EdgeRange>
  constexpr void set_on_intersection(G&, const EdgeRange&) const {}
  template<class EdgeRange>
  constexpr void reset_on_intersection(G&, const EdgeRange&) const {}
  constexpr bool is_constrained(G&, edge_descriptor) const { return false;}
  constexpr void update_on_intersection_status_for_all_edges(bool) {}
};

template <class G, class NP1, class NP2>
struct Get_Edge_properties_for_input
{
  typedef No_mark<G> D;
  typedef typename internal_np::Lookup_named_param_def<internal_np::edge_is_constrained_t, NP1, D> ::type Cst_map1;
  typedef typename internal_np::Lookup_named_param_def<internal_np::edge_is_constrained_t, NP2, D> ::type Cst_map2;
  typedef typename internal_np::Lookup_named_param_def<internal_np::edge_is_marked_map_t, NP1, D> ::type Mark_map1;
  typedef typename internal_np::Lookup_named_param_def<internal_np::edge_is_marked_map_t, NP2, D> ::type Mark_map2;
  typedef Edge_properties_for_input<G, Cst_map1, Cst_map2, Mark_map1, Mark_map2> type;
};


template <class G,
          class CstMap_0, class CstMap_1, class CstMap_2, class CstMap_3,
          class MarkMap_0, class MarkMap_1, class MarkMap_2, class MarkMap_3>
struct Edge_properties_for_output
{
  std::tuple<CstMap_0, CstMap_1, CstMap_2, CstMap_3> edge_cst_tuple;
  std::tuple<MarkMap_0, MarkMap_1, MarkMap_2, MarkMap_3> edge_mark_tuple;


  Edge_properties_for_output(CstMap_0 edge_cst_map0, CstMap_1 edge_cst_map1, CstMap_2 edge_cst_map2, CstMap_3 edge_cst_map3,
                             MarkMap_0 edge_mark_map0, MarkMap_1 edge_mark_map1, MarkMap_2 edge_mark_map2, MarkMap_3 edge_mark_map3)
  : edge_cst_tuple(edge_cst_map0,edge_cst_map1,edge_cst_map2,edge_cst_map3)
  , edge_mark_tuple(edge_mark_map0,edge_mark_map1,edge_mark_map2,edge_mark_map3)
  {}

  template<class NP_tuple>
  Edge_properties_for_output(const NP_tuple nps)
    : Edge_properties_for_output(parameters::choose_parameter<No_mark<G>>(parameters::get_parameter(std::get<0>(nps), internal_np::edge_is_constrained)),
                                 parameters::choose_parameter<No_mark<G>>(parameters::get_parameter(std::get<1>(nps), internal_np::edge_is_constrained)),
                                 parameters::choose_parameter<No_mark<G>>(parameters::get_parameter(std::get<2>(nps), internal_np::edge_is_constrained)),
                                 parameters::choose_parameter<No_mark<G>>(parameters::get_parameter(std::get<3>(nps), internal_np::edge_is_constrained)),
                                 parameters::choose_parameter<No_mark<G>>(parameters::get_parameter(std::get<0>(nps), internal_np::edge_is_marked_map)),
                                 parameters::choose_parameter<No_mark<G>>(parameters::get_parameter(std::get<1>(nps), internal_np::edge_is_marked_map)),
                                 parameters::choose_parameter<No_mark<G>>(parameters::get_parameter(std::get<2>(nps), internal_np::edge_is_marked_map)),
                                 parameters::choose_parameter<No_mark<G>>(parameters::get_parameter(std::get<3>(nps), internal_np::edge_is_marked_map)))
  {}
};

template <class G, class NP_tuple>
struct Get_edge_properties_for_output
{
  typedef No_mark<G> D;
  typedef typename internal_np::Lookup_named_param_def<internal_np::edge_is_constrained_t, std::tuple_element_t<0, NP_tuple>, D> ::type CstMap0;
  typedef typename internal_np::Lookup_named_param_def<internal_np::edge_is_constrained_t, std::tuple_element_t<1, NP_tuple>, D> ::type CstMap1;
  typedef typename internal_np::Lookup_named_param_def<internal_np::edge_is_constrained_t, std::tuple_element_t<2, NP_tuple>, D> ::type CstMap2;
  typedef typename internal_np::Lookup_named_param_def<internal_np::edge_is_constrained_t, std::tuple_element_t<3, NP_tuple>, D> ::type CstMap3;
  typedef typename internal_np::Lookup_named_param_def<internal_np::edge_is_marked_map_t, std::tuple_element_t<0, NP_tuple>, D> ::type Mark_map0;
  typedef typename internal_np::Lookup_named_param_def<internal_np::edge_is_marked_map_t, std::tuple_element_t<1, NP_tuple>, D> ::type Mark_map1;
  typedef typename internal_np::Lookup_named_param_def<internal_np::edge_is_marked_map_t, std::tuple_element_t<2, NP_tuple>, D> ::type Mark_map2;
  typedef typename internal_np::Lookup_named_param_def<internal_np::edge_is_marked_map_t, std::tuple_element_t<3, NP_tuple>, D> ::type Mark_map3;
  typedef Edge_properties_for_output<G, CstMap0, CstMap1, CstMap2, CstMap3, Mark_map0, Mark_map1, Mark_map2, Mark_map3> type;
};


template <class G>
using Default_edge_properties_for_input = Edge_properties_for_input<G,No_mark<G>,No_mark<G>,No_mark<G>,No_mark<G>>;


template<class G>
struct No_extra_output_from_corefinement
{
  using halfedge_descriptor = typename boost::graph_traits<G>::halfedge_descriptor;
  void start_new_polyline(std::size_t, std::size_t) {}
  void add_node_to_polyline(std::size_t){}
  template<class Node_id_pair, class halfedge_descriptor>
  void set_edge_per_polyline(G& /*tm*/,
                             Node_id_pair /*indices*/,
                             halfedge_descriptor /*hedge*/){}
  template <class vertex_descriptor, class Node_id>
  void set_vertex_id(vertex_descriptor, Node_id, const G&){}
  template <class Node_vector,
            class Mesh_to_map_node,
            class AABBTree1,
            class AABBTree2>
  void operator()(
    const Node_vector& /*nodes*/,
    bool /*input_have_coplanar_faces*/,
    const boost::dynamic_bitset<>& /* is_node_of_degree_one */,
    const Mesh_to_map_node& /*mesh_to_node_id_to_vertex*/,
    const std::vector<std::pair<halfedge_descriptor,halfedge_descriptor>>& /*identical_patches*/,
    const AABBTree1& /*tree1*/,
    const AABBTree2& /*tree2*/) const
  {}
};

// Visitor of `Intersection_of_triangle_meshes` corefining tm1 and tm2.
template <class TriangleMesh,
          class VertexPointMap1,
          class VertexPointMap2,
          class OutputBuilder = No_extra_output_from_corefinement<TriangleMesh>,
          class EdgeMarkMapBind = Edge_properties_for_input<TriangleMesh, No_mark<TriangleMesh>, No_mark<TriangleMesh>,
                                                            No_mark<TriangleMesh>, No_mark<TriangleMesh> >,
          class UserVisitor = Default_visitor<TriangleMesh>,
          class ConcurrencyTag = Sequential_tag>
class Corefine_visitor
{
public:
  using Graph = Intersection_graph<TriangleMesh, VertexPointMap1, VertexPointMap2, Exact_predicates_inexact_constructions_kernel, ConcurrencyTag>;
  using GT = typename Graph::GT;
  using vertex_descriptor = typename GT::vertex_descriptor;
  using halfedge_descriptor = typename GT::halfedge_descriptor;
  using edge_descriptor = typename GT::edge_descriptor;
  using face_descriptor = typename GT::face_descriptor;

  using Node_id = typename Graph::Node_id;
  using EK = typename Graph::EK;
  using EPoint_3 = typename Graph::EPoint_3;
  static constexpr Node_id NO_NODE = Graph::NO_NODE;

private:
  using Vertex_node_map = typename boost::property_map<TriangleMesh, CGAL::dynamic_vertex_property_t<Node_id> >::type;

  UserVisitor& m_user_visitor;
  OutputBuilder& m_output_builder;
  EdgeMarkMapBind m_marks;

  // set by `finalize()`
  const Graph* m_graph = nullptr;
  std::array<TriangleMesh*, 2> m_tm{{nullptr, nullptr}};
  std::optional<VertexPointMap1> m_vpm1;
  std::optional<VertexPointMap2> m_vpm2;

  std::array<std::vector<vertex_descriptor>, 2> m_node_to_vertex;
  // node of the vertices created by split_edges() (the graph knows the input vertices)
  std::array<Vertex_node_map, 2> m_split_vertex_node;

  // The new elements of a Surface_mesh have consecutive indices: only the first one is stored.
  template <class Descriptor>
  struct Consecutive_descriptors
  {
    std::size_t first = 0, nb = 0;
    Descriptor operator[](std::size_t j) const
    {
      return Descriptor(static_cast<typename TriangleMesh::size_type>(first + j));
    }
    std::size_t size() const { return nb; }
    void clear() {}
  };
  template <class Descriptor>
  using New_descriptors = std::conditional_t<Is_base_of_surface_mesh<TriangleMesh>::value,
                                             Consecutive_descriptors<Descriptor>,
                                             std::vector<Descriptor> >;

  // Elements created by `create_new_elements()` before the splits and the triangulations, so that the edges
  // can be split and the faces triangulated in parallel without adding elements to the meshes.
  std::array<New_descriptors<vertex_descriptor>, 2> m_new_vertices;
  std::array<New_descriptors<edge_descriptor>, 2> m_new_edges;
  std::array<New_descriptors<face_descriptor>, 2> m_new_faces;
  // the nodes of the new edges that are constrained, (NO_NODE, NO_NODE) for the others;
  // given to the output builder once all the faces are triangulated
  std::array<std::vector<std::pair<Node_id, Node_id> >, 2> m_new_edge_nodes;

  // An edge to split and the first index of its new elements
  // store halfedge pointing before the splits
  struct Edge_to_split
  {
    int i;
    edge_descriptor e;
    std::size_t first;
    halfedge_descriptor prev_h, next_h_opp;
  };
  std::vector<Edge_to_split> m_edges_to_split;

  // a face to triangulate and the first indices of its elements in m_new_*
  struct Face_to_triangulate
  {
    int i;
    face_descriptor f;
    std::size_t first_vertex, first_edge, first_face;
  };
  std::vector<Face_to_triangulate> m_faces_to_triangulate;

  void put_point(int i, vertex_descriptor v, Node_id n)
  {
    const typename Graph::Point_3 p = m_graph->point(n);
    if (i == 0) put(*m_vpm1, v, p);
    else        put(*m_vpm2, v, p);
  }
  void mark_edge(int i, edge_descriptor e)
  {
    m_marks.set_on_intersection(*m_tm[i], e);
  }

  // node of a vertex created by split_edges(), NO_NODE if none
  Node_id split_vertex_node(int i, vertex_descriptor v) const
  {
    return get(m_split_vertex_node[i], v);
  }
  // node of a vertex on the boundary of a face to triangulate (input or split vertex), NO_NODE if none
  Node_id node_of_vertex(int i, vertex_descriptor v) const
  {
    Node_id n = split_vertex_node(i, v);
    return n != NO_NODE ? n : m_graph->node_of_vertex(i, v);
  }

public:
  Corefine_visitor(UserVisitor& uv, OutputBuilder& ob, const EdgeMarkMapBind& marks,
                   TriangleMesh* const_mesh_ptr = nullptr)
    : m_user_visitor(uv), m_output_builder(ob), m_marks(marks)
  {
    CGAL_USE(const_mesh_ptr);
    CGAL_assertion_msg(const_mesh_ptr == nullptr, "do_not_modify is not handled yet by the new corefinement");
  }

  // progress of `Intersection_of_triangle_meshes`, forwarded to the user visitor
  void start_filtering_intersections() const { m_user_visitor.start_filtering_intersections(); }
  void end_filtering_intersections() const { m_user_visitor.end_filtering_intersections(); }
  void start_handling_edge_face_intersections(std::size_t n) const { m_user_visitor.start_handling_edge_face_intersections(n); }
  void end_handling_edge_face_intersections() const { m_user_visitor.end_handling_edge_face_intersections(); }

  // the polylines of nodes, given before `finalize()`
  void start_new_polyline(Node_id i, Node_id j) { m_output_builder.start_new_polyline(i, j); }
  void add_node_to_polyline(Node_id i) { m_output_builder.add_node_to_polyline(i); }

  // vertex of the node n in mesh i (valid after `split_edges()` and `triangulate_faces()`)
  vertex_descriptor vertex_of_node(int i, Node_id n) const { return m_node_to_vertex[i][n]; }

  template <class AABBTree1, class AABBTree2>
  void finalize(const Graph& graph,
                const TriangleMesh& tm1, const TriangleMesh& tm2,
                const VertexPointMap1& vpm1, const VertexPointMap2& vpm2,
                const AABBTree1& tree1, const AABBTree2& tree2)
  {
    CGAL_precondition(&tm1 == &graph.mesh(0) && &tm2 == &graph.mesh(1));
    m_graph = &graph;
    m_tm = {{const_cast<TriangleMesh*>(&tm1), const_cast<TriangleMesh*>(&tm2)}};
    m_vpm1 = vpm1;
    m_vpm2 = vpm2;
    for (int i = 0; i < 2; ++i)
    {
      m_split_vertex_node[i] = get(CGAL::dynamic_vertex_property_t<Node_id>(), *m_tm[i], NO_NODE);
      m_node_to_vertex[i].assign(graph.number_of_nodes(), GT::null_vertex());
      for (Node_id n = 0; n < graph.number_of_nodes(); ++n)
        if (graph.support(n, i).dim == 0)
          m_node_to_vertex[i][n] = target(graph.support(n, i).h, *m_tm[i]);
    }

    for (int i = 0; i < 2; ++i)
      for (face_descriptor f : m_graph->all_faces_with_nodes_in_closure(i))
        m_faces_to_triangulate.push_back(Face_to_triangulate{i, f, 0, 0, 0});

    create_new_elements();
    split_edges();
    triangulate_faces();

    for (int i = 0; i < 2; ++i)
      for (Node_id n = 0; n < graph.number_of_nodes(); ++n)
      {
        CGAL_assertion(m_node_to_vertex[i][n] != GT::null_vertex());
        m_output_builder.set_vertex_id(m_node_to_vertex[i][n], n, *m_tm[i]);
      }

    boost::dynamic_bitset<> is_node_of_degree_one(graph.number_of_nodes());
    for (Node_id n = 0; n < graph.number_of_nodes(); ++n)
      if (graph.degree(n) == 1)
        is_node_of_degree_one.set(n);
    m_user_visitor.start_building_output();
    m_output_builder(graph, false /* input_have_coplanar_faces */, is_node_of_degree_one, 0 /* unused */,
                     std::vector<std::pair<halfedge_descriptor, halfedge_descriptor> >(), tree1, tree2);
    m_user_visitor.end_building_output();
  }

  // Counts the elements created by the splits and the triangulations, and creates them.
  void create_new_elements()
  {
    // An edge split by k nodes gets k new vertices and k new edges
    std::array<std::size_t, 2> nv{{0, 0}},
                               ne{{0, 0}},
                               nf{{0, 0}};
    for (int i = 0; i < 2; ++i)
      for (edge_descriptor e : m_graph->edges_with_nodes(i))
      {
        const TriangleMesh& tm = *m_tm[i];
        const std::size_t k = m_graph->nodes_on_edge(i, e).size();
        const halfedge_descriptor h = halfedge(e, tm);
        m_edges_to_split.push_back(Edge_to_split{i, e, nv[i], prev(h, tm), next(opposite(h, tm), tm)});
        nv[i] += k;
        ne[i] += k;
      }

    // A face with b boundary vertices (after the splits) and k interior nodes gets k new vertices,
    // b+3k-3 new edges, and b+2k-2 triangles (f is reused for one of them)
    parallel_if_available_for<ConcurrencyTag>(m_faces_to_triangulate.size(), [&](std::size_t j)
    {
      Face_to_triangulate& ft = m_faces_to_triangulate[j];
      const TriangleMesh& tm = *m_tm[ft.i];
      std::size_t b = 0;
      for (halfedge_descriptor h : halfedges_around_face(halfedge(ft.f, tm), tm))
        b += 1 + m_graph->nodes_on_edge(ft.i, edge(h, tm)).size();
      const std::size_t k = m_graph->nodes_in_face(ft.i, ft.f).size();
      ft.first_vertex = k;
      ft.first_edge = b + 3 * k - 3;
      ft.first_face = b + 2 * k - 3;
    });

    // prefix sums: the counts become the first indices
    for (Face_to_triangulate& ft : m_faces_to_triangulate)
    {
      ft.first_vertex = std::exchange(nv[ft.i], nv[ft.i] + ft.first_vertex);
      ft.first_edge = std::exchange(ne[ft.i], ne[ft.i] + ft.first_edge);
      ft.first_face = std::exchange(nf[ft.i], nf[ft.i] + ft.first_face);
    }

    // resize the meshes
    parallel_if_available_for<ConcurrencyTag>(2, [&](std::size_t i)
    {
      resize_mesh(int(i), nv[i], ne[i], nf[i]);
      m_new_edge_nodes[i].assign(ne[i], std::make_pair(NO_NODE, NO_NODE));
    });
  }

  // Splits the edges with nodes, using the elements created by `create_new_elements()`.
  void split_edges()
  {
    // Split the edges in parallel.
    // The links with the neighboring edges are set in the sequential loop below.
    parallel_if_available_for<ConcurrencyTag>(m_edges_to_split.size(), [&](std::size_t r)
    {
      const Edge_to_split& s = m_edges_to_split[r];
      const int i = s.i;
      TriangleMesh& tm = *m_tm[i];

      const halfedge_descriptor h = halfedge(s.e, tm),
                                h_opp = opposite(h, tm);
      const face_descriptor f = face(h, tm),
                            f_opp = face(h_opp, tm);

      auto new_halfedge = [&](std::size_t j) { return halfedge(m_new_edges[i][s.first + j], tm); };

      // Sort the nodes along e
      std::vector<Node_id> ids = m_graph->nodes_on_edge(i, s.e);
      const EPoint_3 src_p = m_graph->exact_input_point(i, target(h_opp, tm));
      std::sort(ids.begin(), ids.end(), [&](Node_id a, Node_id b)
      {
        return compare_distance_to_point(src_p, m_graph->exact_point(a), m_graph->exact_point(b)) == SMALLER;
      });

      // Split the edge and write vertices connectivity
      m_user_visitor.before_edge_split(h, tm);
      vertex_descriptor prev_v = target(h_opp, tm);
      for (std::size_t j = 0; j < ids.size(); ++j)
      {
        const Node_id n = ids[j];
        const vertex_descriptor new_v = m_new_vertices[i][s.first + j];
        const halfedge_descriptor new_h = new_halfedge(j),
                                  new_h_opp = opposite(new_h, tm);

        // Split edge
        set_target(new_h, new_v, tm);
        set_target(new_h_opp, prev_v, tm);
        set_halfedge(new_v, new_h, tm);
        set_face(new_h, f, tm);
        set_face(new_h_opp, f_opp, tm);
        set_next(new_h, j + 1 < ids.size() ? new_halfedge(j+1) : h, tm);
        if (j > 0)
          set_next(new_h_opp, opposite(new_halfedge(j-1), tm), tm);
        put_point(i, new_v, n);
        put(m_split_vertex_node[i], new_v, n);
        m_node_to_vertex[i][n] = new_v;

        m_user_visitor.new_vertex_added(n, new_v, tm);
        m_user_visitor.edge_split(new_h, tm);
        prev_v = new_v;
      }
      set_target(h_opp, prev_v, tm);
      set_next(h_opp, opposite(new_halfedge(ids.size()-1), tm), tm);

      // the sub-edges of a constrained edge are constrained
      if (m_marks.is_constrained(tm, s.e))
        for (std::size_t j = 0; j < ids.size(); ++j)
          m_marks.set_constrained(tm, m_new_edges[i][s.first+j]);
      m_user_visitor.after_edge_split();
    });

    // Sequentially: Write what is shared with the neighboring edges
    for (const Edge_to_split& s : m_edges_to_split)
    {
      const int i = s.i;
      TriangleMesh& tm = *m_tm[i];
      const halfedge_descriptor h = halfedge(s.e, tm),
                                h_opp = opposite(h, tm),
                                h_0 = halfedge(m_new_edges[i][s.first], tm),
                                h_0_opp = opposite(h_0, tm);
      const vertex_descriptor src = target(h_0_opp, tm);

      // h_opp does not end at the source vertex anymore
      if (halfedge(src, tm) == h_opp)
        set_halfedge(src, h_0_opp, tm);

      // Get the new halfedge that ends at the source vertex of h_0_opp
      // set h_0 as next of this halfedge
      halfedge_descriptor prev = s.prev_h;
      while (target(prev, tm) != src)
        prev = next(prev, tm);
      set_next(prev, h_0, tm);

      // Set the next of h_0_opp to next_h_opp
      if (source(s.next_h_opp, tm) == src)
        set_next(h_0_opp, s.next_h_opp, tm);
    }
  }

private:
  struct Vertex_info
  {
    vertex_descriptor v = GT::null_vertex();
    Node_id id = NO_NODE;
    // halfedge of the face boundary starting at this vertex (null for interior vertices)
    halfedge_descriptor h_out = GT::null_halfedge();
  };

  using CDT_traits = Projection_traits_3<EK>;
  using Vb = Triangulation_vertex_base_with_info_2<Vertex_info, CDT_traits>;
  using Fb_base = Constrained_triangulation_face_base_2<CDT_traits>;
  // for each edge i of a face, the halfedge of the mesh going from vertex(ccw(i)) to vertex(cw(i))
  using Fb = Triangulation_face_base_with_info_2<std::array<halfedge_descriptor, 3>, CDT_traits, Fb_base>;
  using TDS = Triangulation_data_structure_2<Vb, Fb>;
  using CDT = Constrained_Delaunay_triangulation_2<CDT_traits, TDS>;
  using CDT_vh = typename CDT::Vertex_handle;
  using CDT_fh = typename CDT::Face_handle;

  // insert a point on the convex_hull using the infinite incident face to the edge the point is inserted into
  // warning: fh is updated
  static CDT_vh insert_point_on_ch_edge(CDT& cdt, CDT_fh& fh, const EPoint_3& p)
  {
    CGAL_assertion(cdt.is_infinite(fh));
    int fi = fh->index(cdt.infinite_vertex());
    CDT_vh vh = cdt.insert(p, CDT::EDGE, fh, fi);
    typename CDT::Edge_circulator ec = cdt.incident_edges(vh);
    while (ec->first->vertex(CDT::ccw(ec->second)) != cdt.infinite_vertex())
      ++ec;
    fh = ec->first->neighbor(ec->second);
    return vh;
  }

  void triangulate_face(const Face_to_triangulate& ft)
  {
    const int i = ft.i;
    const face_descriptor f = ft.f;
    TriangleMesh& tm = *m_tm[i];
    std::size_t next_vertex = ft.first_vertex, next_edge = ft.first_edge, next_face = ft.first_face;

    // boundary of f after the edge splits
    // corners are the vertices not created by a split
    std::vector<halfedge_descriptor> boundary;
    std::array<std::size_t, 3> corners;
    int nb_corners = 0;
    for (halfedge_descriptor h : halfedges_around_face(halfedge(f, tm), tm))
    {
      if (split_vertex_node(i, source(h, tm)) == NO_NODE)
      {
        CGAL_assertion(nb_corners < 3);
        corners[nb_corners++] = boundary.size();
      }
      boundary.push_back(h);
    }
    CGAL_assertion(nb_corners == 3);

    auto point_of = [&](vertex_descriptor v) -> EPoint_3
    {
      Node_id n = node_of_vertex(i, v);
      return n == NO_NODE ? m_graph->exact_input_point(i, v) : m_graph->exact_point(n);
    };

    // The normal of the input face makes the CDT orientation match the mesh orientation.
    const EPoint_3 p = point_of(source(boundary[corners[0]], tm)),
                   q = point_of(source(boundary[corners[1]], tm)),
                   r = point_of(source(boundary[corners[2]], tm));
    CDT cdt(CDT_traits(typename EK::Construct_normal_3()(p, q, r)));

    // node id -> CDT vertex, sorted for binary search
    std::vector<std::pair<Node_id, CDT_vh> > nodes_to_cdt_vh;

    auto set_boundary_info = [&](CDT_vh vh, halfedge_descriptor h)
    {
      vertex_descriptor v = source(h, tm);
      vh->info().v = v;
      vh->info().h_out = h;
      vh->info().id = node_of_vertex(i, v);
      if (vh->info().id != NO_NODE)
        nodes_to_cdt_vh.emplace_back(vh->info().id, vh);
    };

    // ______ Insert corner vertices ______
    // The triangle is built without any predicate: its orientation is known.
    std::array<CDT_vh, 3> corner_vh;
    corner_vh[0] = cdt.insert_outside_affine_hull(p);
    corner_vh[1] = cdt.insert_outside_affine_hull(q);
    corner_vh[2] = cdt.tds().insert_dim_up(cdt.infinite_vertex(), false);
    corner_vh[2]->set_point(r);
    for (int k = 0; k < 3; ++k)
      set_boundary_info(corner_vh[k], boundary[corners[k]]);

    // ______ Insert points on edges ______
    // Points on the sides are inserted directly on the convex hull edge (no point location).
    const std::size_t nb_boundary = boundary.size();
    for (int k = 0; k < 3; ++k)
    {
      // side opposite to corner k, from corner ccw(k) to corner cw(k)
      const int a = CDT::ccw(k), b = CDT::cw(k);
      CDT_fh fh;
      int fi = -1;
      CGAL_assertion_code(bool is_edge =)
      cdt.is_edge(corner_vh[a], corner_vh[b], fh, fi);
      CGAL_assertion(is_edge);
      // the face on the right of corner a -> corner b is the infinite one
      CGAL_assertion(cdt.is_infinite(fh->vertex(fi)));
      for (std::size_t j = (corners[a] + 1) % nb_boundary; j != corners[b]; j = (j + 1) % nb_boundary)
      {
        halfedge_descriptor h = boundary[j];
        CDT_vh vh = insert_point_on_ch_edge(cdt, fh, point_of(source(h, tm)));
        set_boundary_info(vh, h);
      }
    }

    // ______ Insert interior nodes ______
    CDT_fh hint = corner_vh[0]->face();
    const auto& interior = m_graph->nodes_in_face(i, f);
    for (Node_id n : interior)
    {
      CDT_vh vh = cdt.insert(m_graph->exact_point(n), hint);
      vh->info().id = n;
      nodes_to_cdt_vh.emplace_back(n, vh);
      hint = vh->face();
    }

    // ______ Insert constraints ______

    // sort nodes to CDT vertex handles by node id for efficient lookup
    const auto not_found = nodes_to_cdt_vh.end();
    std::sort(nodes_to_cdt_vh.begin(), nodes_to_cdt_vh.end(), [](const auto& a, const auto& b){ return a.first < b.first; });
    auto get_vh = [&](Node_id n) -> CDT_vh
    {
      auto it = std::lower_bound(nodes_to_cdt_vh.begin(), nodes_to_cdt_vh.end(), n,
                                 [](const auto& a, Node_id b){ return a.first < b; });
      return (it != not_found && it->first == n) ? it->second : CDT_vh();
    };
    for (const auto& [n, vh] : nodes_to_cdt_vh)
      for (Node_id m : m_graph->neighbors(n))
      {
        if (m < n) continue; // each edge once
        CDT_vh vh2 = get_vh(m);
        if (vh2 != CDT_vh())
          cdt.insert_constraint(vh, vh2);
      }

    // ______ Import the triangulation in tm _______

    // Create the new vertices
    for (Node_id n : interior)
    {
      const vertex_descriptor v = m_new_vertices[i][next_vertex++];
      put_point(i, v, n);
      m_node_to_vertex[i][n] = v;
      get_vh(n)->info().v = v;
      m_user_visitor.new_vertex_added(n, v, tm);
    }

    // Create the interior edges
    for (CDT_fh fh : cdt.finite_face_handles())
      fh->info().fill(GT::null_halfedge());
    for (CDT_fh fh : cdt.finite_face_handles())
    {
      for (int k = 0; k < 3; ++k)
      {
        if (fh->info()[k] != GT::null_halfedge()) continue;
        CDT_vh a = fh->vertex(CDT::ccw(k)), b = fh->vertex(CDT::cw(k));
        CDT_fh nh = fh->neighbor(k);
        if (cdt.is_infinite(nh))
        {
          // Boundary edge: store the existing halfedge
          CGAL_assertion(a->info().h_out != GT::null_halfedge());
          CGAL_assertion(target(a->info().h_out, tm) == b->info().v);
          fh->info()[k] = a->info().h_out;
        }
        else
        {
          // Interior edge: create a new halfedge pair and set the targets
          const bool is_constrained = fh->is_constrained(k);
          if (is_constrained)
            m_new_edge_nodes[i][next_edge] = std::make_pair(a->info().id, b->info().id);
          const edge_descriptor e = m_new_edges[i][next_edge++];
          halfedge_descriptor h = halfedge(e, tm), h_opp = opposite(h, tm);
          set_target(h, b->info().v, tm);
          set_target(h_opp, a->info().v, tm);
          fh->info()[k] = h;
          nh->info()[nh->index(fh)] = h_opp;
          m_user_visitor.add_retriangulation_edge(h, tm);

          // Update the halfedge of the vertices if needed
          if (b->info().h_out == GT::null_halfedge() && (is_constrained || halfedge(b->info().v, tm) == GT::null_halfedge()))
            set_halfedge(b->info().v, h, tm);
          if (a->info().h_out == GT::null_halfedge() && (is_constrained || halfedge(a->info().v, tm) == GT::null_halfedge()))
            set_halfedge(a->info().v, h_opp, tm);
        }
      }
    }

    // Create the new triangles
    // f is reused for the first triangle
    m_user_visitor.before_subface_creations(f, tm);
    face_descriptor current = f;
    bool first = true;
    for (CDT_fh fh : cdt.finite_face_handles())
    {
      if (!first)
      {
        m_user_visitor.before_subface_created(tm);
        current = m_new_faces[i][next_face++];
        m_user_visitor.after_subface_created(current, tm);
      }
      first = false;
      const std::array<halfedge_descriptor, 3>& hs = fh->info();
      // hs[2]: v0->v1, hs[0]: v1->v2, hs[1]: v2->v0
      set_next(hs[2], hs[0], tm);
      set_next(hs[0], hs[1], tm);
      set_next(hs[1], hs[2], tm);
      set_face(hs[0], current, tm);
      set_face(hs[1], current, tm);
      set_face(hs[2], current, tm);
      set_halfedge(current, hs[2], tm);
    }
    m_user_visitor.after_subface_creations(tm);

    CGAL_assertion(next_vertex == ft.first_vertex + interior.size());
    CGAL_assertion(next_edge == ft.first_edge + nb_boundary + 3 * interior.size() - 3);
    CGAL_assertion(next_face == ft.first_face + nb_boundary + 2 * interior.size() - 3);
  }

  // Adds nv vertices, ne edges, and nf faces to the mesh i
  void resize_mesh(int i, std::size_t nv, std::size_t ne, std::size_t nf)
  {
    TriangleMesh& tm = *m_tm[i];
    if constexpr (Is_base_of_surface_mesh<TriangleMesh>::value)
    {
      // one resize of each property array instead of one push_back per element
      // (the removed elements are not recycled)
      using size_type = typename TriangleMesh::size_type;
      m_new_vertices[i] = {tm.num_vertices(), nv};
      m_new_edges[i] = {tm.num_edges(), ne};
      m_new_faces[i] = {tm.num_faces(), nf};
      tm.uninitialized_resize(static_cast<size_type>(tm.num_vertices() + nv),
                              static_cast<size_type>(tm.num_edges() + ne),
                              static_cast<size_type>(tm.num_faces() + nf));
    }
    else
    {
      reserve(tm, static_cast<typename GT::vertices_size_type>(num_vertices(tm) + nv),
                  static_cast<typename GT::edges_size_type>(num_edges(tm) + ne),
                  static_cast<typename GT::faces_size_type>(num_faces(tm) + nf));
      m_new_vertices[i].resize(nv);
      m_new_edges[i].resize(ne);
      m_new_faces[i].resize(nf);
      for (vertex_descriptor& v : m_new_vertices[i]) v = add_vertex(tm);
      for (edge_descriptor& e : m_new_edges[i]) e = add_edge(tm);
      for (face_descriptor& f : m_new_faces[i]) f = add_face(tm);
    }
  }

public:
  void triangulate_faces()
  {
    const std::vector<Face_to_triangulate>& faces = m_faces_to_triangulate;
    m_user_visitor.start_triangulating_faces(faces.size());
    parallel_if_available_for<ConcurrencyTag>(faces.size(), [&](std::size_t k)
    {
      m_user_visitor.triangulating_faces_step();
      triangulate_face(faces[k]);
    });
    m_user_visitor.end_triangulating_faces();

    for (int i = 0; i < 2; ++i)
    {
      for (std::size_t j = 0; j < m_new_edges[i].size(); ++j)
      {
        const auto& [a, b] = m_new_edge_nodes[i][j];
        if (a == NO_NODE) continue;
        // the halfedge of the edge goes from a to b
        const edge_descriptor e = m_new_edges[i][j];
        mark_edge(i, e);
        m_output_builder.set_edge_per_polyline(*m_tm[i], std::make_pair(a, b), halfedge(e, *m_tm[i]));
      }
      m_new_vertices[i].clear();
      m_new_edges[i].clear();
      m_new_faces[i].clear();
      m_new_edge_nodes[i].clear();
    }
    m_edges_to_split.clear();
    m_faces_to_triangulate.clear();
  }
};

} } } // CGAL::Polygon_mesh_processing::Corefinement

#endif // CGAL_POLYGON_MESH_PROCESSING_INTERNAL_COREFINEMENT_COREFINE_VISITOR_H
