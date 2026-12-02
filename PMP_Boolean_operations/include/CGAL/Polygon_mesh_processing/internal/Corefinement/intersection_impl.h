// Copyright (c) 2016 GeometryFactory (France).
// All rights reserved.
//
// This file is part of CGAL (www.cgal.org).
//
// $URL$
// $Id$
// SPDX-License-Identifier: GPL-3.0-or-later OR LicenseRef-Commercial
//
//
// Author(s)     : Sebastien Loriot

#ifndef CGAL_POLYGON_MESH_PROCESSING_INTERNAL_COREFINEMENT_INTERSECTION_IMPL_H
#define CGAL_POLYGON_MESH_PROCESSING_INTERNAL_COREFINEMENT_INTERSECTION_IMPL_H

#include <CGAL/license/Polygon_mesh_processing/corefinement.h>

#include <boost/graph/graph_traits.hpp>
#include <CGAL/boost/graph/iterator.h>
#include <CGAL/Polygon_mesh_processing/internal/Corefinement/filter_intersections.h>
#include <CGAL/Polygon_mesh_processing/internal/Corefinement/intersection_of_coplanar_triangles_3.h>
#include <CGAL/Polygon_mesh_processing/internal/Corefinement/intersection_nodes.h>
#include <CGAL/Polygon_mesh_processing/internal/soup_and_face_graph_tree_helper.h>
#include <CGAL/Polygon_mesh_processing/Non_manifold_feature_map.h>
#include <CGAL/Polygon_mesh_processing/bbox.h>
#include <CGAL/AABB_trees/intersection.h>
#include <CGAL/utility.h>
#include <CGAL/algorithm.h>

#ifdef CGAL_LINKED_WITH_TBB
#include <tbb/concurrent_vector.h>
#endif

#include <boost/dynamic_bitset.hpp>
#include <boost/container/flat_set.hpp>
#include <boost/functional/hash.hpp>

#ifdef CGAL_LINKED_WITH_TBB
#include <tbb/concurrent_vector.h>
#include <tbb/concurrent_unordered_set.h>
#include <tbb/parallel_sort.h>
#endif

#ifdef CGAL_PMP_BENCH_FILTER_INTERSECTIONS
#include <CGAL/Real_timer.h>
#endif

#include <stdexcept>
#include <unordered_map>
#include <unordered_set>

namespace CGAL{
namespace Polygon_mesh_processing {
namespace Corefinement {

struct Triple_intersection_exception :
  public std::runtime_error
{
  Triple_intersection_exception()
    : std::runtime_error("Non-handled triple intersection of input triangles")
  {}
};
// This functor computes the pairwise intersection of triangle meshes.
// Intersection are given as a set of polylines
// The algorithm works as follow:
// From each triangle mesh, we extract a set of segments from the edges and a
// set of triangles from the faces.
// We use AABB_trees to filter pairs of candidates intersecting faces and extract the intersection of between an edge and a face.
// From this filtered set, for each pair (segment,triangle), we look at the
// intersection type. If not empty, we can have three different cases
//   1)the segment intersect the interior of the triangle:
//        We compute the intersection point and for each face incident to the
//        edge of the segment, we save the fact that the intersection points
//        is common to that face and the face of the intersected triangle
//   2)the segment intersect the triangle on an edge
//        We do the same thing as described above but
//        for all faces incident to the edge intersected
//   3)the segment intersect the triangle at a vertex
//        for each edge incident to the vertex, we do
//        the same operations as in 2)
//
// In case a segment belong to the triangle, we repeat the same procedure
// for each segment incident to this endpoint.
//
// Note that given a pair (segment,triangle)=(S,T), if S belongs
// to the plane of T, we have nothing to do in the following cases:
//   -- no triangle T' contains S such that T and T' are coplanar
//   -- at least one triangle contains S
// Indeed, the intersection points of S and T will be found using segments
// of T or segments adjacent to S.
//
// Coplanar triangles are filtered out and handled separately.
//
template<class TriangleMesh, bool doing_autorefinement = false>
struct Default_surface_intersection_visitor{
  typedef boost::graph_traits<TriangleMesh> Graph_traits;
  typedef typename Graph_traits::halfedge_descriptor halfedge_descriptor;
  typedef typename Graph_traits::face_descriptor face_descriptor;

  void new_node_added(
    std::size_t,Intersection_type,halfedge_descriptor,halfedge_descriptor,
    const TriangleMesh&,const TriangleMesh&,bool,bool){}
  template<class Graph_node>
  void annotate_graph(std::vector<Graph_node>&){}
  void update_terminal_nodes(std::vector<bool>&){}
  void set_number_of_intersection_points_from_coplanar_faces(std::size_t){};
  void start_new_polyline(std::size_t,std::size_t){}
  void add_node_to_polyline(std::size_t){}
  void input_have_coplanar_faces(){}
  template<class T>
  void check_no_duplicates(const T&){}
  void inputs_are_two_identical_meshes(){}
  template<class T,class VPM1,class VPM2>
  void finalize(T&,
                const TriangleMesh&, const TriangleMesh&,
                const VPM1, const VPM2,
                const std::vector<std::pair<halfedge_descriptor, halfedge_descriptor>>&)
  {}
  void new_node_added_triple_face(std::size_t /* node_id */,
                                  face_descriptor /* f1 */,
                                  face_descriptor /* f2 */,
                                  face_descriptor /* f3 */,
                                  const TriangleMesh& /* tm */)
  {}
  // this is required in autorefinement for the do-intersect of 3 segments.
  // If we implement a predicate only test, we can get rid of it.
  static const bool Predicates_on_constructions_needed = doing_autorefinement;
  static const bool do_need_vertex_graph = false;
  void set_non_manifold_feature_map(
    const TriangleMesh&,
    const Non_manifold_feature_map<TriangleMesh>&)
  {}

  // needed for progress tracking
  void start_filtering_intersections() const {}
  void progress_filtering_intersections(double) const{}
  void end_filtering_intersections() const {}

  void start_triangulating_faces(std::size_t) const {}
  void triangulating_faces_step(std::size_t) const {}
  void end_triangulating_faces() const {}

  void start_handling_intersection_of_coplanar_faces(std::size_t) const {}
  void intersection_of_coplanar_faces_step() const {}
  void end_handling_intersection_of_coplanar_faces() const {}

  void start_handling_edge_face_intersections(std::size_t) const {}
  void edge_face_intersections_step() const {}
  void end_handling_edge_face_intersections() const {}

  void start_building_output() const {}
  void end_building_output() const {}
};

struct Node_id_set {
  typedef std::size_t Node_id;

  Node_id first;
  Node_id second;
  std::size_t size_;

  std::vector<std::array<std::size_t, 2> > coplanar_segments;

  Node_id_set()
    : size_(0)
  {}

  void insert(std::size_t i, std::size_t j)
  {
    if (j<i) std::swap(i,j);
    coplanar_segments.push_back( {i,j} );
  }

  void insert(std::size_t v){
    if(size_ == 0){
      first = v;
      ++size_;
    }
    else if((size_ == 1) && (v != first)){
      if(v < first){
        second = first;
        first = v;
      } else {
        second = v;
      }
      ++size_;
    }
  }

  std::size_t size() const
  {
    return size_;
  }

  std::size_t operator[](std::size_t i) const
  {
    CGAL_assertion( (i < size_) && (i == 0 || i == 1));
    return (i == 0)? first : second;
  }

  void get_segments(std::vector<std::array<std::size_t,2> >& ids)
  {
    ids.reserve( (size_==2?1:0) + coplanar_segments.size() );
    if (size_==2)
      ids.push_back({first, second});
    std::copy(coplanar_segments.begin(), coplanar_segments.end(), std::back_inserter(ids));
  }
};

template< class TriangleMesh,
          class VertexPointMap1, class VertexPointMap2,
          class Node_visitor=Default_surface_intersection_visitor<TriangleMesh>,
          class ConcurrencyTag=Sequential_tag
         >
class Intersection_of_triangle_meshes
{
  typedef boost::graph_traits<TriangleMesh> graph_traits;
  typedef typename graph_traits::face_descriptor face_descriptor;
  typedef typename graph_traits::edge_descriptor edge_descriptor;
  typedef typename graph_traits::halfedge_descriptor halfedge_descriptor;
  typedef typename graph_traits::vertex_descriptor vertex_descriptor;

  static const bool Predicates_on_constructions_needed =
    Node_visitor::Predicates_on_constructions_needed;

  typedef std::size_t Node_id;

  using Point = typename boost::property_traits<VertexPointMap1>::value_type;
  Filter_intersections<typename CGAL::Kernel_traits<Point>::Kernel, TriangleMesh, VertexPointMap1, VertexPointMap2, ConcurrencyTag> intersections;

  // we use Face_pair_and_int and not Face_pair to handle coplanar case.
  // Indeed the boundary of the intersection of two coplanar triangles
  // may contain several segments.
  using Face_pair = std::pair<face_descriptor, face_descriptor>;
  typedef std::unordered_map< Face_pair, Node_id_set, boost::hash<Face_pair> >    Faces_to_nodes_map;
  typedef Intersection_nodes<TriangleMesh,
                             VertexPointMap1, VertexPointMap2,
                             Predicates_on_constructions_needed>    Node_vector;

  Node_vector nodes;
  Node_visitor visitor;
  Faces_to_nodes_map         f_to_node;      //Associate a pair of triangles to their intersection points
  std::vector<Node_id> extra_terminal_nodes; //used only for autorefinement
  Non_manifold_feature_map<TriangleMesh> non_manifold_feature_map_1,
                                         non_manifold_feature_map_2;
  const TriangleMesh* const_mesh_ptr;
  static const constexpr std::size_t NM_NID = (std::numeric_limits<std::size_t>::max)();
  CGAL_assertion_code(bool doing_autorefinement;)

  void add_intersection_point_to_face_and_all_edge_incident_faces(face_descriptor f_1,
                                                                  halfedge_descriptor h_2,
                                                                  const TriangleMesh& tm1,
                                                                  const TriangleMesh& tm2,
                                                                  Node_id node_id)
  {
    if (!is_border(h_2, tm2))
    {
      face_descriptor f_2 = face(h_2, tm2);
      if(&tm1!=&tm2 || f_1!=f_2)
      {
        Face_pair face_pair = &tm1==&tm2 ? make_sorted_pair(f_1,f_2):
                                           &tm1<&tm2
                                           ? Face_pair(f_1,f_2)
                                           : Face_pair(f_2,f_1);
        f_to_node[face_pair].insert(node_id);
      }
    }
    h_2 = opposite(h_2, tm2);
    if (!is_border(h_2, tm2))
    {
      face_descriptor f_2 = face(h_2, tm2);
      if(&tm1!=&tm2 || f_1!=f_2)
      {
        Face_pair face_pair = &tm1==&tm2 ? make_sorted_pair(f_1,f_2):
                                           &tm1<&tm2
                                           ? Face_pair(f_1,f_2)
                                           : Face_pair(f_2,f_1);
        f_to_node[face_pair].insert(node_id);
      }
    }
  }

  template <typename VPM1, typename VPM2>
  void compute_intersection_points(const TriangleMesh& tm1,
                                   const TriangleMesh& tm2,
                                   const VPM1& vpm1,
                                   const VPM2& vpm2,
                                   const Non_manifold_feature_map<TriangleMesh>& nm_features_map_1,
                                   const Non_manifold_feature_map<TriangleMesh>& nm_features_map_2,
                                   Node_id& current_node)
  {
    for(auto [v1, v2] : intersections.common_vertices)
    {
      // TODO Create a node, I guess
      std::cerr << "Common vertex intersection not yet implemented." << std::endl;
      exit(1);
    }

    for(auto [e1, e2] : intersections.pairs_of_intersecting_edges)
    {
      halfedge_descriptor h1 = halfedge(e1, tm1);
      halfedge_descriptor h2 = halfedge(e2, tm2);
      Node_id node_id=++current_node;
      nodes.add_new_node(h1, h2, tm1, tm2, vpm1, vpm2); // Make a constructor for two lines
      visitor.new_node_added(node_id, ON_EDGE, h1, h2, tm1, tm2, false, false);
      if(!is_border(h2, tm2))
        add_intersection_point_to_face_and_all_edge_incident_faces(face(h2,tm2), h1, tm2, tm1, node_id);
      if(!is_border(h1, tm1))
        add_intersection_point_to_face_and_all_edge_incident_faces(face(h1,tm1), h2, tm1, tm2, node_id);
    }

    for(edge_descriptor e1 : intersections.tm1_intersecting_edges)
    {
      halfedge_descriptor h1 = halfedge(e1, tm1);
      if(get(intersections.tm1_edge_to_tm2_faces, e1) != nullptr)
        for(face_descriptor f2 : *get(intersections.tm1_edge_to_tm2_faces, e1))
        {
          Node_id node_id=++current_node;

          nodes.add_new_node(h1, f2, tm1, tm2, vpm1, vpm2);
          visitor.new_node_added(node_id, ON_FACE, h1, halfedge(f2,tm2), tm1, tm2, false, false);
          add_intersection_point_to_face_and_all_edge_incident_faces(f2, h1, tm2, tm1, node_id);
        }

      if(get(intersections.tm1_edge_to_tm2_vertices, e1) != nullptr)
        for(vertex_descriptor v2 : *get(intersections.tm1_edge_to_tm2_vertices, e1))
        {
          Node_id node_id=++current_node;
          nodes.add_new_node(get(vpm2, v2));
          for(halfedge_descriptor h2 : halfedges_around_target(v2, tm2))
            if(!is_border(h1, tm1))
              add_intersection_point_to_face_and_all_edge_incident_faces(face(h1, tm1), h2, tm1, tm2, node_id);
            else if(!is_border(opposite(h1, tm1), tm1))
              add_intersection_point_to_face_and_all_edge_incident_faces(face(opposite(h1, tm1), tm1), h2, tm1, tm2, node_id);
        }

      if(!is_border(h1, tm1) && h1 == halfedge(face(h1, tm1), tm1) &&
          get(intersections.tm1_face_to_tm2_vertices, face(h1, tm1)) != nullptr)
        for(vertex_descriptor v2 : *get(intersections.tm1_face_to_tm2_vertices, face(h1, tm1)))
        {
          Node_id node_id=++current_node;
          nodes.add_new_node(get(vpm2, v2));
          for(halfedge_descriptor h2 : halfedges_around_target(v2, tm2))
            add_intersection_point_to_face_and_all_edge_incident_faces(face(h1, tm1), h2, tm1, tm2, node_id);
        }

      h1 = opposite(h1, tm1);
      if(!is_border(h1, tm1) && h1 == halfedge(face(h1, tm1), tm1) &&
          get(intersections.tm1_face_to_tm2_vertices, face(h1, tm1)) != nullptr)
        for(vertex_descriptor v2 : *get(intersections.tm1_face_to_tm2_vertices, face(h1, tm1)))
        {
          Node_id node_id=++current_node;
          nodes.add_new_node(get(vpm2, v2));
          for(halfedge_descriptor h2 : halfedges_around_target(v2, tm2))
            add_intersection_point_to_face_and_all_edge_incident_faces(face(h1, tm1), h2, tm1, tm2, node_id);
        }
    }

    for(edge_descriptor e2 : intersections.tm2_intersecting_edges)
    {
      halfedge_descriptor h2 = halfedge(e2, tm2);
      if(get(intersections.tm2_edge_to_tm1_faces, e2) != nullptr)
        for(face_descriptor f1 : *get(intersections.tm2_edge_to_tm1_faces, e2))
        {
          Node_id node_id=++current_node;

          nodes.add_new_node(h2, f1, tm2, tm1, vpm2, vpm1);
          visitor.new_node_added(node_id, ON_FACE, h2, halfedge(f1,tm1), tm2, tm1, false, false);
          add_intersection_point_to_face_and_all_edge_incident_faces(f1, h2, tm1, tm2, node_id);
        }

      if(get(intersections.tm2_edge_to_tm1_vertices, e2) != nullptr)
        for(vertex_descriptor v1 : *get(intersections.tm2_edge_to_tm1_vertices, e2))
        {
          Node_id node_id=++current_node;
          nodes.add_new_node(get(vpm1, v1));
          for(halfedge_descriptor h1 : halfedges_around_target(v1, tm1))
            if(!is_border(h1, tm1))
              add_intersection_point_to_face_and_all_edge_incident_faces(face(h2, tm2), h1, tm2, tm1, node_id);
            else if(!is_border(opposite(h1, tm1), tm1))
              add_intersection_point_to_face_and_all_edge_incident_faces(face(opposite(h2, tm2), tm2), h1, tm2, tm1, node_id);
        }

      if(!is_border(h2, tm2) && h2 == halfedge(face(h2, tm2), tm2) &&
          get(intersections.tm2_face_to_tm1_vertices, face(h2, tm2)) != nullptr)
        for(vertex_descriptor v1 : *get(intersections.tm2_face_to_tm1_vertices, face(h2, tm2)))
        {
          Node_id node_id=++current_node;
          nodes.add_new_node(get(vpm1, v1));
          for(halfedge_descriptor h1 : halfedges_around_target(v1, tm1))
            add_intersection_point_to_face_and_all_edge_incident_faces(face(h2, tm2), h1, tm2, tm1, node_id);
        }

      h2= opposite(h2, tm2);
      if(!is_border(h2, tm2) && h2 == halfedge(face(h2, tm2), tm2) &&
          get(intersections.tm2_face_to_tm1_vertices, face(h2, tm2)) != nullptr)
        for(vertex_descriptor v1 : *get(intersections.tm2_face_to_tm1_vertices, face(h2, tm2)))
        {
          // Not sure why I can't do it directly in filter_intersections
          Node_id node_id=++current_node;
          nodes.add_new_node(get(vpm1, v1));
          for(halfedge_descriptor h1 : halfedges_around_target(v1, tm1))
            add_intersection_point_to_face_and_all_edge_incident_faces(face(h2, tm2), h1, tm2, tm1, node_id);
        }
    }
  }

  struct Graph_node{
    boost::container::flat_set<Node_id> neighbors;
    unsigned degree;

    Graph_node():degree(0){}

    void insert(Node_id i){
      ++degree;
      CGAL_assertion(!neighbors.count(i));
      neighbors.insert(i);
    }

    void erase(Node_id i){
      CGAL_assertion(neighbors.count(i)!= 0);
      neighbors.erase(i);
    }
    void make_terminal() {if (degree==2) degree=45;}
    bool is_terminal()const {return degree!=2;}
    bool empty() const {return neighbors.empty();}
    Node_id top() const {return *neighbors.begin();}
    void pop() {
      CGAL_assertion(!neighbors.empty());
      neighbors.erase(neighbors.begin());
    }
  };

  /// TODO AUTOREF_TAG replace this by a lexical sort
  struct Less_for_nodes_along_an_edge{
    Node_vector& nodes;
    Node_id ref;
    Less_for_nodes_along_an_edge(Node_vector& nodes, Node_id ref)
      : nodes(nodes), ref(ref)
    {}
    bool operator()(Node_id i, Node_id j) const
    {
      return
        compare_distance_to_point(nodes.exact_node(ref),
                                  nodes.exact_node(i),
                                  nodes.exact_node(j) ) == SMALLER;
    }
  };

  template <class VPM>
  void detect_intersections_in_the_graph(const TriangleMesh& tm,
                                         const VPM& vpm,
                                         Node_id& current_node)
  {
    std::unordered_map<face_descriptor,
                       std::vector<face_descriptor> > face_intersections;
    for (typename Faces_to_nodes_map::iterator it=f_to_node.begin();
                                               it!=f_to_node.end();
                                               ++it)
    {
      face_descriptor f1 = it->first.first, f2 = it->first.second;
      CGAL_assertion( f1 < f2 );
      std::vector<face_descriptor>& inter_faces=face_intersections[f1];
      if (inter_faces.empty() || inter_faces.back()!=f2)
        face_intersections[f1].push_back(f2);
    }

    // TODO AUTOREF_TAG find a better way to avoid too many queries.
    std::map< Node_id_set*, std::vector<std::pair<std::array<std::size_t, 2>, Node_id>> > map_to_process;

    typedef std::pair<const face_descriptor, std::vector<face_descriptor> > Pair_type;
    for(Pair_type& p : face_intersections)
    {
      face_descriptor f1 = p.first;
      std::vector<face_descriptor>& inter_faces=p.second;
      std::sort(inter_faces.begin(), inter_faces.end());

      std::size_t nb_faces = inter_faces.size();
      // TODO AUTOREF_TAG handle 4 and more faces intersecting (only 3 right now)
      for(std::size_t i=0; i<nb_faces-1; ++i)
      {
        face_descriptor f2 = p.second[i];
        CGAL_assertion(f1 < f2);

        for(std::size_t j=i+1; j<nb_faces;++j)
        {
          face_descriptor f3 = p.second[j];
          CGAL_assertion(f2 < f3);
          // use lower bound to get the first entry which key is equal or larger
          // the non-coplanar entry case. That way any coplanar entry will be
          // listed afterward
          typename Faces_to_nodes_map::iterator it_seg23 =
            f_to_node.find(std::make_pair(f2, f3));

          if (it_seg23!=f_to_node.end())
          {
            std::vector<std::array<std::size_t,2> > f2f3_segments;
            it_seg23->second.get_segments(f2f3_segments);

            // look for edges between f1 and f2
            typename Faces_to_nodes_map::iterator it_seg12 =
              f_to_node.find(std::make_pair(f1, f2));
            CGAL_assertion( it_seg12 != f_to_node.end() );
            std::vector<std::array<std::size_t,2> > f1f2_segments;
            it_seg12->second.get_segments(f1f2_segments);

            // look for edges between f1 and f3
            typename Faces_to_nodes_map::iterator it_seg13 =
              f_to_node.find(std::make_pair(f1, f3));
            CGAL_assertion( it_seg13 != f_to_node.end() );
            std::vector<std::array<std::size_t,2> > f1f3_segments;
            it_seg13->second.get_segments(f1f3_segments);

            /// TODO AUTOREF_TAG shall we ignore tangency points?
            /// with the current code, Node_id_set::size()==1 is ignored as we only drop segments
            /// Actually it might be that it is not a tangency point if the third segment was considered!
            /// so not handling it is a bug

            for (const std::array<std::size_t,2>& ns12 : f1f2_segments)
            {
              for (const std::array<std::size_t,2>& ns13 : f1f3_segments)
              {
                // handle cases of segments sharing an endpoint
                if (ns12[0]==ns13[0] || ns12[0]==ns13[1] ||
                    ns12[1]==ns13[0] || ns12[1]==ns13[1] )
                {
                  Node_id common_nid, nid1, nid2;

                  if (ns12[0]==ns13[0])
                  {
                    common_nid=ns12[0];
                    nid1=ns12[1];
                    nid2=ns13[1];
                  }
                  else
                  {
                    if (ns12[0]==ns13[1])
                    {
                      common_nid=ns12[0];
                      nid1=ns12[1];
                      nid2=ns13[0];
                    }
                    else
                    {
                      if (ns12[1]==ns13[0])
                      {
                        common_nid=ns12[1];
                        nid1=ns12[0];
                        nid2=ns13[1];
                      }
                      else
                      {
                        common_nid=ns12[1];
                        nid1=ns12[0];
                        nid2=ns13[0];
                      }
                    }
                  }

                  if (nid1==nid2)
                  {
                    // shared intersection edge ( TODO what happen for boundary intersection edges)
                    throw Triple_intersection_exception();
                  }

                  typename Node_vector::Exact_kernel::Point_3
                    common_pt = nodes.exact_node(common_nid),
                    pt1 = nodes.exact_node(nid1), pt2 = nodes.exact_node(nid2);
                  if (collinear(common_pt, pt1, pt2))
                  {
                    if ( !collinear_are_ordered_along_line(pt1, common_pt, pt2)  )
                    {
                      throw Triple_intersection_exception();
                    }
                  }
                  continue;
                }

                // TODO AUTOREF_TAG there might be a better test rather than relying on constructions
                typedef typename Node_vector::Exact_kernel::Segment_3 Segment_3;
                Segment_3 s12(nodes.exact_node(ns12[0]), nodes.exact_node(ns12[1])),
                          s13(nodes.exact_node(ns13[0]), nodes.exact_node(ns13[1])),
                          s23;

                if( do_intersect(s12, s13) )
                {
                  /// TODO AUTOREF_TAG it might be the end point of a segment!
                  // we need to find which segment is the third one intersecting
                  // with the point found.

                  // first check if there is only one such edge (no test is needed then)
                  CGAL_assertion(!f2f3_segments.empty() || !"AUTOREF_TAG HANDLE ME");

                  std::array<std::size_t,2> ns23 = f2f3_segments.front();

                  if (f2f3_segments.size()!=1)
                  {
                    std::size_t k=0;
                    for (;k<f2f3_segments.size(); ++k)
                    {
                      ns23=f2f3_segments[k];
                      s23=Segment_3(nodes.exact_node(ns23[0]), nodes.exact_node(ns23[1]));
                      if (do_intersect(s12, s23))
                      {
                        CGAL_assertion(do_intersect(s13,s23));
                        break;
                      }
                    }
                    CGAL_assertion(k!=f2f3_segments.size());
                  }
                  else
                    s23=Segment_3(nodes.exact_node(ns23[0]), nodes.exact_node(ns23[1]));

                  CGAL_assertion(do_intersect(s12, s23));

                  // use s23
                  ///TODO AUTOREF_TAG the collinear test could be factorized in the do-intersect
                  /// TODO AUTOREF_TAG if we don't factorise maybe checking for collinearity with
                  ///      cross product would be cheaper?
                  if ( (collinear(s12[0], s12[1], s13[0]) && collinear(s12[0], s12[1], s13[1]) ) ||
                       (collinear(s12[0], s12[1], s23[0]) && collinear(s12[0], s12[1], s23[1]) ) ||
                       (collinear(s13[0], s13[1], s23[0]) && collinear(s13[0], s13[1], s23[1]) ) )
                  {
                    throw Triple_intersection_exception();
                  }

                  // we now considered the refinement of the 3 edges defined
                  // by the intersection of f1, f2, and f3
                  /// TODO AUTOREF_TAG the new intersection point might be the endpoint of an intersection segment!
                  nodes.add_new_node(halfedge(f1, tm),
                                     halfedge(f2, tm),
                                     halfedge(f3, tm),
                                     tm, vpm);
                  Node_id node_id=++current_node;
#ifdef CGAL_DEBUG_AUTOREFINEMENT
                  std::cerr << "New triple node " << node_id << "\n";
#endif
                  visitor.new_node_added_triple_face(node_id, f1, f2, f3, tm);

                  map_to_process[&(it_seg12->second)].push_back(std::make_pair(ns12, node_id));
                  map_to_process[&(it_seg13->second)].push_back(std::make_pair(ns13, node_id));
                  map_to_process[&(it_seg23->second)].push_back(std::make_pair(ns23, node_id));
                }
              }
            }
          }
        }
      }
    }

#ifdef CGAL_DEBUG_AUTOREFINEMENT
    std::cout << "\nAt the end of new node creation, current_node is " << current_node << "\n\n";
#endif
    typedef std::pair<Node_id_set* const, std::vector<std::pair<std::array<std::size_t,2>, Node_id> > > Node_id_set_and_nodes;
    for(Node_id_set_and_nodes& n_id_and_new_nodes : map_to_process)
    {
      Node_id_set& nids = *(n_id_and_new_nodes.first);
      CGAL_assertion(nids.size()!=1); // TODO AUTOREF_TAG handle case size = 1

      // let's abuse coplanar_segments to store refinements
      if (nids.size()==2)
      {
        nids.coplanar_segments.push_back({nids[0], nids[1]});
        nids.size_=0;
      }

      std::map<std::array<std::size_t, 2>, std::vector<Node_id> > local_map;
      for (const std::pair<std::array<std::size_t,2>, Node_id>& p : n_id_and_new_nodes.second)
      {
        CGAL_assertion(p.first[0]<p.first[1]);
        local_map[p.first].push_back(p.second);
      }

      for (std::pair<const std::array<std::size_t,2>, std::vector<Node_id> >& p : local_map)
      {
        //get the original entry and remove it
        auto it = std::find(nids.coplanar_segments.begin(), nids.coplanar_segments.end(), p.first);
        CGAL_assertion(it!=nids.coplanar_segments.end());
        nids.coplanar_segments.erase(it);

        std::vector<Node_id>& new_nodes = p.second;
        Node_id n1 = p.first[0];
        Node_id n2 = p.first[1];

        // sort node ids along the edge
        std::sort(new_nodes.begin(),
                  new_nodes.end(),
                  Less_for_nodes_along_an_edge(nodes, n1));

        // insert new segments
        Node_id prev = n1;
        new_nodes.push_back(n2); // add last node id to avoid having another case after the loop
  #ifdef CGAL_DEBUG_AUTOREFINEMENT
        std::cout << n1 << " -> " << n2 << "\n";
  #endif
        for(Node_id id : new_nodes)
        {
          nids.coplanar_segments.push_back( {prev, id} );
  #ifdef CGAL_DEBUG_AUTOREFINEMENT
          std::cerr <<"  adding " << prev << " " << id << " into "
                    << n1 << " and " << n2 <<  "\n";
  #endif
          prev=id;
        }
      }

      // update main entry
      nids.first=nids.coplanar_segments.back()[0];
      nids.second=nids.coplanar_segments.back()[1];
      nids.size_=2;
      nids.coplanar_segments.pop_back();
    }
  }

  template <class Output_iterator>
  void construct_polylines(Output_iterator out){
    typedef typename boost::property_traits<VertexPointMap1>::value_type Point_3;
    std::size_t nb_nodes=nodes.size();
    std::vector<Graph_node> graph(nb_nodes);
    //counts the number of time each node has been seen
    bool isolated_point_seen=false;
    for (typename Faces_to_nodes_map::iterator it=f_to_node.begin();it!=f_to_node.end();++it){
      const Node_id_set& segment=it->second;
      CGAL_assertion(segment.size()<=2);
      if (segment.size()==2){
        Node_id i=segment.first;
        Node_id j=segment.second;
        graph[i].insert(j);
        graph[j].insert(i);
      }
      else{
        if (segment.size()==1)
          isolated_point_seen=true; // NOT TRUE CAN BE END POINT OF POLYLINE FALLING ONTO AN INPUT EDGE
        else
        {
          CGAL_assertion(!it->second.coplanar_segments.empty());
        }
      }

      for (const std::array<std::size_t, 2>& ij : it->second.coplanar_segments)
      {
        graph[ij[0]].insert(ij[1]);
        graph[ij[1]].insert(ij[0]);
      }
    }

    CGAL_assertion(extra_terminal_nodes.empty() || doing_autorefinement);
    // these nodes are created by pinchements along an edge of the surface.
    // the node ids being the same for the two edges, the degree of the node
    // in the graph is two while it should be 3
    for(Node_id id : extra_terminal_nodes)
      graph[id].make_terminal();

    //visitor call
    visitor.annotate_graph(graph);

    //collect terminal and interior nodes
    boost::dynamic_bitset<> terminal_nodes(nb_nodes), interior_nodes(nb_nodes);
    for (std::size_t i=0;i<nb_nodes;++i)
      if (graph[i].is_terminal())
        terminal_nodes.set(i);
      else
        interior_nodes.set(i);

    //handle isolated points
    if (isolated_point_seen){
      for (std::size_t i=0;i<nb_nodes;++i)
        if (graph[i].degree==0){
          *out++=std::vector<Point_3>(1,nodes[i]);
          visitor.start_new_polyline(i,i);
          terminal_nodes.reset(i);
        }
    }

    //handle polylines
    while(terminal_nodes.any())
    {
      std::size_t i=terminal_nodes.find_first();
      Graph_node& node_i = graph[i];
      std::vector<Point_3> polyline;

      std::size_t j=node_i.top();
      visitor.start_new_polyline(i,j);
      CGAL_assertion(i!=j);
      node_i.pop();
      if (node_i.empty())
        terminal_nodes.reset(i);
      polyline.push_back(nodes[i]);
      while(true){
        Graph_node& node_j=graph[j];
        CGAL_assertion(!node_j.empty());
        node_j.erase(i);
        i=j;
        polyline.push_back(nodes[i]);
        if (node_j.is_terminal())
        {
          if (node_j.empty())
            terminal_nodes.reset(j);
          break;
        }
        else{
          j=node_j.top();
          visitor.add_node_to_polyline(j);
          node_j.pop();
          CGAL_assertion(node_j.empty());
          interior_nodes.reset(i);
        }
      }
      *out++=polyline;
    }

    //handle cycles
    while(interior_nodes.any())
    {
      std::size_t i=interior_nodes.find_first();
      Graph_node& node_i=graph[i];
      std::vector<Point_3> polyline;

      Node_id j=node_i.top();
      visitor.start_new_polyline(i,j);
      interior_nodes.reset(i);
      polyline.push_back(nodes[i]);
      Node_id first=i;
      do{
        Graph_node& node_j=graph[j];
        interior_nodes.reset(j);
        node_j.erase(i);
        i=j;
        polyline.push_back(nodes[i]);
        j=node_j.top();
        visitor.add_node_to_polyline(j);
      }while(j!=first);
      polyline.push_back(nodes[j]);// we duplicate first point for cycles
      *out++=polyline;
    }
  }

  void remove_duplicated_intersecting_edges()
  {
    std::set< std::array<Node_id,2> > already_seen;
    std::vector<typename Faces_to_nodes_map::iterator> to_erase;
    for (typename Faces_to_nodes_map::iterator it=f_to_node.begin();
          it!=f_to_node.end(); ++it)
    {
      if (it->second.size()==2)
      {
        CGAL_assertion(it->second.first < it->second.second);
        if (!already_seen.insert( {it->second.first, it->second.second} ).second)
          it->second.size_=0;
      }

      it->second.coplanar_segments.erase(
        std::remove_if(it->second.coplanar_segments.begin(),
                       it->second.coplanar_segments.end(),
                       [&already_seen](const std::array<std::size_t, 2>& a)
                       {
                         CGAL_assertion(a[0]<a[1]);
                         return !already_seen.insert(a).second;
                       }),
        it->second.coplanar_segments.end());

      if (it->second.size()==0 && it->second.coplanar_segments.empty())
        to_erase.push_back(it);
    }

    for(typename Faces_to_nodes_map::iterator it : to_erase)
      f_to_node.erase(it);
  }

  void add_common_vertices_for_pairs_of_faces_with_isolated_node(Node_id& current_node)
  {
    const TriangleMesh& tm = nodes.tm1;
    CGAL_assertion(doing_autorefinement);
    std::map<vertex_descriptor, Node_id> vertex_to_node_id;
    for (typename Faces_to_nodes_map::iterator it=f_to_node.begin();
          it!=f_to_node.end(); ++it)
    {
      if (it->second.size()!=1) continue;

      halfedge_descriptor h1 = halfedge(it->first.first, tm);
      halfedge_descriptor h2 = halfedge(it->first.second, tm);

      for (int i=0; i<3; ++i)
      {
        for(int j=0; j<3; ++j)
        {
          if ( target(h1, tm)==target(h2,tm) )
          {
            Node_id node_id = current_node+1;
            std::pair< typename std::map<vertex_descriptor, Node_id>::iterator, bool>
              insert_res = vertex_to_node_id.insert(std::make_pair(target(h1,tm), node_id));
            if (insert_res.second)
            {
              ++current_node;
              nodes.add_new_node(get(nodes.vpm1, target(h1,tm)));
              visitor.new_node_added(node_id,ON_VERTEX,h1,h2,tm,tm,true,false);
              extra_terminal_nodes.push_back(node_id);
            }
            else
              node_id = insert_res.first->second;
            it->second.insert(node_id);
            break;
          }
          h2 = next(h2, tm);
        }
        h1 = next(h1, tm);
      }
    }
  }

public:
  Intersection_of_triangle_meshes(const TriangleMesh& tm1,
                                  const TriangleMesh& tm2,
                                  const VertexPointMap1& vpm1,
                                  const VertexPointMap2& vpm2,
                                  const Node_visitor& v=Node_visitor(),
                                  const TriangleMesh* const_mesh_ptr=nullptr)
  : nodes(tm1, tm2, vpm1, vpm2)
  , visitor(v)
  , intersections(tm1, tm2, vpm1, vpm2)
  , const_mesh_ptr(const_mesh_ptr)
  {
    CGAL_precondition(is_triangle_mesh(tm1));
    CGAL_precondition(is_triangle_mesh(tm2));
    CGAL_assertion_code( doing_autorefinement=false; )
  }

  // for autorefinement
  Intersection_of_triangle_meshes(const TriangleMesh& tm,
                                  const VertexPointMap1& vpm,
                                  const Node_visitor& v=Node_visitor())
  : nodes(tm, tm, vpm, vpm)
  , visitor(v)
  {
    CGAL_precondition(is_triangle_mesh(tm));
    CGAL_assertion_code( doing_autorefinement=true; )
  }

// setting maps of non manifold features
  void set_non_manifold_feature_map_1(internal_np::Param_not_found){}
  void set_non_manifold_feature_map_2(internal_np::Param_not_found){}
  void set_non_manifold_feature_map_1(const Non_manifold_feature_map<TriangleMesh>& m)
  {
    non_manifold_feature_map_1=m;
    visitor.set_non_manifold_feature_map(nodes.tm1, non_manifold_feature_map_1);
  }
  void set_non_manifold_feature_map_2(const Non_manifold_feature_map<TriangleMesh>& m)
  {
    non_manifold_feature_map_2=m;
    visitor.set_non_manifold_feature_map(nodes.tm2, non_manifold_feature_map_2);
  }

  template <class OutputIterator>
  OutputIterator operator()(OutputIterator output,
                            bool throw_on_self_intersection,
                            bool build_polylines)
  {
    CGAL_assertion(!doing_autorefinement);

    using Point = typename boost::property_traits<VertexPointMap1>::value_type;
    using GT = typename CGAL::Kernel_traits<Point>::Kernel;
    using AABB_tree_helper_1 = CGAL::Polygon_mesh_processing::internal::AABB_tree_graph_helper<TriangleMesh, GT, VertexPointMap1>;
    using AABB_tree_helper_2 = CGAL::Polygon_mesh_processing::internal::AABB_tree_graph_helper<TriangleMesh, GT, VertexPointMap2>;
    using Tree_1 = typename AABB_tree_helper_1::Tree;
    using Tree_2 = typename AABB_tree_helper_2::Tree;
    AABB_tree_helper_1 helper_1;
    AABB_tree_helper_2 helper_2;

    const TriangleMesh& tm1=nodes.tm1;
    const TriangleMesh& tm2=nodes.tm2;
    const VertexPointMap1& vpm1=nodes.vpm1;
    const VertexPointMap2& vpm2=nodes.vpm2;

#ifdef CGAL_PMP_BENCH_FILTER_INTERSECTIONS
    Real_timer t;
    t.start();
#endif
    Bbox_3 tm1_bb=bbox(tm1, parameters::vertex_point_map(vpm1)),
           tm2_bb=bbox(tm2, parameters::vertex_point_map(vpm2));

    if (!do_overlap(tm1_bb, tm2_bb))
    {
      visitor.finalize(nodes,tm1,tm2,vpm1,vpm2,{});
      return output;
    }

    Tree_1 tree1;
    Tree_2 tree2;

    Bbox_3 bb12((std::max)(tm1_bb.xmin(),tm2_bb.xmin()), (std::max)(tm1_bb.ymin(),tm2_bb.ymin()), (std::max)(tm1_bb.zmin(),tm2_bb.zmin()),
                (std::min)(tm1_bb.xmax(),tm2_bb.xmax()), (std::min)(tm1_bb.ymax(),tm2_bb.ymax()), (std::min)(tm1_bb.zmax(),tm2_bb.zmax()));
#ifdef CGAL_PMP_BENCH_FILTER_INTERSECTIONS
    std::cout << "Compute bbox time: " << t.time() << " sec\n";
#endif

#ifdef CGAL_LINKED_WITH_TBB
    if constexpr(ConcurrencyTag::is_parallel)
    {
      oneapi::tbb::task_group tg;
      tg.run([&]{ helper_1.template build<ConcurrencyTag>(bb12, tree1, tm1, vpm1); });
                  helper_2.template build<ConcurrencyTag>(bb12, tree2, tm2, vpm2);
      tg.wait();
    }
    else
#endif
    {
      helper_1.build(bb12, tree1, tm1, vpm1);
      helper_2.build(bb12, tree2, tm2, vpm2);
    }
#ifdef CGAL_PMP_BENCH_FILTER_INTERSECTIONS
    std::cout << "Build tree: " << t.time() << std::endl;
#endif

#ifdef CGAL_LINKED_WITH_TBB
    using Face_pair_range = std::conditional_t<ConcurrencyTag::is_parallel,
                                             tbb::concurrent_vector<std::pair<face_descriptor, face_descriptor>>,
                                             std::vector<std::pair<face_descriptor, face_descriptor>>>;
#else
    using Face_pair_range = std::vector<std::pair<face_descriptor, face_descriptor>>;
#endif
    Face_pair_range pairs;
    CGAL::AABB_trees::all_pairs_of_primitives_with_overlapping_bbox(tree1, tree2, std::back_inserter(pairs), parameters::concurrency_tag(ConcurrencyTag()));
#ifdef CGAL_PMP_BENCH_FILTER_INTERSECTIONS
    std::cout << "Traversal: " << t.time() << std::endl;
#endif

    // Use the pairs from the intersection of the AABB tree to detect common vertices
    static constexpr std::size_t NOT_SHARED = (std::numeric_limits<std::size_t>::max)();
    auto is_vshared_map1 = get(CGAL::dynamic_vertex_property_t<std::size_t>(), tm1, NOT_SHARED);
    auto is_vshared_map2 = get(CGAL::dynamic_vertex_property_t<std::size_t>(), tm2, NOT_SHARED);
    std::vector<std::pair<vertex_descriptor, vertex_descriptor> > common_vertices;
    for(auto &[f1, f2]: pairs)
    {
      for (vertex_descriptor v1 : vertices_around_face(halfedge(f1, tm1), tm1))
      {
        // Use the face of halfedge of v1 to avoid testing pair of vertices several times
        halfedge_descriptor h1 = halfedge(v1, tm1);
        if (is_border(h1, tm1)) h1 = opposite(h1, tm1);
        if (face(h1, tm1) != f1) continue;

        const Point& p1 = get(vpm1, v1);
        for (vertex_descriptor v2 : vertices_around_face(halfedge(f2, tm2), tm2))
        {
          halfedge_descriptor h2 = halfedge(v2, tm2);
          if(is_border(h2, tm2)) h2 = opposite(h2, tm2);
          if(face(h2, tm2) != f2) continue;

          // the two vertices are common
          if(p1 == get(vpm2, v2)){
            put(is_vshared_map1, v1, common_vertices.size());
            put(is_vshared_map2, v2, common_vertices.size());
            common_vertices.emplace_back(v1, v2);
          }
        }
      }
    }
#ifdef CGAL_PMP_BENCH_FILTER_INTERSECTIONS
    std::cout << "Detect common vertices time: " << t.time() << " sec\n";
#endif

    std::vector<std::pair<halfedge_descriptor, halfedge_descriptor>> identical_patches;
    if (common_vertices.size()>=4) // one triangle is useless
    {
      auto is_fshared_map1 = get(CGAL::dynamic_face_property_t<bool>(), tm1, false);
      auto is_fshared_map2 = get(CGAL::dynamic_face_property_t<bool>(), tm2, false);
      auto is_eshared_map1 = get(CGAL::dynamic_edge_property_t<bool>(), tm1, false);
      auto is_eshared_map2 = get(CGAL::dynamic_edge_property_t<bool>(), tm2, false);
      bool identical_meshes = tm1_bb==tm2_bb && vertices(tm1).size()==vertices(tm2).size() && vertices(tm1).size()==common_vertices.size();

      // detect and make identical faces and edges in tm1 and tm2
      for(auto &[f1, f2]: pairs)
      {
        std::array<halfedge_descriptor, 3> h_f1 = {halfedge(f1, tm1),
                                                   next(halfedge(f1, tm1), tm1),
                                                   next(next(halfedge(f1, tm1), tm1), tm1)};
        std::array<std::size_t, 3> shared_ids = {get(is_vshared_map1, target(h_f1[0], tm1)),
                                                 get(is_vshared_map1, target(h_f1[1], tm1)),
                                                 get(is_vshared_map1, target(h_f1[2], tm1))};

        // Search equal edges
        for (int i = 0; i < 3; ++i)
        {
          const std::size_t id0 = shared_ids[i];
          const std::size_t id1 = shared_ids[(i + 1) % 3];
          if (id0 == NOT_SHARED || id1 == NOT_SHARED)
            continue;

          vertex_descriptor src = common_vertices[id0].second;
          vertex_descriptor tgt = common_vertices[id1].second;

          for (halfedge_descriptor h2 : halfedges_around_face(halfedge(f2, tm2), tm2))
          {
            if (source(h2, tm2) == src && target(h2, tm2) == tgt)
            {
              halfedge_descriptor h1 = h_f1[i];
              put(is_eshared_map1, edge(h1, tm1), true);
              put(is_eshared_map2, edge(h2, tm2), true);
              break;
            }
          }
        }

        // If edges are equal, faces are equal
        if(get(is_eshared_map1, edge(h_f1[0], tm1)) &&
           get(is_eshared_map1, edge(h_f1[1], tm1)) &&
           get(is_eshared_map1, edge(h_f1[2], tm1)))
        {
          put(is_fshared_map1, f1, true);
          put(is_fshared_map2, f2, true);
        }
      }
      if(identical_meshes)
        for(face_descriptor f1: faces(tm1))
          if(!get(is_fshared_map1, f1))
          {
            identical_meshes=false;
            break;
          }

      // TODO: we should also be able to fill coplanar_patches_of_tm[1/2] as we might exclude entirely some components
      if (!identical_meshes)
      {
        visitor.start_filtering_intersections();
#ifdef CGAL_LINKED_WITH_TBB
        if constexpr (ConcurrencyTag::is_parallel)
        {
          tbb::parallel_for(std::size_t(0), pairs.size(), [&](std::size_t i){
            auto [f1, f2] = pairs[i];
            intersections(f1, f2);
          });
        }
        else
#endif
        {
          for(auto [f1, f2] : pairs)
            intersections(f1, f2);
        }
        visitor.end_filtering_intersections();

        // dumping shared edges in output
        if constexpr (!std::is_same_v<OutputIterator, Emptyset_iterator>)
        {
          typedef typename boost::property_traits<VertexPointMap1>::value_type Point_3;
          for (edge_descriptor e : edges(tm1))
          {
            if (get(is_eshared_map1, e))
            {
              std::vector<Point_3> polyline;
              polyline.push_back(get(vpm1, source(e,tm1)));
              polyline.push_back(get(vpm1, target(e,tm1)));
              *output++=polyline;
            }
          }
        }
      }
      else
      {
        if constexpr (!std::is_same_v<OutputIterator, Emptyset_iterator>)
        {
          typedef typename boost::property_traits<VertexPointMap1>::value_type Point_3;
          for (edge_descriptor e : edges(tm1))
          {

            std::vector<Point_3> polyline;
            polyline.push_back(get(vpm1, source(e,tm1)));
            polyline.push_back(get(vpm1, target(e,tm1)));
            *output++=polyline;
          }
        }
        visitor.inputs_are_two_identical_meshes();
        visitor.finalize(nodes,tm1,tm2,vpm1,vpm2, identical_patches);

        return output;
      }
    }
    else
    {
      Static_boolean_property_map<face_descriptor,false> is_fshared_map;
      Static_boolean_property_map<edge_descriptor,false> is_eshared_map;

      visitor.start_filtering_intersections();
#ifdef CGAL_LINKED_WITH_TBB
      if constexpr (ConcurrencyTag::is_parallel)
      {
        tbb::parallel_for(std::size_t(0), pairs.size(), [&](std::size_t i){
          auto [f1, f2] = pairs[i];
          intersections(f1, f2);
        });
      }
      else
#endif
      {
        for(auto [f1, f2] : pairs)
          intersections(f1, f2);
      }
      visitor.end_filtering_intersections();
    }
#ifdef CGAL_PMP_BENCH_FILTER_INTERSECTIONS
    std::cout << "filtering intersections time: " << t.time() << " sec\n";
#endif

    Node_id current_node((std::numeric_limits<Node_id>::max)());
    CGAL_assertion(current_node+1==0);
    // TODO: handle non-manifold edges in coplanar
    //first handle coplanar triangles
    std::map<vertex_descriptor, Node_id> vids1;
    // if (&tm1<&tm2)
    //   compute_intersection_of_coplanar_faces(current_node, tm1, tm2, vpm1, vpm2, non_manifold_feature_map_1, non_manifold_feature_map_2, &vids1);
    // else
    //   compute_intersection_of_coplanar_faces(current_node, tm2, tm1, vpm2, vpm1, non_manifold_feature_map_2, non_manifold_feature_map_1, nullptr);

    // look for border halfedges of common faces
    // for (auto [h1, h2] : identical_patches)
    // {
    //   bool same_ori = (get(vpm1, target(h1, tm1))==get(vpm2, target(h2, tm2)));

    //   for (int l=0; l<3; ++l)
    //   {
    //     if (is_border(opposite(h1, tm1), tm1) || is_border(opposite(h2, tm2), tm2))
    //     {
    //       Node_id_set& node_id_set = f_to_node[std::make_pair(face(h1, tm1), face(h2, tm2))];
    //       auto same_ori_h2 = same_ori ? h2 : opposite(h2,tm2);
    //       CGAL_assertion(get(vpm1, source(h1, tm1))==get(vpm2, source(same_ori_h2, tm2)));
    //       CGAL_assertion(get(vpm1, target(h1, tm1))==get(vpm2, target(same_ori_h2, tm2)));

    //       auto insert_res = vids1.emplace(source(h1, tm1), current_node+1);
    //       if ( insert_res.second )
    //       {
    //         ++current_node;
    //         nodes.add_new_node(get(vpm1,source(h1, tm1)));
    //         handle_coplanar_case_VERTEX_VERTEX(opposite(h1, tm1), opposite(same_ori_h2, tm2), tm1, tm2, non_manifold_feature_map_1, non_manifold_feature_map_2, current_node, true);
    //       }
    //       std::size_t nid1=insert_res.first->second;
    //       insert_res = vids1.emplace(target(h1, tm1), current_node+1);
    //       if ( insert_res.second )
    //       {
    //         ++current_node;
    //         nodes.add_new_node(get(vpm1, target(h1, tm1)));
    //         handle_coplanar_case_VERTEX_VERTEX(h1, same_ori_h2, tm1, tm2, non_manifold_feature_map_1, non_manifold_feature_map_2, current_node, true);
    //       }
    //       std::size_t nid2=insert_res.first->second;
    //       node_id_set.insert(nid1,nid2);
    //     }

    //     h1=next(h1,tm1);
    //     if (same_ori)
    //       h2=next(h2, tm2);
    //     else
    //       h2=prev(h2, tm2);
    //   }
    // }

    visitor.set_number_of_intersection_points_from_coplanar_faces(current_node+1);
    if (!intersections.coplanar_faces.empty())
      visitor.input_have_coplanar_faces();

    //compute intersection points of segments and triangles.
    //build the nodes of the graph and connectivity infos
    compute_intersection_points(tm1, tm2, vpm1, vpm2, non_manifold_feature_map_1, non_manifold_feature_map_2, current_node);
#ifdef CGAL_PMP_BENCH_FILTER_INTERSECTIONS
    std::cout << "compute intersections node time: " << t.time() << " sec\n";
#endif

    visitor.check_no_duplicates(nodes);

    if (!build_polylines){
      visitor.finalize(nodes,tm1,tm2,vpm1,vpm2, identical_patches);
      return output;
    }
    //remove duplicated intersecting edges:
    //  In case two faces are incident along an intersection edge coplanar
    //  in a face of another polyhedron (and one extremity inside the face),
    //  the intersection will be reported twice. We kept track
    //  (check_coplanar_edge(s)) of this so that,
    //  we can remove one intersecting edge out of the two
    remove_duplicated_intersecting_edges();

#if 0
    //collect connectivity infos and create polylines
    if ( Node_visitor::do_need_vertex_graph )
#endif
      //using the graph approach (at some point we know all
      // connections between intersection points)
      construct_polylines(output);
#if 0
    else
      construct_polylines_with_info(nodes,out); //direct construction by propagation
#endif
#ifdef CGAL_PMP_BENCH_FILTER_INTERSECTIONS
    std::cout << "before finalize time: " << t.time() << " sec\n";
#endif
    visitor.finalize(nodes,tm1,tm2,vpm1,vpm2, identical_patches);

    return output;
  }

  //for autorefinement
  template <class OutputIterator>
  OutputIterator operator()(OutputIterator output,
                            bool build_polylines)
  {
    CGAL_assertion(doing_autorefinement);

    const TriangleMesh& tm=nodes.tm1;
    const VertexPointMap1& vpm=nodes.vpm1;

    // filter_intersections(tm, vpm);

    Node_id current_node((std::numeric_limits<Node_id>::max)());
    CGAL_assertion(current_node+1==0);

    //first handle coplanar triangles
    compute_intersection_of_coplanar_faces(current_node, tm, tm, vpm, vpm, non_manifold_feature_map_1, non_manifold_feature_map_1);
    // if (!coplanar_faces.empty())
      visitor.input_have_coplanar_faces();

    // CGAL_assertion(ltm_edge_to_stm_faces.empty());

    //compute intersection points of segments and triangles.
    //build the nodes of the graph and connectivity infos
    // compute_intersection_points(tm1_edge_to_tm2_faces, tm, tm, vpm, vpm, non_manifold_feature_map_1, non_manifold_feature_map_1, current_node);

    if (!build_polylines){
      visitor.finalize(nodes,tm,tm,vpm,vpm,{});
      return output;
    }
    //remove duplicated intersecting edges:
    //  In case two faces are incident along an intersection edge coplanar
    //  in a face of another polyhedron (and one extremity inside the face),
    //  the intersection will be reported twice. We kept track
    //  (check_coplanar_edge(s)) of this so that,
    //  we can remove one intersecting edge out of the two
/// TODO AUTOREF_TAG does this happen in coplanar cases only? + shall we do it have new edge splitting?
    remove_duplicated_intersecting_edges();


    // If a pair of faces defines an isolated node, check if they share a common
    // vertex and create a new node in that case.
    add_common_vertices_for_pairs_of_faces_with_isolated_node(current_node);

    detect_intersections_in_the_graph(tm, vpm, current_node);
#if 0
    //collect connectivity infos and create polylines
    if ( Node_visitor::do_need_vertex_graph )
#endif
      //using the graph approach (at some point we know all
      // connections between intersection points)
      construct_polylines(output);
#if 0
    else
      construct_polylines_with_info(nodes,out); //direct construction by propagation
#endif

    visitor.finalize(nodes,tm,tm,vpm,vpm,{});

    return output;
  }

};

} } } // CGAL::Polygon_mesh_processing::Corefinement

#endif //CGAL_POLYGON_MESH_PROCESSING_INTERNAL_COREFINEMENT_INTERSECTION_IMPL_H
