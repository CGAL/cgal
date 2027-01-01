// Copyright (c) 2025 GeometryFactory (France).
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


#ifndef CGAL_POLYGON_MESH_PROCESSING_CLIP_CONVEX_H
#define CGAL_POLYGON_MESH_PROCESSING_CLIP_CONVEX_H

#include <CGAL/license/Polygon_mesh_processing/corefinement.h>

#include <CGAL/Polygon_mesh_processing/internal/Corefinement/Default_user_visitor.h>

#include <CGAL/boost/graph/named_params_helper.h>
#include <CGAL/Named_function_parameters.h>
#include <CGAL/Polygon_mesh_processing/triangulate_faces.h>

#include <boost/property_map/function_property_map.hpp>

#include <algorithm>
#include <array>
#include <map>
#include <vector>

namespace CGAL {
namespace Polygon_mesh_processing {
namespace internal {

template<class Visitor, class PolygonMesh>
struct Wrap_visitor_for_triangulation: public Triangulate_faces::Default_visitor<PolygonMesh>
{
  Wrap_visitor_for_triangulation(const PolygonMesh &pm, Visitor &v): pm(pm), visitor(v){}

  typedef typename boost::graph_traits<PolygonMesh>::face_descriptor face_descriptor;
  typedef typename boost::graph_traits<PolygonMesh>::vertex_descriptor vertex_descriptor;

  void before_subface_creations(face_descriptor f_old) {
    visitor.before_subface_creations(f_old, pm);
  }
  void after_subface_creations() {
    visitor.after_subface_creations(pm);
  }
  void after_subface_created(face_descriptor f_new) {
    visitor.after_subface_created(f_new, pm);
  }

private:
  const PolygonMesh &pm;
  Visitor &visitor;
};

/**
  * Given a convex mesh and a plane, return an halfedge crossing the plane from a vertex on positive side to a vertex on the plane or the negative side.
  * Return a null halfedge if the mesh and the plane do not intersect.
  */
template <class PolygonMesh, class NamedParameters =  parameters::Default_named_parameters>
typename boost::graph_traits<PolygonMesh>::halfedge_descriptor
find_crossing_edge(PolygonMesh& pm,
                   const typename GetGeomTraits<PolygonMesh, NamedParameters>::type::Plane_3& plane,
                   const NamedParameters& np = parameters::default_values(),
                   typename boost::graph_traits<PolygonMesh>::face_descriptor plane_fd = boost::graph_traits<PolygonMesh>::null_face(),
                   bool clear_if_positive = true)
{
  using parameters::choose_parameter;
  using parameters::get_parameter;

  // graph typedefs
  using BGT = boost::graph_traits<PolygonMesh>;
  using halfedge_descriptor = typename BGT::halfedge_descriptor;
  using vertex_descriptor = typename BGT::vertex_descriptor;
  using face_descriptor = typename BGT::face_descriptor;

  if(vertices(pm).empty())
    return BGT::null_halfedge();

  // np typedefs
  using GT = typename GetGeomTraits<PolygonMesh, NamedParameters>::type;
  GT traits = choose_parameter<GT>(get_parameter(np, internal_np::geom_traits));

  using Direction_3 = typename GT::Direction_3;

  auto vpm = choose_parameter(get_parameter(np, internal_np::vertex_point),
                              get_property_map(vertex_point, pm));

  auto oriented_side = traits.oriented_side_3_object();
  auto normal = traits.construct_orthogonal_vector_3_object();
  auto direction = traits.construct_direction_3_object();
  auto cpad = traits.compare_projection_along_direction_3_object();
  Direction_3 dir = direction(normal(plane));

  // ____________________ Find a crossing edge _____________________

  vertex_descriptor start = choose_parameter(get_parameter(np, internal_np::starting_vertex_descriptor), *vertices(pm).begin());
  vertex_descriptor src = start;
  vertex_descriptor trg;
  Orientation direction_to_zero = oriented_side(plane, get(vpm, src));

  bool is_crossing_edge=false;
  if(direction_to_zero!=EQUAL){
    do{
      bool is_local_max=true;
      for(auto v: vertices_around_target(src ,pm)){
        // Check if v in the direction to the plane
        if(cpad(get(vpm, src), get(vpm, v), dir) == direction_to_zero){
          if(oriented_side(plane, get(vpm, v))!= direction_to_zero){
            // Fund a crossing edge
            trg = v;
            is_crossing_edge=true;
          } else {
            // Continue from v
            src = v;
          }
          is_local_max=false; // repeat with the new vertex
          break;
        }
      }
      // No intersection with the plane, kernel is either empty or full
      if(is_local_max){
        if(clear_if_positive && direction_to_zero==POSITIVE)
          clear(pm); // The result is empty
        return BGT::null_halfedge();
      }
    } while(!is_crossing_edge);
  } else {
    // src on the plane
    trg=src;
  }

  if(oriented_side(plane, get(vpm, trg))==EQUAL && direction_to_zero!=POSITIVE){
    // Search a vertex around trg coming from positive side
    bool no_positive_side = true;
    for(auto v: vertices_around_target(trg ,pm)){
      Oriented_side side_v = oriented_side(plane, get(vpm, v));
      if(side_v==ON_POSITIVE_SIDE){
        src = v;
        no_positive_side = false;
        break;
      }
    }

    // Nothing on positive side
    if(no_positive_side){
      if constexpr(!parameters::is_default_parameter<NamedParameters, internal_np::face_to_face_map_t>::value){
        // Search a coplanar face
        for(auto h: halfedges_around_target(trg ,pm)){
          Oriented_side side_src = oriented_side(plane, get(vpm, source(h, pm)));
          Oriented_side side_next_target = oriented_side(plane, get(vpm, target(next(h, pm), pm)));
          if(side_src == ON_ORIENTED_BOUNDARY && side_next_target == ON_ORIENTED_BOUNDARY){
            // Coplanar face
            using Default_f2f_map = boost::associative_property_map<std::map<face_descriptor, face_descriptor>>;
            auto f2f = choose_parameter<Default_f2f_map>(get_parameter(np, internal_np::face_to_face_map));
            put(f2f, face(h, pm), plane_fd);
          }
        }
      }
      return BGT::null_halfedge();
    }
  } else if(direction_to_zero==NEGATIVE){
    // Orient the edge from positive to negative
    std::swap(src, trg);
  }

  halfedge_descriptor he = halfedge(src, trg, pm).first;
  if(is_border(he, pm)){
    halfedge_descriptor opp = opposite(he, pm);
    if(is_border(opp, pm))
      return BGT::null_halfedge();
    halfedge_descriptor h_scan = next(opp, pm);
    while(oriented_side(plane, get(vpm, target(h_scan, pm))) == ON_POSITIVE_SIDE)
      h_scan = next(h_scan, pm);
    he = h_scan;
  }

  CGAL_assertion(!is_border(he, pm));
  CGAL_assertion(oriented_side(plane, get(vpm, source(he, pm))) == ON_POSITIVE_SIDE);
  CGAL_assertion(oriented_side(plane, get(vpm, target(he, pm))) != ON_POSITIVE_SIDE);

  return he;
}

template <bool is_f2f_map, class PolygonMesh, class Visitor, class F2FMap>
void triangulate_split_face_side(typename boost::graph_traits<PolygonMesh>::halfedge_descriptor h,
                                 PolygonMesh& pm,
                                 Visitor& visitor,
                                 F2FMap& f2f)
{
  if(!is_triangle(h, pm)){
    visitor.before_subface_created(pm);
    visitor.before_subface_creations(face(h, pm), pm);
    auto newh = CGAL::Euler::split_face(h, next(next(h, pm), pm), pm);
    if constexpr(is_f2f_map)
      put(f2f, face(opposite(newh, pm), pm), get(f2f, face(newh, pm)));
    visitor.after_subface_created(face(opposite(newh, pm), pm), pm);
    visitor.after_subface_creations(pm);
    visitor.add_retriangulation_edge(newh, pm);
  }
}

/**
  * Given a convex mesh, a plane and an halfedge crossing the plane from positive side, refine the mesh with the plane
  * Go in the opposite direction, use only for input with boundaries
  */
template <class PolygonMesh, class Plane_3, class NamedParameters =  parameters::Default_named_parameters>
std::vector<typename boost::graph_traits<PolygonMesh>::halfedge_descriptor>
refine_convex_with_plane_using_opposite_direction(PolygonMesh& pm,
                                                  const Plane_3& plane,
                                                  typename boost::graph_traits<PolygonMesh>::halfedge_descriptor h,
                                                  const NamedParameters& np = parameters::default_values(),
                                                  bool triangulate_both_sides = false)
{
  using parameters::choose_parameter;
  using parameters::get_parameter;
  using parameters::get_parameter_reference;

  // graph typedefs
  using BGT = boost::graph_traits<PolygonMesh>;
  using face_descriptor = typename BGT::face_descriptor;
  using halfedge_descriptor = typename BGT::halfedge_descriptor;
  using vertex_descriptor = typename BGT::vertex_descriptor;

  // np typedefs
  using Default_visitor = Corefinement::Default_visitor<PolygonMesh>;
  using Visitor_ref = typename internal_np::Lookup_named_param_def<internal_np::visitor_t, NamedParameters, Default_visitor>::reference;
  using GT = typename GetGeomTraits<PolygonMesh, NamedParameters>::type;
  GT traits = choose_parameter<GT>(get_parameter(np, internal_np::geom_traits));

  using Default_f2f_map = boost::associative_property_map<std::map<face_descriptor, face_descriptor>>;
  constexpr bool is_f2f_map = !parameters::is_default_parameter<NamedParameters, internal_np::face_to_face_map_t>::value;
  auto f2f = choose_parameter<Default_f2f_map>(get_parameter(np, internal_np::face_to_face_map));

  Default_visitor default_visitor;
  Visitor_ref visitor = choose_parameter(get_parameter_reference(np, internal_np::visitor), default_visitor);
  // constexpr bool has_visitor = !std::is_same_v<Default_visitor, std::remove_cv_t<std::remove_reference_t<Visitor_ref>>>;

  auto vpm = choose_parameter(get_parameter(np, internal_np::vertex_point),
                              get_property_map(vertex_point, pm));

  // config flags
  bool triangulate = !choose_parameter(get_parameter(np, internal_np::do_not_triangulate_faces), true);

  auto oriented_side = traits.oriented_side_3_object();
  auto intersection_point = traits.construct_plane_line_intersection_point_3_object();

  // ____ Cut the convex along the plane by marching along crossing edges starting from the previous edge _____
  std::vector<halfedge_descriptor> boundaries;

  if(oriented_side(plane, get(vpm, target(h,pm)))!=ON_ORIENTED_BOUNDARY)
  {
    // split the first edge
    auto pts = make_sorted_pair(get(vpm, source(h, pm)), get(vpm, target(h, pm)));
    typename GT::Point_3 ip = intersection_point(plane, pts.first, pts.second);
    visitor.before_edge_split(h, pm);
    h = CGAL::Euler::split_edge(h, pm);
    put(vpm, target(h, pm), ip);
    visitor.new_vertex_added((std::numeric_limits<std::size_t>::max)(), target(h,pm), pm);
    visitor.edge_split(h, pm);
    visitor.after_edge_split();
  }

  vertex_descriptor v_start = target(h, pm);
  halfedge_descriptor h_start=h;
  do{
    halfedge_descriptor h_previous = h;
    CGAL_assertion(oriented_side(plane, get(vpm, source(h,pm)))==ON_NEGATIVE_SIDE);
    CGAL_assertion(oriented_side(plane, get(vpm, target(h,pm)))==ON_ORIENTED_BOUNDARY);

    h = next(h, pm);
    Oriented_side side_trg = oriented_side(plane, get(vpm, target(h,pm)));

    if(side_trg != ON_POSITIVE_SIDE){
      // The face does not cross the plane, we look for a face incident to the same vertex than h that crosses the plane.
      while(side_trg == ON_ORIENTED_BOUNDARY){
        // The edge is along the plane, add it to boundaries
        boundaries.emplace_back(h);
        set_halfedge(target(h, pm), h, pm);
        h = next(h, pm);
        side_trg=oriented_side(plane, get(vpm, target(h,pm)));
      }
      // continue on next face
      h = opposite(h, pm);

      // if h is a border, end the function
      if(is_border(h, pm)){
        CGAL_assertion(is_valid_polygon_mesh(pm));
        return boundaries;
      }
      continue;
    }

    // Search a crossing edge
    h = next(h, pm);
    side_trg=oriented_side(plane, get(vpm, target(h,pm)));
    while(side_trg == ON_POSITIVE_SIDE){
      h = next(h,pm);
      side_trg=oriented_side(plane, get(vpm, target(h,pm)));
    }

    if(side_trg != ON_ORIENTED_BOUNDARY){
      // Split the edge
      auto pts = make_sorted_pair(get(vpm, source(h,pm)), get(vpm, target(h,pm)));
      typename GT::Point_3 ip = intersection_point(plane, pts.first, pts.second);
      visitor.before_edge_split(h, pm);
      h = CGAL::Euler::split_edge(h, pm);
      put(vpm, target(h, pm), ip);
      visitor.new_vertex_added((std::numeric_limits<std::size_t>::max)(), target(h,pm), pm);
      visitor.edge_split(h, pm);
      visitor.after_edge_split();
    }

    // Split the face
    visitor.before_subface_created(pm);
    visitor.before_subface_creations(face(h, pm), pm);
    halfedge_descriptor sh = CGAL::Euler::split_face(h_previous, h, pm);
    if constexpr(is_f2f_map)
      put(f2f, face(opposite(sh, pm), pm), get(f2f, face(sh, pm)));

    visitor.after_subface_created(face(h, pm), pm);
    visitor.after_subface_creations(pm);
    boundaries.emplace_back(sh);
    set_halfedge(target(sh, pm), sh, pm);
    visitor.add_retriangulation_edge(sh, pm);

    // The input is assumed to be triangulated
    CGAL_assertion(target(sh, pm) == target(h, pm));
    halfedge_descriptor h_next = opposite(next(sh, pm), pm);
    if (triangulate){
      triangulate_split_face_side<is_f2f_map>(opposite(sh, pm), pm, visitor, f2f);
      if (triangulate_both_sides)
        triangulate_split_face_side<is_f2f_map>(sh, pm, visitor, f2f);
    }

    h = h_next;

    // if h is a border, end the function
    if(is_border(h, pm)){
      CGAL_assertion(is_valid_polygon_mesh(pm));
      return boundaries;
    }

    // During the loop, if a mesh vertex lies on the plane, we look for a face incident to that vertex that crosses the plane.
    // The second part of the while-condition ensures we don't exit prematurely
  } while(target(h, pm)!=v_start || (boundaries.empty() && h!=h_start));

  CGAL_assertion(is_valid_polygon_mesh(pm));
  return boundaries;
}

/**
  * Given a convex mesh, a plane and an halfedge crossing the plane from positive side, refine the mesh with the plane
  */
template <class PolygonMesh, class Plane_3, class NamedParameters =  parameters::Default_named_parameters>
std::vector<typename boost::graph_traits<PolygonMesh>::halfedge_descriptor>
refine_convex_with_plane(PolygonMesh& pm,
                         const Plane_3& plane,
                         typename boost::graph_traits<PolygonMesh>::halfedge_descriptor h,
                         const NamedParameters& np = parameters::default_values(),
                         bool triangulate_both_sides = false)
{
  using parameters::choose_parameter;
  using parameters::get_parameter;
  using parameters::get_parameter_reference;

  // graph typedefs
  using BGT = boost::graph_traits<PolygonMesh>;
  using face_descriptor = typename BGT::face_descriptor;
  using halfedge_descriptor = typename BGT::halfedge_descriptor;
  using vertex_descriptor = typename BGT::vertex_descriptor;

  // np typedefs
  using Default_visitor = Corefinement::Default_visitor<PolygonMesh>;
  using Visitor_ref = typename internal_np::Lookup_named_param_def<internal_np::visitor_t, NamedParameters, Default_visitor>::reference;
  using GT = typename GetGeomTraits<PolygonMesh, NamedParameters>::type;
  GT traits = choose_parameter<GT>(get_parameter(np, internal_np::geom_traits));

  using Default_f2f_map = boost::associative_property_map<std::map<face_descriptor, face_descriptor>>;
  constexpr bool is_f2f_map = !parameters::is_default_parameter<NamedParameters, internal_np::face_to_face_map_t>::value;
  auto f2f = choose_parameter<Default_f2f_map>(get_parameter(np, internal_np::face_to_face_map));

  Default_visitor default_visitor;
  Visitor_ref visitor = choose_parameter(get_parameter_reference(np, internal_np::visitor), default_visitor);
  // constexpr bool has_visitor = !std::is_same_v<Default_visitor, std::remove_cv_t<std::remove_reference_t<Visitor_ref>>>;

  auto vpm = choose_parameter(get_parameter(np, internal_np::vertex_point),
                              get_property_map(vertex_point, pm));

  // config flags
  bool triangulate = !choose_parameter(get_parameter(np, internal_np::do_not_triangulate_faces), true);

  auto oriented_side = traits.oriented_side_3_object();
  auto intersection_point = traits.construct_plane_line_intersection_point_3_object();

  // ____ Cut the convex along the plane by marching along crossing edges starting from the previous edge _____
  std::vector<halfedge_descriptor> boundaries;

  bool first_edge_split = false;
  if(oriented_side(plane, get(vpm, target(h,pm)))!=ON_ORIENTED_BOUNDARY)
  {
    first_edge_split = true;
    // split the first edge
    auto pts = make_sorted_pair(get(vpm, source(h, pm)), get(vpm, target(h, pm)));
    typename GT::Point_3 ip = intersection_point(plane, pts.first, pts.second);
    visitor.before_edge_split(h, pm);
    h = CGAL::Euler::split_edge(h, pm);
    put(vpm, target(h, pm), ip);
    visitor.new_vertex_added((std::numeric_limits<std::size_t>::max)(), target(h,pm), pm);
    visitor.edge_split(h, pm);
    visitor.after_edge_split();
  }

  vertex_descriptor v_start = target(h, pm);
  halfedge_descriptor h_start=h;
  // Capture before split_face() in the forward loop rewires next(h_start, pm)
  halfedge_descriptor h_opp_init = (first_edge_split && !is_border(opposite(h_start, pm), pm))
                                   ? opposite(next(h_start, pm), pm)
                                   : BGT::null_halfedge();

  // Continue in the opposite direction if h_start is not on a boundary
  auto finish_at_boundary = [&]() -> std::vector<halfedge_descriptor>
  {
    halfedge_descriptor opp = opposite(h_start, pm);
    if(is_border(opp, pm)){
      CGAL_assertion(is_valid_polygon_mesh(pm));
      return boundaries;
    }

    halfedge_descriptor h_opp = h_opp_init;
    std::vector<halfedge_descriptor> extra_on_plane;
    if(!first_edge_split){
      halfedge_descriptor h_rev = opp;
      while(!is_border(h_rev, pm) && h_rev != h_start){
        halfedge_descriptor h_in = prev(h_rev, pm);
        Oriented_side s = oriented_side(plane, get(vpm, source(h_in, pm)));
        if(s == ON_NEGATIVE_SIDE){
          h_opp = h_in;
          break;
        }
        if(s == ON_ORIENTED_BOUNDARY && is_border(opposite(h_in, pm), pm))
          extra_on_plane.push_back(h_in);
        h_rev = opposite(h_in, pm);
      }
    }

    if(h_opp == BGT::null_halfedge()){
      boundaries.insert(boundaries.begin(), extra_on_plane.rbegin(), extra_on_plane.rend());
      CGAL_assertion(is_valid_polygon_mesh(pm));
      return boundaries;
    }

    auto other_direction_boundaries = refine_convex_with_plane_using_opposite_direction(pm, plane, h_opp, np, triangulate_both_sides);
    std::vector<halfedge_descriptor> combined;
    combined.reserve(other_direction_boundaries.size() + extra_on_plane.size() + boundaries.size());
    for(auto it = other_direction_boundaries.rbegin(); it != other_direction_boundaries.rend(); ++it)
      combined.push_back(opposite(*it, pm));
    for(auto it = extra_on_plane.rbegin(); it != extra_on_plane.rend(); ++it)
      combined.push_back(*it);
    combined.insert(combined.end(), boundaries.begin(), boundaries.end());
    CGAL_assertion(is_valid_polygon_mesh(pm));
    return combined;
  };

  do{
    halfedge_descriptor h_previous = h;
    CGAL_assertion(oriented_side(plane, get(vpm, source(h,pm)))==ON_POSITIVE_SIDE);
    CGAL_assertion(oriented_side(plane, get(vpm, target(h,pm)))==ON_ORIENTED_BOUNDARY);

    h = next(h, pm);
    Oriented_side side_trg = oriented_side(plane, get(vpm, target(h,pm)));

    if(side_trg != ON_NEGATIVE_SIDE){
      // The face does not cross the plane, we look for a face incident to the same vertex than h that crosses the plane.
      while(side_trg == ON_ORIENTED_BOUNDARY){
        // The edge is along the plane, add it to boundaries
        boundaries.emplace_back(h);
        set_halfedge(target(h, pm), h, pm);
        h = next(h, pm);
        side_trg=oriented_side(plane, get(vpm, target(h,pm)));
      }
      // continue on next face
      h = opposite(h, pm);

      // Specific case with boundaries, we explore in the opposite direction
      if(is_border(h, pm))
        return finish_at_boundary();
      continue;
    }

    // Search a crossing edge
    h = next(h, pm);
    side_trg=oriented_side(plane, get(vpm, target(h,pm)));
    while(side_trg == ON_NEGATIVE_SIDE){
      h = next(h,pm);
      side_trg=oriented_side(plane, get(vpm, target(h,pm)));
    }

    if(side_trg != ON_ORIENTED_BOUNDARY){
      // Split the edge
      auto pts = make_sorted_pair(get(vpm, source(h,pm)), get(vpm, target(h,pm)));
      typename GT::Point_3 ip = intersection_point(plane, pts.first, pts.second);
      visitor.before_edge_split(h, pm);
      h = CGAL::Euler::split_edge(h, pm);
      put(vpm, target(h, pm), ip);
      visitor.new_vertex_added((std::numeric_limits<std::size_t>::max)(), target(h,pm), pm);
      visitor.edge_split(h, pm);
      visitor.after_edge_split();
    }

    // Split the face
    visitor.before_subface_created(pm);
    visitor.before_subface_creations(face(h, pm), pm);
    halfedge_descriptor sh = CGAL::Euler::split_face(h_previous, h, pm);
    if constexpr(is_f2f_map)
      put(f2f, face(opposite(sh, pm), pm), get(f2f, face(sh, pm)));

    visitor.after_subface_created(face(h, pm), pm);
    visitor.after_subface_creations(pm);
    boundaries.emplace_back(sh);
    set_halfedge(target(sh, pm), sh, pm);
    visitor.add_retriangulation_edge(sh, pm);

    // The input is assumed to be triangulated
    CGAL_assertion(target(sh, pm) == target(h, pm));
    halfedge_descriptor h_next = opposite(next(sh, pm), pm);
    if (triangulate){
      triangulate_split_face_side<is_f2f_map>(opposite(sh, pm), pm, visitor, f2f);
      if (triangulate_both_sides)
        triangulate_split_face_side<is_f2f_map>(sh, pm, visitor, f2f);
    }

    h = h_next;

    // Specific case with boundaries, we explore in the opposite direction
    if(is_border(h, pm))
      return finish_at_boundary();

    // During the loop, if a mesh vertex lies on the plane, we look for a face incident to that vertex that crosses the plane.
    // The second part of the while-condition ensures we don't exit prematurely
  } while(target(h, pm)!=v_start || (boundaries.empty() && h!=h_start));

  CGAL_assertion(is_valid_polygon_mesh(pm));
  return boundaries;
}

/**
  * Given a mesh, a cycle of halfedges forming a boundary and a vertex, remove all connected elements to the vertex without crossing the boundary
  */
template <class PolygonMesh, class NamedParameters =  parameters::Default_named_parameters>
typename boost::graph_traits<PolygonMesh>::vertex_descriptor
remove_bounded_region_and_fill(PolygonMesh& pm,
                               const std::vector<typename boost::graph_traits<PolygonMesh>::halfedge_descriptor> &boundaries,
                               typename boost::graph_traits<PolygonMesh>::vertex_descriptor inside_vertex,
                               const NamedParameters& np = parameters::default_values(),
                               typename boost::graph_traits<PolygonMesh>::face_descriptor plane_fd = boost::graph_traits<PolygonMesh>::null_face())
{
  using parameters::choose_parameter;
  using parameters::is_default_parameter;
  using parameters::get_parameter;
  using parameters::get_parameter_reference;

  // graph typedefs
  using BGT = boost::graph_traits<PolygonMesh>;
  using face_descriptor = typename BGT::face_descriptor;
  using edge_descriptor = typename BGT::edge_descriptor;
  using halfedge_descriptor = typename BGT::halfedge_descriptor;
  using vertex_descriptor = typename BGT::vertex_descriptor;

  // np typedefs
  using Default_visitor = Corefinement::Default_visitor<PolygonMesh>;
  using Visitor_ref = typename internal_np::Lookup_named_param_def<internal_np::visitor_t, NamedParameters, Default_visitor>::reference;
  using GT = typename GetGeomTraits<PolygonMesh, NamedParameters>::type;
  // GT traits = choose_parameter<GT>(get_parameter(np, internal_np::geom_traits));

  using Point_3 = typename GT::Point_3;

  constexpr bool update_bbox = !is_default_parameter<NamedParameters, internal_np::bounding_box_t>::value;
  Bbox_3* bbox_pointer = nullptr;
  std::array<vertex_descriptor, 6>* bbox_vertices_pointer = nullptr;

  if constexpr (update_bbox){
    bbox_pointer = get_parameter(np, internal_np::bounding_box).first;
    bbox_vertices_pointer = get_parameter(np, internal_np::bounding_box).second;
  }

  Default_visitor default_visitor;
  Visitor_ref visitor = choose_parameter(get_parameter_reference(np, internal_np::visitor), default_visitor);
  constexpr bool has_visitor = !std::is_same_v<Default_visitor, std::remove_cv_t<std::remove_reference_t<Visitor_ref>>>;

  // Used only if do_triangulate_faces or bounding_box check
  auto vpm = choose_parameter(get_parameter(np, internal_np::vertex_point),
                              get_property_map(vertex_point, pm));

  // config flags
  bool clip_volume =  choose_parameter(get_parameter(np, internal_np::clip_volume), true);
  bool triangulate = !choose_parameter(get_parameter(np, internal_np::do_not_triangulate_faces), true);

  // ________________________ Remove the negative side _________________________
  std::vector<vertex_descriptor> vertices_to_remove;
  std::vector<edge_descriptor> edges_to_remove;
  std::vector<face_descriptor> faces_to_remove;

  std::vector<halfedge_descriptor> boundary_edges;
  std::vector<vertex_descriptor> boundary_vertices;
  boundary_edges.reserve(boundaries.size());
  boundary_vertices.reserve(boundaries.size());
  for(halfedge_descriptor h: boundaries){
    boundary_edges.push_back(h);
    boundary_vertices.push_back(target(h, pm));
  }
  std::sort(boundary_vertices.begin(), boundary_vertices.end());
  std::sort(boundary_edges.begin(), boundary_edges.end());
  auto is_boundary=[&](edge_descriptor e){
    halfedge_descriptor h = halfedge(e, pm);
    return std::binary_search(boundary_edges.begin(), boundary_edges.end(), h) ||
           std::binary_search(boundary_edges.begin(), boundary_edges.end(), opposite(h, pm));
  };
  connected_component(face(halfedge(inside_vertex, pm), pm), pm, std::back_inserter(faces_to_remove),
                      parameters::edge_is_constrained_map(boost::make_function_property_map<edge_descriptor>(is_boundary)));
  for(face_descriptor f: faces_to_remove){
    halfedge_descriptor h_start = halfedge(f, pm);
    halfedge_descriptor h = h_start;
    do {
      if(!is_boundary(edge(h, pm))){
        if(h < opposite(h, pm)) // To avoid multiple assertions of a same edge
          edges_to_remove.push_back(edge(h, pm));
        if(halfedge(target(h, pm), pm) == h && // To avoid multiple assertions of a same vertex
           !std::binary_search(boundary_vertices.begin(), boundary_vertices.end(), target(h, pm)))
          vertices_to_remove.push_back(target(h, pm));
      }
      h = next(h, pm);
    } while (h != h_start);
  }

  if constexpr (update_bbox)
  {
    // Update the bounding box of the result and store the vertices realizing its boundaries.
    // A bounding-box boundary changes if and only if the vertex realizing it is deleted.
    // In that case, the new boundary in that direction is realized by a vertex on the border.
    // (Proof idea: Otherwise, consider the intersection of the cutting plane with the segment connecting the old vertex to the new one.)
    // Updating the bbox complexity is proportional to the size of the border (O(sqrt(n)) under the appropriate assumptions)
    // ** Remark ** The computation are done using the approximation of the vertices that may changed in further computations
    CGAL_assertion(bbox_pointer!=nullptr && bbox_vertices_pointer!=nullptr);
    auto &bbox = *bbox_pointer;
    auto &bbox_vertices = *bbox_vertices_pointer;
    struct Bbox_entry {
      int index;
      std::function<double(const Point_3&)> bound;
      bool take_min;
    };

    std::array<Bbox_entry,6> entries {{
        {0, [](const Point_3& p){ return approx(p).x().inf();  }, true},  // xmin
        {1, [](const Point_3& p){ return approx(p).y().inf();  }, true},  // ymin
        {2, [](const Point_3& p){ return approx(p).z().inf();  }, true},  // zmin
        {3, [](const Point_3& p){ return approx(p).x().sup();  }, false}, // xmax
        {4, [](const Point_3& p){ return approx(p).y().sup();  }, false}, // ymax
        {5, [](const Point_3& p){ return approx(p).z().sup();  }, false}  // zmax
    }};

    for (vertex_descriptor v : vertices_to_remove){
      for (const auto& e : entries){
        // Only update this bbox entry if the removed vertex *was* this extremum
        int i = e.index;
        if (v == bbox_vertices[i]){
          auto it = boundary_vertices.begin();
          bbox_vertices[i] = *it;
          bbox.set_value(i, e.bound(get(vpm, bbox_vertices[i])));
          for (++it; it != boundary_vertices.end(); ++it){
            vertex_descriptor v = *it;
            double val = e.bound(get(vpm, v));
            if (( e.take_min && val < bbox.get_value(i)) ||
                (!e.take_min && val > bbox.get_value(i))){
              bbox.set_value(i, val);
              bbox_vertices[i] = v;
            }
          }
        }
      }
    }
  }

  for (vertex_descriptor v : vertices_to_remove)
    remove_vertex(v, pm);
  for (edge_descriptor e : edges_to_remove)
    remove_edge(e, pm);
  for (face_descriptor f : faces_to_remove)
    remove_face(f, pm);

  // Reorder halfedges of the hole
  for(size_t i=1; i<boundaries.size(); ++i)
    set_next(boundaries[i-1], boundaries[i], pm);
  set_next(boundaries.back(), boundaries[0], pm);

  // Fill the hole
  if (clip_volume && faces(pm).size()>1){ // If there is only one face, the output is flat does not need to be closed
    visitor.before_face_copy(BGT::null_face(), pm, pm);
    face_descriptor f=add_face(pm);
    for(auto h: boundaries){
      set_face(h, f, pm);
    }
    set_halfedge(f, boundaries[0], pm);
    if constexpr(!parameters::is_default_parameter<NamedParameters, internal_np::face_to_face_map_t>::value){
      using Default_f2f_map = boost::associative_property_map<std::map<face_descriptor, face_descriptor>>;
      auto f2f = choose_parameter<Default_f2f_map>(get_parameter(np, internal_np::face_to_face_map));
      put(f2f, f, plane_fd);
    }
    visitor.after_face_copy(BGT::null_face(), pm, f, pm);

    if(triangulate){
      if constexpr(has_visitor){
        Wrap_visitor_for_triangulation wrap_visitor(pm, visitor);
        triangulate_face(f, pm, parameters::vertex_point_map(vpm).visitor(wrap_visitor));
      } else {
        triangulate_face(f, pm, parameters::vertex_point_map(vpm));
      }
    }
  } else {
    for(auto h: boundaries){
      set_face(h, BGT::null_face(), pm);
    }
  }

  // Case where the output is degenerated to a segment or a vertex
  if(vertices(pm).size() < 3){
    if(!faces(pm).empty())
      remove_face(*faces(pm).begin(), pm);
    std::vector<edge_descriptor> edges_to_remove(edges(pm).begin(), edges(pm).end());
    for(edge_descriptor e: edges_to_remove)
      remove_edge(e, pm);
    for(vertex_descriptor v: vertices(pm))
      set_halfedge(v, BGT::null_halfedge(), pm);
  }

  CGAL_assertion(is_valid_polygon_mesh(pm));

  return *boundary_vertices.begin();
}

template <class PolygonMesh, class NamedParameters =  parameters::Default_named_parameters>
typename boost::graph_traits<PolygonMesh>::vertex_descriptor
clip_convex(PolygonMesh& pm,
            const typename GetGeomTraits<PolygonMesh, NamedParameters>::type::Plane_3& plane,
            const NamedParameters& np = parameters::default_values(),
            typename boost::graph_traits<PolygonMesh>::face_descriptor plane_fd = boost::graph_traits<PolygonMesh>::null_face()){
  using parameters::choose_parameter;
  using parameters::get_parameter;
  using parameters::get_parameter_reference;

  // graph typedefs
  using BGT = boost::graph_traits<PolygonMesh>;
  using face_descriptor = typename BGT::face_descriptor;
  using halfedge_descriptor = typename BGT::halfedge_descriptor;
  using edge_descriptor = typename BGT::edge_descriptor;
  using vertex_descriptor = typename BGT::vertex_descriptor;

  // np typedefs
  // using Default_ecm = Static_boolean_property_map<edge_descriptor, false>;
  using Default_visitor = Corefinement::Default_visitor<PolygonMesh>;
  using Visitor_ref = typename internal_np::Lookup_named_param_def<internal_np::visitor_t, NamedParameters, Default_visitor>::reference;
  using GT = typename GetGeomTraits<PolygonMesh, NamedParameters>::type;
  GT traits = choose_parameter<GT>(get_parameter(np, internal_np::geom_traits));

  using Point_3 = typename GT::Point_3;

  Default_visitor default_visitor;
  Visitor_ref visitor = choose_parameter(get_parameter_reference(np, internal_np::visitor), default_visitor);
  constexpr bool has_visitor = !std::is_same_v<Default_visitor, std::remove_cv_t<std::remove_reference_t<Visitor_ref>>>;

  auto vpm = choose_parameter(get_parameter(np, internal_np::vertex_point),
                              get_property_map(vertex_point, pm));

  // config flags
  bool triangulate = !choose_parameter(get_parameter(np, internal_np::do_not_triangulate_faces), true);

  auto oriented_side = traits.oriented_side_3_object();
  auto intersection_point = traits.construct_plane_line_intersection_point_3_object();

  if(vertices(pm).size()==1){
    // Dimension == 0
    vertex_descriptor v0 = *(vertices(pm).begin());
    Oriented_side side_v0 = oriented_side(plane, get(vpm, v0));
    if(side_v0 == ON_POSITIVE_SIDE){ // empty
      clear(pm);
      return BGT::null_vertex();
    }
    return v0;

  } else if(vertices(pm).size()==2){
    // Dimension == 1
    vertex_descriptor v0 = *(vertices(pm).begin());
    vertex_descriptor v1 = *(++(vertices(pm).begin()));
    Oriented_side side_v0 = oriented_side(plane, get(vpm, v0));
    Oriented_side side_v1 = oriented_side(plane, get(vpm, v1));
    if(side_v0 == ON_POSITIVE_SIDE){
      if(side_v1 == ON_POSITIVE_SIDE){ // empty
        clear(pm);
        return BGT::null_vertex();
      }
      if(side_v1 == ON_NEGATIVE_SIDE){
        auto ip = intersection_point(plane, get(vpm, v0), get(vpm, v1));
        put(vpm, v0, ip);
      } else { // side_v1 == ON_ORIENTED_BOUNDARY
        remove_vertex(v0, pm); // Degenerate to a point
      }
    } else if(side_v1 == ON_POSITIVE_SIDE){
      if(side_v0 == ON_NEGATIVE_SIDE){
        auto ip = intersection_point(plane, get(vpm, v0), get(vpm, v1));
        put(vpm, v1, ip);
      } else { // side_v0 == ON_ORIENTED_BOUNDARY
        remove_vertex(v1, pm); // Degenerate to a point
      }
    }
    return *vertices(pm).begin();

  } else if(faces(pm).size()==1){
    // Dimension == 2 with only one face
    halfedge_descriptor h_start = halfedge(*faces(pm).begin(), pm);
    // halfedge_descriptor h = next(h_start, pm);
    halfedge_descriptor h = h_start;
    halfedge_descriptor src_split = BGT::null_halfedge();
    halfedge_descriptor split_edge = BGT::null_halfedge();

    std::vector<vertex_descriptor> vertices_to_remove;
    std::vector<edge_descriptor> edges_to_remove;

    Oriented_side side_src = oriented_side(plane, get(vpm, source(h, pm)));
    do {
      Oriented_side side_trg = oriented_side(plane, get(vpm, target(h, pm)));
      if(side_src != side_trg && side_src != ON_ORIENTED_BOUNDARY && side_trg != ON_ORIENTED_BOUNDARY){
        // split edge
        auto pts = make_sorted_pair(get(vpm, source(h,pm)), get(vpm, target(h,pm)));
        Point_3 ip = intersection_point(plane, pts.first, pts.second);
        visitor.before_edge_split(h, pm);
        if(h == h_start){ // In that case, the split edge become the start
          h = CGAL::Euler::split_edge(h, pm);
          h_start = h;
        } else {
          h = CGAL::Euler::split_edge(h, pm);
        }
        put(vpm, target(h, pm), ip);
        // visitor.new_vertex_added(vpm.size()-1, target(h,pm), pm);
        visitor.edge_split(h, pm);
        visitor.after_edge_split();
        side_trg = ON_ORIENTED_BOUNDARY;
      }

      // Memorize the edges targeting the plane
      if(side_src == ON_POSITIVE_SIDE && side_trg == ON_ORIENTED_BOUNDARY)
        split_edge = h;
      else if(side_src == ON_NEGATIVE_SIDE && side_trg == ON_ORIENTED_BOUNDARY)
        src_split = h;

      // Remove positive side
      if(side_trg == ON_POSITIVE_SIDE){
        vertices_to_remove.push_back(target(h, pm));
        edges_to_remove.push_back(edge(h, pm));
      }

      h = next(h, pm);
      side_src = side_trg;
    } while(h != h_start);

    for(vertex_descriptor v: vertices_to_remove)
      remove_vertex(v, pm);
    for(edge_descriptor e: edges_to_remove)
      remove_edge(e, pm);

    // Close the face if cut
    if(src_split != BGT::null_halfedge() && split_edge != BGT::null_halfedge()){
      set_target(opposite(split_edge, pm), target(src_split, pm), pm);
      set_next(src_split, split_edge, pm);
      set_next(opposite(split_edge, pm), opposite(src_split, pm), pm);
      set_halfedge(*faces(pm).begin(), split_edge, pm);
      set_halfedge(target(src_split, pm), src_split, pm);
      if(triangulate){
        if constexpr(has_visitor){
          Wrap_visitor_for_triangulation wrap_visitor(pm, visitor);
          triangulate_face(face(split_edge, pm), pm, parameters::vertex_point_map(vpm).visitor(wrap_visitor));
        } else {
          triangulate_face(face(split_edge, pm), pm, parameters::vertex_point_map(vpm));
        }
      }
    }

    if(vertices(pm).size() < 3){
      edges_to_remove = std::vector<edge_descriptor>(edges(pm).begin(), edges(pm).end());
      for(edge_descriptor e: edges_to_remove)
        remove_edge(e, pm);
      remove_face(*faces(pm).begin(), pm);
      for(vertex_descriptor v: vertices(pm))
        set_halfedge(v, BGT::null_halfedge(), pm);
    }
    CGAL_assertion(is_valid_polygon_mesh(pm));
    return *vertices(pm).begin();
  }

  // Dimension == 3
  halfedge_descriptor he = find_crossing_edge(pm, plane, np, plane_fd);
  // Early exit
  if(he == boost::graph_traits<PolygonMesh>::null_halfedge())
    return parameters::choose_parameter(parameters::get_parameter(np, internal_np::starting_vertex_descriptor), *vertices(pm).begin());
  const auto &boundaries =refine_convex_with_plane(pm, plane, he, np);
  if(boundaries.empty()){ // No edges in the plane after refine, it means there are only a vertex
    vertex_descriptor v0 = target(he, pm);
    CGAL_assertion(oriented_side(plane, get(vpm, v0)) == ON_ORIENTED_BOUNDARY);
    std::vector<face_descriptor> faces_to_remove(faces(pm).begin(), faces(pm).end());
    for(face_descriptor f: faces_to_remove)
      remove_face(f, pm);
    std::vector<edge_descriptor> edges_to_remove(edges(pm).begin(), edges(pm).end());
    for(edge_descriptor e: edges_to_remove)
      remove_edge(e, pm);
    std::vector<vertex_descriptor> vertices_to_remove;
    vertices_to_remove.reserve(vertices(pm).size()-1);
    for(vertex_descriptor v: vertices(pm))
      if(v!=v0)
        vertices_to_remove.push_back(v);
    for(vertex_descriptor v: vertices_to_remove)
      remove_vertex(v, pm);
    set_halfedge(v0, BGT::null_halfedge(), pm);
    return v0;
  }
  return remove_bounded_region_and_fill(pm, boundaries, source(he, pm), np, plane_fd);
}

} // namespace internal
} // namespace Polygon_mesh_processing
} // namespace CGAL

#endif // CGAL_POLYGON_MESH_PROCESSING_CLIP_CONVEX_H
