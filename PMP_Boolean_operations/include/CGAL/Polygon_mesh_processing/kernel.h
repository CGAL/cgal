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
// Author(s)     : Sebastien Loriot, Léo Valque

#ifndef CGAL_POLYGON_MESH_PROCESSING_KERNEL_H
#define CGAL_POLYGON_MESH_PROCESSING_KERNEL_H

#include <CGAL/license/Polygon_mesh_processing/corefinement.h>

#include <CGAL/Polygon_mesh_processing/clip.h>
#include <CGAL/Polygon_mesh_processing/internal/clip_convex.h>
#include <CGAL/Polygon_mesh_processing/internal/Three_point_cut_plane_traits.h>

#include <CGAL/Algebraic_structure_traits.h>
#include <CGAL/algorithm.h>
#include <CGAL/assertions.h>
#include <CGAL/Bbox_3.h>
#include <CGAL/boost/graph/generators.h>
#include <CGAL/boost/graph/named_params_helper.h>
#include <CGAL/boost/graph/properties.h>
#include <CGAL/Cartesian_converter.h>
#include <CGAL/centroid.h>
#include <CGAL/Dynamic_property_map.h>
#include <CGAL/enum.h>
#include <CGAL/Exact_predicates_exact_constructions_kernel.h>
#include <CGAL/Fraction_traits.h>
#include <CGAL/global_functions_distance_3.h>
#include <CGAL/Lazy.h>
#include <CGAL/Named_function_parameters.h>
#include <CGAL/number_utils.h>
#include <CGAL/Origin.h>
#include <CGAL/Profile_counter.h>
#include <CGAL/property_map.h>
#include <CGAL/Simple_cartesian.h>

#include <CGAL/utils.h>
#include <boost/graph/graph_traits.hpp>
#include <boost/graph/properties.hpp>
#include <boost/iterator/transform_iterator.hpp>
#include <boost/property_map/property_map.hpp>

#include <algorithm>
#include <array>
#include <chrono>
#include <climits>
#include <cmath>
#include <cstddef>
#include <functional>
#include <iostream>
#include <iterator>
#include <limits>
#include <optional>
#include <random>
#include <string_view>
#include <vector>

namespace CGAL {
namespace Polygon_mesh_processing {
namespace internal {

template<typename GT, typename PolygonMesh, typename GetPointFunctor>
auto barycenter_of_points(const PolygonMesh& pm, const GetPointFunctor& gpf)
{
  const auto vrange = vertices(pm);
  return centroid(boost::make_transform_iterator(vrange.begin(), gpf),
                  boost::make_transform_iterator(vrange.end(), gpf));
}

template<typename GT, typename PolygonMesh, typename GetPointFunctor>
auto centroid(const PolygonMesh& pm, const GetPointFunctor& gpf)
{
  const auto vrange = vertices(pm);
  const auto p0 = gpf(*vrange.begin());

  typename GT::Vector_3 weighted_center = NULL_VECTOR;
  typename GT::FT total_volume(0);

  for(auto f : faces(pm)){
    auto h = halfedge(f, pm);
    const auto v1 = source(h, pm);
    const auto& p1 = gpf(v1);
    auto h_next = next(h, pm);

    while(target(h_next, pm) != v1){
      const auto& p2 = gpf(target(h, pm));
      const auto& p3 = gpf(target(h_next, pm));
      auto vol = CGAL::volume(p0, p1, p2, p3);
      if(!is_zero(vol)){
        total_volume = total_volume + vol;
        auto tet_centroid = ((p0 - ORIGIN) + (p1 - ORIGIN) + (p2 - ORIGIN) + (p3 - ORIGIN))/4;
        weighted_center = weighted_center + vol * tet_centroid;
      }

      h = h_next;
      h_next = next(h_next, pm);
    }
  }

  if(possibly(is_zero(total_volume)))
    return barycenter_of_points<GT>(pm, gpf);
  return CGAL::ORIGIN + (weighted_center / total_volume);
}

template<typename GT, typename PolygonMesh, typename GetPointFunctor>
typename GT::Point_3 find_intern_point(const PolygonMesh& pm,const GetPointFunctor& gpf)
{
#ifdef CGAL_PMP_KERNEL_POINT_USE_BARYCENTER
  return barycenter_of_points<GT>(pm, gpf);
#else
  using Point_3 = typename GT::Point_3;
  using FT = typename GT::FT;
  using Line_3 = typename GT::Line_3;
  using Plane_3 = typename GT::Plane_3;
  using vertex_descriptor = typename boost::graph_traits<PolygonMesh>::vertex_descriptor;

  if (faces(pm).size() <= 4)
    return centroid(boost::make_transform_iterator(vertices(pm).begin(), gpf),
                    boost::make_transform_iterator(vertices(pm).end(), gpf));

  const vertex_descriptor v0 = *vertices(pm).begin();
  vertex_descriptor v1;
  FT max_sd(0);
  for(vertex_descriptor v: vertices(pm)){
    FT sd(squared_distance(gpf(v), gpf(v0)));
    if(sd > max_sd){
      v1 = v;
      max_sd = sd;
    }
  }

  const Point_3& p0 = gpf(v0);

  if(v1 == vertex_descriptor())
    return p0;

  CGAL_assertion(v1 != vertex_descriptor());
  CGAL_assertion(v1 != v0);

  const Point_3& p1 = gpf(v1);
  FT max_depth(0);
  vertex_descriptor v2;
  for(vertex_descriptor v: vertices(pm)){
    if(v == v0 || v == v1) continue;
    const Point_3& p2 = gpf(v);
#ifdef CGAL_PMP_KERNEL_POINT_TETRAHEDRON_WITH_MAX_DISTANCE
    FT dist = (CGAL::min)(squared_distance(p0, p2), squared_distance(p1, p2));
    if( dist > max_depth ){
      v2 = v;
      max_depth = dist;
    }
#else // CGAL_PMP_KERNEL_POINT_TETRAHEDRON_WITH_MAX_DEPTH
    Point_3 c = centroid(p0, p1, p2);
    FT centroid_depth = (CGAL::max)( squared_distance(c, Line_3(p0, p1)),
                          (CGAL::max)( squared_distance(c, Line_3(p0, p2)),
                                       squared_distance(c, Line_3(p1, p2))));
    if(centroid_depth > max_depth){
      v2 = v;
      max_depth = centroid_depth;
    }
#endif
  }


  if(v2 == vertex_descriptor())
    return midpoint(p0, p1);

  CGAL_assertion(v2 != v0);
  CGAL_assertion(v2 != v1);

  const Point_3& p2 = gpf(v2);

  max_depth = 0;
  vertex_descriptor v3;
  for(vertex_descriptor v: vertices(pm)){
    if(v == v0 || v == v1 || v == v2) continue;
    const Point_3& p3 = gpf(v);
#ifdef CGAL_PMP_KERNEL_POINT_TETRAHEDRON_WITH_MAX_DISTANCE
    FT dist = (CGAL::min)( squared_distance(p0, p3),
                  (CGAL::min)( squared_distance(p1, p3),
                               squared_distance(p2, p3)));
    if( dist > max_depth ){
      v3 = v;
      max_depth = dist;
    }
#else // CGAL_PMP_KERNEL_POINT_TETRAHEDRON_WITH_MAX_DEPTH
    Point_3 c = centroid(p0, p1, p2, p3);
    FT centroid_depth = (CGAL::max)(
                          (CGAL::max)( squared_distance(c, Plane_3(p0, p1, p2)),
                                       squared_distance(c, Plane_3(p0, p1, p3))),
                          (CGAL::max)( squared_distance(c, Plane_3(p0, p2, p3)),
                                       squared_distance(c, Plane_3(p1, p2, p3))));
    if(centroid_depth > max_depth){
      v3 = v;
      max_depth = centroid_depth;
    }
#endif
  }
  if(v3 != vertex_descriptor())
    return centroid(p0, p1, p2, gpf(v3));
  else
    return centroid(p0, p1, p2);
#endif
}

// Builds the starting shape of the kernel from a bounding box.
// dim = 3 -> cube, dim = 2 -> quad, dim = 1 -> segment, dim = 0 -> point
template<typename GT, typename PolygonMesh, typename VertexPointMap>
void make_starting_shape(const Bbox_3& bb, PolygonMesh& pm, VertexPointMap vpm)
{
  using BGT = boost::graph_traits<PolygonMesh>;
  using vertex_descriptor = typename BGT::vertex_descriptor;

  int dim = 0;
  for(int i = 0; i < 3; ++i)
    if((bb.min_coord)(i) != (bb.max_coord)(i))
      dim++;

  if(dim == 3) {
    make_hexahedron(bb, pm, parameters::vertex_point_map(vpm));
    return;
  }

  auto point = GT().construct_point_3_object();
  if(dim == 2) {
    // We exploit that min=max for degenerate axes to minimize the number of cases
    bool x_degen = bb.xmin() == bb.xmax();
    CGAL::make_quad(point(bb.xmin(), bb.ymin(), bb.zmin()),
                    point(bb.xmax(), x_degen ? bb.ymax() : bb.ymin(), bb.zmin()),
                    point(bb.xmax(), bb.ymax(), bb.zmax()),
                    point(bb.xmin(), x_degen ? bb.ymin() : bb.ymax(), bb.zmax()),
                    pm, parameters::vertex_point_map(vpm));
  } else {
    vertex_descriptor v0 = add_vertex(pm);
    put(vpm, v0, point(bb.xmin(), bb.ymin(), bb.zmin()));
    if(dim == 1)
    {
      vertex_descriptor v1 = add_vertex(pm);
      put(vpm, v1, point(bb.xmax(), bb.ymax(), bb.zmax()));
    }
  }
}

template <bool used_to_find_a_point = false,
          typename PolygonMesh,
          typename FaceRange,
          typename NamedParameters = parameters::Default_named_parameters,
          typename NamedParametersOut = parameters::Default_named_parameters>
void
kernel(const FaceRange& face_range,
       const PolygonMesh& pm,
       PolygonMesh& kernel,
       const NamedParameters& np = parameters::default_values(),
       const NamedParametersOut& np_out = parameters::default_values(),
       std::optional<typename GetGeomTraits<PolygonMesh, NamedParameters>::type::Point_3> *p = nullptr)
{
  using parameters::choose_parameter;
  using parameters::get_parameter;
  using parameters::is_default_parameter;

  // graph typedefs
  using BGT = boost::graph_traits<PolygonMesh>;
  using face_descriptor = typename BGT::face_descriptor;
  // using edge_descriptor = typename BGT::edge_descriptor;
  using halfedge_descriptor = typename BGT::halfedge_descriptor;
  using vertex_descriptor = typename BGT::vertex_descriptor;

  using GT = typename GetGeomTraits<PolygonMesh, NamedParameters>::type;
  using EK = Exact_predicates_exact_constructions_kernel;
  using K2EK = Cartesian_converter<GT, EK>;
  using EK2K = Cartesian_converter<EK, GT>;
  K2EK to_exact;
  EK2K from_exact;
  auto vpm = choose_parameter(get_parameter(np, internal_np::vertex_point),
                              get_const_property_map(vertex_point, pm));
  auto vpm_out = choose_parameter(get_parameter(np_out, internal_np::vertex_point),
                                  get_property_map(vertex_point, kernel));

  using DefaultF2FMap = Constant_property_map<face_descriptor, face_descriptor>;

  constexpr bool is_face_to_face_map = !parameters::is_default_parameter<NamedParametersOut, internal_np::face_to_face_map_t>::value;
  auto f2f_map = choose_parameter<DefaultF2FMap>(get_parameter(np_out, internal_np::face_to_face_map));

  using EPoint_3 = typename EK::Point_3;
  using EVector_3 = typename EK::Vector_3;
  using Plane_3 = typename Three_point_cut_plane_traits<EK>::Plane_3;

  using KernelPointMap = typename boost::property_map<PolygonMesh, dynamic_vertex_property_t<EPoint_3> >::type;

  bool bbox_filtering = choose_parameter(get_parameter(np, internal_np::use_bounding_box_filtering), true);
  bool shuffle_planes = choose_parameter(get_parameter(np, internal_np::shuffle_planes), true);
  bool check_euler_characteristic = !choose_parameter(get_parameter(np, internal_np::allow_open_input), false) && std::size_t(std::distance(face_range.begin(), face_range.end()))==faces(pm).size();
  unsigned seed = choose_parameter(get_parameter(np, internal_np::random_seed), UINT_MAX);
  auto rng = is_default_parameter<NamedParameters, internal_np::random_seed_t>::value ? std::default_random_engine(): std::default_random_engine(seed);

  // Immediate exit if the input is well-formed and not of genus zero
  if(check_euler_characteristic && (vertices(pm).size() - edges(pm).size() + faces(pm).size() != 2)){
    clear(kernel);
    return;
  }

  // Build the starting cube
  KernelPointMap kvpm = get(CGAL::dynamic_vertex_property_t<EPoint_3>(), kernel);
  if(is_empty(kernel))
    make_starting_shape<GT>(bbox(pm, parameters::vertex_point_map(vpm)), kernel, vpm_out);
  for(vertex_descriptor v: vertices(kernel))
    put(kvpm, v, to_exact(get(vpm_out, v)));
  Bbox_3 bb3 = bbox(kernel, parameters::vertex_point_map(kvpm));
  vertex_descriptor start_vertex = *vertices(kernel).begin();
  if constexpr(is_face_to_face_map)
    for(face_descriptor f: faces(kernel))
      put(f2f_map, f, BGT::null_face());

  std::array<vertex_descriptor, 6> bbox_vertices;
  if(bbox_filtering){
    // We compute and store the vertices that realized the bbox
    struct Bbox_entry {
      int index;
      std::function<double(const EPoint_3&)> bound;
      bool take_min;
    };
    std::array<Bbox_entry,6> entries {{
        {0, [](const EPoint_3& p){ return approx(p).x().inf();  }, true},  // xmin
        {1, [](const EPoint_3& p){ return approx(p).y().inf();  }, true},  // ymin
        {2, [](const EPoint_3& p){ return approx(p).z().inf();  }, true},  // zmin
        {3, [](const EPoint_3& p){ return approx(p).x().sup();  }, false}, // xmax
        {4, [](const EPoint_3& p){ return approx(p).y().sup();  }, false}, // ymax
        {5, [](const EPoint_3& p){ return approx(p).z().sup();  }, false}  // zmax
    }};

    // Remark: No other operations have been performed since the bounding box was computed,
    // so the intervals have not been refined.
    for (const auto& e : entries){
      for (vertex_descriptor v : vertices(kernel)){
        int i = e.index;
        if (e.bound(get(kvpm, v)) == bb3.get_value(i)){
          bbox_vertices[i] = v;
          break;
        }
      }
    }
  }


  // Get the planes and possibly shuffle them
  Three_point_cut_plane_traits<EK> kgt;
  auto oriented_side = kgt.oriented_side_3_object();
  auto orthogonal_vector = kgt.construct_orthogonal_vector_3_object();

  std::vector<face_descriptor> planes(face_range.begin(), face_range.end());
  if(shuffle_planes)
    std::shuffle(planes.begin(), planes.end(), rng);

  // Cut iteratively the temporary kernel by halfspaces
  for(auto f: planes){
    auto h = halfedge(f, pm);
    Plane_3 plane(to_exact(get(vpm,source(h, pm))),
                  to_exact(get(vpm,target(h, pm))),
                  to_exact(get(vpm,target(next(h, pm), pm))));

    if(plane.is_degenerate())
      continue;

    if(bbox_filtering && vertices(kernel).size() >= 3 && faces(kernel).size()>1){
      // Early exit if the plane does not cut the bbox of the temporary kernel

      // By looking the sign of the plane value, we can check only two corners
      EVector_3 normal = orthogonal_vector(plane);
      // Look extreme corner according to the plane normal
      EPoint_3 corner( is_positive(normal.x())?bb3.xmax():bb3.xmin(),
                       is_positive(normal.y())?bb3.ymax():bb3.ymin(),
                       is_positive(normal.z())?bb3.zmax():bb3.zmin());
      if(oriented_side(plane, corner) != ON_POSITIVE_SIDE)
        continue;

      // Look the opposite corner
      EPoint_3 opposite_corner( is_positive(normal.x())?bb3.xmin():bb3.xmax(),
                                is_positive(normal.y())?bb3.ymin():bb3.ymax(),
                                is_positive(normal.z())?bb3.zmin():bb3.zmax());
      if(oriented_side(plane, opposite_corner) == ON_POSITIVE_SIDE){
        clear(kernel); // empty
        return;
      }

      if constexpr(is_face_to_face_map)
        start_vertex = clip_convex(kernel, plane, CGAL::parameters::clip_volume(true).
                                                                    geom_traits(kgt).
                                                                    do_not_triangulate_faces(true).
                                                                    vertex_point_map(kvpm).
                                                                    bounding_box(std::make_pair(&bb3, &bbox_vertices)).
                                                                    starting_vertex_descriptor(start_vertex).
                                                                    face_to_face_map(f2f_map),
                                                                    f);
      else
        start_vertex = clip_convex(kernel, plane, CGAL::parameters::clip_volume(true).
                                                                    geom_traits(kgt).
                                                                    do_not_triangulate_faces(true).
                                                                    vertex_point_map(kvpm).
                                                                    bounding_box(std::make_pair(&bb3, &bbox_vertices)).
                                                                    starting_vertex_descriptor(start_vertex));
      if (is_empty(kernel)) return;
    }
    else
    {
      if constexpr(is_face_to_face_map)
        start_vertex = clip_convex(kernel, plane, CGAL::parameters::clip_volume(true).
                                                                    geom_traits(kgt).
                                                                    do_not_triangulate_faces(true).
                                                                    vertex_point_map(kvpm).
                                                                    starting_vertex_descriptor(start_vertex).
                                                                    face_to_face_map(f2f_map),
                                                                    f);
      else
        start_vertex = clip_convex(kernel, plane, CGAL::parameters::clip_volume(true).
                                                                    geom_traits(kgt).
                                                                    do_not_triangulate_faces(true).
                                                                    vertex_point_map(kvpm).
                                                                    starting_vertex_descriptor(start_vertex));
      if (is_empty(kernel)) return;
    }
  }

  if constexpr(used_to_find_a_point){
    bool strictly_inside = choose_parameter(get_parameter(np, internal_np::strictly_inside), true);

    CGAL_BRANCH_PROFILER_3(std::string("failures/need_refinements/calls to PMP::kernel_point() filters: "), tmp);

    // If we don't want a point on the surface and the kernel is degenerated, do nothing
    if(strictly_inside && ((vertices(kernel).size()<3) || (faces(kernel).size()==1))){
      clear(kernel);
      return;
    }

    // lambda-expression to check is a point is inside the kernel
    auto is_inside_kernel = [&](const EPoint_3& p) {
      bool inside = true;
      for(face_descriptor f: faces(kernel)){
        halfedge_descriptor h = halfedge(f, kernel);
        Plane_3 plane(get(kvpm,source(h, kernel)),
                      get(kvpm,target(h, kernel)),
                      get(kvpm,target(next(h, kernel), kernel)));
        if(oriented_side(plane, p) != ON_NEGATIVE_SIDE){
          inside = false;
          break;
        }
      }
      return inside;
    };

    bool debug = choose_parameter(get_parameter(np, internal_np::debug), false);

    auto test_a_method_to_construct_an_inside_point = [&](auto functor, std::string_view method_name) -> bool {
      auto start_time = std::chrono::high_resolution_clock::now();
      auto point = functor();
      double x = to_double(point.x());
      double y = to_double(point.y());
      double z = to_double(point.z());
      if(debug) {
        auto end_time = std::chrono::high_resolution_clock::now();
        auto duration = std::chrono::duration_cast<std::chrono::microseconds>(end_time - start_time);
        std::cerr << method_name << " computation time: " << duration.count() << " microseconds" << std::endl;
      }

      if(!is_finite(x) || !is_finite(y) || !is_finite(z)) { return false; } // reject NaN and infinity
      EPoint_3 exact_point(x, y, z);

      if(is_inside_kernel(exact_point)) {
        *p = from_exact(exact_point);
        return true;
      }

      x = std::nextafter(x, -std::numeric_limits<double>::infinity());
      y = std::nextafter(y, -std::numeric_limits<double>::infinity());
      z = std::nextafter(z, -std::numeric_limits<double>::infinity());

      for(int i = 0; i < 3; ++i) {
        for(int j = 0; j < 3; ++j) {
          for(int k = 0; k < 3; ++k) {
            EPoint_3 candidate_point(x, y, z);
            if(is_inside_kernel(candidate_point)) {
              *p = from_exact(candidate_point);
              return true;
            }
            z = std::nextafter(z, std::numeric_limits<double>::infinity());
          }
          y = std::nextafter(y, std::numeric_limits<double>::infinity());
        }
        x = std::nextafter(x, std::numeric_limits<double>::infinity());
      }

      return false;
    };

    // Get the centroid
    using AK = Simple_cartesian<double>;
    using APoint_3 = typename AK::Point_3;

    auto to_approx = [&kvpm](vertex_descriptor v) {
      auto &p = approx(get(kvpm, v));
      return APoint_3(to_double(p.x()),
                      to_double(p.y()),
                      to_double(p.z()));
    };

    if(test_a_method_to_construct_an_inside_point([&] { return barycenter_of_points<AK>(kernel, to_approx); },
                                                  "Approximate barycenter"))
    {
      return;
    }

    if(test_a_method_to_construct_an_inside_point([&] { return centroid<AK>(kernel, to_approx); },
                                                  "Approximate centroid"))
    {
      return;
    }

    if(test_a_method_to_construct_an_inside_point([&] { return find_intern_point<AK>(kernel, to_approx); },
                                                  "Approximate find_intern_point"))
    {
      return;
    }

    // else switch to exact computation
    CGAL_BRANCH_PROFILER_BRANCH_1(tmp);

    // If not, refine the centroid position
    using ExactK = typename EK::Exact_kernel;
    using ExactPoint_3 = typename ExactK::Point_3;

    auto to_exactk = [&](vertex_descriptor v) { return exact(get(kvpm, v)); };

    if(test_a_method_to_construct_an_inside_point([&] { return barycenter_of_points<ExactK>(kernel, to_exactk); },
                                                  "Exact barycenter"))
    {
      return;
    }

    ExactPoint_3 exact_centroid;
    if(test_a_method_to_construct_an_inside_point([&] { return exact_centroid = centroid<ExactK>(kernel, to_exactk); },
                                                  "Exact centroid"))
    {
      return;
    }

    ExactPoint_3 exact_inner_point;
    if(test_a_method_to_construct_an_inside_point(
           [&] { return exact_inner_point = find_intern_point<ExactK>(kernel, to_exactk); },
           "Exact find_intern_point"))
    {
      return;
    }

    CGAL_BRANCH_PROFILER_BRANCH_2(tmp);

    if(Algebraic_structure_traits<typename GT::FT>::Is_exact::value) {
      // If GT is an exact kernel, we can directly use the exact inner point
      *p = from_exact(EPoint_3(exact_inner_point));

      // Otherwise, we have not found a suitable point inside the kernel.
    }
    return;
  }

  // Convert points of the kernel to the type of the input mesh
  for(vertex_descriptor v : vertices(kernel))
    put(vpm_out, v, from_exact(get(kvpm, v)));
};

} // namespace internal

/**
  * \ingroup PMP_kernel_grp
  *
  * \brief computes the kernel of the given faces of a polygon mesh.
  *
  * The kernel is defined as the convex polyhedron that is the intersection
  * of all the halfspaces on the negative side of the oriented planes defined by a range of faces
  * of the input mesh. The kernel may be empty or degenerate to a lower-dimensional convex shape.
  *
  * In the implementation, a starting shape is iteratively clipped by the faces.
  * By default, the bounding box of the input mesh is used as starting shape.
  * However, the parameter `out` may be non-empty: In this case, it must be a convex polyhedron and will be used as starting shape.
  *
  * The algorithm assumes that the faces of the input range form a closed surface as to perform a quick exit if the genus is non-zero.
  * This precondition can be relaxed using the named parameter `allow_open_input`.
  * In that case, the resulting kernel may contain faces of the starting shape.
  *
  * In case of a degenerate kernel:
  * <ul>
  *   <li>If the dimension of the kernel is `2` (i.e., the kernel is a convex polygon in 3D), the output mesh consists of a single face.</li>
  *   <li>If the dimension of the kernel is `1` (i.e., the kernel is a line segment), the output mesh consists two isolated vertices.</li>
  *   <li>If the dimension of the kernel is `0` (i.e., the kernel is a single point), the output mesh contains one isolated vertex.</li>
  * </ul>
  *
  * @tparam FaceRange a model of `ConstRange` with `boost::graph_traits<PolygonMesh>::%face_descriptor` as value type
  * @tparam PolygonMesh a model of `VertexListGraph`, `HalfedgeListGraph` and `FaceListGraph`
  * @tparam PolygonMeshOut a model of `MutableFaceGraph`, `VertexListGraph` and `FaceListGraph`
  *
  * @tparam NamedParameters a sequence of \ref bgl_namedparameters "Named Parameters"
  * @tparam NamedParametersOut a sequence of \ref bgl_namedparameters "Named Parameters"
  *
  * @param face_range the range of faces used
  * @param pm input surface mesh
  * @param out output surface mesh
  * @param np an optional sequence of \ref bgl_namedparameters "Named Parameters" among the ones listed below
  *
  * \cgalNamedParamsBegin
  *   \cgalParamNBegin{allow_open_input}
  *     \cgalParamDescription{If set to `true`, the input mesh is allowed to have boundaries.}
  *     \cgalParamType{Boolean}
  *     \cgalParamDefault{`false`}
  *   \cgalParamNEnd
  *
  *   \cgalParamNBegin{vertex_point_map}
  *     \cgalParamDescription{a property map associating points to the vertices of `pm`}
  *     \cgalParamType{a class model of `ReadWritePropertyMap` with `boost::graph_traits<PolygonMesh>::%vertex_descriptor`
  *                    as key type and `%Point_3` as value type}
  *     \cgalParamDefault{`boost::get(CGAL::vertex_point, pm)`}
  *     \cgalParamExtra{If this parameter is omitted, an internal property map for `CGAL::vertex_point_t` must be available in PolygonMesh. }
  *   \cgalParamNEnd
  *
  *   \cgalParamNBegin{geom_traits}
  *     \cgalParamDescription{an instance of a geometric traits class}
  *     \cgalParamType{a class model of `Kernel`}
  *     \cgalParamDefault{a \cgal Kernel deduced from the point type, using `CGAL::Kernel_traits`}
  *   \cgalParamNEnd
  *
  *   \cgalParamNBegin{random_seed}
  *     \cgalParamDescription{is used to initialize the random number generator of the algorithm.}
  *     \cgalParamType{unsigned int}
  *     \cgalParamDefault{use `std::default_random_engine()`}
  *   \cgalParamNEnd
  *
  *   \cond SKIP_IN_MANUAL
  *
  *   \cgalParamNBegin{use_bounding_box_filtering}
  *     \cgalParamDescription{Enables the use of the bounding box of the temporary kernel to compute the intersection of a plane with it, improving runtime in most scenarios.}
  *     \cgalParamType{Boolean}
  *     \cgalParamDefault{`true`}
  *   \cgalParamNEnd
  *
  *   \cgalParamNBegin{shuffle_planes}
  *     \cgalParamDescription{If set to `true`, the planes are considered in a random order to compute the kernel, improving runtime in most scenarios.}
  *     \cgalParamType{Boolean}
  *     \cgalParamDefault{`true`}
  *   \cgalParamNEnd
  *
  *   \cgalParamNBegin{visitor}
  *     \cgalParamDescription{a visitor used to track the creation of new faces, edges, and faces.
  *                           Note that as there is no mesh associated with `plane`,
  *                           `boost::graph_traits<PolygonMesh>::null_halfedge()` and `boost::graph_traits<PolygonMesh>::null_face()` will be used when calling
  *                           functions of the visitor expecting a halfedge or a face from `plane`. Similarly, `pm` will be used as the mesh of `plane`.}
  *     \cgalParamType{a class model of `PMPCorefinementVisitor`}
  *     \cgalParamDefault{`Corefinement::Default_visitor<PolygonMesh>`}
  *   \cgalParamNEnd
  *
  *   \endcond
  * \cgalNamedParamsEnd
  *
  * @param np_out an optional sequence of \ref bgl_namedparameters "Named Parameters" among the ones listed below
  *
  * \cgalNamedParamsBegin
  *   \cgalParamNBegin{vertex_point_map}
  *     \cgalParamDescription{a property map associating points to the vertices of `out`}
  *     \cgalParamType{a class model of `ReadWritePropertyMap` with `boost::graph_traits<PolygonMesh>::%vertex_descriptor`
  *                    as key type and `%Point_3` as value type}
  *     \cgalParamDefault{`boost::get(CGAL::vertex_point, out)`}
  *     \cgalParamExtra{If this parameter is omitted, an internal property map for `CGAL::vertex_point_t` must be available in PolygonMesh. }
  *   \cgalParamNEnd
  *   \cgalParamNBegin{face_to_face_map}
  *     \cgalParamDescription{a property map storing, for each face of the output mesh, a face of the input mesh that defined the clipping plane that created it
                              (or `boost::graph_traits<PolygonMeshOut>::%null_face` if the face belongs to the starting shape)}
  *     \cgalParamType{a class model of `ReadWritePropertyMap` with
  *                   `boost::graph_traits<PolygonMeshOut>::%face_descriptor` as key type and
  *                   `boost::graph_traits<PolygonMesh>::%face_descriptor` as value type}
  *     \cgalParamDefault{unused}
  *   \cgalParamNEnd
  * \cgalNamedParamsEnd
  */
template <typename FaceRange,
          typename PolygonMesh,
          typename NamedParameters = parameters::Default_named_parameters,
          typename NamedParametersOut = parameters::Default_named_parameters>
void
kernel(const FaceRange& face_range,
       const PolygonMesh& pm,
       PolygonMesh& out,
       const NamedParameters& np = parameters::default_values(),
       const NamedParametersOut& np_out = parameters::default_values())
{
  internal::kernel(face_range, pm, out, np, np_out);
}

/**
  * \ingroup PMP_kernel_grp
  *
  * \brief computes the kernel of the given polygon mesh.
  *
  * This is a convenience overload that calls the overload above
  * on all faces of the mesh.
  */
template <typename PolygonMesh,
          typename NamedParameters = parameters::Default_named_parameters,
          typename NamedParametersOut = parameters::Default_named_parameters>
void
kernel(const PolygonMesh& pm,
       PolygonMesh& out,
       const NamedParameters& np = parameters::default_values(),
       const NamedParametersOut& np_out = parameters::default_values())
{
  kernel(faces(pm), pm, out, np, np_out);
}

/**
  * \ingroup PMP_kernel_grp
  *
  * \brief indicates whether the kernel of the given faces of a polygon mesh is empty.
  *
  * The kernel is defined as the convex polyhedron that is the intersection
  * of all the halfspaces on the negative side of the oriented planes defined by a range of faces
  * of the input mesh.
  *
  * See `CGAL::Polygon_mesh_processing::kernel()` for a comprehensive description of the parameters.
  */
template <typename FaceRange,
          typename PolygonMesh,
          typename CGAL_NP_TEMPLATE_PARAMETERS>
bool has_empty_kernel(const FaceRange& face_range,
                     const PolygonMesh& pm,
                     const CGAL_NP_CLASS& np = parameters::default_values())
{
  PolygonMesh k;
  kernel(face_range, pm, k, np);
  return is_empty(k);
}

/**
  * \ingroup PMP_kernel_grp
  *
  * \brief indicates whether the kernel of the given polygon mesh is empty.
  *
  * This is a convenience overload that calls the overload above
  * on all faces of the mesh.
  */
template <typename PolygonMesh,
          typename CGAL_NP_TEMPLATE_PARAMETERS>
bool has_empty_kernel(const PolygonMesh& pm,
                      const CGAL_NP_CLASS& np = parameters::default_values())
{
  return has_empty_kernel(faces(pm), pm, np);
}

/**
  * \ingroup PMP_kernel_grp
  *
  * \brief returns a point inside the kernel of the given faces of a polygon mesh.
  *
  * The kernel is defined as the convex polyhedron that is the intersection
  * of all the halfspaces on the negative side of the oriented planes defined by a range of faces
  * of the input mesh.
  *
  * See `CGAL::Polygon_mesh_processing::kernel()` for a comprehensive description of the parameters.
  *
  * In addition to the parameters available in `CGAL::Polygon_mesh_processing::kernel()`, the following named parameter is also available:
  *
  * \cgalNamedParamsBegin
  *   \cgalParamNBegin{strictly_inside}
  *     \cgalParamDescription{If set to `true`, the returned point is required to lie strictly inside
  *         the mesh and not on its boundary. If the kernel is degenerate, this requirement
  *         cannot be satisfied and no point is returned.}
  *     \cgalParamType{Boolean}
  *     \cgalParamDefault{`false`}
  *   \cgalParamNEnd
  * \cgalNamedParamsEnd
  *
  * \return `std::nullopt` if and only if the kernel is empty.
  */
template <typename FaceRange,
          typename PolygonMesh,
          typename NamedParameters = parameters::Default_named_parameters>
#ifdef DOXYGEN_RUNNING
std::optional<Point_3>
#else
std::optional<typename GetGeomTraits<PolygonMesh, NamedParameters>::type::Point_3>
#endif
kernel_point(const FaceRange& face_range,
             const PolygonMesh& pm,
             const NamedParameters& np = parameters::default_values())
{
  std::optional<typename GetGeomTraits<PolygonMesh, NamedParameters>::type::Point_3> res;
  PolygonMesh k;
  internal::kernel<true>(face_range, pm, k, np, parameters::default_values(), &res);

  // If the kernel is empty or degenerated with strictly inside option, return empty
  if(is_empty(k))
    return std::nullopt;

  return res;
}

/**
  * \ingroup PMP_kernel_grp
  *
  * \brief returns a point inside the kernel of the given polygon mesh.
  *
  * This is a convenience overload that calls the overload above
  * on all faces of the mesh.
  */
template <typename PolygonMesh,
          typename CGAL_NP_TEMPLATE_PARAMETERS>
#ifdef DOXYGEN_RUNNING
std::optional<Point_3>
#else
std::optional<typename GetGeomTraits<PolygonMesh, CGAL_NP_CLASS>::type::Point_3>
#endif
kernel_point(const PolygonMesh& pm,
             const CGAL_NP_CLASS& np = parameters::default_values())
{
  return kernel_point(faces(pm), pm, np);
}

} // namespace Polygon_mesh_processing
} // namespace CGAL

#endif // CGAL_POLYGON_MESH_PROCESSING_KERNEL_H
