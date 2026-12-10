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

#ifndef CGAL_POLYGON_MESH_PROCESSING_INTERNAL_SOUP_AND_TREE_HELPER_H
#define CGAL_POLYGON_MESH_PROCESSING_INTERNAL_SOUP_AND_TREE_HELPER_H

#include <CGAL/license/Polygon_mesh_processing/predicate.h>

#include <CGAL/Simple_cartesian.h>

#include <CGAL/AABB_trees/intersection.h>
#include <CGAL/AABB_tree.h>
#include <CGAL/AABB_traits_3.h>
#include <CGAL/AABB_face_graph_triangle_primitive.h>
#include <CGAL/AABB_indexed_triangle_primitive_3.h>

#include <CGAL/Polygon_mesh_processing/bbox.h>
#include <CGAL/property_map.h>
#include <CGAL/Named_function_parameters.h>
#include <CGAL/tags.h>

#include <type_traits>

#ifdef CGAL_LINKED_WITH_TBB
#include <tbb/parallel_for.h>
#endif

namespace CGAL {
namespace Polygon_mesh_processing {
namespace internal {

template<class TriangleMesh, class GT, class VPM>
struct AABB_tree_graph_helper
{
  using Primitive = AABB_face_graph_triangle_primitive<TriangleMesh, VPM>;
  using Traits = AABB_traits_3<GT, Primitive>;
  using Tree = AABB_tree<Traits>;

  using Graph_traits = boost::graph_traits<TriangleMesh>;
  using vertex_descriptor = typename Graph_traits::vertex_descriptor;
  using face_descriptor = typename Graph_traits::face_descriptor;

  template <class RPM>
  struct Split_primitives
  {
    Split_primitives(const RPM &rpm_x, const RPM &rpm_y, const RPM &rpm_z): rpm_x(rpm_x), rpm_y(rpm_y), rpm_z(rpm_z){}

    template <typename PrimitiveIterator>
    PrimitiveIterator operator()(PrimitiveIterator first,
                                 PrimitiveIterator beyond,
                                 const CGAL::Bbox_3& bbox) const
    {
      const int crd = bbox.largest_span_index();
      const std::size_t n = beyond - first;

      // TODO finetune this value
      constexpr std::size_t cutoff = 128;
      constexpr int s = 0;

      if(n <= cutoff)
      {
        PrimitiveIterator middle = first + n / 2;
        switch(crd)
        {
          case 0:
            std::nth_element(first, middle, beyond, [this, crd](const Primitive& p1, const Primitive& p2){ return get(rpm_x, p1.id()) < get(rpm_x, p2.id()); });
            break;
          case 1:
            std::nth_element(first, middle, beyond, [this, crd](const Primitive& p1, const Primitive& p2){ return get(rpm_y, p1.id()) < get(rpm_y, p2.id()); });
            break;
          default: // case 2
            std::nth_element(first, middle, beyond, [this, crd](const Primitive& p1, const Primitive& p2){ return get(rpm_z, p1.id()) < get(rpm_z, p2.id()); });
            break;
        }
        return middle;
      }

      // sample random primitives
      std::array<float, 27> samples;
      Random random(s);

      for(std::size_t i = 0; i < samples.size(); ++i)
      {
        const std::size_t index = random.get_int(0, static_cast<int>(n));
        switch(crd)
        {
          case 0:  samples[i] = get(rpm_x, (first + index)->id()); break;
          case 1:  samples[i] = get(rpm_y, (first + index)->id()); break;
          default: samples[i] = get(rpm_z, (first + index)->id()); break;
        }
      }

      // Estimate the median from the randomly sampled primitives.
      auto median_of_3 = [](float& a, float& b, float& c){
        if(a > b) std::swap(a,b);
        if(b > c) std::swap(b,c);
        if(a > b) std::swap(a,b);
      };
      // Compute median by bins of 3 elements
      for(std::size_t i = 0; i < samples.size(); i+=3)
         median_of_3(samples[i], samples[i+1], samples[i+2]);
      // Further refine the median estimate using middle of each bin
      median_of_3(samples[1], samples[4], samples[7]);
      median_of_3(samples[10], samples[13], samples[16]);
      median_of_3(samples[19], samples[22], samples[25]);
      // Final median estimate from median of medians
      median_of_3(samples[4], samples[13], samples[22]);
      const float pivot = samples[13];
      // Note: this is an approximation of the median, not the exact median of the 27 samples.

      PrimitiveIterator res;
      switch(crd)
      {
        case 0:
          res = std::partition(first, beyond, [this, crd, pivot](const Primitive& p){ return get(rpm_x, p.id()) < pivot; });
          break;
        case 1:
          res = std::partition(first, beyond, [this, crd, pivot](const Primitive& p){ return get(rpm_y, p.id()) < pivot; });
          break;
        default: // case 2
          res = std::partition(first, beyond, [this, crd, pivot](const Primitive& p){ return get(rpm_z, p.id()) < pivot; });
          break;
      }

      // CGAL_assertion(res - first > 3 && beyond - res > 3);
      if(res - first <= 2 || beyond - res <= 2)
      {
        PrimitiveIterator middle = first + n / 2;
        switch(crd)
        {
          case 0:
            std::nth_element(first, middle, beyond, [this, crd](const Primitive& p1, const Primitive& p2){ return get(rpm_x, p1.id()) < get(rpm_x, p2.id()); });
            break;
          case 1:
            std::nth_element(first, middle, beyond, [this, crd](const Primitive& p1, const Primitive& p2){ return get(rpm_y, p1.id()) < get(rpm_y, p2.id()); });
            break;
          default: // case 2
            std::nth_element(first, middle, beyond, [this, crd](const Primitive& p1, const Primitive& p2){ return get(rpm_z, p1.id()) < get(rpm_z, p2.id()); });
            break;
        }
        return middle;
      }
      return res;
    }
    const RPM &rpm_x;
    const RPM &rpm_y;
    const RPM &rpm_z;
  };

  // For exact side_of_triangle_mesh
  template <class BPM>
  struct Compute_bbox {
    Compute_bbox(const BPM& bpm): bpm(bpm){}

    template<typename ConstPrimitiveIterator>
    CGAL::Bbox_3 operator()(ConstPrimitiveIterator first,
                            ConstPrimitiveIterator beyond) const
    {
      CGAL::Bbox_3 bbox;
      for(; first != beyond; ++first)
        bbox += get(bpm, first->id());
      return bbox;
    }

    template<typename ConstPrimitiveIterator>
    CGAL::Bbox_3 approx(ConstPrimitiveIterator first,
                        ConstPrimitiveIterator beyond) const
    {
      CGAL_assertion(beyond - first >= 4);
      std::size_t range = beyond-first;
      CGAL::Bbox_3 bbox = get(bpm, first->id())
                        + get(bpm, (first+range/4)->id())
                        + get(bpm, (first+range/2)->id())
                        + get(bpm, (beyond-1)->id());
      return bbox;
    }
    BPM bpm;
  };

  template<class Concurrency_tag=Sequential_tag, class FaceRange, class VertexPointMap>
  void build(const FaceRange &face_range, Tree& tree, const TriangleMesh& tm, VertexPointMap& vpm){
    // Float is enough for the reference point, since it is only used for sorting the primitives in the tree.
    using Float_k = CGAL::Simple_cartesian<float>;
    using Face_bbox_tag = typename CGAL::dynamic_face_property_t<Bbox_3>;
    using Face_ref_point_tag = typename CGAL::dynamic_face_property_t<float>;
    using Bbox_map = typename boost::property_map<TriangleMesh, Face_bbox_tag>::const_type;
    using Ref_point_map = typename boost::property_map<TriangleMesh, Face_ref_point_tag>::const_type;

    using VPM_kernel = typename Kernel_traits<typename boost::property_traits<VertexPointMap>::value_type>::Kernel;
    CGAL::Cartesian_converter<VPM_kernel, Float_k> to_input;

    Bbox_map bb_map = get(Face_bbox_tag(), tm);
    Ref_point_map rp_map_x = get(Face_ref_point_tag(), tm);
    Ref_point_map rp_map_y = get(Face_ref_point_tag(), tm);
    Ref_point_map rp_map_z = get(Face_ref_point_tag(), tm);

#ifdef CGAL_LINKED_WITH_TBB
    if constexpr(Concurrency_tag::is_parallel)
    {
      tbb::parallel_for(
        tbb::blocked_range<std::size_t>(0, face_range.size()),
        [&](const tbb::blocked_range<std::size_t>& block)
        {
          auto it = std::next(std::begin(face_range), block.begin());
          for (std::size_t i = block.begin(); i != block.end(); ++i, ++it)
          {
            face_descriptor f = *it;
            put(bb_map, f, face_bbox(f, tm, parameters::vertex_point_map(vpm)));
            Float_k::Point_3 p = to_input(get(vpm, target(halfedge(f, tm), tm)));
            put(rp_map_x, f, p.x());
            put(rp_map_y, f, p.y());
            put(rp_map_z, f, p.z());
          }
        });
    }
    else
#endif
    {
      for(face_descriptor f : face_range){
        put(bb_map, f, face_bbox(f, tm, parameters::vertex_point_map(vpm)));
        Float_k::Point_3 p = to_input(get(vpm, target(halfedge(f, tm), tm)));
        put(rp_map_x, f, p.x());
        put(rp_map_y, f, p.y());
        put(rp_map_z, f, p.z());
      }
    }
    tree.insert(face_range.begin(), face_range.end(), tm, vpm);

    Compute_bbox<Bbox_map> compute_bbox(bb_map);
    Split_primitives<Ref_point_map> split_primitives(rp_map_x, rp_map_y, rp_map_z);
    tree.template custom_build<Concurrency_tag, true, false>(compute_bbox, split_primitives);
  }

  template<class Concurrency_tag=Sequential_tag, class VertexPointMap>
  void build(const Bbox_3 &tm_bb, Tree& tree, const TriangleMesh& tm, VertexPointMap& vpm){
    // Float is enough for the reference point, since it is only used for sorting the primitives in the tree.
    using Float_k = CGAL::Simple_cartesian<float>;
    using Face_bbox_tag = typename CGAL::dynamic_face_property_t<Bbox_3>;
    using Face_ref_point_tag = typename CGAL::dynamic_face_property_t<float>;
    using Bbox_map = typename boost::property_map<TriangleMesh, Face_bbox_tag>::const_type;
    using Ref_point_map = typename boost::property_map<TriangleMesh, Face_ref_point_tag>::const_type;

    using VPM_kernel = typename Kernel_traits<typename boost::property_traits<VertexPointMap>::value_type>::Kernel;
    CGAL::Cartesian_converter<VPM_kernel, Float_k> to_input;

    Bbox_map bb_map = get(Face_bbox_tag(), tm);
    Ref_point_map rp_map_x = get(Face_ref_point_tag(), tm);
    Ref_point_map rp_map_y = get(Face_ref_point_tag(), tm);
    Ref_point_map rp_map_z = get(Face_ref_point_tag(), tm);

    std::vector<face_descriptor> faces_intersecting_bb;
    faces_intersecting_bb.reserve(num_faces(tm));

#ifdef CGAL_LINKED_WITH_TBB
    if constexpr(std::is_same_v<Concurrency_tag, Parallel_tag>)
    {
      CGAL_MUTEX result_mutex;
      std::vector<face_descriptor> all_faces(faces(tm).first, faces(tm).second);
      oneapi::tbb::parallel_for(oneapi::tbb::blocked_range<std::size_t>(0, all_faces.size()),
        [&](const oneapi::tbb::blocked_range<std::size_t>& range)
        {
          std::vector<face_descriptor> local_patch;
          local_patch.reserve(range.size());
          for(std::size_t i = range.begin(); i != range.end(); ++i)
          {
            face_descriptor f = all_faces[i];
            const Bbox_3 bb = face_bbox(f, tm, parameters::vertex_point_map(vpm));
            if( do_overlap(tm_bb, bb))
            {
              local_patch.push_back(f);
              put(bb_map, f, bb);
              auto p = to_input(get(vpm, target(halfedge(f, tm), tm)));
              put(rp_map_x, f, p.x() );
              put(rp_map_y, f, p.y() );
              put(rp_map_z, f, p.z() );
            }
          }
          CGAL_SCOPED_LOCK(result_mutex);
          faces_intersecting_bb.insert(faces_intersecting_bb.end(), local_patch.begin(), local_patch.end());
        });
    }
    else
#endif
    {
      for(face_descriptor f : faces(tm)){
        const Bbox_3 bb = face_bbox(f, tm, parameters::vertex_point_map(vpm));
        if( do_overlap(tm_bb, bb) )
        {
          faces_intersecting_bb.push_back(f);
          put(bb_map, f, bb);
          // put(rp_map, f, to_input(get(vpm, target(halfedge(f, tm), tm))) );
          auto p = to_input(get(vpm, target(halfedge(f, tm), tm)));
          put(rp_map_x, f, p.x() );
          put(rp_map_y, f, p.y() );
          put(rp_map_z, f, p.z() );
        }
      }
    }

    tree.insert(faces_intersecting_bb.begin(), faces_intersecting_bb.end(), tm, vpm);
    Compute_bbox<Bbox_map> compute_bbox(bb_map);
    Split_primitives<Ref_point_map> split_primitives(rp_map_x, rp_map_y, rp_map_z);
    tree.template custom_build<Concurrency_tag, true, false>(compute_bbox, split_primitives);
  }

  template<class ConcurrencyTag=Sequential_tag, class VertexPointMap>
  void build(Tree& tree, const TriangleMesh& tm, VertexPointMap& vpm){
    build<ConcurrencyTag>(faces(tm), tree, tm, vpm);
  }
};

// Get the AABB tree from named parameters or build one if not provided
template <class TriangleMesh, class GT, class VPM, class NP, class ConcurrencyTag>
struct Get_AABB_tree_helper
{
  static constexpr bool is_default = parameters::is_default_parameter<NP, internal_np::aabb_tree_t>::value;

  // `reference` and not `type`: an AABB tree is not copyable, so `type` would be a `std::reference_wrapper`
  using AABB_tree = std::remove_cv_t<std::remove_reference_t<
    typename internal_np::Lookup_named_param_def<internal_np::aabb_tree_t, NP,
                                                 typename AABB_tree_graph_helper<TriangleMesh, GT, VPM>::Tree>::reference> >;
  using Tree = std::conditional_t<is_default, AABB_tree, const AABB_tree&>;

  static Tree get_without_built(const NP& np)
  {
    if constexpr (!is_default)
      return parameters::get_parameter_reference(np, internal_np::aabb_tree);
    else
    {
      CGAL_USE(np);
      return AABB_tree();
    }
  }

  static void build_if_default(Tree& tree, const TriangleMesh& tm, const VPM& vpm)
  {
    if constexpr (is_default)
      AABB_tree_graph_helper<TriangleMesh, GT, VPM>().template build<ConcurrencyTag>(tree, tm, vpm);
    else
    {
      CGAL_USE(tree); CGAL_USE(tm); CGAL_USE(vpm);
    }
  }

  // Fills only with the faces overlapping `bb`
  static void build_if_default(Tree& tree, const Bbox_3& bb, const TriangleMesh& tm, const VPM& vpm)
  {
    if constexpr (is_default)
      AABB_tree_graph_helper<TriangleMesh, GT, VPM>().template build<ConcurrencyTag>(bb, tree, tm, vpm);
    else
    {
      CGAL_USE(tree); CGAL_USE(bb); CGAL_USE(tm); CGAL_USE(vpm);
    }
  }

  static Tree get(const TriangleMesh& tm, const VPM& vpm, const NP& np)
  {
    Tree tree = get_without_built(np);
    build_if_default(tree, tm, vpm);
    return tree;
  }

  static Tree get(const Bbox_3& bb, const TriangleMesh& tm, const VPM& vpm, const NP& np)
  {
    Tree tree = get_without_built(np);
    build_if_default(tree, bb, tm, vpm);
    return tree;
  }
};

#ifndef DOXYGEN_RUNNING
template <class PointRange, class VPM>
struct Property_map_for_soup
{
  using VPM_base   = VPM;
  using key_type   = std::size_t;
  using value_type = typename boost::property_traits<VPM>::value_type;
  using category   = boost::readable_property_map_tag;
  using reference  = typename boost::property_traits<VPM>::reference;

  const PointRange& points;
  VPM vpm;

  Property_map_for_soup(const PointRange& points, VPM vpm)
    : points(points)
    , vpm(vpm)
  {}

  inline friend
  reference get(const Property_map_for_soup<PointRange, VPM>& map, key_type k)
  {
    return get(map.vpm, map.points[k]);
  }
};

template<class PointRange, class TriangleRange, class GT, class VPM>
struct AABB_tree_soup_helper
{
  using Primitive = AABB_indexed_triangle_primitive_3<GT, PointRange, TriangleRange, Tag_false, typename VPM::VPM_base>;
  using Traits = AABB_traits_3<GT, Primitive>;
  using Tree = AABB_tree<Traits>;

  template <class RPM>
  struct Split_primitives
  {
    Split_primitives(const RPM &rpm): rpm(rpm){}

    template<typename PrimitiveIterator>
    void operator()(PrimitiveIterator first,
                    PrimitiveIterator beyond,
                    const CGAL::Bbox_3& bbox) const
      {
        PrimitiveIterator middle = first + (beyond - first)/2;
        const int crd = bbox.largest_span_index();
        std::nth_element(first, middle, beyond, [this, crd](const auto& p1, const auto& p2){ return get(rpm, p1.id())[crd] < get(rpm, p2.id())[crd];});
      }
    const RPM &rpm;
  };

  // For exact side_of_triangle_mesh
  template <class BPM>
  struct Compute_bbox {
    Compute_bbox(const BPM& bpm): bpm(bpm){}

    template<typename ConstPrimitiveIterator>
    CGAL::Bbox_3 operator()(ConstPrimitiveIterator first,
                            ConstPrimitiveIterator beyond) const
    {
      CGAL::Bbox_3 bbox;
      for(; first != beyond; ++first)
        bbox += get(bpm, first->id());
      return bbox;
    }
    BPM bpm;
  };

  template<class ConcurrencyTag=Sequential_tag, class FaceRange>
  void build(const FaceRange &face_range, Tree& tree, const PointRange& pts, const TriangleRange& triangles, VPM vpm){
    using PM_kernel     = typename Kernel_traits<typename boost::property_traits<VPM>::value_type>::Kernel;
    using FloatK        = Simple_cartesian<float>;
    using Bbox_map      = Pointer_property_map<Bbox_3>::type;
    using Ref_point_map = Pointer_property_map<FloatK::Point_3>::type;

    CGAL::Cartesian_converter<PM_kernel, FloatK> to_input;

    tree.insert(face_range.begin(), face_range.end(), pts, triangles, vpm.vpm);

    std::vector<Bbox_3> bb_vector(triangles.size(), Bbox_3());
    std::vector<FloatK::Point_3> rp_vector(triangles.size(), FloatK::Point_3());
    Bbox_map bb_map = make_property_map(bb_vector);
    Ref_point_map rp_map = make_property_map(rp_vector);

#ifdef CGAL_LINKED_WITH_TBB
    if constexpr(ConcurrencyTag::is_parallel)
    {
      tbb::parallel_for(std::size_t(0), face_range.size(), [&](std::size_t i){
        auto tid = face_range[i];
        put(bb_map, tid, get(vpm, triangles[tid][0]).bbox() +
                         get(vpm, triangles[tid][1]).bbox() +
                         get(vpm, triangles[tid][2]).bbox());
        put(rp_map, tid, to_input(get(vpm, triangles[tid][0])) );
      });
    }
    else
#endif
    {
      for(std::size_t i: face_range){
        put(bb_map, i, get(vpm, triangles[i][0]).bbox() +
                       get(vpm, triangles[i][1]).bbox() +
                       get(vpm, triangles[i][2]).bbox());
        put(rp_map, i, to_input(get(vpm, triangles[i][0])) );
      }
    }
    Compute_bbox<Bbox_map> compute_bbox(bb_map);
    Split_primitives<Ref_point_map> split_primitives(rp_map);
    tree.template custom_build<ConcurrencyTag>(compute_bbox, split_primitives);
  }

  template<class ConcurrencyTag=Sequential_tag>
  void build(Tree& tree, const PointRange& pts, const TriangleRange& triangles, VPM vpm){
    build<ConcurrencyTag>(triangles, tree, pts, triangles, vpm);
  }
};

#endif

} } } // CGAL::Polygon_mesh_processing::internal

#endif // CGAL_POLYGON_MESH_PROCESSING_INTERNAL_SOUP_AND_TREE_HELPER_H
