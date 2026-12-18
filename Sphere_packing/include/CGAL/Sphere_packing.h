// Copyright (c) 2025 Universitaet Bremen
// All rights reserved.
//
// This file is part of CGAL (www.cgal.org).
//
// $URL$
// $Id$
// SPDX-License-Identifier: GPL-3.0-or-later OR LicenseRef-Commercial
//
//
// Author(s) : Rene Weller, Sven Oesau
//

#ifndef CGAL_SPHERE_PACKING_H
#define CGAL_SPHERE_PACKING_H

#include <CGAL/license/Sphere_packing.h>

#include <CGAL/disable_warnings.h>

#include <CGAL/assertions.h>
#include <CGAL/Named_function_parameters.h>
#include <CGAL/number_utils.h>

#include <CGAL/boost/graph/helpers.h>
#include <CGAL/boost/graph/named_params_helper.h>
#include <CGAL/Polygon_mesh_processing/compute_normal.h>
#include <CGAL/Polygon_mesh_processing/measure.h>

#include <algorithm>
#include <cstddef>
#include <iostream>
#include <limits>
#include <memory>
#include <unordered_map>
#include <vector>

#if defined(CGAL_LINKED_WITH_PROTOSPHERE) || defined(DOXYGEN_RUNNING)

#ifndef DOXYGEN_RUNNING
#ifdef _MSC_VER
#pragma warning( push )
#pragma warning( disable : 4251 )
#endif
#include <ProtoSphereExtended.h>
#ifdef _MSC_VER
#pragma warning( pop )
#endif
#endif // DOXYGEN_RUNNING

namespace CGAL {

#ifndef DOXYGEN_RUNNING
namespace Sphere_packing {
namespace internal {

template<typename TriangleMesh, typename VertexPointMap, typename GeomTraits>
class Face_graph_wrapper : public ProtoSphere::ITriMesh {
public:
  using uint4 = ProtoSphere::uint4;
  using float3 = ProtoSphere::float3;
  using float4 = ProtoSphere::float4;
  using vertex_descriptor = typename boost::graph_traits<TriangleMesh>::vertex_descriptor;

  Face_graph_wrapper(const TriangleMesh& tm, const VertexPointMap& vpm, const GeomTraits& gt)
    : mesh(tm), vpm(vpm), gt(gt)
  {
    aabb_min = { (std::numeric_limits<float>::max)(), (std::numeric_limits<float>::max)(), (std::numeric_limits<float>::max)() };
    aabb_max = { -(std::numeric_limits<float>::max)(), -(std::numeric_limits<float>::max)(), -(std::numeric_limits<float>::max)() };

    std::unordered_map<vertex_descriptor, unsigned int> vertex_to_index;
    points.reserve(num_vertices(mesh));
    vertex_to_index.reserve(num_vertices(mesh));

    unsigned int v_idx = 0;
    for (const auto& v : vertices(mesh)) {
      const auto p = get(vpm, v);
      const float x = static_cast<float>(CGAL::to_double(p.x()));
      const float y = static_cast<float>(CGAL::to_double(p.y()));
      const float z = static_cast<float>(CGAL::to_double(p.z()));
      aabb_min.x = (std::min)(aabb_min.x, x);
      aabb_min.y = (std::min)(aabb_min.y, y);
      aabb_min.z = (std::min)(aabb_min.z, z);
      aabb_max.x = (std::max)(aabb_max.x, x);
      aabb_max.y = (std::max)(aabb_max.y, y);
      aabb_max.z = (std::max)(aabb_max.z, z);
      points.push_back(float4{x, y, z, 1.0f});
      vertex_to_index.emplace(v, v_idx++);
    }

    indices.reserve(num_faces(mesh));
    for (const auto& f : faces(mesh)) {
      const auto h = halfedge(f, mesh);
      indices.push_back(uint4{
        vertex_to_index.at(target(h, mesh)),
        vertex_to_index.at(target(next(h, mesh), mesh)),
        vertex_to_index.at(target(next(next(h, mesh), mesh), mesh)),
        0});
    }
  }

  ~Face_graph_wrapper() override = default;

  float getVolume() const override {
    return static_cast<float>(CGAL::to_double(
      Polygon_mesh_processing::volume(mesh, CGAL::parameters::vertex_point_map(vpm).geom_traits(gt))));
  }

  float3 const getAABBMin() const override { return aabb_min; }
  float3 const getAABBMax() const override { return aabb_max; }

  unsigned int getNumVertices() const override {
    return static_cast<unsigned int>(points.size());
  }

  unsigned int getNumTriangles() const override {
    return static_cast<unsigned int>(indices.size());
  }

  std::vector<uint4> const& getIndices() const override {
    return indices;
  }

  std::vector<float4> const& getVertices() const override { return points; }

  std::vector<uint4> const& getNormalIndices() const override {
    if (normal_indices.empty() && !indices.empty()) {
      normal_indices.reserve(indices.size());
      for (unsigned int i = 0; i < static_cast<unsigned int>(indices.size()); ++i) {
        normal_indices.push_back(uint4{i, i, i, 0});
      }
    }
    return normal_indices;
  }

  std::vector<float4> const& getNormals() const override {
    if (normals.empty()) {
      normals.reserve(indices.size());
      for (const auto& f : faces(mesh)) {
        const auto n = Polygon_mesh_processing::compute_face_normal(
          f, mesh, CGAL::parameters::vertex_point_map(vpm).geom_traits(gt));
        normals.push_back(float4{
          static_cast<float>(CGAL::to_double(n.x())),
          static_cast<float>(CGAL::to_double(n.y())),
          static_cast<float>(CGAL::to_double(n.z())),
          0.0f});
      }
    }

    return normals;
  }

  void moveToCenter(const float cellSize) override {
    if (!points.empty()) {
      for (float4& v : points) {
        v.x += cellSize;
        v.y += cellSize;
        v.z += cellSize;
      }
    }
  }

private:
  float3 aabb_min, aabb_max;
  const TriangleMesh& mesh;
  const VertexPointMap vpm;
  const GeomTraits& gt;
  std::vector<uint4> indices;
  mutable std::vector<uint4> normal_indices;
  std::vector<float4> points;
  mutable std::vector<float4> normals;
};

} // namespace internal
} // namespace Sphere_packing
#endif // DOXYGEN_RUNNING

/**
 * \ingroup PkgSpherePackingAlgorithms
 * \brief packs non-overlapping spheres into a closed triangle mesh.
 *
 * Computes a greedy packing of non-overlapping spheres inside a closed, outward-oriented,
 * self-intersection-free triangle mesh. The allowed range of sphere radii can be constrained
 * via `minimum_radius` and `maximum_radius`; larger spheres are preferred during the packing.
 * An optimal packing is not guaranteed as the general problem is NP-hard.
 *
 * \note This function requires the \ref thirdpartyProtoSphere library and is only available
 * if `CGAL_LINKED_WITH_PROTOSPHERE` is defined (for example, by linking against the CMake
 * target `CGAL::ProtoSphere_support`).
 * \note The computation runs on the GPU using 32-bit single-precision floating-point arithmetic,
 * so exact containment and disjointness hold only up to floating-point precision.
 * \note Because \protosphere relies on global GPU/logging singletons, this function is not
 * thread-safe.
 *
 * \tparam TriangleMesh a model of `VertexListGraph` and `FaceListGraph`
 *
 * \tparam OutputIterator a model of `OutputIterator` accepting objects of type `geom_traits::Sphere_3`
 *
 * \tparam NamedParameters a sequence of \ref bgl_namedparameters "Named Parameters"
 *
 * \param tm the input triangle mesh to pack spheres into. It must be closed, outward-oriented,
 *           and must not have self-intersections.
 * \param out output iterator into which the packed spheres are written
 * \param np an optional sequence of \ref bgl_namedparameters "Named Parameters" among the ones listed below
 *
 * \cgalNamedParamsBegin
 *
 *   \cgalParamNBegin{target_number_of_spheres}
 *     \cgalParamDescription{target number of spheres to be packed into `tm`.}
 *     \cgalParamType{unsigned int}
 *     \cgalParamDefault{`1000`}
 *     \cgalParamExtra{May be exceeded as one packing iteration may insert many spheres.
 *         May also not be reached if `target_coverage` is attained first or no further spheres
 *         satisfying `minimum_radius` can be inserted.}
 *   \cgalParamNEnd
 *
 *   \cgalParamNBegin{target_coverage}
 *     \cgalParamDescription{target ratio of the volume of `tm` to be covered by spheres, in `(0, 1]`.}
 *     \cgalParamType{double}
 *     \cgalParamDefault{`0.92`}
 *     \cgalParamExtra{May be exceeded as one packing iteration may insert many spheres.
 *         May also not be reached if `target_number_of_spheres` is attained first or no further spheres
 *         satisfying `minimum_radius` can be inserted.}
 *   \cgalParamNEnd
 *
 *   \cgalParamNBegin{minimum_radius}
 *     \cgalParamDescription{minimum radius of packed spheres (`>= 0`).}
 *     \cgalParamType{double}
 *     \cgalParamDefault{`0` (disabled)}
 *   \cgalParamNEnd
 *
 *   \cgalParamNBegin{maximum_radius}
 *     \cgalParamDescription{maximum radius of packed spheres (`> 0` and `>= minimum_radius`).}
 *     \cgalParamType{double}
 *     \cgalParamDefault{unbounded}
 *   \cgalParamNEnd
 *
 *   \cgalParamNBegin{initial_grid_resolution}
 *     \cgalParamDescription{number of grid cells along the longest side of the bounding box (`>= 1`). Grid cells are cubic.}
 *     \cgalParamType{unsigned int}
 *     \cgalParamDefault{`2`}
 *   \cgalParamNEnd
 *
 *   \cgalParamNBegin{maximum_splits}
 *     \cgalParamDescription{maximum number of times the grid is subdivided (`0` disables splitting).}
 *     \cgalParamType{unsigned int}
 *     \cgalParamDefault{`3`}
 *   \cgalParamNEnd
 *
 *   \cgalParamNBegin{iterations_between_splits}
 *     \cgalParamDescription{number of sphere placement iterations between grid splits (after the initial split at 6 iterations).}
 *     \cgalParamType{unsigned int}
 *     \cgalParamDefault{`30`}
 *   \cgalParamNEnd
 *
 *   \cgalParamNBegin{verbose}
 *     \cgalParamDescription{if `true`, enables \protosphere logging and profiling output.}
 *     \cgalParamType{bool}
 *     \cgalParamDefault{`false`}
 *   \cgalParamNEnd
 *
 *   \cgalParamNBegin{vertex_point_map}
 *     \cgalParamDescription{a property map associating points to the vertices of `tm`}
 *     \cgalParamType{a class model of `ReadablePropertyMap` with `boost::graph_traits<TriangleMesh>::%vertex_descriptor`
 *                    as key type and `geom_traits::Point_3` as value type}
 *     \cgalParamDefault{`boost::get(CGAL::vertex_point, tm)`}
 *     \cgalParamExtra{If this parameter is omitted, an internal property map for `CGAL::vertex_point_t`
 *                     must be available in `TriangleMesh`.}
 *   \cgalParamNEnd
 *
 *   \cgalParamNBegin{geom_traits}
 *     \cgalParamDescription{an instance of a geometric traits class}
 *     \cgalParamType{a class model of `Kernel`}
 *     \cgalParamDefault{a \cgal Kernel deduced from the point type of `TriangleMesh`, using `CGAL::Kernel_traits`}
 *     \cgalParamExtra{The geometric traits class must be compatible with the vertex point type.}
 *   \cgalParamNEnd
 *
 * \cgalNamedParamsEnd
 *
 * \pre `CGAL::is_triangle_mesh(tm)`
 * \pre `CGAL::is_closed(tm)`
 * \pre `!CGAL::Polygon_mesh_processing::does_self_intersect(tm)`
 * \pre `tm` is outward-oriented (bounds a positive volume).
 * \pre `minimum_radius >= 0`, `0 < target_coverage <= 1`, and `initial_grid_resolution > 0`.
 * \pre If provided, `maximum_radius > 0` and `maximum_radius >= minimum_radius`.
 *
 * \return `out`, the past-the-end output iterator
 */


template<typename TriangleMesh, typename OutputIterator, typename NamedParameters = parameters::Default_named_parameters>
OutputIterator pack_spheres(const TriangleMesh& tm, OutputIterator out, const NamedParameters& np = parameters::default_values()) {
  using parameters::choose_parameter;
  using parameters::get_parameter;

  if (CGAL::is_empty(tm))
    return out;

  CGAL_precondition(CGAL::is_triangle_mesh(tm));
  CGAL_precondition(CGAL::is_closed(tm));

  using VPM = typename GetVertexPointMap<TriangleMesh, NamedParameters>::const_type;
  VPM vpm = choose_parameter(get_parameter(np, internal_np::vertex_point), get_const_property_map(CGAL::vertex_point, tm));
  using Geom_traits = typename GetGeomTraits<TriangleMesh, NamedParameters>::type;
  Geom_traits gt = choose_parameter<Geom_traits>(get_parameter(np, internal_np::geom_traits));

  // named parameters
  const unsigned int target_number_of_spheres = parameters::choose_parameter(parameters::get_parameter(np, internal_np::target_number_of_spheres), 1000u);
  const unsigned int initial_grid_resolution = parameters::choose_parameter(parameters::get_parameter(np, internal_np::initial_grid_resolution), 2u);
  const unsigned int maximum_splits = parameters::choose_parameter(parameters::get_parameter(np, internal_np::maximum_splits), 3u);
  const unsigned int iterations_between_splits = parameters::choose_parameter(parameters::get_parameter(np, internal_np::iterations_between_splits), 30u);
  const double minimum_radius = parameters::choose_parameter(parameters::get_parameter(np, internal_np::minimum_radius), 0.0);
  const double target_coverage = parameters::choose_parameter(parameters::get_parameter(np, internal_np::target_coverage), 0.92);
  const bool verbose = parameters::choose_parameter(parameters::get_parameter(np, internal_np::verbose), false);

  CGAL_precondition(minimum_radius >= 0.0);
  CGAL_precondition(target_coverage > 0.0 && target_coverage <= 1.0);
  CGAL_precondition(initial_grid_resolution > 0u);

  ProtoSphere::Profiler::getProfilerPtr()->disable(!verbose);

  Sphere_packing::internal::Face_graph_wrapper<TriangleMesh, VPM, Geom_traits> wrapper(tm, vpm, gt);

  ProtoSphere::Log::getLog("ProtoSphere", false).setSilentMode(!verbose);
  ProtoSphere::Log::getLog("Profiler", false).setSilentMode(!verbose);

  if (!ProtoSphere::GPUWrapper::init()) {
    if (verbose)
      std::cerr << "GPUWrapper initialization failed!\n";
    return out;
  }

#ifdef USE_OPENCL
  if (ProtoSphere::GPUWrapper::getSingletonPtr()->getType() == ProtoSphere::GPOpenCL) {
#ifdef CGAL_PROTOSPHERE_OPENCL_KERNEL_DIR
    ProtoSphere::GPUWrapper::getSingletonPtr()->getRawOpenCL()->setKernelFolder(CGAL_PROTOSPHERE_OPENCL_KERNEL_DIR);
#else
    ProtoSphere::GPUWrapper::getSingletonPtr()->getRawOpenCL()->setKernelFolder("../oclKernels/");
#endif
  }
#endif // USE_OPENCL

  if (verbose)
    ProtoSphere::Profiler::getProfilerPtr()->startProfiling();

  // Allocate memory for the parameters. Ownership is transferred to GridManager.
  auto params = std::make_unique<ProtoSphere::HybridGridParameters>();
  params->setNumCellsOnLongestSide(initial_grid_resolution);
  params->setMaxSplits(maximum_splits);
  params->setMaxIterations(iterations_between_splits);
  if (!parameters::is_default_parameter<NamedParameters, internal_np::minimum_radius_t>::value) {
    params->setMinRadius(static_cast<float>(minimum_radius));
  }
  if (!parameters::is_default_parameter<NamedParameters, internal_np::maximum_radius_t>::value) {
    const double maximum_radius = parameters::choose_parameter(parameters::get_parameter(np, internal_np::maximum_radius), 0.0);
    CGAL_precondition(maximum_radius > 0.0 && maximum_radius >= minimum_radius);
    params->setMaxRadius(static_cast<float>(maximum_radius));
  }
  params->setExpImpSplitGap(2);
  params->setSplitGapGrowthFactor(2.0f);

  // create the gridmanager that will take care of the grid
  ProtoSphere::GridManager pGridManager(ProtoSphere::GTHybridGrid, params.release(), target_number_of_spheres);
  pGridManager.setMinVolumeDiffPerSphere(1.26f);
  pGridManager.setMaxVolumeDiffPerSphere(8.0f);
  pGridManager.setMinVolumeDiffPerStep(0.02f);
  pGridManager.setMaxVolumeDiffPerStep(0.25f);
  pGridManager.setTargetVolumeCovered(static_cast<float>(target_coverage * 100.0));

  // initialize the grid with the data from the loaded object
  if (!pGridManager.init(&wrapper)) {
    if (verbose)
      ProtoSphere::Profiler::getProfilerPtr()->stopProfiling();
    return out;
  }

  pGridManager.setIterationFileExport(false);

  // start the stepping of the grid
  pGridManager.run();

  if (verbose)
    ProtoSphere::Profiler::getProfilerPtr()->stopProfiling();

  using FT = typename Geom_traits::FT;
  ProtoSphere::float4* pSpheres = static_cast<ProtoSphere::float4*>(pGridManager.getSpheres());
  auto construct_point = gt.construct_point_3_object();
  auto construct_sphere = gt.construct_sphere_3_object();

  for (std::size_t i = 0; i < pGridManager.getCurrentNumberOfSpheres(); ++i) {
    const double r = static_cast<double>(pSpheres[i].w);
    *out++ = construct_sphere(
      construct_point(static_cast<FT>(static_cast<double>(pSpheres[i].x)),
                      static_cast<FT>(static_cast<double>(pSpheres[i].y)),
                      static_cast<FT>(static_cast<double>(pSpheres[i].z))),
      static_cast<FT>(r * r));
  }

  return out;
}

} // namespace CGAL

#endif // #if defined(CGAL_LINKED_WITH_PROTOSPHERE) || defined(DOXYGEN_RUNNING)

#include <CGAL/enable_warnings.h>

#endif // CGAL_SPHERE_PACKING_H
