// Copyright (c) 2024-2025 GeometryFactory (France)
//
// This file is part of CGAL (www.cgal.org)
//
// $URL$
// $Id$
// SPDX-License-Identifier: GPL-3.0-or-later OR LicenseRef-Commercial
//
// Author(s)     : Mael Rouxel-Labbé

#ifndef CGAL_CREATE_OFFSET_POLYHEDRA_3_H
#define CGAL_CREATE_OFFSET_POLYHEDRA_3_H

#include <CGAL/license/Straight_skeleton_3.h>

#include <CGAL/Straight_skeleton_3/internal/Configuration.h>
#include <CGAL/Straight_skeleton_3/internal/HDS/Polyhedron.h>
#include <CGAL/Straight_skeleton_3/IO/Face_graph_IO.h>
#include <CGAL/create_straight_skeleton_3.h>

#include <CGAL/boost/graph/helpers.h>
#include <CGAL/boost/graph/named_params_helper.h>
#include <CGAL/Named_function_parameters.h>
#include <CGAL/Polygon_mesh_processing/repair_degeneracies.h>
#include <CGAL/Polygon_mesh_processing/self_intersections.h>
#include <CGAL/unordered_flat_map.h>
#include <CGAL/use.h>

#include <boost/property_map/property_map.hpp>

#include <algorithm>
#include <filesystem>
#include <iostream>
#include <iterator>
#include <memory>
#include <utility>
#include <vector>

namespace CGAL {
namespace Straight_skeletons_3 {
namespace internal {

template<typename TriangleMeshIn, typename PolygonMeshOut, typename Geom_traits>
struct Output_processor
{
  using face_descriptor_in = typename boost::graph_traits<TriangleMeshIn>::face_descriptor;
  using face_descriptor_out = typename boost::graph_traits<PolygonMeshOut>::face_descriptor;

  using Polyhedron = typename CGAL::Straight_skeletons_3::internal::HDS::Polyhedron<Geom_traits>;
  using PolyhedronSPtr = typename Polyhedron::PolyhedronSPtr;

  using FaceGraphIO = typename CGAL::Straight_skeletons_3::IO::FaceGraphIO<Geom_traits>;

  using FT = typename Geom_traits::FT;

  // Helper to process a single result with given named parameters
  template <typename NamedParameters>
  static bool process_one(std::size_t result_index,
                          const std::vector<PolyhedronSPtr>& results_p,
                          const std::vector<FT>& offset_times,
                          const std::vector<face_descriptor_in>& input_faces,
                          std::vector<PolygonMeshOut>& results,
                          const NamedParameters& np_out)
  {
    using parameters::is_default_parameter;
    using parameters::get_parameter;
    using parameters::choose_parameter;

    const FT& offset_time = offset_times[result_index];
    CGAL_USE(offset_time); // only used in traces

    const bool do_not_triangulate = choose_parameter(get_parameter(np_out, internal_np::do_not_triangulate_faces), false);

    CGAL::unordered_flat_map<face_descriptor_out, std::vector<std::size_t>> of2fis;
    auto of2fis_pm = boost::make_assoc_property_map(of2fis);

    CGAL_SS3_TRACE_V(2, "Post processing of result @ time: " << offset_time)

    PolyhedronSPtr result_p = results_p[result_index];
    CGAL_assertion(result_p && result_p->is_consistent());

    CGAL_SS3_TRACE_V(2, "At time: " << offset_time << ", Polyhedron with " << result_p->vertices().size()
                      << " vertices and " << result_p->facets().size() << " faces");

    PolygonMeshOut result_t;
    const auto vpm = choose_parameter(get_parameter(np_out, internal_np::vertex_point),
                                      get_property_map(CGAL::vertex_point, result_t));
    bool success = FaceGraphIO::save(result_p, result_t,
                                      CGAL::parameters::do_not_triangulate_faces(do_not_triangulate)
                                                       .face_to_faces_map(of2fis_pm)
                                                       .vertex_point_map(vpm));
    if (!success) {
      CGAL_SS3_TRACE_V(1, "Error: failed to convert back to Facegraph");
      return false;
    }

    if constexpr (!is_default_parameter<NamedParameters, internal_np::face_to_faces_map_t>::value) {
      auto f2fs = get_parameter(np_out, internal_np::face_to_faces_map);

      // the facets store the indices of their input faces, see 'input_faces'
      for (face_descriptor_out fo : faces(result_t)) {
        std::vector<face_descriptor_in> fis;
        for (std::size_t index : get(of2fis_pm, fo)) {
          CGAL_assertion(index < input_faces.size());
          fis.push_back(input_faces[index]);
        }
        put(f2fs, fo, fis);
      }
    }

    CGAL_postcondition(is_valid_face_graph(result_t));
    CGAL_postcondition(CGAL::is_closed(result_t));
    CGAL_postcondition(CGAL::is_triangle_mesh(result_t));
    CGAL_postcondition(!CGAL::Polygon_mesh_processing::has_degenerate_faces(result_t, CGAL::parameters::vertex_point_map(vpm)));
    CGAL_postcondition(!CGAL::Polygon_mesh_processing::does_self_intersect(result_t, CGAL::parameters::vertex_point_map(vpm)));

    CGAL_SS3_TRACE_V(2, "At time: " << offset_time << ", Facegraph with " << num_vertices(result_t)
                      << " vertices and " << num_faces(result_t) << " faces");

    results.push_back(std::move(result_t));

    return true;
  }

  // Base case: no more named parameters, use defaults for remaining results
  static bool process(std::size_t result_index,
                      const std::vector<PolyhedronSPtr>& results_p,
                      const std::vector<FT>& offset_times,
                      const std::vector<face_descriptor_in>& input_faces,
                      std::vector<PolygonMeshOut>& results)
  {
    if (result_index >= results_p.size())
      return true;

    // the variadic was shorter than the number of results, so we use default parameters for the remaining ones
    if (!process_one(result_index, results_p, offset_times, input_faces, results, parameters::default_values()))
      return false;

    return process(result_index + 1, results_p, offset_times, input_faces, results);
  }

  // Recursive case: process one result with the first named parameter, then recurse with remaining
  template<typename FirstNP, typename... RestNPs>
  static bool process(std::size_t result_index,
                      const std::vector<PolyhedronSPtr>& results_p,
                      const std::vector<FT>& offset_times,
                      const std::vector<face_descriptor_in>& input_faces,
                      std::vector<PolygonMeshOut>& results,
                      const FirstNP& first_np,
                      const RestNPs&... rest_nps)
  {
    if (result_index >= results_p.size())
      return true;  // All results processed successfully

    if (!process_one(result_index, results_p, offset_times, input_faces, results, first_np))
      return false;

    // the variadic was shorter than the number of results, so we use default parameters for the remaining ones
    return process(result_index + 1, results_p, offset_times, input_faces, results, rest_nps...);
  }
};

} // namespace internal
} // namespace Straight_skeletons_3

/*!
 * \ingroup PkgStraightSkeleton3OffsettingFunctions
 *
 * constructs the offset polyhedra of an input triangle mesh at user-specified offset times.
 *
 * The offset polyhedra are constructed by progressively translating the faces of the input mesh
 * along their normal directions at a speed given by their weight and treating events
 * (face collapses, edge collapses, split events, etc.) as they occur. This process is
 * equivalent to the construction of a straight skeleton, and the offset polyhedra correspond
 * to the intermediate states of the input mesh during the straight skeleton construction.
 *
 * The weight of a face is its signed speed along its oriented normal
 * (see Section \ref Straight_skeleton_3WeightedStraightSkeletonDef): faces move inward if weights
 * are negative, and outward if weights are positive. In both cases, times are positive and time `0`
 * corresponds to the input mesh.
 *
 * The offset polyhedra are always triangle meshes. If the polyhedron has entirely vanished
 * at a requested time, the corresponding offset polyhedron is an empty mesh.
 *
 * \warning An epsilon geometric perturbation is always applied to the input mesh so as to avoid
 * degenerate configurations; see \ref Straight_skeleton_3GeneralPosition for more information.
 *
 * \tparam TriangleMeshIn must be a model of `VertexListGraph`, `EdgeListGraph`, and `FaceListGraph`
 * \tparam PolygonMeshOut must be a model of `HalfedgeListGraph`, `FaceListGraph`, and `MutableFaceGraph`
 * \tparam IFT must be a number type convertible to `GeomTraits::FT`, `GeomTraits` being the type of the parameter `geom_traits`
 * \tparam NamedParametersIn a sequence of \ref bgl_namedparameters "Named Parameters"
 * \tparam NamedParametersOut a sequence of \ref bgl_namedparameters "Named Parameters"
 *
 * \param tmesh the input triangle mesh whose faces are to be offset
 * \param offset_times the times at which the offset polyhedra are to be constructed.
 *                     The times need not be sorted, and may contain duplicates.
 * \param results a vector to which the offset polyhedra are appended, one per offset time,
 *                in increasing order of the offset times.
 * \param np_in an optional sequence of \ref bgl_namedparameters "Named Parameters"
 *              among the ones listed below
 *  \cgalNamedParamsBegin
 *    \cgalParamNBegin{vertex_point_map}
 *      \cgalParamDescription{a property map associating points to the vertices of `tmesh`}
 *      \cgalParamType{a class model of `ReadablePropertyMap` with `boost::graph_traits<TriangleMeshIn>::%vertex_descriptor`
 *                     as key type and `GeomTraits::Point_3` as value type, `GeomTraits` being the type of the parameter `geom_traits`}
 *      \cgalParamDefault{`boost::get(CGAL::vertex_point, tmesh)`}
 *      \cgalParamExtra{If this parameter is omitted, an internal property map for `CGAL::vertex_point_t`
 *                      must be available in `TriangleMeshIn`.}
 *    \cgalParamNEnd
 *    \cgalParamNBegin{geom_traits}
 *      \cgalParamDescription{an instance of a geometric traits class}
 *      \cgalParamType{a class model of `Kernel`}
 *      \cgalParamDefault{a \cgal Kernel deduced from the point type, using `CGAL::Kernel_traits`}
 *      \cgalParamExtra{The geometric traits class must be compatible with the vertex point type
 *                      and must provide exact predicates and exact constructions.}
 *    \cgalParamNEnd
 *    \cgalParamNBegin{face_weight_map}
 *      \cgalParamDescription{a property map associating to each face its weight}
 *      \cgalParamType{a class model of `ReadablePropertyMap` with `boost::graph_traits<TriangleMeshIn>::%face_descriptor`
 *                     as key type and `GeomTraits::FT` as value type, `GeomTraits` being the type of the parameter `geom_traits`}
 *      \cgalParamDefault{a constant property map with uniform weight `-1` for all faces}
 *      \cgalParamExtra{Face weights must be non-zero, and must all have the same sign.}
 *      \cgalParamExtra{Adjacent coplanar faces must have the same weight.}
 *    \cgalParamNEnd
 *    \cgalParamNBegin{face_index_map}
 *      \cgalParamDescription{a property map associating to each face of `tmesh` a unique index between `0` and `num_faces(tmesh) - 1`}
 *      \cgalParamType{a class model of `ReadablePropertyMap` with `boost::graph_traits<TriangleMeshIn>::%face_descriptor`
 *                     as key type and `std::size_t` as value type}
 *      \cgalParamDefault{an automatically indexed internal map}
 *    \cgalParamNEnd
 * \cond SKIP_IN_MANUAL
 *    \cgalParamNBegin{ss3_config_file_path}
 *      \cgalParamDescription{the path to a configuration file to the algorithm. See the documentation
 *                            of the class `CGAL::Straight_skeletons_3::Configuration` for details.}
 *      \cgalParamType{`std::filesystem::path`}
 *      \cgalParamDefault{no configuration file, in which case default values are used for all
 *                        configuration options (see the documentation of the class
 *                        `CGAL::Straight_skeletons_3::Configuration` for details).}
 *    \cgalParamNEnd
 * \endcond
 *  \cgalNamedParamsEnd
 *
 * \param nps_out a variadic sequence of optional \ref bgl_namedparameters "Named Parameters" to specify output options
 *                for each of the constructed offset polyhedra: the `i`-th sequence applies to the `i`-th
 *                offset polyhedron appended to `results`, that is in increasing order of the offset times.
 *  \cgalNamedParamsBegin
 * \cond SKIP_IN_MANUAL
 *   \cgalParamNBegin{do_not_triangulate_faces}
 *     \cgalParamDescription{a Boolean used to specify whether the faces of the offset meshes
 *                           should be triangulated or not.}
 *     \cgalParamDefault{`false` (i.e., faces are triangulated)}
 *     \cgalParamExtra{Note that sometimes faces must be triangulated as to be representable in
 *                     a halfedge data structure, for example faces with holes.}
 *    \cgalParamNEnd
 * \endcond
 *    \cgalParamNBegin{face_to_faces_map}
 *     \cgalParamDescription{a property map filled by this function, associating to an output face
 *                           the input faces it originates from}
 *     \cgalParamType{a class model of `WritablePropertyMap` with `boost::graph_traits<PolygonMeshOut>::%face_descriptor`
 *                    as key type and `std::vector<boost::graph_traits<TriangleMeshIn>::%face_descriptor>` as value type}
 *     \cgalParamDefault{unused}
 *     \cgalParamExtra{Adjacent coplanar input faces are merged into a single facet before the construction
 *                     (see Section \ref Straight_skeleton_3Input): an output face originating
 *                     from such a facet is associated with all the merged faces, as for
 *                     `CGAL::Straight_skeleton_3::Sheet::input_faces()`.}
 *   \cgalParamNEnd
 *    \cgalParamNBegin{vertex_point_map}
 *      \cgalParamDescription{a property map associating points to the vertices of the offset polyhedron}
 *      \cgalParamType{a class model of `WritablePropertyMap` with `boost::graph_traits<PolygonMeshOut>::%vertex_descriptor`
 *                     as key type and `GeomTraits::Point_3` as value type, `GeomTraits` being the type of the parameter `geom_traits`}
 *      \cgalParamDefault{`boost::get(CGAL::vertex_point, pmesh)`, where `pmesh` is the offset polyhedron}
 *      \cgalParamExtra{If this parameter is omitted, an internal property map for `CGAL::vertex_point_t`
 *                      must be available in `PolygonMeshOut`.}
 *    \cgalParamNEnd
 *  \cgalNamedParamsEnd
 *
 * \returns `true` if all offset polyhedra were successfully constructed, and `false` otherwise.
 *
 * \pre The values in `offset_times` must be positive.
 * \pre If the face weights are positive, `offset_times` must not be empty.
 * \pre The input `tmesh` must be a non-empty, closed, outward-oriented, and self-intersection-free triangle mesh.
 */
template <typename TriangleMeshIn, typename PolygonMeshOut,
          typename IFT,
          typename NamedParametersIn = parameters::Default_named_parameters,
          typename... NamedParametersOut>
bool create_straight_skeleton_and_offset_polyhedra_3(const TriangleMeshIn& tmesh,
                                                     const std::vector<IFT>& offset_times,
                                                     std::vector<PolygonMeshOut>& results,
                                                     const NamedParametersIn& np_in = parameters::default_values(),
                                                     const NamedParametersOut&... nps_out)
{
  namespace SS3i = CGAL::Straight_skeletons_3::internal;

  using parameters::choose_parameter;
  using parameters::get_parameter;

  using Geom_traits = typename GetGeomTraits<TriangleMeshIn, NamedParametersIn>::type;

  using FT = typename Geom_traits::FT;

  using Polyhedron = SS3i::HDS::Polyhedron<Geom_traits>;
  using PolyhedronSPtr = typename Polyhedron::PolyhedronSPtr;

  using face_descriptor = typename boost::graph_traits<TriangleMeshIn>::face_descriptor;

  // The construction refers to the input faces through their indices. The face index map is created
  // here if it is not passed, so that the construction and the output processing use the same one.
  const auto fim = get_initialized_face_index_map(tmesh, np_in);
  std::vector<face_descriptor> input_faces(num_faces(tmesh));
  for (face_descriptor f : faces(tmesh)) {
    input_faces[get(fim, f)] = f;
  }

  // the offset polyhedra are constructed in increasing order of time
  std::vector<FT> sorted_offset_times(offset_times.begin(), offset_times.end());
  std::sort(sorted_offset_times.begin(), sorted_offset_times.end());

  // visitor to collect the results at offset times
  struct Mesh_collector_visitor
    : public SS3i::algorithm::Default_mesh_offset_visitor<Geom_traits>
  {
    Mesh_collector_visitor(std::vector<PolyhedronSPtr>& results) : results_(results) { }

    void on_save_event(PolyhedronSPtr polyhedron, FT) override {
      PolyhedronSPtr other_polyhedron = polyhedron->clone();
      results_.push_back(other_polyhedron);
    }

  private:
    std::vector<PolyhedronSPtr>& results_;
  };

  std::vector<PolyhedronSPtr> results_p;
  Mesh_collector_visitor visitor(results_p);

  // the parameters of the construction: those of the input, the visitor collecting the offset polyhedra,
  // and the face index map, shared with the output processing
  const auto vpm = choose_parameter(get_parameter(np_in, internal_np::vertex_point),
                                    get_const_property_map(vertex_point, tmesh));
  const Geom_traits gt = choose_parameter<Geom_traits>(get_parameter(np_in, internal_np::geom_traits));
  const auto fwm = choose_parameter(get_parameter(np_in, internal_np::face_weight),
                                    CGAL::Constant_property_map<face_descriptor, FT>(-1));
  const std::filesystem::path config_path = choose_parameter(get_parameter(np_in, internal_np::ss3_config_file_path),
                                                             std::filesystem::path());
  const std::filesystem::path io_path = choose_parameter(get_parameter(np_in, internal_np::io_path),
                                                         std::filesystem::current_path());

  // Main call
  auto ss_ptr = SS3i::construct_skeleton(tmesh, sorted_offset_times,
                                         parameters::vertex_point_map(vpm)
                                                    .geom_traits(gt)
                                                    .face_weight_map(fwm)
                                                    .face_index_map(fim)
                                                    .ss3_config_file_path(config_path)
                                                    .io_path(io_path)
                                                    .visitor(visitor));
  if (!ss_ptr) {
    return false;
  }

  if (results_p.size() != sorted_offset_times.size()) {
    CGAL_SS3_TRACE_V(1, "Error: expected " << sorted_offset_times.size() << " polyhedra but only got " << results_p.size());
    return false;
  }

  // Start recursive processing with all named parameters
  std::vector<PolygonMeshOut> offset_meshes;
  offset_meshes.reserve(results_p.size());
  using OutputProcessor = SS3i::Output_processor<TriangleMeshIn, PolygonMeshOut, Geom_traits>;
  if (!OutputProcessor::process(0, results_p, sorted_offset_times, input_faces, offset_meshes, nps_out...)) {
    return false;
  }

  results.insert(results.end(), std::make_move_iterator(offset_meshes.begin()),
                                std::make_move_iterator(offset_meshes.end()));
  return true;
}

} // namespace CGAL

#endif /* CGAL_CREATE_OFFSET_POLYHEDRA_3_H */
