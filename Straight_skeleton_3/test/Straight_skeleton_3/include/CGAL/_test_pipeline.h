// Copyright (c) 2024-2025 GeometryFactory (France)
// This file is part of CGAL (www.cgal.org)
// Author(s)     : Mael Rouxel-Labbé

#ifndef CGAL_STRAIGHT_SKELETON_3_TEST_OFFSET_PIPELINE_H
#define CGAL_STRAIGHT_SKELETON_3_TEST_OFFSET_PIPELINE_H

#include <CGAL/Straight_skeleton_3/internal/debug.h>
#include <CGAL/create_offset_polyhedra_3.h>

#include <CGAL/Polygon_mesh_processing/connected_components.h>
#include <CGAL/Polygon_mesh_processing/orientation.h>
#include <CGAL/Polygon_mesh_processing/self_intersections.h>
#include <CGAL/Polygon_mesh_processing/triangulate_faces.h>
#include <CGAL/Polygon_mesh_processing/IO/polygon_mesh_io.h>
#include <CGAL/number_utils.h>

#include <CGAL/Surface_mesh.h>
#include <CGAL/Real_timer.h>
#include <CGAL/Kernel_traits.h>

#include <algorithm>
#include <cstdlib>
#include <filesystem>
#include <iostream>
#include <limits>
#include <type_traits>
#include <utility>
#include <vector>

namespace CGAL {
namespace Straight_skeletons_3 {
namespace utils {

// Weights are signed: faces with a positive weight move outward, and faces with a negative weight
// move inward. Weights of mixed signs are not supported. Zero weights are not supported either,
// and are replaced by a tiny weight, with the same sign as the other weights.
template <typename PolygonMesh, typename FaceWeightMap>
bool clamp_weights(const PolygonMesh& pmesh, FaceWeightMap fwm)
{
  using face_descriptor = typename boost::graph_traits<PolygonMesh>::face_descriptor;
  using FT = typename boost::property_traits<FaceWeightMap>::value_type;

  bool has_positive_weights = false, has_negative_weights = false;
  FT eps_weight = (std::numeric_limits<double>::max)(); // 'double' on purpose
  for (face_descriptor f : faces(pmesh)) {
    const FT& weight = get(fwm, f);
    if (weight > 0) {
      has_positive_weights = true;
      eps_weight = (std::min)(eps_weight, weight);
    } else if (weight < 0) {
      has_negative_weights = true;
      eps_weight = (std::min)(eps_weight, FT(- weight));
    }
  }

  if (!has_positive_weights && !has_negative_weights) {
    std::cerr << "Error: all weights are zero" << std::endl;
    return false;
  }

  if (has_positive_weights && has_negative_weights) {
    std::cerr << "Error: weights must be all non-negative or all non-positive" << std::endl;
    return false;
  }

  CGAL_SS3_TRACE_V(8, "min_weight = " << eps_weight);

  // @todo handle true zero
  eps_weight = 1e-10 * eps_weight;
  if (has_negative_weights) {
    eps_weight = - eps_weight;
  }

  // std::cerr << "WARNING: ZERO SPEED ENABLED" << std::endl;
  // eps_weight = 0;

  for(face_descriptor f : faces(pmesh)) {
    if(get(fwm, f) == 0) {
      CGAL_SS3_TRACE_V(16, "face " << f << " weight set to eps weight " << eps_weight);
      put(fwm, f, eps_weight);
    }
  }

  CGAL_postcondition_code(for(face_descriptor f : faces(pmesh)))
  CGAL_postcondition(has_positive_weights ? get(fwm, f) > 0 : get(fwm, f) < 0);

  return true;
}

// Flips the signs of the weights, that is the direction (inward or outward) in which faces move.
template <typename PolygonMesh, typename FaceWeightMap>
void invert_weights(const PolygonMesh& pmesh, FaceWeightMap fwm)
{
  using face_descriptor = typename boost::graph_traits<PolygonMesh>::face_descriptor;

  for (face_descriptor f : faces(pmesh)) {
    put(fwm, f, - get(fwm, f));
  }
}

template <typename FT>
bool parse_args(int argc, char** argv,
                std::filesystem::path& mesh_filename,
                std::filesystem::path& weights_filename,
                std::filesystem::path& save_path,
                std::filesystem::path& config_path,
                std::vector<FT>& offset_times,
                bool& invert)
{
  if (argc == 1) {
    std::cout << "Usage: " << argv[0] << " <input filename> [--weight-path <weights filename>] [--save-times <time_0> <time_1> ...] [--invert] [--save-path <output directory>] [--config-path <config filename>]" << std::endl;
    std::cout << "  <input filename>                   Path to input mesh file (required)" << std::endl;
    std::cout << "  --weight-path <weights filename>   Path to weights file (optional)" << std::endl;
    std::cout << "  --save-times <times>               List of times (optional, all must be positive)" << std::endl;
    std::cout << "  --invert                           Flip the signs of the weights (optional)" << std::endl;
    std::cout << "  --save-path <output directory>     Directory to save results (optional, defaults to current directory)" << std::endl;
    std::cout << "  --config-path <config filename>    Path to configuration file (optional)" << std::endl;
    return false;
  }

  mesh_filename = argv[1];
  if (mesh_filename.empty() ||
      !std::filesystem::exists(mesh_filename) ||
      !std::filesystem::is_regular_file(mesh_filename)) {
    std::cerr << "Error: invalid filename: " << mesh_filename << std::endl;
    return false;
  }

  std::vector<std::string> time_strings;
  invert = false;

  for (int i = 2; i < argc; ++i) {
    std::string arg = argv[i];
    if (arg == "--weight-path" && i + 1 < argc) {
      std::filesystem::path candidate(argv[i + 1]);
      if (std::filesystem::exists(candidate) && std::filesystem::is_regular_file(candidate)) {
        weights_filename = argv[i + 1];
      } else {
        weights_filename.clear();
        std::cerr << "Warning: '" << argv[i + 1] << "' is not a valid file. Using default weights." << std::endl;
      }
      ++i;
    } else if (arg == "--save-path" && i + 1 < argc) {
      std::filesystem::path candidate(argv[i + 1]);
      if (std::filesystem::is_directory(candidate)) {
        save_path = candidate;
      } else {
        std::cerr << "Warning: '" << argv[i + 1] << "' is not a valid directory. Using current directory instead." << std::endl;
        save_path = std::filesystem::current_path();
      }
      ++i;
    } else if (arg == "--config-path" && i + 1 < argc) {
      std::filesystem::path candidate(argv[i + 1]);
      if (std::filesystem::exists(candidate) && std::filesystem::is_regular_file(candidate)) {
        config_path = candidate;
      } else {
        config_path.clear();
        std::cerr << "Warning: '" << argv[i + 1] << "' is not a valid file. Using default configuration." << std::endl;
      }
      ++i;
    } else if (arg == "--save-times") {
      // Read all following values until next flag or end
      int j = i + 1;
      while (j < argc && std::string(argv[j]).find("--") != 0) {
        time_strings.push_back(argv[j]);
        ++j;
      }
      i = j - 1;
    } else if (arg == "--invert") {
      invert = true;
    }
  }

  // times at which a result should be produced
  boost::container::flat_set<FT> unique_offset_times;
  for (const auto& s : time_strings) {
    try {
      FT val = std::stod(s);
      unique_offset_times.insert(val);
    } catch (const std::exception& e) {
      std::cerr << "Error: invalid time value '" << s << "'" << std::endl;
      return false;
    }
  }

  // sorted, since they come from a set
  offset_times = std::vector<FT>(std::cbegin(unique_offset_times), std::cend(unique_offset_times));

  for (const FT& t : offset_times) {
    if (t <= 0) {
      std::cerr << "Error: times must be positive" << std::endl;
      return false;
    }
  }

  return true;
}

template <typename Mesh, typename OffsetTimesRange>
bool preprocess_input(const std::filesystem::path& mesh_filename,
                      Mesh& sm,
                      const OffsetTimesRange& /*offset_times*/)
{
  namespace PMP = CGAL::Polygon_mesh_processing;

  if(!CGAL::IO::read_polygon_mesh(mesh_filename, sm)) {
    std::cerr << "Error: failed to read input " << mesh_filename << std::endl;
    return false;
  }

  std::cout << "Input mesh: " << vertices(sm).size() << " NV " << faces(sm).size() << " NF" << std::endl;

  if (CGAL::is_empty(sm)) {
    std::cerr << "Error: empty input " << mesh_filename << std::endl;
    return false;
  }

  if (!is_valid_face_graph(sm)) {
    std::cerr << "Error: broken input " << mesh_filename << std::endl;
    return false;
  }

  if (PMP::has_degenerate_edges(sm)) {
    std::cerr << "Error: invalid input " << mesh_filename << std::endl;
    return false;
  }

  // let's tolerate untriangulated inputs
  if (!CGAL::is_triangle_mesh(sm)) {
    PMP::triangulate_faces(sm);
  }

  if (!CGAL::is_closed(sm)) {
    std::cerr << "Error: open input " << mesh_filename << std::endl;
    return false;
  }

  // some sanity checks
  if (CGAL::is_triangle_mesh(sm) && PMP::does_self_intersect(sm)) {
    std::cerr << "Error: input has self intersections" << std::endl;
    return false;
  }

#if 0 // not an issue for the algorithm, but sometimes useful to analyze the input
  auto vol_id_map = sm.add_property_map<face_descriptor, std::size_t>().first;
  std::size_t vccn = PMP::volume_connected_components(sm, vol_id_map,
                                                      CGAL::parameters::do_orientation_tests(false));
  std::size_t ccn = PMP::internal::number_of_connected_components(sm);
  if (vccn != ccn) {
    std::cerr << "Error: input has nested connected components" << std::endl;
    return false;
  }
#endif

  return true;
}

template <typename Mesh,
          typename FaceWeightMap,
          typename FT>
bool run(const Mesh& sm,
         const FaceWeightMap fwm,
         const std::vector<FT>& offset_times,
         const std::filesystem::path& save_path,
         const std::filesystem::path& config_path = {})
{
  namespace PMP = CGAL::Polygon_mesh_processing;
  namespace SS3 = CGAL::Straight_skeletons_3;

  std::vector<Mesh> results;
  results.reserve(offset_times.size());

  // Main call
  CGAL::Real_timer timer;
  timer.start();

  bool success = CGAL::create_straight_skeleton_and_offset_polyhedra_3(sm, offset_times, results,
                   CGAL::parameters::face_weight_map(fwm)
                                    .ss3_config_file_path(config_path));

  timer.stop();
  std::cout << "Elapsed: " << timer.time() << std::endl;

  if (!success) {
    std::cerr << "Error: create_straight_skeleton_and_offset_polyhedra_3() returned 'false'" << std::endl;
    return false;
  }

  // Check the sanity of the results, and save them
  for (std::size_t i=0; i<results.size(); ++i) {
    const FT offset_time = offset_times[i];
    const Mesh& sm = results[i];

    if (!sm.is_valid() || !is_valid_face_graph(sm)) {
      std::cerr << "Error: broken output" << std::endl;
      return false;
    }

    std::stringstream ss_time;
    ss_time.precision(17);
    ss_time << offset_time;
    const std::filesystem::path out_filename = save_path / ("result_" + ss_time.str() + ".obj");

    // this writes 'double', not FT (aka EPECK::FT), but this is what we want
    if (!CGAL::IO::write_polygon_mesh(out_filename, sm,
                                      CGAL::parameters::stream_precision(17))) {
      std::cerr << "Error: failed to write result " << out_filename << std::endl;
      return false;
    }

    if (!CGAL::is_closed(sm)) {
      std::cerr << "open output" << std::endl;
      return false;
    }
    if (!CGAL::is_triangle_mesh(sm)) {
      std::cerr << "Error: non-triangulated output" << std::endl;
      return false;
    }
    if (PMP::has_degenerate_faces(sm)) {
      std::cerr << "Error: degenerate faces in output" << std::endl;
      return false;
    }

    CGAL::Real_timer si_timer;
    si_timer.start();

    if (PMP::does_self_intersect(sm)) {
      std::cerr << "Error: output self-intersects" << std::endl;
      return false;
    }

    si_timer.stop();
    std::cout << "Self-intersection test: " << si_timer.time() << std::endl;
    std::cout << num_vertices(sm) << " NV " << num_faces(sm) << " NF" << std::endl;
    std::cout << "kernel is " << (std::is_same<FT, CGAL::Epeck::FT>::value ? "EPECK" : "unknown") << std::endl;
  }

  return true;
}

} // namespace utils
} // namespace Straight_skeletons_3
} // namespace CGAL

#endif // CGAL_STRAIGHT_SKELETON_3_TEST_OFFSET_PIPELINE_H
