#include <CGAL/Exact_predicates_exact_constructions_kernel.h>
#include <CGAL/Surface_mesh.h>

#include "CGAL/_test_pipeline.h"

#include <CGAL/property_map.h>

#include <algorithm>
#include <cmath>
#include <filesystem>
#include <iostream>
#include <list>
#include <vector>

namespace SS3 = CGAL::Straight_skeletons_3;

bool failed = false;

using K = CGAL::Exact_predicates_exact_constructions_kernel;
using FT = K::FT;
using Point_3 = K::Point_3;

using Mesh = CGAL::Surface_mesh<Point_3>;
using face_descriptor = typename boost::graph_traits<Mesh>::face_descriptor;

void test(const std::string& mesh_filename,
          const std::vector<FT>& offset_times,
          const bool invert = false,
          const std::filesystem::path& save_path = std::filesystem::current_path(),
          const std::filesystem::path& config_path = {},
          bool redict_stdout = true)
{
  std::cout << "\n==== TEST: " << mesh_filename << " ====" << std::endl;
  std::cout << "offset_times: ";
  for (const auto& t : offset_times) {
    std::cout << t << " ";
  }
  std::cout << (invert ? "(inverted weights)" : "") << std::endl;

  // do nothing if filename is commented (used in scripts)
  if (std::string_view(mesh_filename) == "#" || std::string_view(mesh_filename) == "//") {
    std::cerr << mesh_filename << " is not a valid path" << std::endl;
    failed = true;
    return;
  }

  // triangulate if necessary, and check if this is a sane input
  Mesh sm;
  if (!SS3::utils::preprocess_input(mesh_filename, sm, offset_times)) {
    std::cerr << mesh_filename << " is not a valid input" << std::endl;
    failed = true;
    return;
  } else {
    std::cout << mesh_filename << " is a valid input" << std::endl;
  }

#if 0
  if (num_faces(sm) > 500) {
    std::cerr << mesh_filename << " is too large" << std::endl;
    return;
  }
#endif

  std::ofstream log;

  if (redict_stdout) {
    std::string mesh_file_stem = std::filesystem::path(mesh_filename).stem().string();
    std::string log_path = "logs/" + mesh_file_stem + ".log";
    std::cout << "Writing to " << log_path << std::endl;
    log.open(log_path, std::ios::out | std::ios::trunc);
    log.precision(17);
    CGAL::Straight_skeletons_3::internal::set_log_stream(log);
    CGAL::Straight_skeletons_3::internal::set_verbosity_level(8);
  }

  // weights
  auto fwm = get(CGAL::dynamic_face_property_t<FT>{}, sm);

  auto inner_fwm = sm.template add_property_map<face_descriptor, double>("f:weight");
  if (!inner_fwm.second)
  {
    std::cout << "Input mesh had an inner f:weight property map" << std::endl;
    for (face_descriptor f : faces(sm)) {
      std::cout << "  " << f << ": " << get(inner_fwm.first, f) << std::endl;
      put(fwm, f, get(inner_fwm.first, f));
    }

    if (!SS3::utils::clamp_weights(sm, fwm)) {
      std::cerr << mesh_filename << " has invalid weights" << std::endl;
      failed = true;
      return;
    }
  } else {
    // unit weights, inward
    for (face_descriptor f : faces(sm)) {
      put(fwm, f, -1);
    }
  }

  if (invert) {
    SS3::utils::invert_weights(sm, fwm);
  }

  bool result = SS3::utils::run(sm, fwm, offset_times, save_path, config_path);
  std::cout << "result: " << result << std::endl;
  if (!result)
    failed = true;
  assert(result);
}

void test_custom_models(const std::vector<FT>& offset_times = {},
                        const bool invert = false)
{
  test("data/pyramid.off", offset_times, invert);
  test("data/cubet.obj", offset_times, invert);
  test("data/sticking.obj", offset_times, invert);
  test("data/box_3.obj", offset_times, invert);
  test("data/box.obj", offset_times, invert);
  test("data/box_2.obj", offset_times, invert);
  test("data/tunnel.obj", offset_times, invert);
  test("data/auren_8.obj", offset_times, invert);
  test("data/arrangement.obj", offset_times, invert);
  test("data/4xtreme.obj", offset_times, invert);
  test("data/pyramid_3c2r.obj", offset_times, invert);
  test("data/pyramid_5c1r.obj", offset_times, invert);
  test("data/Schoenhardt.obj", offset_times, invert);
  test("data/kiev.obj", offset_times, invert);
  test("data/discontinuous.obj", offset_times, invert);
  test("data/saddle_2.obj", offset_times, invert);
  test("data/EdgeEvent_old.obj", offset_times, invert);
  test("data/saddle_3.obj", offset_times, invert);
  test("data/ted_mit_loch.obj", offset_times, invert);
  test("data/disproof_spherical.obj", offset_times, invert);
  test("data/saddle6.obj", offset_times, invert);
  test("data/wedge_tabletop.obj", offset_times, invert);
  test("data/StarVertex.obj", offset_times, invert);
  test("data/held_convex.obj", offset_times, invert);
  test("data/graph_test_2.obj", offset_times, invert);
  test("data/testWeightVertexSplitter.obj", offset_times, invert);
  test("data/mini_maiden.obj", offset_times, invert);
  test("data/cube_with_hole.off", offset_times, invert);
  test("data/saddle.obj", offset_times, invert);
  test("data/Star.obj", offset_times, invert);
  test("data/aoi_asteroid.obj", offset_times, invert);
  test("data/graph_test_auren.obj", offset_times, invert);
  test("data/seastar.obj", offset_times, invert);
  test("data/culver_iron_maiden.obj", offset_times, invert);
  test("data/torus.obj", offset_times, invert);
  test("data/idea_lower_bound.obj", offset_times, invert);
  test("data/convex_piece_2.obj", offset_times, invert);
  test("data/krampus_tunnel_n.obj", offset_times, invert);
  test("data/torus_void_n.obj", offset_times, invert);
  test("data/torus_void.obj", offset_times, invert);
  test("data/doublebox_n.obj", offset_times, invert);

#ifndef CGAL_TEST_SUITE
  test("data/doublebox_n-tmp.obj", offset_times, invert);
  test("data/double_hole_n.obj", offset_times, invert);
  test("data/Armadillo_000096.obj", offset_times, invert);
  test("data/small_sphere_shake.obj", offset_times, invert);
  test("data/hand_small.obj", offset_times, invert);
  test("data/724_star-Butterfly.obj", offset_times, invert);
  test("data/chess_bauer.obj", offset_times, invert);
  test("data/journal_asteroid.obj", offset_times, invert);
  test("data/iron_maiden.obj", offset_times, invert);
  test("data/verworrtakelt_fixed.obj", offset_times, invert);
  test("data/pyramids_hole.obj", offset_times, invert);
  test("data/pyramids_hole_n.obj", offset_times, invert);
  test("data/verworrtakelt.obj", offset_times, invert);
  test("data/prisms5_n.obj", offset_times, invert);
  test("data/journal_verworrtakelt.obj", offset_times, invert);
  test("data/prisms5.obj", offset_times, invert);
  test("data/venus_115.obj", offset_times, invert);
  test("data/Armadillo_000194.obj", offset_times, invert);
  test("data/journal_lion.obj", offset_times, invert);
  test("data/golem_tunnel_n.obj", offset_times, invert);
  test("data/726_star-PNSplit.obj", offset_times, invert);
  test("data/chinese_lion_174.obj", offset_times, invert);
  test("data/bunny_small.obj", offset_times, invert);
  test("data/connected_tunnel.obj", offset_times, invert);
  test("data/journal_armadillo.obj", offset_times, invert);
  test("data/journal_bunny.obj", offset_times, invert);
  test("data/journal_venus.obj", offset_times, invert);
  test("data/mpi.off", offset_times, invert);
  test("data/transformer_clean_n.obj", offset_times, invert);
  test("data/transformer_last_n.obj", offset_times, invert);
  test("data/transformer_n.obj", offset_times, invert);
  test("data/venus_267.obj", offset_times, invert);
  test("data/verworrtakelt_n.obj", offset_times, invert);
#endif // CGAL_TEST_SUITE
}

void test_defaults()
{
  test_custom_models(); // complete interior skeletons
  test_custom_models({1, 2, 3}, false /*inward offsets*/);
  test_custom_models({1, 2, 3}, true /*invert: outward offsets*/);
}

int main(int argc, char** argv)
{
  std::cout.precision(17);
  std::cerr.precision(17);

  if (argc == 1) {
    test_defaults();
  } else {
    // Argument parsing
    std::filesystem::path mesh_filename;
    std::filesystem::path weights_filename;
    std::filesystem::path save_path = std::filesystem::current_path();
    std::filesystem::path config_path;
    std::vector<FT> offset_times;
    bool invert = false;

    if (!SS3::utils::parse_args(argc, argv, mesh_filename, weights_filename, save_path, config_path, offset_times, invert)) {
      return EXIT_FAILURE;
    }

    test(mesh_filename, offset_times, invert, save_path, config_path, false /*do not redirect stdout*/);
  }

  std::cout << "Done" << std::endl;
  return failed ? EXIT_FAILURE : EXIT_SUCCESS;
}