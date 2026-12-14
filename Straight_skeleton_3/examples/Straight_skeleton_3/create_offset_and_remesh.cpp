#include <CGAL/Exact_predicates_exact_constructions_kernel.h>
#include <CGAL/Surface_mesh.h>

#include <CGAL/create_offset_polyhedra_3.h>

#include <CGAL/IO/polygon_mesh_io.h>
#include <CGAL/Polygon_mesh_processing/bbox.h>
#include <CGAL/Polygon_mesh_processing/region_growing.h>
#include <CGAL/Polygon_mesh_processing/remesh_planar_patches.h>
#include <CGAL/Polygon_mesh_processing/repair_degeneracies.h>
#include <CGAL/Polygon_mesh_processing/triangulate_faces.h>
#include <CGAL/property_map.h>
#include <CGAL/Real_timer.h>

#include <boost/property_map/vector_property_map.hpp>

#include <cmath>
#include <cstdlib>
#include <filesystem>
#include <iostream>
#include <sstream>
#include <vector>

namespace PMP = CGAL::Polygon_mesh_processing;

using K = CGAL::Exact_predicates_exact_constructions_kernel;
using FT = K::FT;
using Point_3 = K::Point_3;

using Mesh = CGAL::Surface_mesh<Point_3>;
using face_descriptor = boost::graph_traits<Mesh>::face_descriptor;

int main(int argc, char** argv)
{
  const std::filesystem::path filename = (argc > 1) ? argv[1] : CGAL::data_file_path("meshes/anchor.off");

  Mesh sm;
  if(!CGAL::IO::read_polygon_mesh(filename, sm) || CGAL::is_empty(sm) || !is_valid_face_graph(sm)) {
    std::cerr << "Error: failed to read input " << filename << std::endl;
    return EXIT_FAILURE;
  }

  // the input must be a triangle mesh
  if (!CGAL::is_triangle_mesh(sm)) {
    std::cout << "Triangulating input mesh..." << std::endl;
    PMP::triangulate_faces(sm);
  }

  std::cout << "Input mesh: " << vertices(sm).size() << " vertices, " << faces(sm).size() << " faces" << std::endl;

  const CGAL::Bbox_3 bbox = PMP::bbox(sm);
  const double diag_length = std::sqrt(CGAL::square(bbox.xmax() - bbox.xmin()) +
                                       CGAL::square(bbox.ymax() - bbox.ymin()) +
                                       CGAL::square(bbox.zmax() - bbox.zmin()));
  const double threshold_lgth = 0.01 * diag_length;

  // sorted times: the i-th result is the offset polyhedron at time offset_times[i]
  const std::vector<FT> offset_times = { 0.03, 0.06, 0.09 };

  // arbitrary weight: every face is given a weight of 3 (faces move outward, at thrice the unit speed)
  CGAL::Constant_property_map<face_descriptor, FT> face_weight_map(3);

  std::vector<Mesh> results;
  results.reserve(offset_times.size());

  CGAL::Real_timer timer;
  timer.start();

  // Main call
  if (!CGAL::create_straight_skeleton_and_offset_polyhedra_3(sm, offset_times, results,
                                                             CGAL::parameters::face_weight_map(face_weight_map))) {
    std::cerr << "Error: failed to create offset polyhedra." << std::endl;
    return EXIT_FAILURE;
  }

  timer.stop();
  std::cout << "Elapsed: " << timer.time() << std::endl;

  // save the results
  for (std::size_t i=0; i<results.size(); ++i) {
    const FT offset_time = offset_times[i];
    Mesh& result_sm = results[i];

    std::cout << "Offset polyhedron @ " << offset_time << ": " << vertices(result_sm).size() << " vertices, "
                                                                << faces(result_sm).size() << " faces (triangulated)" << std::endl;

    std::stringstream out_ss;
    out_ss << "result_" << offset_time << ".off";

    if (!CGAL::IO::write_OFF(out_ss.str(), result_sm, CGAL::parameters::stream_precision(17))) {
      std::cerr << "Error: failed to write result " << out_ss.str() << std::endl;
      return EXIT_FAILURE;
    }

    // Now, let's simplify the mesh to get polygonal faces

    // Do some preprocessing to remove nasty elements that were created by perturbation of almost parallel faces
    PMP::remove_almost_degenerate_faces(result_sm,
                                        CGAL::parameters::cap_threshold(std::cos(179. / 180 * CGAL_PI))
                                                         .needle_threshold(10)
                                                         .collapse_length_threshold(threshold_lgth)
                                                         .flip_triangle_height_threshold(threshold_lgth));

    // the removal leaves garbage, while vertex, edge and face indices are used below to index vectors
    result_sm.collect_garbage();

    std::stringstream out_css;
    out_css << "cleaned_result_" << offset_time << ".off";
    if (!CGAL::IO::write_OFF(out_css.str(), result_sm, CGAL::parameters::stream_precision(17))) {
      std::cerr << "Error: failed to write result " << out_css.str() << std::endl;
      return EXIT_FAILURE;
    }

    std::vector<std::size_t> region_ids(num_faces(result_sm));
    std::vector<std::size_t> corner_id_map(num_vertices(result_sm), std::size_t(-1)); // corner status of vertices
    std::vector<bool> ecm(num_edges(result_sm), false); // mark edges at the boundary of regions
    boost::vector_property_map<K::Vector_3> normal_map; // normal of the supporting planes of the regions detected

    // detect planar regions in the mesh
    std::size_t nb_regions =
      PMP::region_growing_of_planes_on_faces(result_sm,
                                             CGAL::make_random_access_property_map(region_ids),
                                             CGAL::parameters::maximum_distance(threshold_lgth)
                                                              .region_primitive_map(normal_map));

    // detect corner vertices on the boundary of planar regions
    std::size_t nb_corners =
      PMP::detect_corners_of_regions(result_sm,
                                     CGAL::make_random_access_property_map(region_ids),
                                     nb_regions,
                                     CGAL::make_random_access_property_map(corner_id_map),
                                     CGAL::parameters::maximum_distance(threshold_lgth)
                                                      .edge_is_constrained_map(CGAL::make_random_access_property_map(ecm)));

    Mesh remeshed_sm;
    PMP::remesh_almost_planar_patches(result_sm, remeshed_sm,
                                      nb_regions, nb_corners,
                                      CGAL::make_random_access_property_map(region_ids),
                                      CGAL::make_random_access_property_map(corner_id_map),
                                      CGAL::make_random_access_property_map(ecm),
                                      CGAL::parameters::patch_normal_map(normal_map),
                                      CGAL::parameters::do_not_triangulate_faces(true));

    std::cout << "Remeshed offset polyhedron @ " << offset_time << ": " << vertices(remeshed_sm).size() << " vertices, "
                                                                        << faces(remeshed_sm).size() << " faces" << std::endl;

    std::stringstream out_rss;
    out_rss << "remeshed_result_" << offset_time << ".off";

    if (!CGAL::IO::write_OFF(out_rss.str(), remeshed_sm, CGAL::parameters::stream_precision(17))) {
      std::cerr << "Error: failed to write result " << out_rss.str() << std::endl;
      return EXIT_FAILURE;
    }
  }

  std::cout << "Done" << std::endl;
  return EXIT_SUCCESS;
}
