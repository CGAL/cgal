#include <CGAL/Exact_predicates_exact_constructions_kernel.h>
#include <CGAL/Surface_mesh.h>

#include <CGAL/create_offset_polyhedra_3.h>

#include <CGAL/IO/polygon_mesh_io.h>
#include <CGAL/Polygon_mesh_processing/triangulate_faces.h>
#include <CGAL/Real_timer.h>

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

int main(int argc, char** argv)
{
  const std::filesystem::path filename = (argc > 1) ? argv[1] : CGAL::data_file_path("meshes/tripod.off");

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

  // sorted times: the i-th result is the offset polyhedron at time offset_times[i]
  const std::vector<FT> offset_times = { 0.03, 0.06, 0.09 };

  std::vector<Mesh> results;
  results.reserve(offset_times.size());

  CGAL::Real_timer timer;
  timer.start();

  // Main call: with the default weights (-1), faces move inward at unit speed
  if (!CGAL::create_straight_skeleton_and_offset_polyhedra_3(sm, offset_times, results)) {
    std::cerr << "Error: failed to create offset polyhedra." << std::endl;
    return EXIT_FAILURE;
  }

  timer.stop();
  std::cout << "Elapsed: " << timer.time() << std::endl;

  // save the results
  for (std::size_t i=0; i<results.size(); ++i) {
    const Mesh& offset = results[i];
    std::cout << "Offset polyhedron @ " << offset_times[i] << ": " << vertices(offset).size() << " vertices, "
                                                                     << faces(offset).size() << " faces" << std::endl;

    std::stringstream out_ss;
    out_ss << "offset_" << offset_times[i] << ".off";
    if (!CGAL::IO::write_polygon_mesh(out_ss.str(), offset, CGAL::parameters::stream_precision(17))) {
      std::cerr << "Error: failed to write result " << out_ss.str() << std::endl;
      return EXIT_FAILURE;
    }
  }

  std::cout << "Done" << std::endl;
  return EXIT_SUCCESS;
}
