// Regression test for https://github.com/CGAL/cgal/issues/9997:
// cached vertex degrees in edge flips must stay consistent with the mesh.
// Assertions are forced on so that the internal checks run in all builds.
#ifdef NDEBUG
#undef NDEBUG
#endif

#include <CGAL/Exact_predicates_inexact_constructions_kernel.h>
#include <CGAL/Surface_mesh.h>
#include <CGAL/Polygon_mesh_processing/remesh.h>
#include <CGAL/boost/graph/helpers.h>
#include <CGAL/IO/polygon_mesh_io.h>

#include <cassert>
#include <cstdlib>
#include <filesystem>
#include <iostream>

typedef CGAL::Exact_predicates_inexact_constructions_kernel   Kernel;
typedef CGAL::Surface_mesh<Kernel::Point_3>                   Mesh;

namespace PMP = CGAL::Polygon_mesh_processing;

int main(int argc, char** argv)
{
  const std::filesystem::path filename = (argc > 1) ? argv[1] : CGAL::data_file_path("meshes/pig.off");

  Mesh mesh;
  if(!CGAL::IO::read_polygon_mesh(filename, mesh) || !CGAL::is_triangle_mesh(mesh))
  {
    std::cerr << "Error: invalid input " << filename << std::endl;
    return EXIT_FAILURE;
  }

  PMP::isotropic_remeshing(faces(mesh), 0.03, mesh,
                           CGAL::parameters::number_of_iterations(1));

  assert(CGAL::is_valid_polygon_mesh(mesh));
  assert(CGAL::is_triangle_mesh(mesh));

  std::cout << "Done (" << num_faces(mesh) << " faces)" << std::endl;
  return EXIT_SUCCESS;
}
