#include <CGAL/Sphere_packing.h>
#include <CGAL/Surface_mesh.h>
#include <CGAL/Simple_cartesian.h>
#include <CGAL/Polygon_mesh_processing/IO/polygon_mesh_io.h>
#include <CGAL/Polygon_mesh_processing/measure.h>

#include <cstdlib>
#include <fstream>
#include <iostream>
#include <iterator>
#include <string>
#include <vector>

using Kernel = CGAL::Simple_cartesian<double>;
using Point_3 = Kernel::Point_3;
using Mesh = CGAL::Surface_mesh<Point_3>;
using Sphere_3 = Kernel::Sphere_3;

namespace PMP = CGAL::Polygon_mesh_processing;

int main(int argc, const char** argv) {
  const std::string filename = (argc > 1) ? argv[1] : CGAL::data_file_path("meshes/dino.off");
  const std::string out_filename = (argc > 2) ? argv[2] : "dino.spheres";

  Mesh mesh;
  if (!PMP::IO::read_polygon_mesh(filename, mesh) ||
      mesh.is_empty() || !CGAL::is_triangle_mesh(mesh) || !CGAL::is_closed(mesh))
  {
    std::cerr << "Invalid input: expected a non-empty, closed triangle mesh." << std::endl;
    return EXIT_FAILURE;
  }

  std::vector<Sphere_3> spheres;
  const unsigned int target_number_of_spheres = 1000;
  const double target_coverage = 0.98;

  CGAL::pack_spheres(mesh, std::back_inserter(spheres),
    CGAL::parameters::target_number_of_spheres(target_number_of_spheres)
                     .target_coverage(target_coverage));

  std::cout << "Number of spheres: " << spheres.size()
            << " (target: " << target_number_of_spheres << ")" << std::endl;

  std::ofstream out(out_filename);
  if (!out) {
    std::cerr << "Error: cannot open output file " << out_filename << std::endl;
    return EXIT_FAILURE;
  }

  double sphere_volume = 0.0;
  for (const auto& s : spheres) {
    const double radius = CGAL::sqrt(s.squared_radius());
    sphere_volume += (4.0 / 3.0) * CGAL_PI * radius * radius * radius;
    out << s.center() << " " << radius << "\n";
  }
  out.close();

  const double mesh_volume = PMP::volume(mesh);
  std::cout << "Total volume of spheres: " << sphere_volume << std::endl;
  std::cout << "Volume of the mesh: " << mesh_volume << std::endl;
  std::cout << "Coverage: " << sphere_volume / mesh_volume
            << " (target: " << target_coverage << ")" << std::endl;

  return EXIT_SUCCESS;
}
