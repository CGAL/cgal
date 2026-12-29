#include <CGAL/Exact_predicates_inexact_constructions_kernel.h>
#include <CGAL/Surface_mesh.h>
#include <CGAL/poisson_surface_reconstruction.h>
#include <CGAL/compute_average_spacing.h>
#include <CGAL/IO/read_points.h>
#include <CGAL/Polygon_mesh_processing/measure.h>
#include <CGAL/Polygon_mesh_processing/orientation.h>
#include <CGAL/property_map.h>

#include <cassert>
#include <cmath>
#include <cstdlib>
#include <iostream>
#include <string>
#include <utility>
#include <vector>

typedef CGAL::Exact_predicates_inexact_constructions_kernel Kernel;
typedef Kernel::Point_3 Point;
typedef Kernel::Vector_3 Vector;
typedef std::pair<Point, Vector> Point_with_normal;
typedef CGAL::Surface_mesh<Point> Mesh;

namespace PMP = CGAL::Polygon_mesh_processing;

int main(int argc, char** argv)
{
  const std::string filename = (argc > 1) ? argv[1] : CGAL::data_file_path("points_3/sphere926.pwn");

  std::vector<Point_with_normal> points;
  if(!CGAL::IO::read_points(filename, std::back_inserter(points),
                            CGAL::parameters::point_map(CGAL::First_of_pair_property_map<Point_with_normal>())
                                             .normal_map(CGAL::Second_of_pair_property_map<Point_with_normal>())))
  {
    std::cerr << "Error: cannot read " << filename << std::endl;
    return EXIT_FAILURE;
  }

  const double spacing = CGAL::compute_average_spacing<CGAL::Sequential_tag>(
    points, 6, CGAL::parameters::point_map(CGAL::First_of_pair_property_map<Point_with_normal>()));

  Mesh mesh;
  const bool ok = CGAL::poisson_surface_reconstruction_delaunay(points.begin(), points.end(),
                    CGAL::First_of_pair_property_map<Point_with_normal>(),
                    CGAL::Second_of_pair_property_map<Point_with_normal>(),
                    mesh, spacing);
  assert(ok);

  std::cout << num_vertices(mesh) << " vertices, " << num_faces(mesh) << " faces" << std::endl;

  // no holes
  assert(CGAL::is_closed(mesh));

  // normals point outward
  assert(PMP::is_outward_oriented(mesh));

  const double volume = PMP::volume(mesh);
  const double expected = 4. / 3. * CGAL_PI * 1000.; // sphere of radius 10
  std::cout << "volume = " << volume << " (sphere: " << expected << ")" << std::endl;
  assert(std::abs(volume - expected) < 0.1 * expected);

  CGAL_USE(ok);
  CGAL_USE(volume);
  CGAL_USE(expected);

  return EXIT_SUCCESS;
}
