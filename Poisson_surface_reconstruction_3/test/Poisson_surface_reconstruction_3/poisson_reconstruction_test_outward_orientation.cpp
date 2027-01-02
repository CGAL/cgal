// Checks that the output of `poisson_surface_reconstruction_delaunay()`
// is closed and outward oriented, see https://github.com/CGAL/cgal/issues/9136

#include <CGAL/Exact_predicates_inexact_constructions_kernel.h>
#include <CGAL/Surface_mesh.h>
#include <CGAL/poisson_surface_reconstruction.h>
#include <CGAL/compute_average_spacing.h>
#include <CGAL/IO/read_points.h>
#include <CGAL/Polygon_mesh_processing/orientation.h>

#include <filesystem>
#include <iostream>
#include <iterator>
#include <utility>
#include <vector>

typedef CGAL::Exact_predicates_inexact_constructions_kernel Kernel;
typedef Kernel::Point_3 Point;
typedef Kernel::Vector_3 Vector;
typedef std::pair<Point, Vector> Pwn;
typedef CGAL::First_of_pair_property_map<Pwn> Point_map;
typedef CGAL::Second_of_pair_property_map<Pwn> Normal_map;
typedef CGAL::Surface_mesh<Point> Mesh;

namespace PMP = CGAL::Polygon_mesh_processing;

bool test(const std::filesystem::path& filename)
{
  std::cout << "Testing " << filename << std::endl;

  std::vector<Pwn> points;
  if(!CGAL::IO::read_points(filename, std::back_inserter(points),
                            CGAL::parameters::point_map(Point_map())
                                             .normal_map(Normal_map())))
  {
    std::cerr << "Error: cannot read input file" << std::endl;
    return false;
  }

  const double average_spacing = CGAL::compute_average_spacing<CGAL::Sequential_tag>
    (points, 6, CGAL::parameters::point_map(Point_map()));

  Mesh mesh;
  if(!CGAL::poisson_surface_reconstruction_delaunay(points.begin(), points.end(),
                                                    Point_map(), Normal_map(),
                                                    mesh, average_spacing))
  {
    std::cerr << "Error: reconstruction failed" << std::endl;
    return false;
  }

  // `is_outward_oriented()` requires a closed mesh
  if(!CGAL::is_closed(mesh))
  {
    std::cerr << "Error: the output mesh is not closed" << std::endl;
    return false;
  }

  if(!PMP::is_outward_oriented(mesh))
  {
    std::cerr << "Error: the output mesh is not outward oriented" << std::endl;
    return false;
  }

  return true;
}

int main()
{
  bool ok = true;
  for(const char* filename : { "points_3/kitten.xyz",
                               "points_3/sphere926.pwn" })
    ok = test(CGAL::data_file_path(filename)) && ok;

  return ok ? EXIT_SUCCESS : EXIT_FAILURE;
}
