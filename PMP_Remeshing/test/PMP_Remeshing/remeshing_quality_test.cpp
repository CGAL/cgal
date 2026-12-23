#include <CGAL/Polygon_mesh_processing/remesh.h>
#include <CGAL/Polygon_mesh_processing/Adaptive_sizing_field.h>
#include <CGAL/Polygon_mesh_processing/IO/polygon_mesh_io.h>
#include <CGAL/Polygon_mesh_processing/shape_predicates.h>

#include <CGAL/Surface_mesh.h>

#include <CGAL/Exact_predicates_inexact_constructions_kernel.h>

#include <algorithm>
#include <array>
#include <cassert>
#include <cmath>
#include <filesystem>
#include <fstream>
#include <iostream>
#include <limits>

typedef CGAL::Exact_predicates_inexact_constructions_kernel K;
typedef K::Point_3 Point_3;
typedef CGAL::Surface_mesh<Point_3> Mesh;

namespace PMP = CGAL::Polygon_mesh_processing;

int main(int argc, char* argv[])
{
  const std::filesystem::path filename = (argc > 1) ? argv[1] : CGAL::data_file_path("meshes/hand.off");

  Mesh mesh;
  if (!PMP::IO::read_polygon_mesh(filename, mesh) || !CGAL::is_triangle_mesh(mesh))
  {
    std::cerr << "Not a valid input file." << std::endl;
    return 1;
  }

  std::cout << "Start remeshing of " << filename
    << " (" << num_faces(mesh) << " faces)..." << std::endl;

  const double tol = 0.001;
  const std::pair edge_min_max{0.001, 0.5};
  PMP::Adaptive_sizing_field sizing_field(tol, edge_min_max, faces(mesh), mesh);
  const unsigned int nb_iter = 5;

  PMP::isotropic_remeshing(
      faces(mesh),
      sizing_field,
      mesh,
      CGAL::parameters::number_of_iterations(nb_iter).number_of_relaxation_steps(3)
      );

  /*
   * More information on quality metrics can be found here: https://ieeexplore.ieee.org/document/9167456
   */
  std::cout << "Remeshing done, checking triangle quality...\n" << std::endl;
  double qmin = (std::numeric_limits<double>::max)(); // minimum triangle quality
  double qavg = 0.;                                   // average quality
  double min_angle = 180.;                            // minimum angle (deg)
  double avg_min_angle = 0.;                          // average minimum angle (deg)
  std::size_t nb_degenerate = 0, nb_measured = 0;

  for (auto f : faces(mesh))
  {
    if (PMP::is_degenerate_triangle_face(f, mesh))
    {
      ++nb_degenerate;
      continue;
    }

    std::array<Point_3, 3> pts;
    int k = 0;
    for (auto v : vertices_around_face(halfedge(f, mesh), mesh))
      pts[k++] = mesh.point(v);

    // Q(t) = 6/sqrt(3) * area / (half_perimeter * longest_edge)
    double half_perim = 0.; // half-perimeter
    double lmax = 0.;       // longest edge
    for (int i = 0; i < 3; ++i)
    {
      const double l = std::sqrt(CGAL::squared_distance(pts[i], pts[(i + 1) % 3]));
      half_perim += l;
      lmax = (std::max)(lmax, l);
    }
    half_perim /= 2.;
    const double area = std::sqrt(CGAL::squared_area(pts[0], pts[1], pts[2]));
    const double face_quality = 6. / std::sqrt(3.) * area / (half_perim * lmax);

    qavg += face_quality;
    qmin = (std::min)(qmin, face_quality);

    // minimum angle, in degrees (approximate_angle clamps the cosine internally)
    const double a0 = CGAL::approximate_angle(pts[1], pts[0], pts[2]);
    const double a1 = CGAL::approximate_angle(pts[0], pts[1], pts[2]);
    const double a2 = 180. - (a0 + a1);
    const double curr_min_angle = (std::min)({a0, a1, a2});

    avg_min_angle += curr_min_angle;
    min_angle = (std::min)(min_angle, curr_min_angle);
    ++nb_measured;
  }

  assert(nb_measured > 0);
  qavg /= nb_measured;
  avg_min_angle /= nb_measured;

  std::cout << "Mesh size: " << nb_measured+nb_degenerate
            << " (" << nb_degenerate << " degenerate)" << std::endl;
  std::cout << "Average quality: " << qavg << std::endl;
  std::cout << "Minimum quality: " << qmin << std::endl;
  std::cout << "Average minimum angle: " << avg_min_angle << " deg" << std::endl;
  std::cout << "Minimum angle: " << min_angle << " deg" << std::endl;

  assert(nb_degenerate == 0);
  assert(qmin > 0.);

  return 0;
}
