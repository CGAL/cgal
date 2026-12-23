#include <CGAL/Sphere_packing.h>
#include <CGAL/Surface_mesh.h>
#include <CGAL/Polyhedron_3.h>
#include <CGAL/Exact_predicates_inexact_constructions_kernel.h>
#include <CGAL/Exact_predicates_exact_constructions_kernel.h>
#include <CGAL/Polygon_mesh_processing/IO/polygon_mesh_io.h>
#include <CGAL/Side_of_triangle_mesh.h>
#include <CGAL/boost/graph/generators.h>

#include <CGAL/AABB_tree.h>
#include <CGAL/AABB_traits_3.h>
#include <CGAL/AABB_face_graph_triangle_primitive.h>

#include <boost/property_map/property_map.hpp>

#include <cmath>
#include <cstdlib>
#include <iomanip>
#include <iostream>
#include <iterator>
#include <map>
#include <string>
#include <vector>

using Epick = CGAL::Exact_predicates_inexact_constructions_kernel;
using Epeck = CGAL::Exact_predicates_exact_constructions_kernel;

namespace PMP = CGAL::Polygon_mesh_processing;

template<typename Mesh, typename Kernel>
bool verify_packing(const Mesh& mesh,
                    const std::vector<typename Kernel::Sphere_3>& spheres,
                    const char* label,
                    double min_r = 0.0,
                    double max_r = 0.0)
{
  using Point = typename Kernel::Point_3;
  using Primitive = CGAL::AABB_face_graph_triangle_primitive<Mesh>;
  using AABB_triangle_traits = CGAL::AABB_traits_3<Kernel, Primitive>;
  using Tree = CGAL::AABB_tree<AABB_triangle_traits>;

  if (spheres.empty()) {
    std::cerr << "[" << label << "] Expected non-empty sphere packing." << std::endl;
    return false;
  }

  CGAL::Side_of_triangle_mesh<Mesh, Kernel> inside(mesh);
  Tree tree(faces(mesh).first, faces(mesh).second, mesh);

  // The sphere packing runs on GPU using 32-bit floats, so exact containment/disjointness
  // is checked up to a tolerance relative to the mesh bounding box diagonal.
  const double tol = std::sqrt(CGAL::to_double(tree.bbox().squared_diagonal_length())) * 1e-4;

  bool pass = true;
  std::vector<double> radii;
  radii.reserve(spheres.size());

  for (const auto& s : spheres) {
    const double sq_r = CGAL::to_double(s.squared_radius());
    if (!(sq_r > 0.0)) {
      std::cerr << "[" << label << "] Invalid non-positive squared radius: " << sq_r << std::endl;
      pass = false;
      radii.push_back(0.0);
      continue;
    }

    const double r = std::sqrt(sq_r);
    radii.push_back(r);

    if (min_r > 0.0 && r < min_r - tol) {
      std::cerr << "[" << label << "] Sphere radius below minimum_radius. r: " << r
                << " min_r: " << min_r << std::endl;
      pass = false;
    }
    if (max_r > 0.0 && r > max_r + tol) {
      std::cerr << "[" << label << "] Sphere radius above maximum_radius. r: " << r
                << " max_r: " << max_r << std::endl;
      pass = false;
    }

    if (CGAL::ON_BOUNDED_SIDE != inside(s.center())) {
      std::cerr << std::setprecision(17) << "[" << label << "] Sphere center is not inside the mesh. c: ("
                << s.center() << ") r: " << r << std::endl;
      pass = false;
    } else {
      const Point cp = tree.closest_point(s.center());
      const double d = std::sqrt(CGAL::to_double(CGAL::squared_distance(cp, s.center())));
      if (d - r < -tol) {
        std::cerr << std::setprecision(17) << "[" << label << "] Sphere is not fully inside the mesh. c: ("
                  << s.center() << ") r: " << r << " d: " << d << std::endl;
        pass = false;
      }
    }
  }

  // Pairwise non-overlapping check.
  for (std::size_t i = 0; i < spheres.size(); ++i) {
    for (std::size_t j = i + 1; j < spheres.size(); ++j) {
      const double dist = std::sqrt(CGAL::to_double(
        CGAL::squared_distance(spheres[i].center(), spheres[j].center())));
      const double sum_r = radii[i] + radii[j];
      if (dist - sum_r < -tol) {
        std::cerr << std::setprecision(17) << "[" << label << "] Overlapping spheres " << i << " and " << j
                  << ". dist: " << dist << " r_i+r_j: " << sum_r << std::endl;
        pass = false;
        break;
      }
    }
    if (!pass)
      break;
  }

  return pass;
}

bool test_empty_mesh() {
  using Mesh = CGAL::Surface_mesh<Epick::Point_3>;
  Mesh empty_mesh;
  std::vector<Epick::Sphere_3> spheres;
  CGAL::pack_spheres(empty_mesh, std::back_inserter(spheres));
  if (!spheres.empty()) {
    std::cerr << "[empty_mesh] Expected 0 spheres for empty mesh." << std::endl;
    return false;
  }
  return true;
}

bool test_dino(const std::string& filename) {
  using Mesh = CGAL::Surface_mesh<Epick::Point_3>;
  Mesh mesh;
  if (!PMP::IO::read_polygon_mesh(filename, mesh)) {
    std::cerr << "[dino] Invalid input: " << filename << std::endl;
    return false;
  }

  std::vector<Epick::Sphere_3> spheres;
  CGAL::pack_spheres(mesh, std::back_inserter(spheres),
    CGAL::parameters::target_number_of_spheres(1000).target_coverage(0.98));

  return verify_packing<Mesh, Epick>(mesh, spheres, "dino");
}

bool test_polyhedron_3() {
  using Mesh = CGAL::Polyhedron_3<Epick>;
  Mesh mesh;
  CGAL::make_icosahedron(mesh, Epick::Point_3(0, 0, 0), 1.0);

  std::vector<Epick::Sphere_3> spheres;
  CGAL::pack_spheres(mesh, std::back_inserter(spheres),
    CGAL::parameters::target_number_of_spheres(50).target_coverage(0.9));

  return verify_packing<Mesh, Epick>(mesh, spheres, "polyhedron_3");
}

bool test_surface_mesh_with_garbage() {
  using Mesh = CGAL::Surface_mesh<Epick::Point_3>;
  Mesh mesh;
  // Add and remove dummy vertices without collect_garbage() so vertex indices are non-contiguous.
  for (int i = 0; i < 5; ++i) {
    auto v = mesh.add_vertex(Epick::Point_3(100.0 + i, 100.0, 100.0));
    mesh.remove_vertex(v);
  }
  CGAL::make_icosahedron(mesh, Epick::Point_3(0, 0, 0), 1.0);

  std::vector<Epick::Sphere_3> spheres;
  CGAL::pack_spheres(mesh, std::back_inserter(spheres),
    CGAL::parameters::target_number_of_spheres(50).target_coverage(0.9));

  return verify_packing<Mesh, Epick>(mesh, spheres, "surface_mesh_garbage");
}

bool test_epeck() {
  using Mesh = CGAL::Surface_mesh<Epeck::Point_3>;
  Mesh mesh;
  CGAL::make_icosahedron(mesh, Epeck::Point_3(0, 0, 0), Epeck::FT(1));

  std::vector<Epeck::Sphere_3> spheres;
  CGAL::pack_spheres(mesh, std::back_inserter(spheres),
    CGAL::parameters::target_number_of_spheres(50).target_coverage(0.9));

  return verify_packing<Mesh, Epeck>(mesh, spheres, "epeck");
}

bool test_custom_vpm() {
  using Mesh = CGAL::Surface_mesh<Epick::Point_3>;
  using vertex_descriptor = boost::graph_traits<Mesh>::vertex_descriptor;

  Mesh mesh;
  CGAL::make_icosahedron(mesh, Epick::Point_3(0, 0, 0), 1.0);

  // External vertex_point_map translating by (10, 20, 30) and scaling by 2.
  std::map<vertex_descriptor, Epick::Point_3> vpm_storage;
  Mesh mapped_mesh;
  CGAL::make_icosahedron(mapped_mesh, Epick::Point_3(10, 20, 30), 2.0);
  for (auto v : vertices(mesh)) {
    const auto p = mesh.point(v);
    vpm_storage[v] = Epick::Point_3(2.0 * p.x() + 10.0, 2.0 * p.y() + 20.0, 2.0 * p.z() + 30.0);
  }
  auto vpm = boost::make_assoc_property_map(vpm_storage);

  std::vector<Epick::Sphere_3> spheres;
  CGAL::pack_spheres(mesh, std::back_inserter(spheres),
    CGAL::parameters::vertex_point_map(vpm)
                     .geom_traits(Epick())
                     .target_number_of_spheres(50)
                     .target_coverage(0.9));

  return verify_packing<Mesh, Epick>(mapped_mesh, spheres, "custom_vpm");
}

bool test_radius_and_grid_parameters() {
  using Mesh = CGAL::Surface_mesh<Epick::Point_3>;
  Mesh mesh;
  CGAL::make_icosahedron(mesh, Epick::Point_3(0, 0, 0), 1.0);

  const double min_r = 0.05;
  const double max_r = 0.4;
  std::vector<Epick::Sphere_3> spheres;
  CGAL::pack_spheres(mesh, std::back_inserter(spheres),
    CGAL::parameters::target_number_of_spheres(100)
                     .target_coverage(0.9)
                     .minimum_radius(min_r)
                     .maximum_radius(max_r)
                     .initial_grid_resolution(4)
                     .maximum_splits(2)
                     .iterations_between_splits(15)
                     .verbose(false));

  return verify_packing<Mesh, Epick>(mesh, spheres, "radius_and_grid_params", min_r, max_r);
}

int main(int argc, const char** argv) {
  const std::string filename = (argc > 1) ? argv[1] : CGAL::data_file_path("meshes/dino.off");

  bool pass = true;
  pass &= test_empty_mesh();
  pass &= test_dino(filename);
  pass &= test_polyhedron_3();
  pass &= test_surface_mesh_with_garbage();
  pass &= test_epeck();
  pass &= test_custom_vpm();
  pass &= test_radius_and_grid_parameters();

  return pass ? EXIT_SUCCESS : EXIT_FAILURE;
}
