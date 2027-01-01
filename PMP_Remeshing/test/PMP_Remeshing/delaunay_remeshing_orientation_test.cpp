// Checks that for a closed input, the output of `surface_Delaunay_remeshing()` bounds a volume,
// with the same global orientation as the input

#include <CGAL/Exact_predicates_inexact_constructions_kernel.h>
#include <CGAL/Surface_mesh.h>
#include <CGAL/boost/graph/copy_face_graph.h>

#include <CGAL/Polygon_mesh_processing/IO/polygon_mesh_io.h>
#include <CGAL/Polygon_mesh_processing/bbox.h>
#include <CGAL/Polygon_mesh_processing/orientation.h>
#include <CGAL/Polygon_mesh_processing/surface_Delaunay_remeshing.h>

#include <cmath>
#include <iostream>
#include <string>

using K    = CGAL::Exact_predicates_inexact_constructions_kernel;
using Mesh = CGAL::Surface_mesh<K::Point_3>;

namespace PMP = CGAL::Polygon_mesh_processing;

Mesh remesh(const Mesh& mesh, const double relative_size)
{
  const CGAL::Bbox_3 bb = PMP::bbox(mesh);
  const double size = relative_size * std::sqrt(CGAL::square(bb.x_span()) +
                                                CGAL::square(bb.y_span()) +
                                                CGAL::square(bb.z_span()));
  return PMP::surface_Delaunay_remeshing(mesh, CGAL::parameters::mesh_facet_size(size)
                                                                .mesh_facet_angle(25)
                                                                .mesh_facet_distance(size / 5));
}

bool test_closed(Mesh mesh, const std::string& name, const double relative_size)
{
  bool ok = true;
  for (int i = 0; i < 2; ++i) // input orientation, then reversed orientation
  {
    const bool outward = PMP::is_outward_oriented(mesh);
    std::cout << "Testing " << name << (outward ? " (outward)" : " (inward)") << std::endl;

    const Mesh out = remesh(mesh, relative_size);
    if (is_empty(out) || !CGAL::is_closed(out))
    {
      std::cerr << "Error: the output is empty or not closed" << std::endl;
      ok = false;
    }
    else if (!PMP::does_bound_a_volume(out))
    {
      std::cerr << "Error: the output does not bound a volume" << std::endl;
      ok = false;
    }
    else if (PMP::is_outward_oriented(out) != outward)
    {
      std::cerr << "Error: the global orientation is not preserved" << std::endl;
      ok = false;
    }
    PMP::reverse_face_orientations(mesh);
  }
  return ok;
}

bool test_closed(const std::string& filename, const double relative_size)
{
  Mesh mesh;
  if (!PMP::IO::read_polygon_mesh(CGAL::data_file_path(filename), mesh) || !CGAL::is_closed(mesh))
  {
    std::cerr << "Error: invalid input " << filename << std::endl;
    return false;
  }
  return test_closed(mesh, filename, relative_size);
}

// three nested spheres and a disjoint one, with all possible orientations
bool test_components(const double relative_size)
{
  Mesh sphere;
  if (!PMP::IO::read_polygon_mesh(CGAL::data_file_path("meshes/ellipsoid.off"), sphere))
  {
    std::cerr << "Error: invalid input" << std::endl;
    return false;
  }
  const CGAL::Bbox_3 bb = PMP::bbox(sphere);
  const K::Point_3 center = CGAL::midpoint(K::Point_3(bb.xmin(), bb.ymin(), bb.zmin()),
                                           K::Point_3(bb.xmax(), bb.ymax(), bb.zmax()));
  const double scales[] = { 1., 0.7, 0.4, 0.5 };

  bool ok = true;
  for (int mask = 0; mask < 8; ++mask) // the global reversal is done in `test_closed()`
  {
    Mesh mesh;
    for (int i = 0; i < 4; ++i)
    {
      Mesh component = sphere;
      const K::Vector_3 shift((i == 3) ? 1.5 * bb.x_span() : 0., 0., 0.);
      for (auto v : vertices(component))
        component.point(v) = center + scales[i] * (component.point(v) - center) + shift;
      if (mask & (1 << i))
        PMP::reverse_face_orientations(component);
      CGAL::copy_face_graph(component, mesh);
    }
    ok = test_closed(mesh, "components, orientations " + std::to_string(mask), relative_size) && ok;
  }
  return ok;
}

// the orientation is not specified, only check that the output is valid
bool test_open(const std::string& filename, const double relative_size)
{
  std::cout << "Testing " << filename << " (open)" << std::endl;

  Mesh mesh;
  if (!PMP::IO::read_polygon_mesh(CGAL::data_file_path(filename), mesh) || CGAL::is_closed(mesh))
  {
    std::cerr << "Error: invalid input " << filename << std::endl;
    return false;
  }

  const Mesh out = remesh(mesh, relative_size);
  if (is_empty(out) || !CGAL::is_valid_polygon_mesh(out))
  {
    std::cerr << "Error: the output is empty or not valid" << std::endl;
    return false;
  }
  return true;
}

int main()
{
  bool ok = true;
  ok = test_closed("meshes/eight.off", 0.05) && ok;
  ok = test_closed("meshes/cactus.off", 0.05) && ok;
  ok = test_closed("meshes/dragknob.off", 0.05) && ok;
  ok = test_components(0.03) && ok;
  ok = test_open("meshes/mesh_with_border.off", 0.05) && ok;

  return ok ? EXIT_SUCCESS : EXIT_FAILURE;
}
