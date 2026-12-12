#include "Surface_mesh_deformation_test_commons.h"

#include <CGAL/Simple_cartesian.h>
#include <CGAL/Surface_mesh.h>
#include <CGAL/IO/polygon_mesh_io.h>
#include <CGAL/Surface_mesh_deformation.h>
#include <CGAL/use.h>

#include <cassert>
#include <cmath>
#include <iostream>
#include <vector>

typedef CGAL::Simple_cartesian<double>                     Kernel;
typedef Kernel::Point_3                                    Point;
typedef CGAL::Surface_mesh<Point>                          Mesh;
typedef boost::graph_traits<Mesh>::vertex_descriptor       vertex_descriptor;

typedef CGAL::Surface_mesh_deformation<Mesh, CGAL::Default, CGAL::Default, CGAL::SMOOTHED_JACOBIAN_ARAP> Deform_mesh_smoothed_jacobian;

double max_distance(const Mesh& mesh, const std::vector<Point>& expected)
{
  double max_sq_dist = 0;
  for(vertex_descriptor vd : vertices(mesh))
    max_sq_dist = (std::max)(max_sq_dist, CGAL::squared_distance(mesh.point(vd), expected[vd.idx()]));
  return std::sqrt(max_sq_dist);
}

std::vector<Point> points(const Mesh& mesh)
{
  std::vector<Point> pts;
  for(vertex_descriptor vd : vertices(mesh))
    pts.push_back(mesh.point(vd));
  return pts;
}

// Without any displacement of the control vertices, the mesh must not move.
void test_identity(const Mesh& input)
{
  Mesh mesh = input;
  const std::vector<Point> original = points(mesh);

  Deform_mesh_smoothed_jacobian deform_mesh(mesh);
  read_rois(deform_mesh, "data/cactus_roi.txt", "data/cactus_handle.txt");
  const bool preprocessed = deform_mesh.preprocess();
  assert(preprocessed);
  CGAL_USE(preprocessed);

  deform_mesh.deform(10, 0);

  const double d = max_distance(mesh, original);
  std::cerr << "identity: max distance = " << d << std::endl;
  assert(d < 1e-8);
}

// If the ROI is the whole mesh and all control vertices undergo the same rigid motion,
// the minimizer of an ARAP-type energy is that rigid motion applied to the whole mesh.
void test_rigid_motion(const Mesh& input)
{
  Mesh mesh = input;

  const double angle = CGAL_PI / 6.;
  const Kernel::Aff_transformation_3 rigid(std::cos(angle), -std::sin(angle), 0, 0.1,
                                           std::sin(angle),  std::cos(angle), 0, -0.2,
                                           0, 0, 1, 0.3);
  std::vector<Point> expected;
  for(vertex_descriptor vd : vertices(mesh))
    expected.push_back(mesh.point(vd).transform(rigid));

  Deform_mesh_smoothed_jacobian deform_mesh(mesh);
  deform_mesh.insert_roi_vertices(vertices(mesh).begin(), vertices(mesh).end());
  std::vector<vertex_descriptor> controls =
    read_rois(deform_mesh, "data/cactus_roi.txt", "data/cactus_handle.txt");
  // add a few vertices spread over the mesh so that the rigid motion is fully determined
  for(std::size_t i = 0; i < num_vertices(mesh); i += num_vertices(mesh) / 10)
  {
    vertex_descriptor vd(static_cast<Mesh::size_type>(i));
    if(deform_mesh.insert_control_vertex(vd))
      controls.push_back(vd);
  }
  const bool preprocessed = deform_mesh.preprocess();
  assert(preprocessed);
  CGAL_USE(preprocessed);

  for(vertex_descriptor vd : controls)
    deform_mesh.set_target_position(vd, expected[vd.idx()]);

  deform_mesh.deform(300, 0);

  const double d = max_distance(mesh, expected);
  std::cerr << "rigid motion: max distance = " << d << std::endl;
  assert(d < 1e-5);
}

// With a tolerance, the iterations stop on the relative change of the energy:
// the result must be close to the one obtained with many iterations.
void test_tolerance(const Mesh& input)
{
  Mesh mesh_tol = input, mesh_ref = input;
  Deform_mesh_smoothed_jacobian deform_tol(mesh_tol), deform_ref(mesh_ref);
  std::vector<vertex_descriptor> controls =
    read_rois(deform_tol, "data/cactus_roi.txt", "data/cactus_handle.txt");
  read_rois(deform_ref, "data/cactus_roi.txt", "data/cactus_handle.txt");
  const bool preprocessed = deform_tol.preprocess() && deform_ref.preprocess();
  assert(preprocessed);
  CGAL_USE(preprocessed);

  const Kernel::Vector_3 t(0.1, 0.05, 0);
  for(vertex_descriptor vd : controls)
  {
    deform_tol.translate(vd, t);
    deform_ref.translate(vd, t);
  }
  deform_tol.deform(300, 1e-7);
  deform_ref.deform(300, 0);

  const double d = max_distance(mesh_tol, points(mesh_ref));
  std::cerr << "tolerance: max distance to converged result = " << d << std::endl;
  assert(d < 1e-3);
}

int main()
{
  Mesh mesh;
  if(!CGAL::IO::read_polygon_mesh(CGAL::data_file_path("meshes/cactus.off"), mesh))
  {
    std::cerr << "Error: cannot read cactus.off" << std::endl;
    return EXIT_FAILURE;
  }

  test_identity(mesh);
  test_rigid_motion(mesh);
  test_tolerance(mesh);

  std::cerr << "All done!" << std::endl;
  return EXIT_SUCCESS;
}
