#include <CGAL/Polygon_mesh_processing/orientation.h>
#include <CGAL/Surface_mesh.h>
#include <CGAL/Exact_predicates_inexact_constructions_kernel.h>
#include <CGAL/boost/graph/helpers.h>

#include <iostream>
#include <fstream>

typedef CGAL::Exact_predicates_inexact_constructions_kernel Kernel;
typedef CGAL::Surface_mesh<Kernel::Point_3> Surface_mesh;

int main(int argc, char** argv)
{
  // isolated vertices must be ignored, not crash
  {
    Surface_mesh sm;
    sm.add_vertex(Kernel::Point_3(0, 0, 10)); // isolated vertex
    Surface_mesh::Vertex_index v0 = sm.add_vertex(Kernel::Point_3(0, 0, 0));
    Surface_mesh::Vertex_index v1 = sm.add_vertex(Kernel::Point_3(1, 0, 0));
    Surface_mesh::Vertex_index v2 = sm.add_vertex(Kernel::Point_3(0, 1, 0));
    Surface_mesh::Vertex_index v3 = sm.add_vertex(Kernel::Point_3(0, 0, 1));
    sm.add_face(v0, v2, v1);
    sm.add_face(v0, v1, v3);
    sm.add_face(v0, v3, v2);
    sm.add_face(v1, v2, v3);
    assert(CGAL::is_closed(sm));
    assert(CGAL::is_triangle_mesh(sm));
    if (!CGAL::Polygon_mesh_processing::does_bound_a_volume(sm))
      CGAL_error_msg("Result is not as expected (mesh with isolated vertex)");
    std::cout << "Isolated vertex test passed\n";
  }

  if (argc==1)
  {
    std::cerr << "Nothing tested\n";
    return 1;
  }

  for(int i=0;i<(argc-1)/2; ++i)
  {
    std::cout << "Handling " << argv[2*i+1]
              << " expected res is " << argv[2*(i+1)] << "\n";

    std::ifstream input(argv[2*i+1]);
    assert(input);
    Surface_mesh sm;
    input >> sm;
    bool res = atoi(argv[2*(i+1)])>0;
    if (CGAL::Polygon_mesh_processing::does_bound_a_volume(sm)!=res)
      CGAL_error_msg("Result is not as expected (input orientation)");
    CGAL::Polygon_mesh_processing::reverse_face_orientations(sm);
    if (CGAL::Polygon_mesh_processing::does_bound_a_volume(sm)!=res)
      CGAL_error_msg("Result is not as expected (reversed orientation)");
  }
}
