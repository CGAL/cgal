
#include <CGAL/Surface_mesh.h>
#include <CGAL/Simple_cartesian.h>
#include <CGAL/boost/graph/Euler_operations.h>

#include <iostream>
#include <fstream>

typedef CGAL::Simple_cartesian<double> K;
typedef K::Point_3 Point_3;
typedef CGAL::Surface_mesh<Point_3> Sm;

typedef boost::graph_traits<Sm>::vertex_descriptor vertex_descriptor;
typedef boost::graph_traits<Sm>::halfedge_descriptor halfedge_descriptor;
typedef boost::graph_traits<Sm>::edge_descriptor edge_descriptor;
typedef boost::graph_traits<Sm>::face_descriptor face_descriptor;

// checks the number of removed vertices, faces, and edges, counted
// both by the mesh and by iterating over all indices
void
freelist(const Sm& sm, int vc, int fc, int ec)
{
  int v = 0, f = 0, e = 0;
  for(Sm::size_type i = 0; i < sm.num_vertices(); ++i)
    if(sm.is_removed(vertex_descriptor(i))) {
      ++v;
      std::cout << "removed " << vertex_descriptor(i) << std::endl;
    }
  for(Sm::size_type i = 0; i < sm.num_faces(); ++i)
    if(sm.is_removed(face_descriptor(i))) {
      ++f;
      std::cout << "removed " << face_descriptor(i) << std::endl;
    }
  for(Sm::size_type i = 0; i < sm.num_edges(); ++i)
    if(sm.is_removed(edge_descriptor(i))) {
      ++e;
      std::cout << "removed " << edge_descriptor(i) << std::endl;
    }
  assert(v == vc && int(sm.number_of_removed_vertices()) == vc);
  assert(f == fc && int(sm.number_of_removed_faces()) == fc);
  assert(e == ec && int(sm.number_of_removed_edges()) == ec);
  assert(sm.is_valid());
}


int main()
{
  Sm sm1, sm2;
  {
    std::ifstream in(CGAL::data_file_path("meshes/cube.off"));
    in >> sm1;
    CGAL::Euler::remove_center_vertex(*(halfedges(sm1).first),sm1);
  }
  freelist(sm1,1,5,6);

  {
    std::ifstream in(CGAL::data_file_path("meshes/cube.off"));
    in >> sm2;
    CGAL::Euler::remove_center_vertex(*(halfedges(sm2).first),sm2);
  }

  freelist(sm1,1,5,6);

  sm1.join(sm2);
  freelist(sm1,2,10,12);

  return 0;
}

