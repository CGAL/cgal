#include <CGAL/Surface_mesh/Surface_mesh.h>
#include <CGAL/Exact_predicates_inexact_constructions_kernel.h>
#include <CGAL/boost/graph/generators.h>

#include <boost/property_map/property_map.hpp>

#include <cstring>
#include <iostream>
#include <fstream>
#include <map>
#include <sstream>

typedef CGAL::Exact_predicates_inexact_constructions_kernel   Kernel;
typedef Kernel::Point_3                                       Point;

typedef CGAL::Surface_mesh<Point>                             SMesh;
typedef boost::graph_traits<SMesh>::vertex_descriptor         vertex_descriptor;
typedef boost::graph_traits<SMesh>::face_descriptor           face_descriptor;

// normals given with `vertex_normal_map` must be written once, override "v:normal",
// and must not prevent the other vertex properties from being written
void test_vertex_normal_map()
{
  SMesh mesh;
  CGAL::make_tetrahedron(Point(0,0,0), Point(1,0,0), Point(0,1,0), Point(0,0,1), mesh);
  mesh.add_property_map<SMesh::Vertex_index, Kernel::Vector_3>("v:normal", Kernel::Vector_3(0,0,-1));
  auto smap = mesh.add_property_map<SMesh::Vertex_index, double>("v:s").first;
  std::map<SMesh::Vertex_index, Kernel::Vector_3> normals;
  for(SMesh::Vertex_index v : vertices(mesh))
  {
    normals[v] = Kernel::Vector_3(1, 2, double(v) + 3);
    smap[v] = double(v) + 0.5;
  }

  std::stringstream ss;
  CGAL::IO::write_PLY(ss, mesh, CGAL::parameters::vertex_normal_map(boost::make_assoc_property_map(normals)));
  const std::string header = ss.str().substr(0, ss.str().find("end_header"));
  assert(header.find("property double nx") != std::string::npos);
  assert(header.find("property double nx") == header.rfind("property double nx"));

  SMesh mesh_bis;
  assert(CGAL::IO::read_PLY(ss, mesh_bis));
  auto normals_bis = mesh_bis.property_map<SMesh::Vertex_index, Kernel::Vector_3>("v:normal");
  auto smap_bis = mesh_bis.property_map<SMesh::Vertex_index, double>("v:s");
  assert(normals_bis.has_value() && smap_bis.has_value());
  for(SMesh::Vertex_index v : vertices(mesh_bis))
  {
    assert(get(*normals_bis, v) == normals[v]);
    assert(get(*smap_bis, v) == smap[v]);
  }
}

void test_out_of_range_indices()
{
  const std::string header = "ply\nformat ascii 1.0\n"
                             "element vertex 3\nproperty double x\nproperty double y\nproperty double z\n"
                             "element face 1\nproperty list uchar int vertex_indices\n";
  const std::string vertices = "0 0 0\n1 0 0\n0 1 0\n";

  // valid: the last vertex is referenced
  {
    std::istringstream is(header + "end_header\n" + vertices + "3 0 1 2\n");
    SMesh m;
    bool ok = CGAL::IO::read_PLY(is, m);
    assert(ok && m.number_of_faces() == 1);
  }

  // one past the last vertex, in a face
  {
    std::istringstream is(header + "end_header\n" + vertices + "3 0 1 3\n");
    SMesh m;
    bool ok = CGAL::IO::read_PLY(is, m);
    assert(!ok);
  }

  // negative index, in a face
  {
    std::istringstream is(header + "end_header\n" + vertices + "3 0 1 -1\n");
    SMesh m;
    bool ok = CGAL::IO::read_PLY(is, m);
    assert(!ok);
  }

  // one past the last vertex, in an edge and in a halfedge: like edges and halfedges
  // that are not in the mesh, they are ignored
  {
    std::istringstream is(header + "element edge 1\nproperty int vertex1\nproperty int vertex2\n"
                                   "element halfedge 1\nproperty int source\nproperty int target\n"
                                   "end_header\n" + vertices + "3 0 1 2\n0 3\n3 0\n");
    SMesh m;
    bool ok = CGAL::IO::read_PLY(is, m);
    assert(ok && m.number_of_faces() == 1);
  }
}
int main()
{
  test_vertex_normal_map();
  test_out_of_range_indices();

  std::ifstream in(CGAL::data_file_path("meshes/colored_tetra.ply"));
  SMesh mesh;
  CGAL::IO::read_PLY(in, mesh);

  std::cerr << "Read mesh with " << mesh.number_of_vertices() << " vertices and "
            << mesh.number_of_faces() << " faces" << std::endl;

  std::cerr << "Properties associated with vertices:" << std::endl;
  std::vector<std::string> properties = mesh.properties<SMesh::Vertex_index>();
  for(std::size_t i = 0; i < properties.size(); ++ i)
    std::cerr << " * " << properties[i] << std::endl;

  std::cerr << "Properties associated with faces:" << std::endl;
  properties = mesh.properties<SMesh::Face_index>();
  for(std::size_t i = 0; i < properties.size(); ++ i)
    std::cerr << " * " << properties[i] << std::endl;

  mesh.add_property_map<SMesh::Edge_index, short>("id", 42);
  mesh.add_property_map<SMesh::Halfedge_index, float>("u", 13.f);
  mesh.add_property_map<SMesh::Halfedge_index, float>("v", 37.f);

  // Append second mesh
  std::ifstream in2("tetra.ply");
  CGAL::IO::read_PLY(in2, mesh);

  std::ofstream out("out.ply");
//  CGAL::IO::set_binary_mode(out);
  CGAL::IO::write_PLY(out, mesh);

  // extra test for read/write of properties
  mesh = SMesh();
  in.close();
  in.open(CGAL::data_file_path("meshes/colored_tetra.ply"));
  CGAL::IO::read_PLY(in, mesh);
  float fvalue=1001;
  auto v_uvmap = mesh.add_property_map<SMesh::Vertex_index, std::vector<float>>("v:uv").first;
  auto v_umap = mesh.add_property_map<SMesh::Vertex_index, float>("v:u").first;
  auto v_vmap = mesh.add_property_map<SMesh::Vertex_index, float>("v:v").first;
  for (SMesh::Vertex_index v : vertices(mesh))
  {
    v_uvmap[v]={fvalue, -fvalue};
    v_umap[v]=fvalue;
    v_vmap[v]=-fvalue;
    ++fvalue;
  }

  double dvalue=2001;
  auto f_uvmap = mesh.add_property_map<SMesh::Face_index, std::vector<double>>("f:uv").first;
  auto f_umap = mesh.add_property_map<SMesh::Face_index, double>("f:u").first;
  auto f_vmap = mesh.add_property_map<SMesh::Face_index, double>("f:v").first;
  for (SMesh::Face_index f : faces(mesh))
  {
    f_uvmap[f]={dvalue, -dvalue};
    f_umap[f]=dvalue;
    f_vmap[f]=-dvalue;
    ++dvalue;
  }

  std::size_t uvalue=3001;
  auto h_uvmap = mesh.add_property_map<SMesh::Halfedge_index, std::vector<std::size_t>>("h:uv").first;
  auto h_umap = mesh.add_property_map<SMesh::Halfedge_index, std::size_t>("h:u").first;
  auto h_vmap = mesh.add_property_map<SMesh::Halfedge_index, std::size_t>("h:v").first;
  for (SMesh::Halfedge_index h : halfedges(mesh))
  {
    h_uvmap[h]={uvalue, 2*uvalue};
    h_umap[h]=uvalue;
    h_vmap[h]=2*uvalue;
    ++uvalue;
  }

  out.close();
  out.open("out_ascii.ply");
  CGAL::IO::write_PLY(out, mesh);
  out.close();
  out.open("out_binary.ply", std::ios::binary);
  CGAL::IO::set_binary_mode(out);
  CGAL::IO::write_PLY(out, mesh);
  out.close();
  mesh.clear();

  const std::array<std::string,2> fnames = {"out_ascii.ply", "out_binary.ply"};
  for (std::string fn : fnames)
  {
    std::cout << "Reading " << fn << std::endl;
    in.close();
    in.open(fn, std::ios::binary);
    SMesh mesh_bis;
    CGAL::IO::read_PLY(in, mesh_bis);

    v_uvmap = mesh_bis.property_map<SMesh::Vertex_index, std::vector<float>>("v:uv").value();
    v_umap = mesh_bis.property_map<SMesh::Vertex_index, float>("v:u").value();
    v_vmap = mesh_bis.property_map<SMesh::Vertex_index, float>("v:v").value();

    fvalue=1001;
    for (SMesh::Vertex_index v : vertices(mesh_bis))
    {
      assert(v_uvmap[v].size()==2);
      assert(v_uvmap[v][0]==fvalue);
      assert(v_uvmap[v][1]==-fvalue);
      assert(v_umap[v]==fvalue);
      assert(v_vmap[v]==-fvalue);
      ++fvalue;
    }

    f_uvmap = mesh_bis.property_map<SMesh::Face_index, std::vector<double>>("f:uv").value();
    f_umap = mesh_bis.property_map<SMesh::Face_index, double>("f:u").value();
    f_vmap = mesh_bis.property_map<SMesh::Face_index, double>("f:v").value();

    dvalue=2001;
    for (SMesh::Face_index f : faces(mesh_bis))
    {
      assert(f_uvmap[f].size()==2);
      assert(f_uvmap[f][0]==dvalue);
      assert(f_uvmap[f][1]==-dvalue);
      assert(f_umap[f]==dvalue);
      assert(f_vmap[f]==-dvalue);
      ++dvalue;
    }

    assert((mesh_bis.property_map<SMesh::Halfedge_index, std::vector<std::uint32_t>>("h:uv").has_value()));
    auto h_uvmap_bis = mesh_bis.property_map<SMesh::Halfedge_index, std::vector<std::uint32_t>>("h:uv").value();
    assert((mesh_bis.property_map<SMesh::Halfedge_index, std::uint32_t>("h:u").has_value()));
    auto h_umap_bis = mesh_bis.property_map<SMesh::Halfedge_index, std::uint32_t>("h:u").value();
    assert((mesh_bis.property_map<SMesh::Halfedge_index, std::uint32_t>("h:v").has_value()));
    auto h_vmap_bis = mesh_bis.property_map<SMesh::Halfedge_index, std::uint32_t>("h:v").value();

    uvalue=3001;
    for (SMesh::Halfedge_index h : halfedges(mesh_bis))
    {
      assert(h_uvmap_bis[h].size()==2);
      assert(h_uvmap_bis[h][0]==uvalue);
      assert(h_uvmap_bis[h][1]==2*uvalue);
      assert(h_umap_bis[h]==uvalue);
      assert(h_vmap_bis[h]==2*uvalue);
      ++uvalue;
    }
  }

  return 0;
}
