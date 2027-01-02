#include <CGAL/Simple_cartesian.h>
#include <CGAL/Exact_predicates_exact_constructions_kernel.h>

#include <CGAL/IO/PLY.h>
#include <CGAL/IO/polygon_soup_io.h>

#include <iostream>
#include <fstream>
#include <sstream>
#include <vector>

typedef CGAL::Simple_cartesian<double>                Kernel;
typedef Kernel::Point_3                               Point;
typedef std::vector<std::size_t>                      Face;

template <typename PointType, typename PolygonType>
void read(const std::string& fname,
          std::size_t v, std::size_t f)
{
  std::cout << "Reading "<< fname << std::endl;
  std::ifstream input(fname);
  assert(input);

  std::cout << "Types: " << std::endl;
  std::cout << typeid(PointType).name() << std::endl;
  std::cout << typeid(PolygonType).name() << std::endl;

  std::cout << "Expecting " << v << " vertices and " << f << " triangles" << std::endl;

  std::vector<PointType> points;
  std::vector<PolygonType> faces;
  bool ok = CGAL::IO::read_PLY(input, points, faces);

  std::cout << "Read " << points.size() << " vertices and " << faces.size() << " triangles" << std::endl;

  assert(ok);
  assert(points.size() == v);
  assert(faces.size() == f);
}

void test_types()
{
  // PLY uses Kernel_traits<P>
  // typedef std::array<double, 3>                                       Point_type_1;
  typedef CGAL::Exact_predicates_exact_constructions_kernel::Point_3  Point_type_2;
  // typedef std::basic_string<double>                                   Point_type_3;

  typedef std::array<int, 3>                                          Polygon_type_1;
  typedef std::vector<int>                                            Polygon_type_2;
  typedef std::basic_string<int>                                      Polygon_type_3;

  read<Point_type_2, Polygon_type_1>("data/simple_ascii.ply", 3, 0);
  read<Point_type_2, Polygon_type_2>("data/simple_ascii.ply", 3, 0);
  read<Point_type_2, Polygon_type_3>("data/simple_ascii.ply", 3, 0);
}

void test_out_of_range_indices()
{
  const std::string vertex_header = "element vertex 3\nproperty double x\nproperty double y\nproperty double z\n";
  const std::string face_header = "element face 1\nproperty list uchar int vertex_indices\n";
  const std::string vertices = "0 0 0\n1 0 0\n0 1 0\n";

  std::vector<Point> points;
  std::vector<Face> polygons;

  // valid: the last vertex is referenced
  std::istringstream valid("ply\nformat ascii 1.0\n" + vertex_header + face_header + "end_header\n" + vertices + "3 0 1 2\n");
  bool ok = CGAL::IO::read_PLY(valid, points, polygons);
  assert(ok);
  assert(points.size() == 3 && polygons.size() == 1);

  // valid: the faces come before the vertices
  points.clear();
  polygons.clear();
  std::istringstream faces_first("ply\nformat ascii 1.0\n" + face_header + vertex_header + "end_header\n3 0 1 2\n" + vertices);
  ok = CGAL::IO::read_PLY(faces_first, points, polygons);
  assert(ok);
  assert(points.size() == 3 && polygons.size() == 1);

  // one past the last vertex
  points.clear();
  polygons.clear();
  std::istringstream past_end("ply\nformat ascii 1.0\n" + vertex_header + face_header + "end_header\n" + vertices + "3 0 1 3\n");
  ok = CGAL::IO::read_PLY(past_end, points, polygons);
  assert(!ok);

  // negative index
  points.clear();
  polygons.clear();
  std::istringstream negative("ply\nformat ascii 1.0\n" + vertex_header + face_header + "end_header\n" + vertices + "3 0 1 -1\n");
  ok = CGAL::IO::read_PLY(negative, points, polygons);
  assert(!ok);
}

int main(int argc, char** argv)
{
  test_out_of_range_indices();

  const std::filesystem::path ply_file = (argc > 1) ? argv[1] : CGAL::data_file_path("meshes/colored_tetra.ply");

  std::vector<Point> points;
  std::vector<Face> polygons;

  bool ok = CGAL::IO::read_PLY(ply_file, points, polygons);
  assert(ok);
  std::cout << points.size() << " points and " << polygons.size() << " polygons" << std::endl;

  if(argc == 0)
    assert(points.size() == 4 && polygons.size() == 4);

  points.clear();
  polygons.clear();
  ok = CGAL::IO::read_PLY(ply_file, points, polygons);
  assert(ok);

  points.clear();
  polygons.clear();

  std::ifstream is(ply_file);
  ok = CGAL::IO::read_PLY(is, points, polygons);
  assert(ok);
  is.close();
  points.clear();
  polygons.clear();

  is.open(ply_file, std::ios::binary);
  ok = CGAL::IO::read_PLY(is, points, polygons);
  assert(ok);
  is.close();

  ok = CGAL::IO::write_PLY("tmp.ply", points, polygons);
  assert(ok);

  ok = CGAL::IO::write_polygon_soup("tmp.ply", points, polygons);
  assert(ok);

  std::ofstream os("tmp.ply");
  CGAL::IO::set_binary_mode(os);
  ok = CGAL::IO::write_PLY(os, points, polygons);
  assert(ok);
  os.close();

  std::vector<Point> pts_backup = points;
  std::vector<Face> pls_backup = polygons;
  points.clear();
  polygons.clear();

  ok = CGAL::IO::read_polygon_soup("tmp.ply", points, polygons);
  assert(ok);

  assert(points.size() == pts_backup.size());
  for(std::size_t i=0; i<points.size(); ++i)
    assert(CGAL::squared_distance(points[i], pts_backup[i]) < 1e-6);
  assert(polygons == pls_backup);

  test_types();

  std::cout << "Done!" << std::endl;
  return EXIT_SUCCESS;
}
