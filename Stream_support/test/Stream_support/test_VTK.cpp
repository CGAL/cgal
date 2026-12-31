#include <CGAL/Simple_cartesian.h>
#include <CGAL/Exact_predicates_exact_constructions_kernel.h>
#include <CGAL/Exact_rational.h>
#include <CGAL/IO/VTK.h>

#include <fstream>
#include <vector>


template <typename Kernel>
void test_VTK()
{
  typedef typename Kernel::Point_3                               Point;
  typedef std::vector<std::size_t>                      Face;

  const std::vector<Point> points = { Point(0,0,0), Point(1,0,0), Point(0,1,0), Point(0,0,1) };
  const std::vector<Face> polygons = { Face{0,1,2}, Face{0,1,3}, Face{0,2,3}, Face{1,2,3} };

  bool ok = CGAL::IO::write_VTP("tmp.vtp", points, polygons, CGAL::parameters::use_binary_mode(true));
  assert(ok);

  std::vector<Point> rpoints;
  std::vector<Face> rpolygons;
  ok = CGAL::IO::read_VTP("tmp.vtp", rpoints, rpolygons, CGAL::parameters::use_binary_mode(true));
  assert(points == rpoints);
  assert(polygons == rpolygons);

  ok = CGAL::IO::write_VTP("tmp2.vtp", points, polygons, CGAL::parameters::use_binary_mode(false));
  assert(ok);

  rpoints.clear();
  rpolygons.clear();
  ok = CGAL::IO::read_VTP("tmp2.vtp", rpoints, rpolygons, CGAL::parameters::use_binary_mode(false));
  assert(points == rpoints);
  assert(polygons == rpolygons);

}

void test_out_of_range_indices()
{
  typedef CGAL::Simple_cartesian<double>::Point_3      Point;
  typedef std::vector<std::size_t>                      Face;

  // a triangle that uses the vertex 3, while there are only 3 vertices
  {
    std::ofstream os("invalid_index.vtp");
    os << "<?xml version=\"1.0\"?>\n"
          "<VTKFile type=\"PolyData\" version=\"0.1\" byte_order=\"LittleEndian\">\n"
          "<PolyData><Piece NumberOfPoints=\"3\" NumberOfPolys=\"1\">\n"
          "<Points><DataArray type=\"Float64\" NumberOfComponents=\"3\" format=\"ascii\">0 0 0 1 0 0 0 1 0</DataArray></Points>\n"
          "<Polys><DataArray type=\"Int64\" Name=\"connectivity\" format=\"ascii\">0 1 3</DataArray>\n"
          "<DataArray type=\"Int64\" Name=\"offsets\" format=\"ascii\">3</DataArray></Polys>\n"
          "</Piece></PolyData></VTKFile>\n";
  }
  {
    std::ofstream os("invalid_index.vtk");
    os << "# vtk DataFile Version 3.0\ninvalid index\nASCII\nDATASET POLYDATA\n"
          "POINTS 3 double\n0 0 0 1 0 0 0 1 0\nPOLYGONS 1 4\n3 0 1 3\n";
  }

  std::vector<Point> points;
  std::vector<Face> polygons;
  bool ok = CGAL::IO::read_VTP("invalid_index.vtp", points, polygons);
  assert(!ok);

  points.clear();
  polygons.clear();
  ok = CGAL::IO::read_VTK("invalid_index.vtk", points, polygons);
  assert(!ok);
}

int main()
{
  test_out_of_range_indices();

  test_VTK<CGAL::Simple_cartesian<double>>();
  test_VTK<CGAL::Simple_cartesian<CGAL::Exact_rational>>();
  test_VTK<CGAL::Exact_predicates_exact_constructions_kernel>();
  return 0;
}