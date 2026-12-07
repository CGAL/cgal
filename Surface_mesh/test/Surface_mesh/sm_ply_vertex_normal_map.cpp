// Tests the named parameter `vertex_normal_map` of `CGAL::IO::write_PLY()` for `CGAL::Surface_mesh`:
// the normals of the named parameter must be written exactly once, as `nx`, `ny`, `nz`,
// whatever the other vertex property maps of the mesh are, and these must still be written.

#include <CGAL/Exact_predicates_inexact_constructions_kernel.h>
#include <CGAL/Surface_mesh.h>
#include <CGAL/Surface_mesh/IO/PLY.h>

#include <boost/property_map/property_map.hpp>

#include <cstdlib>
#include <iostream>
#include <map>
#include <sstream>
#include <string>

typedef CGAL::Exact_predicates_inexact_constructions_kernel   Kernel;
typedef Kernel::Point_3                                       Point;
typedef Kernel::Vector_3                                      Vector;
typedef CGAL::Surface_mesh<Point>                             Mesh;
typedef Mesh::Vertex_index                                    VIndex;

std::size_t nb_test = 0;
std::size_t nb_success = 0;

void test(bool expr, const std::string& msg)
{
  ++nb_test;
  if(!expr)
    std::cerr << "Error on test " << nb_test << ": " << msg << std::endl;
  else
    ++nb_success;
}

Mesh make_tetrahedron()
{
  Mesh sm;
  const VIndex v0 = sm.add_vertex(Point(0, 0, 0));
  const VIndex v1 = sm.add_vertex(Point(1, 0, 0));
  const VIndex v2 = sm.add_vertex(Point(0, 1, 0));
  const VIndex v3 = sm.add_vertex(Point(0, 0, 1));
  sm.add_face(v0, v2, v1);
  sm.add_face(v0, v1, v3);
  sm.add_face(v1, v2, v3);
  sm.add_face(v2, v0, v3);
  return sm;
}

// normals that are not stored in the mesh
std::map<VIndex, Vector> make_normals(const Mesh& sm)
{
  std::map<VIndex, Vector> normals;
  for(VIndex v : sm.vertices())
    normals[v] = Vector(1, 2, double(v) + 3);
  return normals;
}

// number of lines of the PLY header starting with `line`
std::size_t count_header_lines(const std::string& file, const std::string& line)
{
  std::istringstream iss(file);
  std::string l;
  std::size_t n = 0;
  while(std::getline(iss, l) && l != "end_header")
    if(l.compare(0, line.size(), line) == 0)
      ++n;
  return n;
}

// writes `sm` with the normals `normals` given as named parameter, checks the header and reads it back
void check(const Mesh& sm, std::map<VIndex, Vector> normals, const std::string& name, Mesh& out)
{
  auto vnm = boost::make_assoc_property_map(normals);

  std::stringstream ss;
  CGAL::IO::set_mode(ss, CGAL::IO::ASCII);
  test(CGAL::IO::write_PLY(ss, sm, CGAL::parameters::vertex_normal_map(vnm).stream_precision(17)), name + ": write");
  const std::string file = ss.str();

  test(count_header_lines(file, "property double x") == 1, name + ": points are written once");
  test(count_header_lines(file, "property double nx") == 1 && count_header_lines(file, "property double ny") == 1 &&
       count_header_lines(file, "property double nz") == 1, name + ": normals are written once");

  std::istringstream is(file);
  test(CGAL::IO::read_PLY(is, out), name + ": read");
  test(out.number_of_vertices() == sm.number_of_vertices() && out.number_of_faces() == sm.number_of_faces(),
       name + ": mesh size");

  auto out_normals = out.property_map<VIndex, Vector>("v:normal");
  test(out_normals.has_value(), name + ": normal map is read");
  if(!out_normals.has_value() || out.number_of_vertices() != sm.number_of_vertices())
    return;

  bool equal = true;
  for(VIndex v : sm.vertices())
    equal = equal && out.point(v) == sm.point(v) && get(*out_normals, v) == normals.at(v);
  test(equal, name + ": points and normals are restored");
}

void test_only_points()
{
  // the mesh has no vertex property map besides the points
  const Mesh sm = make_tetrahedron();
  Mesh out;
  check(sm, make_normals(sm), "only points", out);
}

void test_other_properties()
{
  // the other vertex property maps must still be written
  Mesh sm = make_tetrahedron();
  auto s = sm.add_property_map<VIndex, double>("v:s").first;
  auto label = sm.add_property_map<VIndex, int>("v:label").first;
  for(VIndex v : sm.vertices())
  {
    put(s, v, double(v) + 0.5);
    put(label, v, int(v) * 10);
  }

  Mesh out;
  check(sm, make_normals(sm), "other properties", out);

  auto out_s = out.property_map<VIndex, double>("v:s");
  auto out_label = out.property_map<VIndex, int>("v:label");
  test(out_s.has_value() && out_label.has_value(), "other properties: properties are read");
  if(!out_s.has_value() || !out_label.has_value() || out.number_of_vertices() != sm.number_of_vertices())
    return;

  bool equal = true;
  for(VIndex v : sm.vertices())
    equal = equal && get(*out_s, v) == get(s, v) && get(*out_label, v) == get(label, v);
  test(equal, "other properties: values are restored");
}

void test_internal_normal_map()
{
  // the named parameter overrides the internal "v:normal" property map, which must not be written as well
  Mesh sm = make_tetrahedron();
  auto internal_normals = sm.add_property_map<VIndex, Vector>("v:normal").first;
  for(VIndex v : sm.vertices())
    put(internal_normals, v, Vector(0, 0, -1));
  sm.add_property_map<VIndex, double>("v:s", 1.);

  Mesh out;
  check(sm, make_normals(sm), "internal normal map", out);
  test(out.property_map<VIndex, double>("v:s").has_value(), "internal normal map: other property is read");
}

int main()
{
  test_only_points();
  test_other_properties();
  test_internal_normal_map();

  std::cerr << nb_success << "/" << nb_test << " test(s) succeeded." << std::endl;
  return (nb_success == nb_test) ? EXIT_SUCCESS : EXIT_FAILURE;
}
