// Tests the named parameter `compound_properties` of `CGAL::IO::write_PLY()` and `CGAL::IO::read_PLY()`
// for `CGAL::Point_set_3` and `CGAL::Surface_mesh`: properties with type `Vector`, `std::array<T, N>` and
// `std::array<Vector, N>` are written as several scalar PLY properties and combined again when reading.

#include <CGAL/Exact_predicates_inexact_constructions_kernel.h>

#include <CGAL/Point_set_3.h>
#include <CGAL/Point_set_3/IO.h>
#include <CGAL/Surface_mesh.h>
#include <CGAL/Surface_mesh/IO/PLY.h>

#include <array>
#include <iostream>
#include <sstream>
#include <string>

typedef CGAL::Exact_predicates_inexact_constructions_kernel Kernel;
typedef Kernel::Point_3 Point;
typedef Kernel::Vector_3 Vector;
typedef CGAL::Point_set_3<Point> Point_set;
typedef CGAL::Surface_mesh<Point> Mesh;
typedef Mesh::Vertex_index VIndex;
typedef Mesh::Face_index FIndex;
typedef Mesh::Edge_index EIndex;
typedef Mesh::Halfedge_index HIndex;

typedef std::array<double, 3> Double3;
typedef std::array<float, 2> Float2;
typedef std::array<Vector, 3> Vector3;
typedef std::array<double, 6> Double6; // unsupported size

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

template <typename T>
bool has(const Point_set& ps, const std::string& name)
{
  return ps.template property_map<T>(name).has_value();
}

Point_set make_point_set()
{
  Point_set ps;
  ps.add_normal_map();
  auto los = ps.add_property_map<Vector>("los").first;
  auto sv = ps.add_property_map<Double3>("sv").first;
  auto uv = ps.add_property_map<Float2>("uv").first;
  auto ev = ps.add_property_map<Vector3>("ev").first;
  auto big = ps.add_property_map<Double6>("big").first;
  auto s = ps.add_property_map<double>("s").first;

  for(int i=0; i<10; ++i)
  {
    const double d = i + 0.1234567890123;
    auto idx = *ps.insert(Point(d, 2 * d, 3 * d), Vector(0, 0, 1));
    put(los, idx, Vector(d / 3, -d / 7, d * 11));
    put(sv, idx, Double3{ d, d / 3, d / 9 });
    put(uv, idx, Float2{ float(d), float(d) / 3.f });
    put(ev, idx, Vector3{ Vector(d, 0, 1), Vector(0, d / 3, 0), Vector(1, 0, d / 9) });
    put(big, idx, Double6{ 1, 2, 3, 4, 5, 6 });
    put(s, idx, d * d);
  }
  return ps;
}

// `out` was written and read back with `compound_properties(true)`
void check_compound(const Point_set& in, const Point_set& out, const std::string& mode)
{
  test(out.size() == in.size(), mode + ": number of points");
  test(out.has_normal_map(), mode + ": normal map");
  test(has<Vector>(out, "los"), mode + ": vector property");
  test(has<Double3>(out, "sv"), mode + ": array of doubles");
  test(has<Float2>(out, "uv"), mode + ": array of floats");
  test(has<Vector3>(out, "ev"), mode + ": array of vectors");
  test(has<double>(out, "s"), mode + ": scalar property");
  test(!has<double>(out, "los_x") && !has<double>(out, "sv_0") && !has<float>(out, "uv_0") && !has<double>(out, "ev_0_x"),
       mode + ": no scalar component left");
  test(!has<Double6>(out, "big") && !has<double>(out, "big_0"), mode + ": array of unsupported size is not written");
  if(out.size() != in.size() || !has<Vector>(out, "los") || !has<Double3>(out, "sv") || !has<Float2>(out, "uv") ||
     !has<Vector3>(out, "ev") || !has<double>(out, "s") || !out.has_normal_map())
    return;

  auto in_los = in.property_map<Vector>("los").value();
  auto in_sv = in.property_map<Double3>("sv").value();
  auto in_uv = in.property_map<Float2>("uv").value();
  auto in_ev = in.property_map<Vector3>("ev").value();
  auto in_s = in.property_map<double>("s").value();
  auto out_los = out.property_map<Vector>("los").value();
  auto out_sv = out.property_map<Double3>("sv").value();
  auto out_uv = out.property_map<Float2>("uv").value();
  auto out_ev = out.property_map<Vector3>("ev").value();
  auto out_s = out.property_map<double>("s").value();

  bool equal = true;
  auto it = in.begin();
  for(auto jt = out.begin(); jt != out.end(); ++it, ++jt)
  {
    equal = equal && in.point(*it) == out.point(*jt) && in.normal(*it) == out.normal(*jt) &&
            get(in_los, *it) == get(out_los, *jt) && get(in_sv, *it) == get(out_sv, *jt) &&
            get(in_uv, *it) == get(out_uv, *jt) && get(in_ev, *it) == get(out_ev, *jt) &&
            get(in_s, *it) == get(out_s, *jt);
  }
  test(equal, mode + ": values are restored");
}

void test_round_trip(bool binary)
{
  const std::string mode = binary ? "binary" : "ascii";
  const Point_set in = make_point_set();

  std::stringstream ss;
  CGAL::IO::set_mode(ss, binary ? CGAL::IO::BINARY : CGAL::IO::ASCII);
  test(CGAL::IO::write_PLY(ss, in, CGAL::parameters::compound_properties(true).stream_precision(17)), mode + ": write");
  const std::string file = ss.str();

  // read back, combining the components
  {
    std::istringstream is(file);
    CGAL::IO::set_mode(is, binary ? CGAL::IO::BINARY : CGAL::IO::ASCII);
    Point_set out;
    test(CGAL::IO::read_PLY(is, out, CGAL::parameters::compound_properties(true)), mode + ": read compound");
    check_compound(in, out, mode);
  }

  // read back without combining: each component is a scalar property, the normals are unchanged
  {
    std::istringstream is(file);
    CGAL::IO::set_mode(is, binary ? CGAL::IO::BINARY : CGAL::IO::ASCII);
    Point_set out;
    test(CGAL::IO::read_PLY(is, out), mode + ": read");
    test(out.has_normal_map(), mode + ": normal map without compound_properties");
    test(has<double>(out, "los_x") && has<double>(out, "los_y") && has<double>(out, "los_z") && !has<Vector>(out, "los"),
         mode + ": vector components without compound_properties");
    test(has<double>(out, "sv_2") && has<float>(out, "uv_1") && has<double>(out, "ev_2_z") && !has<Double3>(out, "sv"),
         mode + ": array components without compound_properties");
  }
}

void test_default_write()
{
  // without the named parameter, compound properties are not written (unchanged behavior)
  const Point_set in = make_point_set();
  std::stringstream ss;
  CGAL::IO::set_mode(ss, CGAL::IO::ASCII);
  test(CGAL::IO::write_PLY(ss, in), "default write");
  std::istringstream is(ss.str());
  Point_set out;
  test(CGAL::IO::read_PLY(is, out, CGAL::parameters::compound_properties(true)), "default write: read");
  test(out.has_normal_map() && has<double>(out, "s"), "default write: normals and scalar property");
  test(!has<Vector>(out, "los") && !has<double>(out, "los_x") && !has<Double3>(out, "sv"),
       "default write: compound properties are not written");
}

void test_groups()
{
  // only complete groups are combined
  const std::string file =
    "ply\n"
    "format ascii 1.0\n"
    "element vertex 1\n"
    "property double x\n"
    "property double y\n"
    "property double z\n"
    "property double nx\n"
    "property double ny\n"
    "property double nz\n"
    "property double a_x\n"   // vector a
    "property float a_y\n"
    "property double a_z\n"
    "property double b_x\n"   // incomplete vector: no b_z
    "property double b_y\n"
    "property double c_0\n"   // array of 5 elements: unsupported size
    "property double c_1\n"
    "property double c_2\n"
    "property double c_3\n"
    "property double c_4\n"
    "property double d_0\n"   // mixed types: not combined
    "property float d_1\n"
    "property int e_0\n"     // not floating point: not combined
    "property int e_1\n"
    "property double f\n"     // f is a PLY property itself: f_0, f_1 are not combined into f
    "property double f_0\n"
    "property double f_1\n"
    "property float g_0\n"    // array of floats
    "property float g_1\n"
    "property float g_2\n"
    "property float g_3\n"
    "end_header\n"
    "1 2 3 0 0 1 4 5 6 7 8 9 10 11 12 13 14 15 16 17 18 19 20 21 22 23 24\n";

  std::istringstream is(file);
  Point_set ps;
  test(CGAL::IO::read_PLY(is, ps, CGAL::parameters::compound_properties(true)), "groups: read");
  test(ps.size() == 1 && ps.has_normal_map() && ps.normal(*ps.begin()) == Vector(0, 0, 1), "groups: normal map");
  test(has<Vector>(ps, "a") && !has<double>(ps, "a_x") && !has<float>(ps, "a_y"), "groups: vector with mixed float/double components");
  if(has<Vector>(ps, "a"))
    test(get(ps.property_map<Vector>("a").value(), *ps.begin()) == Vector(4, 5, 6), "groups: vector value");
  test(!has<Vector>(ps, "b") && has<double>(ps, "b_x") && has<double>(ps, "b_y"), "groups: incomplete vector");
  test(has<double>(ps, "c_0") && has<double>(ps, "c_4"), "groups: array of unsupported size");
  test(has<double>(ps, "d_0") && has<float>(ps, "d_1"), "groups: array with mixed types");
  test(has<int>(ps, "e_0") && has<int>(ps, "e_1"), "groups: integer components");
  test(has<double>(ps, "f") && has<double>(ps, "f_0") && has<double>(ps, "f_1"), "groups: name of an existing PLY property");
  test(has<std::array<float, 4> >(ps, "g"), "groups: array of floats");
  if(has<std::array<float, 4> >(ps, "g"))
    test(get(ps.property_map<std::array<float, 4> >("g").value(), *ps.begin()) == std::array<float, 4>{ 21, 22, 23, 24 },
         "groups: array value");
}

////////////////////////////////////////////////////////////////////////////////////////////////////
// Surface_mesh

typedef std::array<Vector, 2> Vector2;

template <typename Simplex, typename T>
bool has(const Mesh& sm, const std::string& name)
{
  return sm.template property_map<Simplex, T>(name).has_value();
}

// a tetrahedron with compound properties on vertices, faces, edges and halfedges
Mesh make_mesh()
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

  auto normal = sm.add_property_map<VIndex, Vector>("v:normal").first;
  auto los = sm.add_property_map<VIndex, Vector>("v:los").first;
  auto s = sm.add_property_map<VIndex, double>("v:s").first;
  auto sv = sm.add_property_map<FIndex, Double3>("f:sv").first;
  auto big = sm.add_property_map<FIndex, Double6>("f:big").first;
  auto uv = sm.add_property_map<EIndex, Float2>("e:uv").first;
  auto ev = sm.add_property_map<HIndex, Vector2>("h:ev").first;

  for(VIndex v : sm.vertices())
  {
    const double d = double(v) + 0.1234567890123;
    put(normal, v, Vector(0, 0, 1));
    put(los, v, Vector(d / 3, -d / 7, d * 11));
    put(s, v, d * d);
  }
  for(FIndex f : sm.faces())
  {
    const double d = double(f) + 0.1234567890123;
    put(sv, f, Double3{ d, d / 3, d / 9 });
    put(big, f, Double6{ 1, 2, 3, 4, 5, 6 });
  }
  for(EIndex e : sm.edges())
  {
    const double d = double(e) + 0.1234567890123;
    put(uv, e, Float2{ float(d), float(d) / 3.f });
  }
  for(HIndex h : sm.halfedges())
  {
    const double d = double(h) + 0.1234567890123;
    put(ev, h, Vector2{ Vector(d, 0, 1), Vector(0, d / 3, 0) });
  }
  return sm;
}

// `out` was written and read back with `compound_properties(true)`
void check_compound(const Mesh& in, const Mesh& out, const std::string& mode)
{
  test(out.number_of_vertices() == in.number_of_vertices() && out.number_of_faces() == in.number_of_faces(),
       mode + ": mesh size");
  test(has<VIndex, Vector>(out, "v:normal"), mode + ": mesh normal map");
  test(has<VIndex, Vector>(out, "v:los"), mode + ": mesh vertex vector property");
  test(has<VIndex, double>(out, "v:s"), mode + ": mesh vertex scalar property");
  test(has<FIndex, Double3>(out, "f:sv"), mode + ": mesh face array of doubles");
  test(has<EIndex, Float2>(out, "e:uv"), mode + ": mesh edge array of floats");
  test(has<HIndex, Vector2>(out, "h:ev"), mode + ": mesh halfedge array of vectors");
  test(!has<VIndex, double>(out, "v:los_x") && !has<FIndex, double>(out, "f:sv_0") &&
       !has<EIndex, float>(out, "e:uv_0") && !has<HIndex, double>(out, "h:ev_0_x"),
       mode + ": mesh: no scalar component left");
  test(!has<FIndex, Double6>(out, "f:big") && !has<FIndex, double>(out, "f:big_0"),
       mode + ": mesh: array of unsupported size is not written");
  if(out.number_of_vertices() != in.number_of_vertices() || out.number_of_faces() != in.number_of_faces() ||
     !has<VIndex, Vector>(out, "v:normal") || !has<VIndex, Vector>(out, "v:los") || !has<VIndex, double>(out, "v:s") ||
     !has<FIndex, Double3>(out, "f:sv") || !has<EIndex, Float2>(out, "e:uv") || !has<HIndex, Vector2>(out, "h:ev"))
    return;

  // the vertices and faces are read in the order in which they were written
  bool equal = true;
  for(VIndex v : in.vertices())
  {
    equal = equal && in.point(v) == out.point(v) &&
            get(in.property_map<VIndex, Vector>("v:normal").value(), v) == get(out.property_map<VIndex, Vector>("v:normal").value(), v) &&
            get(in.property_map<VIndex, Vector>("v:los").value(), v) == get(out.property_map<VIndex, Vector>("v:los").value(), v) &&
            get(in.property_map<VIndex, double>("v:s").value(), v) == get(out.property_map<VIndex, double>("v:s").value(), v);
  }
  for(FIndex f : in.faces())
    equal = equal && get(in.property_map<FIndex, Double3>("f:sv").value(), f) == get(out.property_map<FIndex, Double3>("f:sv").value(), f);
  // the edges and halfedges are found by their vertices
  for(HIndex h : in.halfedges())
  {
    const HIndex oh = out.halfedge(in.source(h), in.target(h));
    equal = equal && oh != out.null_halfedge() &&
            get(in.property_map<HIndex, Vector2>("h:ev").value(), h) == get(out.property_map<HIndex, Vector2>("h:ev").value(), oh) &&
            get(in.property_map<EIndex, Float2>("e:uv").value(), in.edge(h)) ==
            get(out.property_map<EIndex, Float2>("e:uv").value(), out.edge(oh));
  }
  test(equal, mode + ": mesh values are restored");
}

void test_mesh_round_trip(bool binary)
{
  const std::string mode = binary ? "binary" : "ascii";
  const Mesh in = make_mesh();

  std::stringstream ss;
  CGAL::IO::set_mode(ss, binary ? CGAL::IO::BINARY : CGAL::IO::ASCII);
  test(CGAL::IO::write_PLY(ss, in, CGAL::parameters::compound_properties(true).stream_precision(17)), mode + ": mesh write");
  const std::string file = ss.str();

  // read back, combining the components
  {
    std::istringstream is(file);
    CGAL::IO::set_mode(is, binary ? CGAL::IO::BINARY : CGAL::IO::ASCII);
    Mesh out;
    std::string comments;
    test(CGAL::IO::read_PLY(is, out, comments, CGAL::parameters::compound_properties(true)), mode + ": mesh read compound");
    check_compound(in, out, mode);
  }

  // read back without combining: each component is a scalar property, the normals are unchanged
  {
    std::istringstream is(file);
    CGAL::IO::set_mode(is, binary ? CGAL::IO::BINARY : CGAL::IO::ASCII);
    Mesh out;
    test(CGAL::IO::read_PLY(is, out), mode + ": mesh read");
    test(has<VIndex, Vector>(out, "v:normal"), mode + ": mesh normal map without compound_properties");
    test(has<VIndex, double>(out, "v:los_x") && has<VIndex, double>(out, "v:los_z") && !has<VIndex, Vector>(out, "v:los"),
         mode + ": mesh vector components without compound_properties");
    test(has<FIndex, double>(out, "f:sv_2") && has<EIndex, float>(out, "e:uv_1") && has<HIndex, double>(out, "h:ev_1_z") &&
         !has<FIndex, Double3>(out, "f:sv"),
         mode + ": mesh array components without compound_properties");
  }
}

void test_mesh_default_write()
{
  // without the named parameter, compound properties are not written (unchanged behavior)
  const Mesh in = make_mesh();
  std::stringstream ss;
  CGAL::IO::set_mode(ss, CGAL::IO::ASCII);
  test(CGAL::IO::write_PLY(ss, in), "mesh default write");
  std::istringstream is(ss.str());
  Mesh out;
  std::string comments;
  test(CGAL::IO::read_PLY(is, out, comments, CGAL::parameters::compound_properties(true)), "mesh default write: read");
  test(has<VIndex, Vector>(out, "v:normal") && has<VIndex, double>(out, "v:s"), "mesh default write: normals and scalar property");
  test(!has<VIndex, Vector>(out, "v:los") && !has<VIndex, double>(out, "v:los_x") && !has<FIndex, Double3>(out, "f:sv") &&
       !has<EIndex, Float2>(out, "e:uv") && !has<HIndex, Vector2>(out, "h:ev"),
       "mesh default write: compound properties are not written");
}

int main()
{
  test_round_trip(true);
  test_round_trip(false);
  test_default_write();
  test_groups();
  test_mesh_round_trip(true);
  test_mesh_round_trip(false);
  test_mesh_default_write();

  std::cerr << nb_success << "/" << nb_test << " test(s) succeeded." << std::endl;
  return (nb_success == nb_test) ? EXIT_SUCCESS : EXIT_FAILURE;
}
