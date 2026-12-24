// Regression test for https://github.com/CGAL/cgal/issues/8661:
// split_long_edges() must give the polyline id of a split edge to all its pieces,
// and leave the diagonals created to keep the faces triangular unmarked.

#include <CGAL/Exact_predicates_inexact_constructions_kernel.h>
#include <CGAL/Surface_mesh.h>
#include <CGAL/Polygon_mesh_processing/remesh.h>
#include <CGAL/Polygon_mesh_processing/measure.h>

#include <cmath>
#include <cstdlib>
#include <iostream>
#include <vector>

typedef CGAL::Exact_predicates_inexact_constructions_kernel   Kernel;
typedef Kernel::Point_3                                       Point_3;
typedef CGAL::Surface_mesh<Point_3>                           Mesh;
typedef Mesh::Edge_index                                      edge_descriptor;
typedef Mesh::Property_map<edge_descriptor, int>              Polyline_map;

namespace PMP = CGAL::Polygon_mesh_processing;

// Checks that the edges lying on the line (p,q) have id `id` and all other edges have -1.
// Returns false on failure. `nb_pieces` and `length` are those of the edges on the line.
bool check_polyline_ids(const Mesh& m, const Polyline_map& ids,
                        const Point_3& p, const Point_3& q, const int id,
                        std::size_t& nb_pieces, double& length)
{
  nb_pieces = 0;
  length = 0;
  for(edge_descriptor e : edges(m))
  {
    const bool on_polyline = CGAL::collinear(p, q, m.point(source(e, m))) &&
                             CGAL::collinear(p, q, m.point(target(e, m)));
    const int expected = on_polyline ? id : -1;
    if(get(ids, e) != expected)
    {
      std::cerr << "Error: edge " << e << " (" << m.point(source(e, m)) << ") ("
                << m.point(target(e, m)) << ") has id " << get(ids, e)
                << ", expected " << expected << std::endl;
      return false;
    }
    if(on_polyline)
    {
      ++nb_pieces;
      length += PMP::edge_length(e, m);
    }
  }
  return true;
}

// The example of issue #8661: a border edge of a single triangle is split once.
bool test_border_edge()
{
  Mesh m;
  const Point_3 p(1, 0, 0), q(0, 1, 0);
  Mesh::Vertex_index v0 = m.add_vertex(Point_3(0, 0, 0));
  Mesh::Vertex_index v1 = m.add_vertex(p);
  Mesh::Vertex_index v2 = m.add_vertex(q);
  m.add_face(v0, v1, v2);

  Polyline_map ids = m.add_property_map<edge_descriptor, int>("e:polyline", -1).first;
  put(ids, edge(m.halfedge(v1, v2), m), 1);

  PMP::split_long_edges(edges(m), 1.0, m, CGAL::parameters::edge_polyline_map(ids));

  std::size_t nb_pieces;
  double length;
  if(!check_polyline_ids(m, ids, p, q, 1, nb_pieces, length))
    return false;
  if(nb_pieces != 2 || num_edges(m) != 5)
  {
    std::cerr << "Error: expected 2 pieces and 5 edges, got " << nb_pieces
              << " pieces and " << num_edges(m) << " edges" << std::endl;
    return false;
  }
  return true;
}

// An interior edge, with a diagonal created on both sides at each split,
// split several times so that new pieces are split again.
bool test_interior_edge()
{
  Mesh m;
  const Point_3 p(0, 0, 0), q(4, 4, 0);
  Mesh::Vertex_index a = m.add_vertex(p);
  Mesh::Vertex_index b = m.add_vertex(Point_3(4, 0, 0));
  Mesh::Vertex_index c = m.add_vertex(q);
  Mesh::Vertex_index d = m.add_vertex(Point_3(0, 4, 0));
  m.add_face(a, b, c);
  m.add_face(a, c, d);

  Polyline_map ids = m.add_property_map<edge_descriptor, int>("e:polyline", -1).first;
  const edge_descriptor shared = edge(m.halfedge(a, c), m);
  put(ids, shared, 7);
  const double original_length = PMP::edge_length(shared, m);

  std::vector<edge_descriptor> to_split(1, shared);
  PMP::split_long_edges(to_split, 1.0, m, CGAL::parameters::edge_polyline_map(ids));

  std::size_t nb_pieces;
  double length;
  if(!check_polyline_ids(m, ids, p, q, 7, nb_pieces, length))
    return false;
  if(nb_pieces < 3 || num_edges(m) <= nb_pieces + 4) // 4 = edges of the input not on the polyline
  {
    std::cerr << "Error: expected the edge to be split several times, got " << nb_pieces
              << " pieces and " << num_edges(m) << " edges" << std::endl;
    return false;
  }
  if(std::abs(length - original_length) > 1e-9 * original_length)
  {
    std::cerr << "Error: the pieces have length " << length
              << ", expected " << original_length << std::endl;
    return false;
  }
  return true;
}

int main()
{
  const bool ok_border = test_border_edge();
  std::cout << "Border edge: " << (ok_border ? "OK" : "FAILED") << std::endl;
  const bool ok_interior = test_interior_edge();
  std::cout << "Interior edge: " << (ok_interior ? "OK" : "FAILED") << std::endl;

  return (ok_border && ok_interior) ? EXIT_SUCCESS : EXIT_FAILURE;
}
