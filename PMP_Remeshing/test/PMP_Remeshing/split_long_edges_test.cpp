#include <CGAL/Polygon_mesh_processing/remesh.h>
#include <CGAL/Polygon_mesh_processing/measure.h>

#include <CGAL/Exact_predicates_inexact_constructions_kernel.h>
#include <CGAL/Surface_mesh.h>
#include <CGAL/Polyhedron_3.h>
#include <CGAL/boost/graph/generators.h>
#include <CGAL/boost/graph/helpers.h>

#include <cassert>
#include <iostream>
#include <set>
#include <vector>

typedef CGAL::Exact_predicates_inexact_constructions_kernel  Kernel;
typedef Kernel::Point_3                                      Point_3;

namespace PMP = CGAL::Polygon_mesh_processing;

template <typename Mesh>
void test_split_border(const bool do_not_triangulate)
{
  typedef typename boost::graph_traits<Mesh>::halfedge_descriptor halfedge_descriptor;
  typedef typename boost::graph_traits<Mesh>::edge_descriptor     edge_descriptor;
  typedef typename boost::graph_traits<Mesh>::face_descriptor     face_descriptor;

  // 4x4 triangulated grid, with unit length border edges
  Mesh m;
  CGAL::make_grid(4, 4, m,
                  [](std::size_t i, std::size_t j){ return Point_3(double(i), double(j), 0.); },
                  true /*triangulated*/);
  assert(is_triangle_mesh(m));

  const std::size_t nv = num_vertices(m);
  const std::size_t ne = num_edges(m);
  const std::size_t nf = num_faces(m);

  typedef CGAL::dynamic_edge_property_t<bool>                             Constraint_property;
  typedef typename boost::property_map<Mesh, Constraint_property>::type  ECM;
  ECM ecm = get(Constraint_property(), m, false);

  std::vector<edge_descriptor> border;
  std::set<face_descriptor> faces_on_border;
  for(halfedge_descriptor h : halfedges(m))
  {
    if(!is_border(h, m))
      continue;
    border.push_back(edge(h, m));
    put(ecm, edge(h, m), true);
    faces_on_border.insert(face(opposite(h, m), m));
  }
  const std::size_t nb_border = border.size();
  assert(nb_border == 16);

  // each border edge (length 1) is split into 4 sub-edges of length 0.25
  const double max_length = 0.3;
  PMP::split_long_edges(border, max_length, m,
                        CGAL::parameters::edge_is_constrained_map(ecm)
                                         .do_not_triangulate_faces(do_not_triangulate));

  assert(is_valid_polygon_mesh(m));

  const std::size_t nb_new_vertices = 3 * nb_border;
  assert(num_vertices(m) == nv + nb_new_vertices);

  std::size_t nb_constrained = 0;
  for(edge_descriptor e : edges(m))
  {
    if(!get(ecm, e))
      continue;
    ++nb_constrained;
    assert(is_border(e, m));
    assert(PMP::edge_length(e, m) <= max_length);
  }
  assert(nb_constrained == 4 * nb_border);

  if(do_not_triangulate)
  {
    // no face nor edge has been added, except sub-edges
    assert(num_faces(m) == nf);
    assert(num_edges(m) == ne + nb_new_vertices);

    // only faces incident to a split edge are not triangles anymore
    std::size_t nb_non_triangles = 0;
    for(face_descriptor f : faces(m))
    {
      if(is_triangle(halfedge(f, m), m))
        continue;
      ++nb_non_triangles;
      assert(faces_on_border.count(f) == 1);
    }
    assert(nb_non_triangles == faces_on_border.size());
  }
  else
  {
    // each split adds an edge and a face to keep a triangle mesh
    assert(is_triangle_mesh(m));
    assert(num_faces(m) == nf + nb_new_vertices);
    assert(num_edges(m) == ne + 2 * nb_new_vertices);
  }
}

int main()
{
  typedef CGAL::Surface_mesh<Point_3> Surface_mesh;
  typedef CGAL::Polyhedron_3<Kernel>  Polyhedron;

  test_split_border<Surface_mesh>(false);
  test_split_border<Surface_mesh>(true);
  test_split_border<Polyhedron>(false);
  test_split_border<Polyhedron>(true);

  std::cout << "Done" << std::endl;
  return EXIT_SUCCESS;
}
