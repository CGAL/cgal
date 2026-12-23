#include <CGAL/Simple_cartesian.h>
#include <CGAL/Index_base.h>
#include <CGAL/Property_container.h>

#include <array>
#include <cstddef>
#include <iostream>
#include <vector>

using K = CGAL::Simple_cartesian<double>;
using Point = K::Point_3;

//! [Index_types]
// Strongly typed 32-bit indices: a vertex index cannot be used for a face.
struct Vertex_index : CGAL::Index_base<Vertex_index> { using Index_base::Index_base; };
struct Face_index : CGAL::Index_base<Face_index> { using Index_base::Index_base; };
//! [Index_types]

//! [Containers]
// A triangle soup: one container per index type. Faces refer to vertices
// through a property whose values are vertex indices.
struct Triangle_soup
{
  using Triangle = std::array<Vertex_index, 3>;

  CGAL::Property_container<Vertex_index> vertices;
  CGAL::Property_container<Face_index> faces;

  CGAL::Property_container<Vertex_index>::Handle<Point> point
    = vertices.add_property<Point>("v:point").value();
  CGAL::Property_container<Face_index>::Handle<Triangle> triangle
    = faces.add_property<Triangle>("f:vertices").value();
};
//! [Containers]

void print(const Triangle_soup& soup)
{
  for(Face_index f : soup.faces.indices()) {
    std::cout << "  face " << f << ":";
    for(Vertex_index v : soup.triangle[f])
      std::cout << " " << v << " (" << soup.point[v] << ")";
    std::cout << std::endl;
  }
}

int main()
{
  Triangle_soup soup;

  // a 3x3 grid of vertices and two triangles per grid cell
  for(int j = 0; j < 3; ++j)
    for(int i = 0; i < 3; ++i)
      soup.point[soup.vertices.emplace()] = Point(i, j, 0);
  for(std::size_t j = 0; j < 2; ++j)
    for(std::size_t i = 0; i < 2; ++i) {
      Vertex_index a(3 * j + i), b(3 * j + i + 1), c(3 * j + i + 3), d(3 * j + i + 4);
      soup.triangle[soup.faces.emplace()] = { a, b, d };
      soup.triangle[soup.faces.emplace()] = { a, d, c };
    }

  // soup.point[Face_index(0)];   // does not compile: a face index for a vertex property
  // Vertex_index(0) == Face_index(0); // does not compile either

  // Remove the center vertex and the faces incident to it. Removing elements
  // invalidates `indices()`, so the faces are collected first.
  Vertex_index center(4);
  std::vector<Face_index> incident;
  for(Face_index f : soup.faces.indices())
    for(Vertex_index v : soup.triangle[f])
      if(v == center) {
        incident.push_back(f);
        break;
      }
  for(Face_index f : incident)
    soup.faces.erase(f);
  soup.vertices.erase(center);
  std::cout << "before garbage collection:" << std::endl;
  print(soup);

  //! [Garbage_collection]
  // The vertex map is used to update the vertex indices stored by the faces.
  std::vector<std::size_t> vertex_map = soup.vertices.collect_garbage();
  soup.faces.collect_garbage();
  for(Face_index f : soup.faces.indices())
    for(Vertex_index& v : soup.triangle[f])
      v = Vertex_index(vertex_map[v]);
  //! [Garbage_collection]

  std::cout << "after garbage collection:" << std::endl;
  print(soup);
  return 0;
}
