#include <CGAL/Side_of_triangle_mesh.h>
#include <CGAL/boost/graph/generators.h>
#include <utility>
#include <cassert>
#include <iostream>
#include <CGAL/Surface_mesh.h>
#include <CGAL/AABB_face_graph_triangle_primitive.h>
#include <CGAL/boost/graph/helpers.h>

#include <CGAL/Exact_predicates_inexact_constructions_kernel.h>
#include <CGAL/Exact_predicates_exact_constructions_kernel.h>

#include "point_inside_helpers.h"

typedef CGAL::Exact_predicates_inexact_constructions_kernel Epic;
typedef CGAL::Exact_predicates_exact_constructions_kernel Epec;


template <class K>
int test_surface_mesh(const std::filesystem::path& filename)
{
  typedef typename K::Point_3 Point;
  typedef CGAL::Surface_mesh<Point> Mesh;
  Mesh mesh;

  std::ifstream input(filename);
  if (!input || !(input >> mesh)){
    std::cerr << "Error: can not read file.";
    return 1;
  }

  std::vector<Point> points;
  std::vector<bool> on_boundary;
  generate_near_boundary(mesh, points, on_boundary);
  inside_test(mesh, points, on_boundary);

  points.clear();
  const int nb_query = (int)1.e4;
  points.reserve(nb_query);
  random_points<Point>(mesh, nb_query, back_inserter(points));
  inside_test(mesh, points);

  //test compilation of constructor from AABB_tree
  typedef CGAL::AABB_face_graph_triangle_primitive<Mesh> FGTP;
  typedef CGAL::AABB_traits_3<K, FGTP>  AABB_traits;
  typedef CGAL::AABB_tree<AABB_traits>  AABB_tree;

  AABB_tree tree(faces(mesh).first, faces(mesh).second, mesh);
  CGAL::Side_of_triangle_mesh<Mesh, K> inside_tester(tree);

  CGAL::Bounded_side bs = inside_tester(CGAL::ORIGIN);
  std::cout << "Origin is " << bs << std::endl;
  return 0;
}
template <class K>
void test_move_construct()
{
  typedef typename K::Point_3 Point;
  typedef CGAL::Surface_mesh<Point> Mesh;
  typedef CGAL::AABB_face_graph_triangle_primitive<Mesh> FGTP;
  typedef CGAL::AABB_traits_3<K, FGTP> AABB_traits;
  typedef CGAL::AABB_tree<AABB_traits> AABB_tree;
  typedef CGAL::Side_of_triangle_mesh<Mesh, K> Tester;

  Mesh mesh;
  CGAL::make_tetrahedron(Point(0,0,0), Point(1,0,0), Point(0,1,0), Point(0,0,1), mesh);

  AABB_tree tree(faces(mesh).first, faces(mesh).second, mesh);
  Tester tester(std::move(tree));
  Tester moved(std::move(tester));

  assert(moved(Point(0.1, 0.1, 0.1)) == CGAL::ON_BOUNDED_SIDE);
}

template <class K>
void test_move_assign_over_existing()
{
  typedef typename K::Point_3 Point;
  typedef CGAL::Surface_mesh<Point> Mesh;
  typedef CGAL::AABB_face_graph_triangle_primitive<Mesh> FGTP;
  typedef CGAL::AABB_traits_3<K, FGTP> AABB_traits;
  typedef CGAL::AABB_tree<AABB_traits> AABB_tree;
  typedef CGAL::Side_of_triangle_mesh<Mesh, K> Tester;

  Mesh mesh1;
  CGAL::make_tetrahedron(Point(0,0,0), Point(1,0,0), Point(0,1,0), Point(0,0,1), mesh1);
  AABB_tree tree1(faces(mesh1).first, faces(mesh1).second, mesh1);
  Tester dst(std::move(tree1));
  assert(dst(Point(0.1, 0.1, 0.1)) == CGAL::ON_BOUNDED_SIDE);

  Mesh mesh2;
  CGAL::make_tetrahedron(Point(10,10,10), Point(11,10,10), Point(10,11,10), Point(10,10,11), mesh2);
  AABB_tree tree2(faces(mesh2).first, faces(mesh2).second, mesh2);
  Tester src(std::move(tree2));

  dst = std::move(src);

  assert(dst(Point(10.1, 10.1, 10.1)) == CGAL::ON_BOUNDED_SIDE);
  assert(dst(Point(0.1, 0.1, 0.1)) == CGAL::ON_UNBOUNDED_SIDE);
}

template <class K>
void test_self_move_assign()
{
  typedef typename K::Point_3 Point;
  typedef CGAL::Surface_mesh<Point> Mesh;
  typedef CGAL::AABB_face_graph_triangle_primitive<Mesh> FGTP;
  typedef CGAL::AABB_traits_3<K, FGTP> AABB_traits;
  typedef CGAL::AABB_tree<AABB_traits> AABB_tree;
  typedef CGAL::Side_of_triangle_mesh<Mesh, K> Tester;

  Mesh mesh;
  CGAL::make_tetrahedron(Point(0,0,0), Point(1,0,0), Point(0,1,0), Point(0,0,1), mesh);
  AABB_tree tree(faces(mesh).first, faces(mesh).second, mesh);
  Tester tester(std::move(tree));

  assert(tester(Point(0.1, 0.1, 0.1)) == CGAL::ON_BOUNDED_SIDE);
  tester = std::move(tester);
  assert(tester(Point(0.1, 0.1, 0.1)) == CGAL::ON_BOUNDED_SIDE);
}
int main(int argc, char** argv)
{
  const std::filesystem::path filename = (argc > 1) ? argv[1] : CGAL::data_file_path("meshes/elephant.off");

  assert(test_surface_mesh<Epic>(filename) == 0);
  assert(test_surface_mesh<Epec>(filename) == 0);
  test_move_construct<Epic>();
  test_move_assign_over_existing<Epic>();
  test_self_move_assign<Epic>();

  test_move_construct<Epec>();
  test_move_assign_over_existing<Epec>();
  test_self_move_assign<Epec>();
  return 0;
}
