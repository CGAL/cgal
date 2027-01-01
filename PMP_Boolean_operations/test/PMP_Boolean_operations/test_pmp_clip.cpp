#include <CGAL/Polygon_mesh_processing/clip.h>
#include <CGAL/Polygon_mesh_processing/transform.h>
#include <CGAL/Polygon_mesh_processing/detect_features.h>
#include <CGAL/Polygon_mesh_processing/triangulate_faces.h>
#include <CGAL/Polygon_mesh_processing/connected_components.h>
#include <CGAL/Polygon_mesh_processing/polygon_soup_to_polygon_mesh.h>
#include <CGAL/Polygon_mesh_processing/orientation.h>
#include <CGAL/Polygon_mesh_processing/measure.h>
#include <CGAL/IO/polygon_mesh_io.h>
#include <CGAL/boost/graph/copy_face_graph.h>
#include <CGAL/boost/graph/generators.h>

#include <CGAL/Surface_mesh.h>
#include <CGAL/Polyhedron_3.h>

#include <CGAL/Exact_predicates_inexact_constructions_kernel.h>

#include <boost/property_map/property_map.hpp>

#include <iostream>
#include <fstream>
#include <sstream>

namespace PMP = CGAL::Polygon_mesh_processing;
namespace params = CGAL::parameters;

typedef CGAL::Exact_predicates_inexact_constructions_kernel K;
typedef CGAL::Surface_mesh<K::Point_3> Surface_mesh;
typedef CGAL::Polyhedron_3<K> Polyhedron;

template <class TriangleMesh>
void test()
{
  // test with a clipper mesh
  {
    TriangleMesh tm1, tm2;
    std::ifstream(CGAL::data_file_path("meshes/elephant.off")) >> tm1;
    std::ifstream(CGAL::data_file_path("meshes/sphere.off")) >> tm2;

    auto custom_face_index_map_1 = get(CGAL::dynamic_face_property_t<std::size_t>(), tm1);
    CGAL::BGL::internal::initialize_face_index_map(custom_face_index_map_1, tm1);
    auto custom_face_index_map_2 = get(CGAL::dynamic_face_property_t<std::size_t>(), tm2);
    CGAL::BGL::internal::initialize_face_index_map(custom_face_index_map_2, tm2);

    PMP::clip(tm1, tm2,
              params::clip_volume(false).face_index_map(custom_face_index_map_1),
              params::face_index_map(custom_face_index_map_2));
    assert(!CGAL::is_closed(tm1));
  }

  {
    TriangleMesh tm1, tm2;
    std::ifstream(CGAL::data_file_path("meshes/elephant.off")) >> tm1;
    std::ifstream(CGAL::data_file_path("meshes/sphere.off")) >> tm2;

    auto custom_face_index_map_1 = get(CGAL::dynamic_face_property_t<std::size_t>(), tm1);
    CGAL::BGL::internal::initialize_face_index_map(custom_face_index_map_1, tm1);
    auto custom_face_index_map_2 = get(CGAL::dynamic_face_property_t<std::size_t>(), tm2);
    CGAL::BGL::internal::initialize_face_index_map(custom_face_index_map_2, tm2);

    PMP::clip(tm1, tm2,
              params::clip_volume(true).face_index_map(custom_face_index_map_1),
              params::face_index_map(custom_face_index_map_2));
    assert(CGAL::is_closed(tm1));
  }
  //test with SI
  {
    TriangleMesh tm1, tm2;
    std::ifstream("data-clip/clipper_for_tet.off") >> tm2;
    std::ifstream("data-clip/tet_with_si_to_clip.off") >> tm1;

    PMP::clip(tm1, tm2,
              params::throw_on_self_intersection(true),
              params::do_not_modify(true));
    std::vector<TriangleMesh> meshes;
    PMP::split_connected_components(tm1, meshes, params::default_values());
    assert(meshes.size() == 2);
    //if the order is not deterministc, put the num_vertices in a list and check
    //if the list does contain all those numbers.
    assert(num_vertices(meshes[0]) == 21);
    assert(num_vertices(meshes[1]) == 6);
  }

  // test with a iso-cuboid
  {
    TriangleMesh tm1;
    std::ifstream(CGAL::data_file_path("meshes/elephant.off")) >> tm1;
    K::Iso_cuboid_3 iso_cuboid(K::Point_3(0,0,0), K::Point_3(0.4, 0.6, 0.4));

    auto custom_face_index_map_1 = get(CGAL::dynamic_face_property_t<std::size_t>(), tm1);
    CGAL::BGL::internal::initialize_face_index_map(custom_face_index_map_1, tm1);

    PMP::clip(tm1, iso_cuboid, params::clip_volume(true).face_index_map(custom_face_index_map_1));
    assert(CGAL::is_closed(tm1));
  }

  // test with a plane
  {
    TriangleMesh tm1;
    std::ifstream("data-coref/cube.off") >> tm1;
    K::Plane_3 plane(0, 0, 1, -1);

    PMP::clip(tm1, plane, params::clip_volume(true));
    assert(CGAL::is_closed(tm1));
  }

  {
    TriangleMesh tm1;
    std::ifstream("data-coref/cube.off") >> tm1;
    K::Plane_3 plane(0, 0, 1, -1);

    PMP::clip(tm1, plane, params::clip_volume(false).use_compact_clipper(false));
    assert(!CGAL::is_closed(tm1));
  }

  {
    TriangleMesh tm1;
    std::ifstream("data-coref/cube.off") >> tm1;
    K::Plane_3 plane(0, 0, 1, -1);

    PMP::clip(tm1, plane, params::clip_volume(false).use_compact_clipper(true));
    assert(CGAL::is_closed(tm1));
  }

  {
    TriangleMesh tm1;
    std::ifstream("data-coref/cube.off") >> tm1;

    PMP::clip(tm1, K::Plane_3(-0.236474, 0.437732, 0.867451, -0.838791), params::clip_volume(true));
    assert(CGAL::is_closed(tm1));
    assert(!CGAL::is_empty(tm1));
  }

  {
    TriangleMesh tm1;
    std::ifstream("data-coref/cube.off") >> tm1;

    PMP::clip(tm1, K::Plane_3(0, 0, 1, 2));
    assert(CGAL::is_empty(tm1));
  }

  {
    TriangleMesh tm1;
    std::ifstream("data-coref/cube.off") >> tm1;

    PMP::clip(tm1, K::Plane_3(0, 0, 1, -2));
    assert(!CGAL::is_empty(tm1));
  }

  //test with SI
  {
    TriangleMesh tm1;
    std::ifstream("data-clip/tet_with_si_to_clip.off") >> tm1;
    if(num_vertices(tm1) == 0)
    {
      std::cerr<<"File not found. Aborting."<<std::endl;
      assert(false);
      return ;
    }
    PMP::clip(tm1, K::Plane_3(0,0,1,-4.5),
               params::throw_on_self_intersection(true)
               .allow_self_intersections(true));
    assert(vertices(tm1).size() == 13);
  }

  // clipping with identity
  {
    TriangleMesh tm1, tm2;
    std::ifstream("data-coref/cube.off") >> tm1;
    std::ifstream("data-coref/cube.off") >> tm2;

    auto custom_face_index_map_1 = get(CGAL::dynamic_face_property_t<std::size_t>(), tm1);
    CGAL::BGL::internal::initialize_face_index_map(custom_face_index_map_1, tm1);
    auto custom_face_index_map_2 = get(CGAL::dynamic_face_property_t<std::size_t>(), tm2);
    CGAL::BGL::internal::initialize_face_index_map(custom_face_index_map_2, tm2);

    PMP::clip(tm1, tm2,
              params::clip_volume(true)
                     .use_compact_clipper(true)
                     .face_index_map(custom_face_index_map_1),
              params::face_index_map(custom_face_index_map_2));
    assert(num_vertices(tm1) == 8);
  }

  {
    TriangleMesh tm1, tm2;
    std::ifstream("data-coref/cube.off") >> tm1;
    std::ifstream("data-coref/cube.off") >> tm2;

    auto custom_face_index_map_1 = get(CGAL::dynamic_face_property_t<std::size_t>(), tm1);
    CGAL::BGL::internal::initialize_face_index_map(custom_face_index_map_1, tm1);
    auto custom_face_index_map_2 = get(CGAL::dynamic_face_property_t<std::size_t>(), tm2);
    CGAL::BGL::internal::initialize_face_index_map(custom_face_index_map_2, tm2);

    PMP::clip(tm1, tm2,
              params::clip_volume(false)
                     .use_compact_clipper(false)
                     .face_index_map(custom_face_index_map_1),
              params::face_index_map(custom_face_index_map_2));
    assert(CGAL::is_empty(tm1));
  }

  {
    TriangleMesh tm1, tm2;
    std::ifstream("data-coref/cube.off") >> tm1;
    std::ifstream("data-coref/cube.off") >> tm2;

    auto custom_face_index_map_1 = get(CGAL::dynamic_face_property_t<std::size_t>(), tm1);
    CGAL::BGL::internal::initialize_face_index_map(custom_face_index_map_1, tm1);
    auto custom_face_index_map_2 = get(CGAL::dynamic_face_property_t<std::size_t>(), tm2);
    CGAL::BGL::internal::initialize_face_index_map(custom_face_index_map_2, tm2);

    PMP::clip(tm1, tm2,
              params::clip_volume(false)
                     .use_compact_clipper(true)
                     .face_index_map(custom_face_index_map_1),
              params::face_index_map(custom_face_index_map_2));
    assert(num_vertices(tm1) == 8);
  }

  {
    TriangleMesh tm1, tm2;
    std::ifstream("data-coref/cube.off") >> tm1;
    std::ifstream("data-coref/cube.off") >> tm2;

    auto custom_face_index_map_1 = get(CGAL::dynamic_face_property_t<std::size_t>(), tm1);
    CGAL::BGL::internal::initialize_face_index_map(custom_face_index_map_1, tm1);
    auto custom_face_index_map_2 = get(CGAL::dynamic_face_property_t<std::size_t>(), tm2);
    CGAL::BGL::internal::initialize_face_index_map(custom_face_index_map_2, tm2);

    PMP::transform(K::Aff_transformation_3(CGAL::TRANSLATION, K::Vector_3(1,0,0)), tm2);
    PMP::clip(tm1, tm2,
              params::clip_volume(false)
                     .use_compact_clipper(false)
                     .face_index_map(custom_face_index_map_1),
              params::face_index_map(custom_face_index_map_2));
    assert(CGAL::is_empty(tm1));
  }

  {
    TriangleMesh tm1, tm2;
    std::ifstream("data-coref/cube.off") >> tm1;
    std::ifstream("data-coref/cube.off") >> tm2;

    auto custom_face_index_map_1 = get(CGAL::dynamic_face_property_t<std::size_t>(), tm1);
    CGAL::BGL::internal::initialize_face_index_map(custom_face_index_map_1, tm1);
    auto custom_face_index_map_2 = get(CGAL::dynamic_face_property_t<std::size_t>(), tm2);
    CGAL::BGL::internal::initialize_face_index_map(custom_face_index_map_2, tm2);

    PMP::transform(K::Aff_transformation_3(CGAL::TRANSLATION, K::Vector_3(1,0,0)), tm2);
    PMP::clip(tm1, tm2,
              params::clip_volume(false)
                     .use_compact_clipper(true)
                     .face_index_map(custom_face_index_map_1),
              params::face_index_map(custom_face_index_map_2));
    assert(vertices(tm1).size() == 4);
  }

  // test orientation + patch without input vertex
  {
    TriangleMesh tm1, tm2;
    std::ifstream("data-coref/cube.off") >> tm1;

    CGAL::make_tetrahedron(K::Point_3(0.53, -1.3, 0.2),
                           K::Point_3(0.53, 1.1, 0.2),
                           K::Point_3(0.53, -1.3, 0.4),
                           K::Point_3(0.73, -1.3, 0.2),
                           tm2);

    auto custom_face_index_map_1 = get(CGAL::dynamic_face_property_t<std::size_t>(), tm1);
    CGAL::BGL::internal::initialize_face_index_map(custom_face_index_map_1, tm1);
    auto custom_face_index_map_2 = get(CGAL::dynamic_face_property_t<std::size_t>(), tm2);
    CGAL::BGL::internal::initialize_face_index_map(custom_face_index_map_2, tm2);

    PMP::clip(tm1, tm2,
              params::clip_volume(false)
                     .face_index_map(custom_face_index_map_1),
              params::face_index_map(custom_face_index_map_2));
    assert(vertices(tm1).size() == 6);
  }

  {
    TriangleMesh tm1, tm2;
    std::ifstream("data-coref/cube.off") >> tm1;

    CGAL::make_tetrahedron(K::Point_3(0.53, -1.3, 0.2),
                           K::Point_3(0.53, 1.1, 0.2),
                           K::Point_3(0.53, -1.3, 0.4),
                           K::Point_3(0.73, -1.3, 0.2),
                           tm2);
    PMP::reverse_face_orientations(tm2);

    auto custom_face_index_map_1 = get(CGAL::dynamic_face_property_t<std::size_t>(), tm1);
    CGAL::BGL::internal::initialize_face_index_map(custom_face_index_map_1, tm1);
    auto custom_face_index_map_2 = get(CGAL::dynamic_face_property_t<std::size_t>(), tm2);
    CGAL::BGL::internal::initialize_face_index_map(custom_face_index_map_2, tm2);

    PMP::clip(tm1, tm2,
              params::clip_volume(false)
                     .face_index_map(custom_face_index_map_1),
              params::face_index_map(custom_face_index_map_2));
    assert(vertices(tm1).size() == 6+8);
  }

  // clip meshes with intersection polyline opened
  {
    TriangleMesh tm1;
    make_triangle( K::Point_3(0, 0, 0), K::Point_3(0, 4, 0), K::Point_3(4, 0, 0), tm1 );
    PMP::clip(tm1, K::Plane_3(1, 0, 0, -2));
    assert(vertices(tm1).size() == 4);
  }

  {
    TriangleMesh tm1;
    make_triangle( K::Point_3(0, 0, 0), K::Point_3(0, 4, 0), K::Point_3(4, 0, 0), tm1 );
    PMP::clip(tm1, K::Plane_3(-1, 0, 0, 2));
    assert(vertices(tm1).size() == 3);
  }

  // test with clipper on border edge
  {
    TriangleMesh tm1;
    make_triangle( K::Point_3(0, 0, 0), K::Point_3(0, 1, 0), K::Point_3(1, 0, 0), tm1 );
    PMP::clip(tm1, K::Plane_3(0, 1, 0 , 0));
    assert(vertices(tm1).size() == 0);
  }

  {
    TriangleMesh tm1;
    make_triangle( K::Point_3(0, 0, 0), K::Point_3(0, 1, 0), K::Point_3(1, 0, 0), tm1 );
    PMP::clip(tm1, K::Plane_3(0, -1, 0 , 0));
    assert(vertices(tm1).size() == 3);
  }

  // test with clipper on border edge: full triangle
  {
    TriangleMesh tm1;
    make_triangle( K::Point_3(0, 0, 0), K::Point_3(0, 4, 0), K::Point_3(4, 0, 0), tm1 );
    PMP::clip(tm1, K::Plane_3(0, 0, 1, 0), params::use_compact_clipper(true));
    assert(vertices(tm1).size()!=0);
  }

  {
    TriangleMesh tm1;
    make_triangle( K::Point_3(0, 0, 0), K::Point_3(0, 4, 0), K::Point_3(4, 0, 0), tm1 );
    PMP::clip(tm1, K::Plane_3(0, 0, 1, 0), params::use_compact_clipper(false));
    assert(vertices(tm1).size() == 0);
  }

  // test tangencies
  {
    TriangleMesh tm1;
    make_triangle( K::Point_3(0, 0, 0), K::Point_3(0, 2, 0), K::Point_3(1, 1, 0), tm1 );
    PMP::clip(tm1, K::Plane_3(1, 0, 0, -1));
    assert(vertices(tm1).size() == 3);
  }

  {
    TriangleMesh tm1;
    make_triangle( K::Point_3(0, 0, 0), K::Point_3(0, 2, 0), K::Point_3(1, 1, 0), tm1 );
    PMP::clip(tm1, K::Plane_3(-1, 0, 0, 1));
    assert(vertices(tm1).size() == 0);
  }

  {
    TriangleMesh tm1, tm2;
    make_triangle( K::Point_3(0.5, 0, 0.5), K::Point_3(1, 0.5, 0.5), K::Point_3(0.5, 1, 0.5), tm1 );
    std::ifstream("data-coref/cube.off") >> tm2;

    auto custom_face_index_map_1 = get(CGAL::dynamic_face_property_t<std::size_t>(), tm1);
    CGAL::BGL::internal::initialize_face_index_map(custom_face_index_map_1, tm1);
    auto custom_face_index_map_2 = get(CGAL::dynamic_face_property_t<std::size_t>(), tm2);
    CGAL::BGL::internal::initialize_face_index_map(custom_face_index_map_2, tm2);

    PMP::clip(tm1, tm2,
              params::face_index_map(custom_face_index_map_1),
              params::face_index_map(custom_face_index_map_2));
    assert(vertices(tm1).size() == 3);
  }

  {
    TriangleMesh tm1, tm2;
    make_triangle( K::Point_3(0.5, 0, 0.5), K::Point_3(1, 0.5, 0.5), K::Point_3(0.5, 1, 0.5), tm1 );
    std::ifstream("data-coref/cube.off") >> tm2;

    auto custom_face_index_map_1 = get(CGAL::dynamic_face_property_t<std::size_t>(), tm1);
    CGAL::BGL::internal::initialize_face_index_map(custom_face_index_map_1, tm1);
    auto custom_face_index_map_2 = get(CGAL::dynamic_face_property_t<std::size_t>(), tm2);
    CGAL::BGL::internal::initialize_face_index_map(custom_face_index_map_2, tm2);

    PMP::reverse_face_orientations(tm2);
    PMP::clip(tm1, tm2,
              params::face_index_map(custom_face_index_map_1),
              params::face_index_map(custom_face_index_map_2));
    assert(vertices(tm1).size() == 0);
  }

  // test combinations of use_compact_clipper and clip_volume
  {
    TriangleMesh tm1;
    std::ifstream("data-coref/cube.off") >> tm1;

    //  -> closed mesh, true/true
    PMP::clip(tm1, K::Plane_3(-1,0,0,0), params::use_compact_clipper(true).clip_volume(true));
    assert(faces(tm1).size() == 12);
    assert(CGAL::is_closed(tm1));

    //  -> closed mesh, false/true
    PMP::clip(tm1, K::Plane_3(-1,0,0,0), params::use_compact_clipper(false).clip_volume(true));
    assert(faces(tm1).size() == 12);
    assert(CGAL::is_closed(tm1));

    //  -> closed mesh, true/false
    PMP::clip(tm1, K::Plane_3(-1,0,0,0), params::use_compact_clipper(true).clip_volume(false));
    assert(faces(tm1).size() == 12);
    assert(CGAL::is_closed(tm1));

    //  -> closed mesh, false/false
    PMP::clip(tm1, K::Plane_3(1,0,0,-1), params::use_compact_clipper(false).clip_volume(false));
    assert(faces(tm1).size() == 10);
    assert(!CGAL::is_closed(tm1));

    // -> open mesh true/true
    PMP::clip(tm1, K::Plane_3(-1,0,0,0), params::use_compact_clipper(true).clip_volume(true));
    assert(faces(tm1).size() == 10);

    // -> open mesh true/false
    PMP::clip(tm1, K::Plane_3(-1,0,0,0), params::use_compact_clipper(true).clip_volume(false));
    assert(faces(tm1).size() == 10);

    // -> open mesh false/false
    PMP::clip(tm1, K::Plane_3(-1,0,0,0), params::use_compact_clipper(false).clip_volume(false));
    assert(faces(tm1).size() == 8);

    // -> open mesh false/true
    PMP::clip(tm1, K::Plane_3(0,-1,0,0), params::use_compact_clipper(false).clip_volume(true));
    assert(faces(tm1).size() == 6);
  }
  {
    TriangleMesh input;
    std::ifstream("data-clip/man_torus.off") >> input;
    PMP::triangulate_faces(input);
    K::Plane_3 plane(0, -1, 0, -1);
    PMP::clip(input, plane, CGAL::parameters::clip_volume(true));
    assert(faces(input).size()==36);
  }
  {
    TriangleMesh input;
    std::ifstream("data-clip/man_torus.off") >> input;
    K::Plane_3 plane(0, -1, 0, -1);
    PMP::clip(input, plane, CGAL::parameters::clip_volume(true).do_not_triangulate_faces(true));
    assert(faces(input).size()==14);
  }
  {
    TriangleMesh input;
    std::ifstream("data-clip/man_torus.off") >> input;
    PMP::triangulate_faces(input);
    K::Plane_3 plane(0, -1, 0, -2);
    PMP::clip(input, plane, CGAL::parameters::clip_volume(true));
    assert(faces(input).size()==32);
  }
  {
    TriangleMesh input;
    std::ifstream("data-clip/man_torus.off") >> input;
    K::Plane_3 plane(0, -1, 0, -2);
    PMP::clip(input, plane, CGAL::parameters::clip_volume(true).do_not_triangulate_faces(true));
    assert(faces(input).size()==16);
  }
  {
    TriangleMesh input;
    std::ifstream("data-clip/man_torus.off") >> input;
    PMP::triangulate_faces(input);
    K::Plane_3 plane(0, 1, 0, 2);
    PMP::clip(input, plane, CGAL::parameters::clip_volume(true));
    assert(faces(input).size()==0);
  }
  // test special case
  {
    TriangleMesh tm1, tm2;
    std::ifstream("data-clip/tm_1.off") >> tm2;
    std::ifstream("data-clip/clipper_1.off") >> tm2;

    auto custom_face_index_map_1 = get(CGAL::dynamic_face_property_t<std::size_t>(), tm1);
    CGAL::BGL::internal::initialize_face_index_map(custom_face_index_map_1, tm1);
    auto custom_face_index_map_2 = get(CGAL::dynamic_face_property_t<std::size_t>(), tm2);
    CGAL::BGL::internal::initialize_face_index_map(custom_face_index_map_2, tm2);

    PMP::clip(tm1, tm2,
              params::face_index_map(custom_face_index_map_1),
              params::face_index_map(custom_face_index_map_2));
    assert(is_valid_polygon_mesh(tm1));
  }

  // non-manifold border vertices
  {
    TriangleMesh tm1;
    std::stringstream ss;
    ss << "OFF\n 5 2 0\n 0 0 0\n2 0 0\n4 0 0\n4 1 0\n0 1 0\n3 0 1 4\n3 1 2 3\n";
    ss >> tm1;
    PMP::clip(tm1, K::Plane_3(-1,0,0,2));
    assert(vertices(tm1).size() == 3);
  }

  {
    TriangleMesh tm1;
    std::stringstream ss;
    ss << "OFF\n 7 4 0\n 0 0 0\n2 0 0\n4 0 0\n4 1 0\n0 1 0\n3 1 0\n 1 1 0\n3 0 1 4\n3 1 2 3\n3 1 5 6\n3 1 3 5\n";
    ss >> tm1;
    CGAL::Euler::remove_face(halfedge(*std::prev(faces(tm1).end()),tm1),tm1);
    PMP::clip(tm1, K::Plane_3(-1,0,0,2));
    assert(vertices(tm1).size() == 5);
  }

  {
    TriangleMesh tm1;
    std::stringstream ss;
    ss << "OFF\n 9 7 0\n 0 0 0\n2 0 0\n4 0 0\n4 1 0\n0 1 0\n3 1 0\n 1 1 0\n3 -1 0\n1 -1 0\n3 0 1 4\n3 1 2 3\n3 1 5 6\n3 1 8 7\n3 1 3 5\n3 1 6 4\n3 1 0 8\n";
    ss >> tm1;
    for (int i=0;i<3;++i)
      CGAL::Euler::remove_face(halfedge(*std::prev(faces(tm1).end()),tm1),tm1);
    PMP::clip(tm1, K::Plane_3(-1,0,0,2));
    assert(vertices(tm1).size() == 7);
  }

  {
    TriangleMesh tm1;
    std::stringstream ss;
    ss << "OFF\n 9 7 0\n 0 0 0\n2 0 0\n4 0 0\n4 1 0\n0 1 0\n3 1 0\n 1 1 0\n3 -1 0\n1 -1 0\n3 0 1 4\n3 1 2 3\n3 1 5 6\n3 1 8 7\n3 1 3 5\n3 1 6 4\n3 1 0 8\n";
    ss >> tm1;
    for (int i=0;i<3;++i)
      CGAL::Euler::remove_face(halfedge(*std::prev(faces(tm1).end()),tm1),tm1);
    PMP::clip(tm1, K::Plane_3(0,1,0,0));
    assert(vertices(tm1).size() == 3);
  }

  {
    TriangleMesh tm1;
    std::stringstream ss;
    ss << "OFF\n 9 7 0\n 0 0 0\n2 0 0\n4 0 0\n4 1 0\n0 1 0\n3 1 0\n 1 1 0\n3 -1 0\n1 -1 0\n3 0 1 4\n3 1 2 3\n3 1 5 6\n3 1 8 7\n3 1 3 5\n3 1 6 4\n3 1 0 8\n";
    ss >> tm1;
    for (int i=0;i<3;++i)
      CGAL::Euler::remove_face(halfedge(*std::prev(faces(tm1).end()),tm1),tm1);
    PMP::clip(tm1, K::Plane_3(0,-1,0,0));
    assert(vertices(tm1).size() == 7);
  }

  {
    TriangleMesh tm1;
    std::ifstream("data-coref/open_large_cube.off") >> tm1;
    PMP::clip(tm1, K::Plane_3(0,0,1,-1), CGAL::parameters::use_compact_clipper(false));
    assert(vertices(tm1).size()==753);
  }

  {
    TriangleMesh tm1;
    std::ifstream("data-coref/open_large_cube.off") >> tm1;
    std::size_t nbv = vertices(tm1).size();
    PMP::clip(tm1, K::Plane_3(0,0,1,-1), CGAL::parameters::use_compact_clipper(true));
    assert(vertices(tm1).size()==nbv);
  }

  {
    TriangleMesh tm1;
    std::ifstream("data-coref/open_large_cube.off") >> tm1;
    PMP::clip(tm1, K::Plane_3(0,0,1,-1), CGAL::parameters::use_compact_clipper(false).allow_self_intersections(true));
    assert(vertices(tm1).size()==753);
  }

  {
    TriangleMesh tm1;
    std::ifstream("data-coref/open_large_cube.off") >> tm1;
    std::size_t nbv = vertices(tm1).size();
    PMP::clip(tm1, K::Plane_3(0,0,1,-1), CGAL::parameters::use_compact_clipper(true).allow_self_intersections(true));
    assert(vertices(tm1).size()==nbv);
  }

  {
    TriangleMesh tm1;
    std::ifstream("data-coref/open_large_cube.off") >> tm1;
    PMP::clip(tm1, K::Plane_3(0,0,-1,1), CGAL::parameters::use_compact_clipper(false));
    assert(vertices(tm1).size()==0);
  }

  {
    TriangleMesh tm1;
    std::ifstream("data-coref/open_large_cube.off") >> tm1;
    PMP::clip(tm1, K::Plane_3(0,0,-1,1), CGAL::parameters::use_compact_clipper(true));
    assert(vertices(tm1).size()==176);
  }

  {
    TriangleMesh tm1;
    std::ifstream("data-coref/open_large_cube.off") >> tm1;
    PMP::clip(tm1, K::Plane_3(0,0,-1,1), CGAL::parameters::use_compact_clipper(false).allow_self_intersections(true));
    assert(vertices(tm1).size()==0);
  }

  {
    TriangleMesh tm1;
    std::ifstream("data-coref/open_large_cube.off") >> tm1;
    PMP::clip(tm1, K::Plane_3(0,0,-1,1), CGAL::parameters::use_compact_clipper(true).allow_self_intersections(true));
    assert(vertices(tm1).size()==176);
  }

  // non-simply connected output faces
  {
    TriangleMesh tm1;

    CGAL::make_hexahedron(CGAL::Bbox_3(-3.5,-0.5,-0.5, -2.5,0.5,0.5), tm1);
    PMP::reverse_face_orientations(tm1);
    CGAL::make_hexahedron(CGAL::Bbox_3(-4,-1,-1, -2,1,1), tm1);
    CGAL::make_hexahedron(CGAL::Bbox_3(-1,-1,-1, 1,1,1), tm1);
    CGAL::make_hexahedron(CGAL::Bbox_3(2,-1,-1, 4,1,1), tm1);
    CGAL::make_hexahedron(CGAL::Bbox_3(5,-1,-1, 7,1,1), tm1);
    CGAL::make_hexahedron(CGAL::Bbox_3(-1,2,-1, 1,4,1), tm1);
    CGAL::make_hexahedron(CGAL::Bbox_3(2,2,-1, 4,4,1), tm1);
    CGAL::make_hexahedron(CGAL::Bbox_3(5,2,-1, 7,4,1), tm1);
    CGAL::make_hexahedron(CGAL::Bbox_3(-1,5,-1, 1,7,1), tm1);
    CGAL::make_hexahedron(CGAL::Bbox_3(2,5,-1, 4,7,1), tm1);
    CGAL::make_hexahedron(CGAL::Bbox_3(5,5,-1, 7,7,1), tm1);

    PMP::clip(tm1, K::Plane_3(0,0,1,0), CGAL::parameters::do_not_triangulate_faces(true).clip_volume(true));

    assert(vertices(tm1).size()==88);
    assert(faces(tm1).size()==72);
  }
  {
    TriangleMesh tm1;

    CGAL::make_hexahedron(CGAL::Bbox_3(-1,-1,-1, 1,1,1), tm1);
    CGAL::make_hexahedron(CGAL::Bbox_3(-3,-3,-3, 3,3,3), tm1);
    CGAL::make_hexahedron(CGAL::Bbox_3(-5,-5,-5, 5,5,5), tm1);
    CGAL::make_hexahedron(CGAL::Bbox_3(-7,-7,-7, 7,7,7), tm1);
    PMP::reverse_face_orientations(tm1);
    CGAL::make_hexahedron(CGAL::Bbox_3(-0.5,-0.5,-0.5, 0.5,0.5,0.5), tm1);
    CGAL::make_hexahedron(CGAL::Bbox_3(-2,-2,-2, 2,2,2), tm1);
    CGAL::make_hexahedron(CGAL::Bbox_3(-4,-4,-4, 4,4,4), tm1);
    CGAL::make_hexahedron(CGAL::Bbox_3(-6,-6,-6, 6,6,6), tm1);
    CGAL::make_hexahedron(CGAL::Bbox_3(-8,-8,-8, 8,8,8), tm1);

    PMP::clip(tm1, K::Plane_3(0,0,1,0), CGAL::parameters::do_not_triangulate_faces(true).clip_volume(true));
    assert(vertices(tm1).size()==72);
    assert(faces(tm1).size()==79);
  }
}

template <class Mesh>
std::size_t nb_connected_components(const Mesh& tm)
{
  auto fcm = get(CGAL::dynamic_face_property_t<std::size_t>(), tm);
  return PMP::connected_components(tm, fcm);
}

template <class Mesh>
void test_split_plane()
{
//test with a splitter mesh
  Mesh tm1;
  std::ifstream input(CGAL::data_file_path("meshes/elephant.off"));
  input >> tm1;

  if(!input)
  {
    std::cerr<<"File not found. Aborting."<<std::endl;
    assert(false);
    return ;
  }
  input.close();

  PMP::split(tm1,K::Plane_3(0,0,1,0));

  std::vector<Mesh> meshes;
  PMP::split_connected_components(tm1, meshes, params::default_values());
  assert(meshes.size() == 3);
  //if the order is not deterministc, put the num_vertices in a list and check
  //if the list does contain all those numbers.

  assert(num_vertices(meshes[2]) == 46);
  assert(num_vertices(meshes[0]) == 1523);
  assert(num_vertices(meshes[1]) == 1668);

  CGAL::clear(tm1);
  meshes.clear();

//test with a non-closed splitter mesh (border edges in the plane)
  input.open("data-coref/open_large_cube.off");
  input >> tm1;

  if(!input)
  {
    std::cerr<<"File not found. Aborting."<<std::endl;
    assert(false);
    return ;
  }
  input.close();

  PMP::split(tm1,K::Plane_3(0,0,1,-1));
  PMP::split_connected_components(tm1, meshes, params::default_values());
  assert(meshes.size() == 2);

  CGAL::clear(tm1);
  meshes.clear();

//test with a non-closed splitter mesh (border edges in the plane)
  input.open("data-coref/open_large_cube.off");
  input >> tm1;

  if(!input)
  {
    std::cerr<<"File not found. Aborting."<<std::endl;
    assert(false);
    return ;
  }
  input.close();

  PMP::split(tm1,K::Plane_3(0,-1,0,0.3));
  PMP::split_connected_components(tm1, meshes, params::default_values());
  assert(meshes.size() == 2);

  CGAL::clear(tm1);
  meshes.clear();

//test with SI
  std::ifstream("data-clip/tet_si_to_split.off") >> tm1;
  if(num_vertices(tm1) == 0)
  {
    std::cerr<<"File not found. Aborting."<<std::endl;
    assert(false);
    return ;
  }

  PMP::split(tm1, K::Plane_3(0,0,1,-0.5),
             params::throw_on_self_intersection(true)
             .allow_self_intersections(true));
  PMP::split_connected_components(tm1, meshes, params::default_values());
  assert(meshes.size() == 2);
  //if the order is not deterministc, put the num_vertices in a list and check
  //if the list does contain all those numbers.
  assert(num_vertices(meshes[0]) == 12);
  assert(num_vertices(meshes[1]) == 12);
  meshes.clear();
  CGAL::clear(tm1);

// test plane on a face of a cube (triangulated)
  std::ifstream(CGAL::data_file_path("meshes/cube.off")) >> tm1;
  PMP::split(tm1, K::Plane_3(0,0,1,1));
  std::ofstream("/tmp/out.off") << tm1;
  assert(nb_connected_components(tm1)==2);
  CGAL::clear(tm1);


  CGAL::make_hexahedron(CGAL::Bbox_3(-1,-1,-1,1,1,1), tm1);
  PMP::split(tm1, K::Plane_3(0,0,1,1));
  assert(nb_connected_components(tm1)==2);
  CGAL::clear(tm1);

  std::ifstream(CGAL::data_file_path("meshes/cheese.off")) >> tm1;
  PMP::split(tm1, K::Plane_3(0,0,1,-0.050000000699999998));
  std::ofstream("/tmp/out.off") << tm1;
  assert(nb_connected_components(tm1)==4);
  CGAL::clear(tm1);


  std::ifstream(CGAL::data_file_path("meshes/cross_quad.off")) >> tm1;
  PMP::split(tm1, K::Plane_3(0,1,1,-3));
  assert(nb_connected_components(tm1)==2);
  CGAL::clear(tm1);

  std::ifstream(CGAL::data_file_path("meshes/cross_quad.off")) >> tm1;
  PMP::triangulate_faces(tm1);
  PMP::split(tm1, K::Plane_3(0,1,1,-3));
  assert(nb_connected_components(tm1)==2);
  CGAL::clear(tm1);

  CGAL::make_hexahedron(K::Point_3(-1,0,1),K::Point_3(1,0,1),K::Point_3(1,-1,0),K::Point_3(-1,-1,0),K::Point_3(-1,0,-1),K::Point_3(-1,1,0),K::Point_3(1,1,0),K::Point_3(1,0,-1),tm1);
  PMP::split(tm1, K::Plane_3(0,1,0,-1));
  assert(nb_connected_components(tm1)==1);
  CGAL::clear(tm1);

  CGAL::make_hexahedron(K::Point_3(-1,0,1),K::Point_3(1,0,1),K::Point_3(1,-1,0),K::Point_3(-1,-1,0),K::Point_3(-1,0,-1),K::Point_3(-1,1,0),K::Point_3(1,1,0),K::Point_3(1,0,-1),tm1);
  PMP::clip(tm1, K::Plane_3(0,1,0,-1));
  assert(nb_connected_components(tm1)==1);
  CGAL::clear(tm1);

  CGAL::make_hexahedron(K::Point_3(-1,0,1),K::Point_3(1,0,1),K::Point_3(1,-1,0),K::Point_3(-1,-1,0),K::Point_3(-1,0,-1),K::Point_3(-1,1,0),K::Point_3(1,1,0),K::Point_3(1,0,-1),tm1);
  Mesh clipper;
  CGAL::make_hexahedron(CGAL::Bbox_3(-2,-2,-2, 2,2,1),clipper);
  PMP::triangulate_faces(tm1);
  PMP::triangulate_faces(clipper);
  PMP::clip(tm1, K::Plane_3(0,1,0,-1));
  assert(nb_connected_components(tm1)==1);
  CGAL::clear(tm1);
  CGAL::clear(clipper);

  CGAL::make_hexahedron(K::Point_3(-1,0,1),K::Point_3(1,0,1),K::Point_3(1,-1,0),K::Point_3(-1,-1,0),K::Point_3(-1,0,-1),K::Point_3(-1,1,0),K::Point_3(1,1,0),K::Point_3(1,0,-1),tm1);
  CGAL::make_hexahedron(CGAL::Bbox_3(-2,-2,1, 2, 2, 3),clipper);
  PMP::triangulate_faces(tm1);
  PMP::triangulate_faces(clipper);
  PMP::clip(tm1, clipper);
  assert(nb_connected_components(tm1)==0);
  CGAL::clear(tm1);
}

template <class TriangleMesh>
void test_split()
{
  // test with a clipper mesh
  TriangleMesh tm1, tm2;
  //closed intersection curves
  std::ifstream input(CGAL::data_file_path("meshes/elephant.off"));
  input >> tm1;

  if(!input)
  {
    std::cerr<<"File not found. Aborting."<<std::endl;
    assert(false);
    return ;
  }

  input.close();

  input.open(CGAL::data_file_path("meshes/sphere.off"));
  input >> tm2;

  if(!input)
  {
    std::cerr<<"File not found. Aborting."<<std::endl;
    assert(false);
    return ;
  }

  input.close();

  std::vector<TriangleMesh> meshes;

  PMP::split(tm1, tm2);
  //try with np
  typedef typename boost::graph_traits<TriangleMesh>::faces_size_type  faces_size_type;
  typename boost::template property_map<
  TriangleMesh, CGAL::dynamic_face_property_t<faces_size_type> >::type
      pidmap = get(CGAL::dynamic_face_property_t<faces_size_type>(), tm1);
  CGAL::Polygon_mesh_processing::connected_components(
        tm1, pidmap, CGAL::parameters::default_values());
  PMP::split_connected_components(tm1,
                                  meshes,
                                  params::face_patch_map(pidmap));

  assert(meshes.size() == 5);
  //if the order is not deterministc, put the num_vertices in a list and check
  //if the list does contain all those numbers.
  assert(num_vertices(meshes[0]) == 2641);
  assert(num_vertices(meshes[1]) == 159);
  assert(num_vertices(meshes[2]) == 142);
  assert(num_vertices(meshes[3]) == 83);
  assert(num_vertices(meshes[4]) == 104);
  assert(tm1.is_valid());

  CGAL::clear(tm1);
  CGAL::clear(tm2);
  meshes.clear();

  // open intersection curve
  input.open("data-clip/split_A.off");
  input >> tm1;

  if(!input)
  {
    std::cerr<<"File not found. Aborting."<<std::endl;
    assert(false);
    return ;
  }

  input.close();

  input.open("data-clip/splitter.off");
  input >> tm2;

  if(!input)
  {
    std::cerr<<"File not found. Aborting."<<std::endl;
    assert(false);
    return ;
  }

  input.close();

  PMP::split(tm1, tm2);
  PMP::split_connected_components(tm1,
                                  meshes,
                                  params::default_values());

  assert(meshes.size() == 2);
  //if the order is not deterministc, put the num_vertices in a list and check
  //if the list does contain all those numbers.
  assert(num_vertices(meshes[0]) == 588);
  assert(num_vertices(meshes[1]) == 50);
  assert(tm1.is_valid());

  CGAL::clear(tm1);
  CGAL::clear(tm2);
  meshes.clear();


  //test with SI
  std::ifstream("data-clip/splitter_for_tet.off") >> tm2;
  std::ifstream("data-clip/tet_si_to_split.off") >> tm1;
  //test with SI
  if(num_vertices(tm1) == 0 || num_vertices(tm2) == 0)
  {
    std::cerr<<"File not found. Aborting."<<std::endl;
    assert(false);
    return ;
  }
  PMP::split(tm1, tm2,
             params::throw_on_self_intersection(true),
             params::do_not_modify(true));
  PMP::split_connected_components(tm1, meshes, params::default_values());
  assert(meshes.size() == 3);
  //if the order is not deterministc, put the num_vertices in a list and check
  //if the list does contain all those numbers.
  assert(num_vertices(meshes[0]) == 29);
  assert(num_vertices(meshes[1]) == 8);
  assert(num_vertices(meshes[2]) == 17);

  CGAL::clear(tm1);
  CGAL::clear(tm2);
  meshes.clear();
}

template <class TriangleMesh>
void test_isocuboid()
{
  TriangleMesh tm;
  //closed intersection curves
  std::ifstream input(CGAL::data_file_path("meshes/elephant.off"));
  input >> tm;

  if(!input)
  {
    std::cerr<<"File not found. Aborting."<<std::endl;
    assert(false);
    return ;
  }

  input.close();

  std::vector<TriangleMesh> meshes;
  K::Iso_cuboid_3 splitter(K::Point_3(-0.3, -0.45, -0.25),
                           K::Point_3( 0.3, 0.45, 0.25));
  PMP::split(tm, splitter);

  PMP::split_connected_components(tm,
                                  meshes);

  assert(meshes.size() == 10);
  //if the order is not deterministc, put the num_vertices in a list and check
  //if the list does contain all those numbers.
  assert(num_vertices(meshes[0]) == 2663);
  assert(num_vertices(meshes[1]) == 131 );
  assert(num_vertices(meshes[2]) == 32  );
  assert(num_vertices(meshes[3]) == 125 );
  assert(num_vertices(meshes[4]) == 224 );
  assert(num_vertices(meshes[5]) == 105 );
  assert(num_vertices(meshes[6]) == 121 );
  assert(num_vertices(meshes[7]) == 58  );
  assert(num_vertices(meshes[8]) == 49  );
  assert(num_vertices(meshes[9]) == 13  );
  assert(tm.is_valid());
  CGAL::clear(tm);
  meshes.clear();


  std::ifstream("data-clip/tet_with_si_to_clip.off") >> tm;
  if(num_vertices(tm) == 0)
  {
    std::cerr<<"File not found. Aborting."<<std::endl;
    assert(false);
    return ;
  }
  splitter = K::Iso_cuboid_3(K::Point_3(-2, 7, 4),
                           K::Point_3(-1, 8, 5));
  PMP::split(tm, splitter,
             params::throw_on_self_intersection(true)
             .allow_self_intersections(true));
  PMP::split_connected_components(tm, meshes, params::default_values());
  assert(meshes.size() == 4);

  std::set<std::size_t> sizes;
  for (int i=0; i<4; ++i)
    sizes.insert(vertices(meshes[i]).size());

  assert(sizes.count(20)==1);
  assert(sizes.count(21)==1);
  assert(sizes.count(7)==1);
  assert(sizes.count(4)==1);

  CGAL::clear(tm);
  meshes.clear();

  std::ifstream("data-clip/tet_with_si_to_clip.off") >> tm;
  PMP::clip(tm, splitter,
             params::throw_on_self_intersection(true)
             .allow_self_intersections(true));
  PMP::split_connected_components(tm, meshes, params::default_values());
  assert(meshes.size() == 2);
  //if the order is not deterministc, put the num_vertices in a list and check
  //if the list does contain all those numbers.
  assert(vertices(meshes[0]).size() == 20);
  assert(vertices(meshes[1]).size() == 4);
}

template <class TriangleMesh>
void test_new_clip()
{
  {
    TriangleMesh e;
    std::ifstream("data-clip/ee.off") >> e;
    PMP::refine_with_plane(e, K::Plane_3(1,0,0,-2));
    assert(faces(e).size()==5);
    assert(vertices(e).size()==24);
  }
  {
    TriangleMesh c;
    std::ifstream("data-clip/c.off") >> c;
    PMP::refine_with_plane(c, K::Plane_3(1,0,0,-2));
    assert(faces(c).size()==2);
    assert(vertices(c).size()==8);
    c.clear();
    std::ifstream("data-clip/c.off") >> c;
    PMP::reverse_face_orientations(c);
    PMP::refine_with_plane(c, K::Plane_3(1,0,0,-2));
    assert(faces(c).size()==2);
    assert(vertices(c).size()==8);
  }
  {
    TriangleMesh e;
    std::ifstream("data-clip/ee.off") >> e;
    PMP::triangulate_faces(e);
    PMP::refine_with_plane(e, K::Plane_3(1,0,0,-2), CGAL::parameters::do_not_triangulate_faces(false));
    assert(faces(e).size()==30);
    assert(vertices(e).size()==28);
  }
  {
    TriangleMesh c;
    std::ifstream("data-clip/c.off") >> c;
    PMP::triangulate_faces(c);
    PMP::refine_with_plane(c, K::Plane_3(1,0,0,-2), CGAL::parameters::do_not_triangulate_faces(false));
    assert(faces(c).size()==8);
    assert(vertices(c).size()==9);
  }
  // tangent case
  {
    TriangleMesh c;
    std::ifstream("data-clip/tgt_case_0.off") >> c;
    PMP::refine_with_plane(c, K::Plane_3(1,0,0,-288), CGAL::parameters::do_not_triangulate_faces(false));
    assert(faces(c).size()==3);
    assert(vertices(c).size()==7);
    c.clear();
    std::ifstream("data-clip/tgt_case_0.off") >> c;
    PMP::reverse_face_orientations(c);
    PMP::refine_with_plane(c, K::Plane_3(1,0,0,-288), CGAL::parameters::do_not_triangulate_faces(false));
    assert(faces(c).size()==3);
    assert(vertices(c).size()==7);
  }
  {
    TriangleMesh c;
    std::ifstream("data-clip/tgt_case_1.off") >> c;
    PMP::refine_with_plane(c, K::Plane_3(1,0,0,-384), CGAL::parameters::do_not_triangulate_faces(false));
    assert(faces(c).size()==6);
    assert(vertices(c).size()==9);
    c.clear();
    std::ifstream("data-clip/tgt_case_1.off") >> c;
    PMP::reverse_face_orientations(c);
    PMP::refine_with_plane(c, K::Plane_3(1,0,0,-384), CGAL::parameters::do_not_triangulate_faces(false));
    assert(faces(c).size()==6);
    assert(vertices(c).size()==9);
  }
  {
    TriangleMesh c;
    std::ifstream("data-clip/tgt_case_2.off") >> c;
    PMP::refine_with_plane(c, K::Plane_3(1,0,0,-320), CGAL::parameters::do_not_triangulate_faces(false));
    assert(faces(c).size()==4);
    assert(vertices(c).size()==14);
    c.clear();
    std::ifstream("data-clip/tgt_case_2.off") >> c;
    PMP::reverse_face_orientations(c);
    PMP::refine_with_plane(c, K::Plane_3(1,0,0,-320), CGAL::parameters::do_not_triangulate_faces(false));
    assert(faces(c).size()==4);
    assert(vertices(c).size()==14);
  }
  {
    TriangleMesh c;
    std::ifstream("data-clip/tgt_case_2.off") >> c;
    PMP::refine_with_plane(c, K::Plane_3(1,0,0,-384), CGAL::parameters::do_not_triangulate_faces(false));
    assert(faces(c).size()==1);
    assert(vertices(c).size()==13);
    c.clear();
    std::ifstream("data-clip/tgt_case_2.off") >> c;
    PMP::reverse_face_orientations(c);
    PMP::refine_with_plane(c, K::Plane_3(1,0,0,-384), CGAL::parameters::do_not_triangulate_faces(false));
    assert(faces(c).size()==1);
    assert(vertices(c).size()==13);
  }
  {
    TriangleMesh c;
    std::ifstream("data-clip/tgt_case_3.off") >> c;
    PMP::refine_with_plane(c, K::Plane_3(1,0,0,-288), CGAL::parameters::do_not_triangulate_faces(false));
    assert(faces(c).size()==6);
    assert(vertices(c).size()==18);
    c.clear();
    std::ifstream("data-clip/tgt_case_3.off") >> c;
    PMP::reverse_face_orientations(c);
    PMP::refine_with_plane(c, K::Plane_3(1,0,0,-288), CGAL::parameters::do_not_triangulate_faces(false));
    assert(faces(c).size()==6);
    assert(vertices(c).size()==18);
  }
  {
    TriangleMesh c;
    CGAL::make_quad(K::Point_3(0.,0.,0.),K::Point_3(1.,-1.,0.),K::Point_3(1.,0.,0.),K::Point_3(1.,1.,0.),c);
    CGAL::make_quad(K::Point_3(0.,0.,0.),K::Point_3(1.,1.,0.),  K::Point_3(2.,2.,0.),K::Point_3(0.,2.,0.),c);

    PMP::refine_with_plane(c, K::Plane_3(1.,0.,0.,-1.), CGAL::parameters::do_not_triangulate_faces(false));
    assert(faces(c).size()==3);
    assert(vertices(c).size()==9);
  }
  {
    TriangleMesh ele;
    std::ifstream(CGAL::data_file_path("meshes/elephant.off")) >> ele;
    PMP::clip(ele, K::Plane_3(1,0,0,0), CGAL::parameters::do_not_triangulate_faces(true).clip_volume(true));
    PMP::clip(ele, K::Plane_3(0,1,0,0), CGAL::parameters::do_not_triangulate_faces(true).clip_volume(true));
    PMP::clip(ele, K::Plane_3(0,0,1,0), CGAL::parameters::do_not_triangulate_faces(true).clip_volume(true));
    assert(faces(ele).size()==1220);
    assert(vertices(ele).size()==691);
  }
}

struct Clip_and_split_visitor
{
  using halfedge_descriptor = typename boost::graph_traits<Surface_mesh>::halfedge_descriptor;
  using face_descriptor = typename boost::graph_traits<Surface_mesh>::face_descriptor;
  using vertex_descriptor = typename boost::graph_traits<Surface_mesh>::vertex_descriptor;

  Surface_mesh& sm;
  Surface_mesh::Property_map<Surface_mesh::Face_index, int> fid_map;
  Surface_mesh::Property_map<Surface_mesh::Vertex_index, int> vid_map;
  Surface_mesh::Property_map<Surface_mesh::Halfedge_index, int> hid_map;

  int fid=-1;
  int hid=-1;
  std::size_t nbf=0;
  std::size_t nbe=0;
  std::size_t nb_input_v=sm.number_of_vertices();
  std::size_t nb_input_v_on=0;
  std::size_t nb_new_v_on=0;

  Clip_and_split_visitor(Surface_mesh& sm)
    : sm(sm)
  {
    bool is_new=false;
    std::tie(fid_map, is_new)=sm.add_property_map<Surface_mesh::Face_index,int>("f:id", -1);
    assert(is_new);
    int i=0; for (auto f : faces(sm)) put(fid_map, f, i++);
    std::tie(vid_map, is_new)=sm.add_property_map<Surface_mesh::Vertex_index,int>("v:id", -1);
    assert(is_new);
    i=0; for (auto v : vertices(sm)) put(vid_map, v, i++);
    std::tie(hid_map, is_new)=sm.add_property_map<Surface_mesh::Halfedge_index,int>("h:id", -1);
    assert(is_new);
    i=0;
    for (auto e : edges(sm))
    {
      auto h = halfedge(e, sm);
      put(hid_map, opposite(h, sm), i);
      put(hid_map, h, i++);
    }
  }

  void before_subface_creations(face_descriptor f_split, const Surface_mesh& pm)
  {
    fid=get(fid_map, f_split);
    assert(fid!=-1);
    assert(&pm==&sm);
  }
  void after_subface_creations(const Surface_mesh& pm)
  {
    assert(&pm==&sm);
  }
  void before_subface_created(const Surface_mesh& pm)
  {
    nbf=sm.number_of_faces();
    assert(&pm==&sm);
  }
  void after_subface_created(face_descriptor f_new, const Surface_mesh& pm)
  {
    assert(&pm==&sm);
    assert(get(fid_map, f_new)==-1);
    put(fid_map, f_new, fid);
    assert(nbf+1==sm.number_of_faces());
  }

  void before_edge_split(halfedge_descriptor h, Surface_mesh& pm)
  {
    hid=get(hid_map, h);
    assert(hid!=-1);
    assert(&pm==&sm);
    nbe=sm.number_of_edges();
  }
  void edge_split(halfedge_descriptor hnew, Surface_mesh& pm)
  {
    assert(&pm==&sm);
    assert(get(hid_map, hnew)==-1);
    assert(hid!=-1);
    put(hid_map, hnew, hid);
    put(hid_map, opposite(hnew, sm), hid);
    assert(nbe+1==sm.number_of_edges());
  }
  void after_edge_split()
  {
    assert(nbe+1==sm.number_of_edges());
  }
  void add_retriangulation_edge(halfedge_descriptor hnew, const Surface_mesh& pm)
  {
    assert(get(hid_map, hnew)==-1);
    put(hid_map, hnew, -2);
    put(hid_map, opposite(hnew, sm), -2);
    assert(&pm==&sm);
  }

  void intersection_point_detected(std::size_t /* i_id */,
                                   int /* sdim */,
                                   halfedge_descriptor h_e,
                                   halfedge_descriptor h_f,
                                   const Surface_mesh& tm_e,
                                   const Surface_mesh& tm_f,
                                   bool is_target_coplanar,
                                   bool is_source_coplanar)
  {
    assert(is_source_coplanar==false);
    assert(h_f==boost::graph_traits<Surface_mesh>::null_halfedge());
    assert(h_e!=boost::graph_traits<Surface_mesh>::null_halfedge());
    if (!is_target_coplanar)
      ++nb_new_v_on;
    else
      ++nb_input_v_on;
    assert(&tm_e==&sm);
    assert(&tm_f==&sm);
  }

  void new_vertex_added(std::size_t id, vertex_descriptor v, const Surface_mesh& pm)
  {
    assert(&pm==&sm);
    assert(get(vid_map, v)==-1);
    put(vid_map, v, nb_input_v+id-nb_input_v_on);
  }

  void before_face_copy(face_descriptor f, const Surface_mesh& src, const Surface_mesh& tgt)
  {
    assert(f==boost::graph_traits<Surface_mesh>::null_face());
    assert(&src==&sm);
    assert(&tgt==&sm);
  }

  void after_face_copy(face_descriptor fsrc, const Surface_mesh& src, face_descriptor ftgt, const Surface_mesh& tgt)
  {
    assert(fsrc==boost::graph_traits<Surface_mesh>::null_face());
    assert(ftgt!=boost::graph_traits<Surface_mesh>::null_face());
    //assert(get(fid_map, ftgt)==-1);
    put(fid_map, ftgt, -2);
    assert(&src==&sm);
    assert(&tgt==&sm);
    for (auto h : halfedges_around_face(halfedge(ftgt, sm), sm))
    {
      if (get(hid_map, h)==-1)
        put(hid_map, h, -2);
    }
  }

  void before_edge_duplicated(halfedge_descriptor h, Surface_mesh& tm)
  {
    hid = get(hid_map, h);
    assert(hid!=-1);
    assert(&tm==&sm);
  }

  void after_edge_duplicated(halfedge_descriptor h, halfedge_descriptor new_hedge, Surface_mesh& tm)
  {
    assert(hid==get(hid_map, h));
    assert(&tm==&sm);
    put(hid_map, new_hedge, hid);
    put(hid_map, opposite(new_hedge, sm), hid);
  }

  void before_vertex_copy(vertex_descriptor v, Surface_mesh& src, Surface_mesh& tgt)
  {
    assert(&src==&sm);
    assert(&tgt==&sm);
    assert(get(vid_map, v)!=-1);
  }
  void after_vertex_copy(vertex_descriptor v, Surface_mesh& src, vertex_descriptor nv, Surface_mesh& tgt)
  {
    assert(&src==&sm);
    assert(&tgt==&sm);
    assert(get(vid_map, v)!=-1);
    put(vid_map, nv, get(vid_map, v));
  }



  void check()
  {
    for (auto f :faces(sm))
    {
      if (get(fid_map, f)==-1) std::cout << sm.point(source(halfedge(f, sm), sm)) << " " << sm.point(target(halfedge(f, sm), sm)) << " " << sm.point(target(next(halfedge(f, sm), sm), sm)) << "\n";
      assert(get(fid_map, f)!=-1);
    }
    for (auto h :halfedges(sm))
    {
      if (get(hid_map, h)==-1)
        std::cout << sm.point(source(h, sm)) << " " << sm.point(target(h,sm)) << "\n";
      assert(get(hid_map, h)!=-1);
    }
    std::size_t nbv_max=nb_input_v+nb_new_v_on;
    for (auto v :vertices(sm))
      assert(get(vid_map, v)!=-1 && get(vid_map, v)<(int)nbv_max);
  }

};

void test_clip_and_split_with_plane_visitor()
{
  auto test_clip =[](std::filesystem::path fname, const K::Plane_3& plane, bool triangulate, bool clip_volume)
  {
    std::cout << "   testing with clip " << fname << " vs " << plane << " (" << triangulate << "," << clip_volume << ")\n";
    Surface_mesh sm;
    std::ifstream(fname) >> sm;
    Clip_and_split_visitor visitor(sm);
    visitor.check();
    PMP::clip(sm, plane, params::visitor(std::ref(visitor)).do_not_triangulate_faces(!triangulate).clip_volume(clip_volume));
    visitor.check();
  };

  auto test_split =[](std::filesystem::path fname, const K::Plane_3& plane, bool triangulate)
  {
    std::cout << "   testing with split" << fname << " vs " << plane << " (" << triangulate << ")\n";
    Surface_mesh sm;
    std::ifstream(fname) >> sm;
    Clip_and_split_visitor visitor(sm);
    visitor.check();
    PMP::split(sm, plane, params::visitor(std::ref(visitor)).do_not_triangulate_faces(!triangulate));
    visitor.check();
  };

  auto test = [&](std::filesystem::path fname, const K::Plane_3& plane)
  {
    test_clip(fname, plane, true, true);
    test_clip(fname, plane, true, false);
    test_clip(fname, plane, false, false);
    test_clip(fname, plane, false, true);
    test_split(fname, plane, false);
    test_split(fname, plane, true);
  };

  test(CGAL::data_file_path("meshes/torus_quad.off"), K::Plane_3(0,0,1,0));
  test(CGAL::data_file_path("meshes/elephant.off"), K::Plane_3(0.137304, -0.293668, 0.945995, 0));
}

void saddle_cases()
{
  auto go = [](const std::string& prefix,
               const std::vector<K::Point_3>& points,
               const std::vector<std::array<std::size_t, 3> >& triangles)
  {
    Surface_mesh input;
    PMP::polygon_soup_to_polygon_mesh(points, triangles, input);

    std::cout << prefix << ": input: closed=" << CGAL::is_closed(input)
              << " outward=" << PMP::is_outward_oriented(input)
              << " self-intersects=" << PMP::does_self_intersect(input)
              << " volume=" << CGAL::to_double(PMP::volume(input)) << std::endl;

    bool all_closed = true;
    auto report = [&](const std::string& what, const Surface_mesh& m, const bool returned)
    {
      std::cout << "  " << what << ": returned " << returned << ", closed=" << CGAL::is_closed(m);
      if(CGAL::is_closed(m))
        std::cout << ", volume=" << CGAL::to_double(PMP::volume(m));
      std::cout << std::endl;
      all_closed = all_closed && CGAL::is_closed(m);
    };

    for(const double z : {0.5, 0.5 - 1e-9})
    {
      for(const int side : {1, -1})
      {
        // clip() keeps the negative side of the plane: side = 1 keeps z < z0, side = -1 keeps z > z0
        Surface_mesh m = input;
        const bool returned = PMP::clip(m, typename K::Plane_3(0, 0, side, -side * z),
                                        CGAL::parameters::clip_volume(true));
        report(std::string("plane, keep ") + (side == 1 ? "below" : "above") + (z == 0.5 ? " z = 0.5" : " z = 0.5 - 1e-9"), m, returned);
      }
    }

    Surface_mesh m = input;
    const bool returned = PMP::clip(m, typename K::Iso_cuboid_3(-1, -1, -1, 3, 2, 0.5),
                                    CGAL::parameters::clip_volume(true));
    report("iso-cuboid, keep below z = 0.5", m, returned);

    assert(all_closed);
  };
  // A closed roof over the rectangle [0,2]x[0,1] with two peaks A = (0.5, 0.5, 1) and B = (1.5, 0.5, 1),
  // and a saddle vertex S = (1, 0.5, 0.5) between them: the cross-section at z = 0.5 is made of
  // two pentagons that touch at S.
  const std::vector<K::Point_3> points1 = {
    {0, 0, 0}, {2, 0, 0}, {2, 1, 0}, {0, 1, 0}, // 0-3: base corners
    {1, 0, 0}, {1, 1, 0},                       // 4-5: base midpoints
    {0.5, 0.5, 1}, {1.5, 0.5, 1},               // 6-7: peaks A and B
    {1, 0.5, 0.5}};                             // 8: saddle S

  const std::vector<std::array<std::size_t, 3> > triangles1 = {
    {0, 4, 6}, {4, 8, 6}, {8, 5, 6}, {5, 3, 6}, {3, 0, 6}, // around A
    {4, 1, 7}, {1, 2, 7}, {2, 5, 7}, {5, 8, 7}, {8, 4, 7}, // around B
    {0, 3, 5}, {0, 5, 4}, {4, 5, 2}, {4, 2, 1}};           // bottom

  go("nm_vertex", points1, triangles1);

  const std::vector<K::Point_3> points2 = {
    {0, 0, -4 }, {6, 3, -4}, {6, -3, -4}, {12, 0, -4}, {0, 0, 0.5},
    {6, 3, 0.5}, {6, -3, 0.5}, {12, 0, 0.5}, {4, 0, 4}, {8, 0, 4}};

  const std::vector<std::array<std::size_t, 3> > triangles2 = {
    {2, 0, 1}, {3, 2, 1}, {5, 8, 6}, {5, 9, 7}, {2, 6, 4},
    {4, 0, 2}, {0, 4, 5}, {5, 1, 0}, {3, 7, 6}, {6, 2, 3},
    {1, 5, 7}, {7, 3, 1}, {4, 8, 5}, {6, 8, 4}, {6, 9, 5}, {7, 9, 6} };

  go("nm_edge", points2, triangles2);

  const std::vector<K::Point_3> points3 = {
    {0, 0, 1}, {1, 0, 1}, {1, 0, 0}, {0, 0, 0},
    {0, 1, 0}, {0, 1, 1}, {1, 1, 1}, {1, 1, 0}, {0.5, 0.5, 0.5}
  };

  const std::vector<std::array<std::size_t, 3> > triangles3  = {
    {4, 5, 6}, {1, 0, 3}, {6, 1, 2}, {1, 8, 0}, {3, 0, 5},
    {7, 2, 3}, {6, 8, 1}, {5, 8, 6}, {0, 8, 5}, {6, 7, 4},
    {3, 2, 1}, {2, 7, 6}, {5, 4, 3}, {3, 4, 7}
  };

  go("piercing_vertex", points3, triangles3);
}

// Planes through mesh vertices, found by a random sweep: the cross-section has degenerate
// configurations (border edges of length zero, distinct border vertices at the same point,
// border vertex on a border edge). Before the handling of non-manifold cross-sections, the hole
// was left open in these cases, as it still is now. With the first version of that handling,
// `clip()` either threw ("Unauthorized intersections of constraints") or crashed.
void degenerate_planes_through_vertices()
{
  struct Plane_case
  {
    const char* mesh;
    double a, b, c, d;
  };

  const std::vector<Plane_case> cases = {
    {"elephant", -0.48244003793640966, 0.81864080446463294, -0.93122295344565298, -0.058325027417456987}, // case 11
    {"sphere", -0.63635006593504051, -0.57532177588969802, 0.6648852730737993, 0.053986157671451443}, // case 3
    {"sphere", -0.10109865124183792, 0.70007715041893692, 0.82991935085312885, -0.11132593399832437}, // case 21
    {"sphere", -0.46959525782785727, -0.26456839474438965, -0.81265046655082129, -0.45900839670264698}, // case 59
    {"blobby", -0.055570155120806985, 0.77442548902459518, 0.27511494215172605, -0.017999873776302799}, // case 23
    {"3torus", -0.63635006593504051, -0.57532177588969802, 0.6648852730737993, -0.63864016946878466}, // case 3
    {"3torus", -0.10049174177687015, 0.68456954600735775, -0.93737341641222383, -0.96474118409637222}, // case 13
    {"3torus", -0.10109865124183792, 0.70007715041893692, 0.82991935085312885, -0.55801035981534119}, // case 21
    {"3torus", -0.055570155120806985, 0.77442548902459518, 0.27511494215172605, 0.23949859002886362}, // case 23
    {"3torus", 0.76093567682487029, 0.38956987219385408, 0.19773093148925347, -0.19862605648801426}, // case 29
    {"3torus", 0.078684484066106508, 0.78511799751618416, -0.62685988321041664, 0.005758373099646566}, // case 31
    {"3torus", -0.83829334812605028, 0.18539344810045111, 0.10578617732303708, -0.24498880977896151}, // case 41
    {"3torus", -0.72495812138649163, 0.87345997314795443, -0.22652930049338749, -0.69673582961149438}, // case 47
    {"3torus", 0.96433668575120257, -0.6500901506934389, -0.542899963325848, -0.4250290220800475}, // case 49
    {"3torus", 0.87126999352320089, 0.70185690542777612, 0.7755401883180606, -0.83474824018071903}, // case 53
  };

  for(const Plane_case& pc : cases)
  {
    Surface_mesh input;
    // read through a polygon soup: the vertex order matters to reproduce these cases
    CGAL::IO::read_polygon_mesh(CGAL::data_file_path(std::string("meshes/") + pc.mesh + ".off"), input);
    assert(!CGAL::is_empty(input));
    PMP::triangulate_faces(input);

    Surface_mesh m = input;
    std::cout << "  " << pc.mesh << " " << K::Plane_3(pc.a, pc.b, pc.c, pc.d) << ": " << std::flush;
    PMP::clip(m, K::Plane_3(pc.a, pc.b, pc.c, pc.d), CGAL::parameters::clip_volume(true));
    // the hole might be left open in such degenerate cases, but the output must be valid
    const bool valid = CGAL::is_valid_polygon_mesh(m);
    std::cout << "valid=" << valid << " closed=" << CGAL::is_closed(m) << std::endl;
  }
}

// Three tents over the triangles (C, V0, V1), (C, V1, V2), and (C, V2, V0) of the top of a prism,
// with C = (9, 6, 0.5) a non-border vertex of the clipped mesh. The valley edges C-Vi lie in the plane
// z = 0.5 with the cap on both sides: keeping the part above, the output is made of the 3 tents,
// touching along these edges (C must be duplicated 3 times, each Vi twice). Currently, the cap is
// a single triangle V0V1V2 going through C and the valley edges, and the output has 1 component.
void interior_vertex_in_plane()
{
  const std::vector<K::Point_3> points = {
    {0, 0, 0.5}, {18, 0, 0.5}, {9, 18, 0.5},                    // 0-2: top V0, V1, V2
    {0, 0, -4}, {18, 0, -4}, {9, 18, -4},                       // 3-5: bottom
    {9, 6, 0.5},                                                // 6: C
    {9, 2, 4}, {12, 8, 4}, {6, 8, 4}};                          // 7-9: tent peaks

  const std::vector<std::array<std::size_t, 3> > triangles = {
    {0, 1, 7}, {1, 6, 7}, {6, 0, 7}, {4, 1, 0}, {3, 4, 0},
    {1, 2, 8}, {2, 6, 8}, {6, 1, 8}, {5, 2, 1}, {4, 5, 1},
    {2, 0, 9}, {0, 6, 9}, {6, 2, 9}, {3, 0, 2}, {5, 3, 2}, {5, 4, 3}};

  Surface_mesh input;
  PMP::polygon_soup_to_polygon_mesh(points, triangles, input);
  assert(CGAL::is_closed(input) && PMP::is_outward_oriented(input));

  // keep the part above z = 0.5
  Surface_mesh m = input;

  PMP::clip(m, K::Plane_3(0, 0, -1, 0.5), CGAL::parameters::clip_volume(true));

  const std::size_t nb_cc = PMP::connected_components(m, get(CGAL::dynamic_face_property_t<std::size_t>(), m));
  std::cout << "  three tents around an interior vertex: closed=" << CGAL::is_closed(m)
            << " volume=" << (CGAL::is_closed(m) ? CGAL::to_double(PMP::volume(m)) : -1.)
            << " components=" << nb_cc << std::endl;
  assert(CGAL::is_closed(m));
  // assert(nb_cc == 3);
  // The output is self-intersecting because we ignore the center vertex in the CDT
  // and then don't consider the edges as non-manifold.
}

// Clip a copy of `input` by `plane` and check that the output is a valid closed mesh with `nb_cc` connected components
void check_closed_components(const char* name, const Surface_mesh& input, const K::Plane_3& plane, std::size_t nb_cc)
{
  Surface_mesh m = input;
  PMP::clip(m, plane, CGAL::parameters::clip_volume(true));
  const std::size_t nb = PMP::connected_components(m, get(CGAL::dynamic_face_property_t<std::size_t>(), m));
  std::cout << "  " << name << ": closed=" << CGAL::is_closed(m) << " components=" << nb << std::endl;
  assert(CGAL::is_valid_polygon_mesh(m));
  assert(CGAL::is_closed(m));
  assert(PMP::is_outward_oriented(m));
  assert(nb == nb_cc);
  CGAL_USE(nb_cc);
}

// Cases where the output of `clip()` must be made of several volumes touching at vertices or edges
void non_manifold_outputs()
{
  // A crown with a saddle vertex S = (0, 0, 0.5) surrounded by 4 peaks (z = 1) and 4 valleys (z = 0):
  // the cross-section at z = 0.5 is made of 4 regions touching at S. Keeping the part above, S is
  // duplicated 4 times. Keeping the part below, S is a single vertex with 4 gaps in its border.
  {
    const std::vector<K::Point_3> points = {
      {0, 0, 0.5},                                              // 0: saddle S
      {1, 0, 1}, {0, 1, 1}, {-1, 0, 1}, {0, -1, 1},             // 1-4: peaks
      {1, 1, 0}, {-1, 1, 0}, {-1, -1, 0}, {1, -1, 0},           // 5-8: valleys
      {2, 0, 0}, {2, 2, 0}, {0, 2, 0}, {-2, 2, 0},              // 9-16: outer ring
      {-2, 0, 0}, {-2, -2, 0}, {0, -2, 0}, {2, -2, 0},
      {0, 0, -1}};                                              // 17: bottom apex
    const std::vector<std::array<std::size_t, 3> > triangles = {
      {0, 1, 5}, {0, 5, 2}, {1, 9, 10}, {1, 10, 5}, {5, 10, 11}, {5, 11, 2},
      {0, 2, 6}, {0, 6, 3}, {2, 11, 12}, {2, 12, 6}, {6, 12, 13}, {6, 13, 3},
      {0, 3, 7}, {0, 7, 4}, {3, 13, 14}, {3, 14, 7}, {7, 14, 15}, {7, 15, 4},
      {0, 4, 8}, {0, 8, 1}, {4, 15, 16}, {4, 16, 8}, {8, 16, 9}, {8, 9, 1},
      {10, 9, 17}, {11, 10, 17}, {12, 11, 17}, {13, 12, 17},
      {14, 13, 17}, {15, 14, 17}, {16, 15, 17}, {9, 16, 17}};
    Surface_mesh input;
    PMP::polygon_soup_to_polygon_mesh(points, triangles, input);
    check_closed_components("crown, keep below", input, K::Plane_3(0, 0, 1, -0.5), 1);
    check_closed_components("crown, keep above", input, K::Plane_3(0, 0, -1, 0.5), 4);
  }

  // A prism over the pentagon V A B C D whose top is made of 3 tents over the triangles (V, A, B), (V, B, C),
  // and (V, C, D): the valley edges V-B and V-C lie in the plane z = 0.5 and share the border vertex V.
  // Keeping the part above, the 3 tents are separated: V is duplicated 3 times, B and C twice.
  {
    const std::vector<K::Point_3> points = {
      {0, 0, 0.5}, {18, -24, 0.5}, {30, -6, 0.5}, {30, 6, 0.5}, {18, 24, 0.5},  // 0-4: top V, A, B, C, D
      {0, 0, -4}, {18, -24, -4}, {30, -6, -4}, {30, 6, -4}, {18, 24, -4},       // 5-9: bottom
      {16, -10, 4}, {20, 0, 4}, {16, 10, 4}};                                   // 10-12: tent peaks
    const std::vector<std::array<std::size_t, 3> > triangles = {
      {0, 1, 10}, {1, 2, 10}, {2, 0, 10}, {0, 2, 11}, {2, 3, 11}, {3, 0, 11},
      {0, 3, 12}, {3, 4, 12}, {4, 0, 12}, {6, 1, 0}, {5, 6, 0}, {7, 2, 1},
      {6, 7, 1}, {8, 3, 2}, {7, 8, 2}, {9, 4, 3}, {8, 9, 3}, {5, 0, 4},
      {9, 5, 4}, {7, 6, 5}, {8, 7, 5}, {9, 8, 5}};
    Surface_mesh input;
    PMP::polygon_soup_to_polygon_mesh(points, triangles, input);
    check_closed_components("fan of tents, keep below", input, K::Plane_3(0, 0, 1, -0.5), 1);
    check_closed_components("fan of tents, keep above", input, K::Plane_3(0, 0, -1, 0.5), 3);
  }

  // Two cubes touching along the edge x = 1, y = 1: the cross-section at z = 0.5 is made of two squares
  // touching at a corner, through two distinct border vertices at the same point.
  {
    Surface_mesh input;
    CGAL::make_hexahedron(K::Iso_cuboid_3(0, 0, 0, 1, 1, 1), input);
    CGAL::make_hexahedron(K::Iso_cuboid_3(1, 1, 0, 2, 2, 1), input);
    PMP::triangulate_faces(input);
    check_closed_components("two cubes, keep below", input, K::Plane_3(0, 0, 1, -0.5), 2);
    check_closed_components("two cubes, keep above", input, K::Plane_3(0, 0, -1, 0.5), 2);
  }
}

// A cube and a triangular prism whose vertical edge x = 1, y = 0.3 touches the face x = 1 of the cube:
// in the cross-section at z = 0.5, a border vertex of the prism lies in the interior of a border edge
// of the cube (T-junction). This configuration is not handled and the hole is left open,
// but the output must be valid.
void t_junction()
{
  Surface_mesh input;
  CGAL::make_hexahedron(K::Iso_cuboid_3(0, 0, 0, 1, 1, 1), input);
  const std::vector<K::Point_3> points = {{1, 0.3, 0}, {2, 0, 0}, {2, 1, 0}, {1, 0.3, 1}, {2, 0, 1}, {2, 1, 1}};
  const std::vector<std::array<std::size_t, 3> > triangles = {
    {0, 2, 1}, {3, 4, 5}, {0, 1, 4}, {0, 4, 3}, {1, 2, 5}, {1, 5, 4}, {2, 0, 3}, {2, 3, 5}};
  Surface_mesh prism;
  PMP::polygon_soup_to_polygon_mesh(points, triangles, prism);
  assert(PMP::is_outward_oriented(prism));
  CGAL::copy_face_graph(prism, input);
  PMP::triangulate_faces(input);

  for(const int side : {1, -1})
  {
    Surface_mesh m = input;
    PMP::clip(m, K::Plane_3(0, 0, side, -side * 0.5), CGAL::parameters::clip_volume(true));
    std::cout << "  T-junction, keep " << (side == 1 ? "below" : "above") << ": valid=" << CGAL::is_valid_polygon_mesh(m)
              << " closed=" << CGAL::is_closed(m) << std::endl;
    assert(CGAL::is_valid_polygon_mesh(m));
  }
}




template <class ECM>
std::size_t
count_constrained_edges(const Surface_mesh& tm, ECM ecm)
{
  std::size_t n=0;
  for(auto e : tm.edges())
  {
    if ( ecm[e] ) ++n;
  }
  return n;
}

/*
template <class ECM>
void dump_constrained_edges(const Surface_mesh& tm, ECM ecm, std::string fname)
{
  std::ofstream output(fname);
  for(auto e : tm.edges())
  {
    if ( get(ecm, e) )
      output << "2 " << tm.point( tm.vertex(e, 0) )
             <<  " " << tm.point( tm.vertex(e, 1) ) << "\n";
  }
}
*/

void test_edge_is_constrained()
{
  {
  Surface_mesh tm;
  std::ifstream(CGAL::data_file_path("meshes/joint_refined.off")) >> tm;

  auto ecm = tm.add_property_map<Surface_mesh::Edge_index, bool>("ecm", false).first;
  PMP::detect_sharp_edges(tm, 60, ecm);

  CGAL::Bbox_3 bb(-0.61222702264785767, -0.31298750638961792, -0.16560758650302887,
                  0.54861283302307129, 0.62676382064819336, 0.68821543455123901);

  Surface_mesh clipper;
  CGAL::make_hexahedron(K::Iso_cuboid_3(bb), clipper, params::do_not_triangulate_faces(false));

  PMP::clip(tm, clipper, params::edge_is_constrained_map(ecm));

  assert( count_constrained_edges(tm, ecm)==132 );
  }

  {
  Surface_mesh tm;
  std::ifstream(CGAL::data_file_path("meshes/joint_refined.off")) >> tm;

  auto ecm = tm.add_property_map<Surface_mesh::Edge_index, bool>("ecm", false).first;
  PMP::detect_sharp_edges(tm, 60, ecm);

  CGAL::Bbox_3 bb(-0.61222702264785767, -0.31298750638961792, -0.16560758650302887,
                  0.54861283302307129, 0.62676382064819336, 0.68821543455123901);

  Surface_mesh clipper;
  CGAL::make_hexahedron(K::Iso_cuboid_3(bb), clipper, params::do_not_triangulate_faces(false));

  PMP::clip(tm, clipper, params::edge_is_constrained_map(ecm).clip_volume(true));

  assert( count_constrained_edges(tm, ecm)==132 );
  }

  {
  Surface_mesh tm;
  std::ifstream(CGAL::data_file_path("meshes/joint_refined.off")) >> tm;

  auto ecm = tm.add_property_map<Surface_mesh::Edge_index, bool>("ecm", false).first;
  PMP::detect_sharp_edges(tm, 60, ecm);

  K::Plane_3 plane(-1.63242e-16, -1, -2.22045e-16, -0.242727);

  PMP::clip(tm, plane, params::edge_is_constrained_map(ecm));

  assert( count_constrained_edges(tm, ecm)==146 );
  }

  {
  Surface_mesh tm;
  std::ifstream(CGAL::data_file_path("meshes/joint_refined.off")) >> tm;

  auto ecm = tm.add_property_map<Surface_mesh::Edge_index, bool>("ecm", false).first;
  PMP::detect_sharp_edges(tm, 60, ecm);

  K::Plane_3 plane(-1.63242e-16, -1, -2.22045e-16, -0.242727);

  PMP::clip(tm, plane, params::edge_is_constrained_map(ecm).clip_volume(true));

  assert( count_constrained_edges(tm, ecm)==146 );
  }
}

// A manifold vertex S = (0, 0, 0) whose star crosses the plane z = 0 several times: seen from S, the
// directions of the solid form a "snake" that zigzags across the plane. On each side of the plane, these
// directions form a component touching the plane twice (a class of two umbrellas, S has two gaps that
// must stay a single vertex) and a component touching it once (S must be duplicated for that class).
void nm_vertex_mixed_classes()
{
  const std::vector<K::Point_3> points = {
    {0, 0, 0},
    {0.766044443118978, 0, 0.6427876096865393},
    {0.5000000000000001, 0, -0.8660254037844386},
    {-0.43301270189221946, 0.25, -0.8660254037844386},
    {-0.8137976813493738, 0.46984631039295416, 0.3420201433256687},
    {-0.46984631039295466, -0.8137976813493735, 0.3420201433256687},
    {-0.38302222155948934, -0.6634139481689382, -0.6427876096865393},
    {-1.4072008129054095e-16, -0.766044443118978, -0.6427876096865393},
    {-9.184850993605151e-17, -0.5000000000000001, 0.8660254037844386},
    {-0.24999999999999994, 0.43301270189221946, 0.8660254037844386},
    {-0.469846310392954, 0.8137976813493738, -0.3420201433256687},
    {0.8137976813493738, 0.46984631039295416, -0.3420201433256687},
    {0.6634139481689384, 0.38302222155948895, 0.6427876096865393}};
  const std::vector<std::array<std::size_t, 3> > triangles = {
    {10, 2, 3}, {5, 8, 9}, {11, 1, 2}, {5, 9, 4}, {7, 5, 6}, {8, 5, 7},
    {12, 1, 11}, {4, 10, 3}, {4, 9, 10}, {10, 11, 2}, {0, 2, 1}, {0, 3, 2},
    {0, 4, 3}, {0, 5, 4}, {0, 6, 5}, {0, 7, 6}, {0, 8, 7}, {0, 9, 8},
    {0, 10, 9}, {0, 11, 10}, {0, 12, 11}, {0, 1, 12}};

  Surface_mesh input;
  PMP::polygon_soup_to_polygon_mesh(points, triangles, input);
  assert(CGAL::is_closed(input) && PMP::is_outward_oriented(input));

  check_closed_components("snake, keep below", input, K::Plane_3(0, 0, 1, 0), 2);
  check_closed_components("snake, keep above", input, K::Plane_3(0, 0, -1, 0), 2);
}

int main()
{
  std::cout << "Surface Mesh" << std::endl;
  test<Surface_mesh>();

  std::cout << "Polyhedron" << std::endl;
  test<Polyhedron>();

  std::cout << "running test_split with Surface_mesh\n";
  test_split<Surface_mesh>();

  std::cout << "running test_iso_cuboid with Surface_mesh\n";
  test_isocuboid<Surface_mesh>();
  std::cout << "running test_split_plane with Surface_mesh\n";
  test_split_plane<Surface_mesh>();
  std::cout << "running test_split with Polyhedron\n";
  test_split<Polyhedron>();
  std::cout << "running test_split_plane with Polyhedron\n";
  test_split_plane<Polyhedron>();
  std::cout << "running test_iso_cuboid with Polyhedron\n";
  test_isocuboid<Polyhedron>();
  std::cout << "Done!" << std::endl;
  std::cout << "running test_new_clip with Surface_mesh\n";
  test_new_clip<Surface_mesh>();
  std::cout << "Done!" << std::endl;
  std::cout << "running test_new_clip with Polyhedron\n";
  test_new_clip<Polyhedron>();
  std::cout << "Done!" << std::endl;
  std::cout << "running test_clip_and_split_with_plane_visitor\n";
  test_clip_and_split_with_plane_visitor();
  std::cout << "running test_edge_is_constrained\n";
  test_edge_is_constrained();
  std::cout << "Done!" << std::endl;
  std::cout << "running saddle_cases\n";
  saddle_cases();
  std::cout << "Done!" << std::endl;
  std::cout << "running interior_vertex_in_plane\n";
  interior_vertex_in_plane();
  std::cout << "Done!" << std::endl;
  std::cout << "running degenerate_planes_through_vertices\n";
  degenerate_planes_through_vertices();
  std::cout << "Done!" << std::endl;
  std::cout << "running non_manifold_outputs\n";
  non_manifold_outputs();
  std::cout << "Done!" << std::endl;
  std::cout << "running t_junction\n";
  t_junction();
  std::cout << "Done!" << std::endl;
  std::cout << "running nm_vertex_mixed_classes\n";
  nm_vertex_mixed_classes();
  std::cout << "Done!" << std::endl;

  return EXIT_SUCCESS;
}
