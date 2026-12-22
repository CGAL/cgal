// #define CGAL_PMP_LOCATE_DEBUG

#include <CGAL/Installation/internal/disable_deprecation_warnings_and_errors.h>

#include <CGAL/Polygon_mesh_processing/locate.h>

// Graphs
#include <CGAL/Polyhedron_3.h>
#include <CGAL/IO/Polyhedron_iostream.h>
#include <CGAL/Surface_mesh.h>
#include <CGAL/boost/graph/graph_traits_Regular_triangulation_2.h>
#include <CGAL/boost/graph/properties_Regular_triangulation_2.h>

#include <CGAL/Exact_predicates_inexact_constructions_kernel.h>
#include <CGAL/Exact_predicates_exact_constructions_kernel.h>
#include <CGAL/Simple_cartesian.h>

#include <CGAL/AABB_tree.h>
#include <CGAL/AABB_face_graph_triangle_primitive.h>
#include <CGAL/Bbox_3.h>
#include <CGAL/boost/graph/io.h>
#include <CGAL/boost/graph/named_params_helper.h>
#include <CGAL/boost/graph/generators.h>
#include <CGAL/boost/graph/helpers.h>
#include <CGAL/Dimension.h>
#include <CGAL/Kernel_traits.h>
#include <CGAL/Origin.h>
#include <CGAL/property_map.h>
#include <CGAL/Random.h>

#include <boost/graph/graph_traits.hpp>
#include <boost/graph/properties.hpp>

#include <optional>
#include <fstream>
#include <iostream>
#include <limits>
#include <map>
#include <set>
#include <type_traits>
#include <utility>
#include <vector>

namespace PMP = CGAL::Polygon_mesh_processing;

typedef CGAL::Exact_predicates_inexact_constructions_kernel    EPICK;

typedef CGAL::Simple_cartesian<typename CGAL::internal::Exact_field_selector<double>::Type> Exact_kernel;

// whether the computations below are exact, in which case results can be checked exactly
template <typename K>
constexpr bool has_exact_constructions()
{
  return CGAL::Algebraic_structure_traits<typename K::FT>::Is_exact::value;
}

template<typename AABB_tree>
typename CGAL::Kernel_traits<typename AABB_tree::AABB_traits::Point_3>::type::Ray_2
random_2D_ray(const AABB_tree& aabb_tree, CGAL::Random& rnd)
{
  typedef typename AABB_tree::AABB_traits::Point_3           Point_3;
  typedef typename CGAL::Kernel_traits<Point_3>::type        Kernel;
  typedef typename Kernel::FT                                FT;
  typedef typename Kernel::Point_2                           Point_2;
  typedef typename Kernel::Ray_2                             Ray_2;

  const CGAL::Bbox_3& bbox = aabb_tree.bbox();

  FT px = (bbox.xmin() == bbox.xmax()) ? bbox.xmin() : rnd.get_double(bbox.xmin(), bbox.xmax());
  FT py = (bbox.ymin() == bbox.ymax()) ? bbox.ymin() : rnd.get_double(bbox.ymin(), bbox.ymax());

  FT qx = (bbox.xmin() == bbox.xmax()) ? bbox.xmin() : rnd.get_double(bbox.xmin(), bbox.xmax());
  FT qy = (bbox.ymin() == bbox.ymax()) ? bbox.ymin() : rnd.get_double(bbox.ymin(), bbox.ymax());

  return Ray_2(Point_2(px, py), Point_2(qx, qy));
}

template<typename AABB_tree>
typename CGAL::Kernel_traits<typename AABB_tree::AABB_traits::Point_3>::type::Ray_3
random_3D_ray(const AABB_tree& aabb_tree, CGAL::Random& rnd)
{
  typedef typename AABB_tree::AABB_traits::Point_3           Point_3;
  typedef typename CGAL::Kernel_traits<Point_3>::type        Kernel;
  typedef typename Kernel::FT                                FT;
  typedef typename Kernel::Ray_3                             Ray_3;

  const CGAL::Bbox_3& bbox = aabb_tree.bbox();

  FT px = (bbox.xmin() == bbox.xmax()) ? bbox.xmin() : rnd.get_double(bbox.xmin(), bbox.xmax());
  FT py = (bbox.ymin() == bbox.ymax()) ? bbox.ymin() : rnd.get_double(bbox.ymin(), bbox.ymax());
  FT pz = (bbox.zmin() == bbox.zmax()) ? bbox.zmin() : rnd.get_double(bbox.zmin(), bbox.zmax());

  FT qx = (bbox.xmin() == bbox.xmax()) ? bbox.xmin() : rnd.get_double(bbox.xmin(), bbox.xmax());
  FT qy = (bbox.ymin() == bbox.ymax()) ? bbox.ymin() : rnd.get_double(bbox.ymin(), bbox.ymax());
  FT qz = (bbox.zmin() == bbox.zmax()) ? bbox.zmin() : rnd.get_double(bbox.zmin(), bbox.zmax());

  return Ray_3(Point_3(px, py, pz), Point_3(qx, qy, qz));
}

template<typename FT>
bool is_equal(const FT& a, const FT& b)
{
  if(std::is_floating_point<FT>::value)
    return (CGAL::abs(a - b) <= 1e-7); // numeric_limits' epsilon is too restrictive...
  else
    return (a == b);
}

template <typename K, typename Point>
void check_degenerate_barycentric_coordinates(const Point& p, const Point& q, const Point& r,
                                             const Point& query,
                                             const typename PMP::Barycentric_coordinates<typename K::FT>& expected)
{
  typedef typename K::FT                                                     FT;
  typedef typename PMP::Barycentric_coordinates<FT>                          Barycentric_coordinates;

  const Barycentric_coordinates coordinates = PMP::barycentric_coordinates(p, q, r, query, K());
  assert(is_equal(coordinates[0], expected[0]));
  assert(is_equal(coordinates[1], expected[1]));
  assert(is_equal(coordinates[2], expected[2]));
}

template <typename K, typename Point>
void test_degenerate_barycentric_coordinates_P()
{
  typedef typename K::FT FT;

  // abusing '1' being a z coordinate for 3D points, and the homogeneous coordinate in 2D
  const Point points[3] = { Point(0, 0, 1), Point(2, 0, 1), Point(1, 0, 1) };
  const Point query(0.5, 0, 1);
  const FT expected[3] = { FT(0.75), FT(0.25), FT(0) };

  for(int i=0; i<3; ++i) {
    for(int j=0; j<3; ++j) {
      for(int k=0; k<3; ++k) {
        if(i == j || i == k || j == k)
          continue;
        check_degenerate_barycentric_coordinates<K>(points[i], points[j], points[k], query,
                                                    CGAL::make_array(expected[i], expected[j], expected[k]));
      }
    }
  }

  // collinear, outside of longest segment
  check_degenerate_barycentric_coordinates<K>(points[0], points[1], points[2], Point(3, 0, 1),
                                              CGAL::make_array(FT(-0.5), FT(1.5), FT(0)));

  // collinear with twice the same points
  check_degenerate_barycentric_coordinates<K>(Point(0, 0, 1), Point(0, 0, 1), Point(2, 0, 1), query,
                                              CGAL::make_array(FT(0.75), FT(0), FT(0.25)));
  check_degenerate_barycentric_coordinates<K>(Point(0, 0, 1), Point(2, 0, 1), Point(0, 0, 1), query,
                                              CGAL::make_array(FT(0.75), FT(0.25), FT(0)));
  check_degenerate_barycentric_coordinates<K>(Point(0, 0, 1), Point(2, 0, 1), Point(2, 0, 1), query,
                                              CGAL::make_array(FT(0.75), FT(0.25), FT(0)));

  // all equal
  check_degenerate_barycentric_coordinates<K>(Point(3, 0, 1), Point(3, 0, 1), Point(3, 0, 1), Point(3, 0, 1),
                                              CGAL::make_array(FT(1), FT(0), FT(0)));

  // collinear on the line y=x
  CGAL::Random rnd(0);
  for(int i=0; i<1000; ++i)
  {
    const double a = rnd.get_double(-10, 10), b = rnd.get_double(-10, 10),
                 c = rnd.get_double(-10, 10), d = rnd.get_double(-10, 10);
    const Point p(a, a, 1), q(b, b, 1), r(c, c, 1), query(d, d, 1);
    assert(CGAL::collinear(p, q, r));

    const PMP::Barycentric_coordinates<FT> coords = PMP::barycentric_coordinates(p, q, r, query, K());

    // the coordinate of the point that is not an extremity of the longest segment is exactly 0
    assert(coords[0] == FT(0) || coords[1] == FT(0) || coords[2] == FT(0));
    assert(is_equal<FT>(coords[0] + coords[1] + coords[2], FT(1)));
    assert(is_equal<FT>(coords[0] * FT(a) + coords[1] * FT(b) + coords[2] * FT(c), FT(d)));
  }
}

template <typename K>
void test_degenerate_barycentric_coordinates()
{
  std::cout << "  test degenerate barycentric coordinates..." << std::endl;
  test_degenerate_barycentric_coordinates_P<K, typename K::Point_2>();
  test_degenerate_barycentric_coordinates_P<K, typename K::Point_3>();
}

template<typename K, typename G>
void test_snappers(const G& g)
{
  std::cout << "  test snappers..." << std::endl;

  typedef typename K::FT                                              FT;

  PMP::Barycentric_coordinates<FT> coords = CGAL::make_array(FT(1e-6), FT(0.9999999999999999999), FT(1e-7));
  PMP::Face_location<G, FT> loc = std::make_pair(*(faces(g).first), coords);

  // ---------------------------------------------------------------------------
  PMP::internal::snap_coordinates_to_border<FT>(coords); // uses numeric_limits' epsilon()
  assert(coords[0] == FT(1e-6) && coords[1] == FT(1) && coords[2] == FT(1e-7));

  PMP::internal::snap_coordinates_to_border(coords, FT(1e-5));
  assert(coords[0] == FT(0) && coords[1] == FT(1) && coords[2] == FT(0));

  // ---------------------------------------------------------------------------
  PMP::internal::snap_location_to_border<FT>(loc, g); // uses numeric_limits' epsilon()
  assert(!PMP::is_on_face_border(loc, g));

  PMP::internal::snap_location_to_border(loc, g, FT(1e-7));
  assert(PMP::is_on_face_border(loc, g));
}

template <typename K, int>
struct Point_to_bare_point
{
  typedef typename K::Point_2 type;
};

template <typename K>
struct Point_to_bare_point<K, 3>
{
  typedef typename K::Point_3 type;
};

template<typename K, typename G, typename VPM>
void test_constructions(const G& g,
                        const VPM vpm,
                        CGAL::Random& rnd)
{
  std::cout << "  test constructions..." << std::endl;

  typedef typename boost::graph_traits<G>::vertex_descriptor                 vertex_descriptor;
  typedef typename boost::graph_traits<G>::halfedge_descriptor               halfedge_descriptor;
  typedef typename boost::graph_traits<G>::face_descriptor                   face_descriptor;
  typedef typename PMP::descriptor_variant<G>                                descriptor_variant;

  typedef typename boost::property_traits<VPM>::value_type                        Point;
  typedef typename boost::property_traits<VPM>::reference                         Point_reference;
  typedef typename K::FT                                                          FT;
  typedef typename Point_to_bare_point<K, Point::Ambient_dimension::value>::type  Bare_point;

  typedef typename PMP::Barycentric_coordinates<FT>                          Barycentric_coordinates;
  typedef typename PMP::Face_location<G, FT>                                 Face_location;

  face_descriptor f = CGAL::internal::random_face_in_mesh(g, rnd);
  halfedge_descriptor h = halfedge(f, g);
  vertex_descriptor v = source(h, g);

  Point_reference p = get(vpm, v);
  Point_reference q = get(vpm, target(h, g));
  Point_reference r = get(vpm, target(next(h, g), g));

  const Bare_point bp(p);
  const Bare_point bq(q);
  const Bare_point br(r);

  Barycentric_coordinates bar;
  Face_location loc;
  loc.first = f;

  // ---------------------------------------------------------------------------
  bar = PMP::barycentric_coordinates(p, q, r, p, K());
  assert(is_equal(bar[0], FT(1)) && is_equal(bar[1], FT(0)) && is_equal(bar[2], FT(0)));

  bar = PMP::barycentric_coordinates(p, q, r, q, K());
  assert(is_equal(bar[0], FT(0)) && is_equal(bar[1], FT(1)) && is_equal(bar[2], FT(0)));

  bar = PMP::barycentric_coordinates(p, q, r, r, K());
  assert(is_equal(bar[0], FT(0)) && is_equal(bar[1], FT(0)) && is_equal(bar[2], FT(1)));

  Point mp = Point(CGAL::midpoint(bp, bq));
  bar = PMP::barycentric_coordinates(p, q, r, mp);
  assert(is_equal(bar[0], FT(0.5)) && is_equal(bar[1], FT(0.5)) && is_equal(bar[2], FT(0)));

  int n = 100;
  while(n --> 0) // :)
  {
    const FT a = rnd.get_double(-1., 1.);
    const FT b = rnd.get_double(-1., 1.);
    const FT c = 1. - a - b;

    // Point to location and inversely
    Bare_point barycentric_pt = CGAL::barycenter(bp, a, bq, b, br, c);
    bar = PMP::barycentric_coordinates(p, q, r, Point(barycentric_pt));
    assert(is_equal(bar[0], a) && is_equal(bar[1], b) && is_equal(bar[2], c));

    loc.second = bar;
    const Bare_point barycentric_pt_2 =
      Bare_point(PMP::construct_point(loc, g,
                                      CGAL::parameters::vertex_point_map(vpm)
                                                       .geom_traits(K())));

    const FT sq_dist = CGAL::squared_distance(barycentric_pt, barycentric_pt_2);
    assert(is_equal(sq_dist, FT(0)));
  }

  // ---------------------------------------------------------------------------
  loc = std::make_pair(f, CGAL::make_array(FT(0.3), FT(0.4), FT(0.3)));
  descriptor_variant dv = PMP::get_descriptor_from_location(loc, g);
  const face_descriptor* fd = std::get_if<face_descriptor>(&dv);
  assert(fd);
  assert(PMP::is_in_face(loc.second));
  assert(PMP::is_in_face(loc, g));

  loc = std::make_pair(f, CGAL::make_array(FT(0.5), FT(0.5), FT(0)));
  dv = PMP::get_descriptor_from_location(loc, g);
  const halfedge_descriptor* hd = std::get_if<halfedge_descriptor>(&dv);
  assert(hd);
  assert(PMP::is_on_halfedge(loc.second));
  assert(PMP::is_on_halfedge(loc, g));

  loc = std::make_pair(f, CGAL::make_array(FT(1), FT(0), FT(0)));
  assert(PMP::is_on_vertex(loc, source(halfedge(f, g), g), g));
  assert(PMP::is_on_vertex(loc.second));
  assert(PMP::is_on_vertex(loc, g));

  dv = PMP::get_descriptor_from_location(loc, g);
  if(const vertex_descriptor* v = std::get_if<vertex_descriptor>(&dv)) { } else { assert(false); }

  // ---------------------------------------------------------------------------
  // just to check the API
  PMP::construct_point(loc, g);
  PMP::construct_point(loc, g, CGAL::parameters::default_values());
}

template<typename K, typename G>
void test_random_entities(const G& g, CGAL::Random& rnd)
{
  std::cout << "  test random entities..." << std::endl;

  typedef typename boost::graph_traits<G>::halfedge_descriptor               halfedge_descriptor;
  typedef typename boost::graph_traits<G>::face_descriptor                   face_descriptor;

  typedef typename K::FT                                                     FT;
  typedef typename PMP::Face_location<G, FT>                                 Face_location;

  // ---------------------------------------------------------------------------
  Face_location loc;

  halfedge_descriptor h = CGAL::internal::random_halfedge_in_mesh(g, rnd);
  if(is_border(h, g))
    h = opposite(h, g);
  face_descriptor f = CGAL::internal::random_face_in_mesh(g, rnd);

  int nn = 100;
  while(nn --> 0) // the infamous 'go to zero' operator
  {
    loc = PMP::random_location_on_mesh<FT>(g, rnd);
    assert(loc.first != boost::graph_traits<G>::null_face());
    assert(loc.second[0] >= FT(0) && loc.second[0] <= FT(1) &&
      loc.second[1] >= FT(0) && loc.second[1] <= FT(1) &&
      loc.second[2] >= FT(0) && loc.second[2] <= FT(1));

    loc = PMP::random_location_on_face<FT>(f, g, rnd);
    assert(loc.first == f);
    assert(loc.second[0] >= FT(0) && loc.second[0] <= FT(1) &&
      loc.second[1] >= FT(0) && loc.second[1] <= FT(1) &&
      loc.second[2] >= FT(0) && loc.second[2] <= FT(1));

    loc = PMP::random_location_on_halfedge<FT>(h, g, rnd);
    assert(loc.first == face(h, g));
    assert(loc.second[0] >= FT(0) && loc.second[0] <= FT(1) &&
      loc.second[1] >= FT(0) && loc.second[1] <= FT(1) &&
      loc.second[2] >= FT(0) && loc.second[2] <= FT(1));
    int h_id = CGAL::halfedge_index_in_face(h, g);

    assert(loc.second[(h_id + 2) % 3] == FT(0));
  }
}

template<typename K, typename G>
void test_helpers(const G& g, CGAL::Random& rnd)
{
  std::cout << "  test helpers..." << std::endl;

  typedef typename boost::graph_traits<G>::vertex_descriptor                 vertex_descriptor;
  typedef typename boost::graph_traits<G>::halfedge_descriptor               halfedge_descriptor;
  typedef typename boost::graph_traits<G>::face_descriptor                   face_descriptor;

  typedef typename K::FT                                                     FT;
  typedef typename PMP::Face_location<G, FT>                                 Face_location;

  face_descriptor f = CGAL::internal::random_face_in_mesh(g, rnd);
  halfedge_descriptor h = halfedge(f, g);
  vertex_descriptor v = source(h, g);

  // ---------------------------------------------------------------------------
  // Local index
  int pos = CGAL::vertex_index_in_face(v, f, g);
  assert(pos == 0);
  pos = CGAL::vertex_index_in_face(target(h, g), f, g);
  assert(pos == 1);
  pos = CGAL::vertex_index_in_face(target(next(h, g), g), f, g);
  assert(pos == 2);

  pos = CGAL::halfedge_index_in_face(h, g);
  assert(pos == 0);
  pos = CGAL::halfedge_index_in_face(next(h, g), g);
  assert(pos == 1);
  pos = CGAL::halfedge_index_in_face(prev(h, g), g);
  assert(pos == 2);

  // ---------------------------------------------------------------------------
  // Incident faces
  Face_location loc = PMP::random_location_on_face<FT>(f, g, rnd);
  std::set<face_descriptor> s;
  PMP::internal::incident_faces(loc, g, std::inserter(s, s.begin()));
  assert(PMP::is_on_face_border(loc, g) || s.size() == 1);

  loc = PMP::random_location_on_halfedge<FT>(h, g, rnd);
  std::vector<face_descriptor> vec;
  PMP::internal::incident_faces(loc, g, std::back_inserter(vec));
  assert(PMP::is_on_vertex(loc, source(h, g), g) ||
    PMP::is_on_vertex(loc, target(h, g), g) ||
    vec.size() == 2);
}

template<typename K, typename G>
void test_predicates(const G& g, CGAL::Random& rnd)
{
  std::cout << "  test predicates..." << std::endl;

  typedef typename K::FT                                                     FT;

  typedef typename boost::graph_traits<G>::vertex_descriptor                 vertex_descriptor;
  typedef typename boost::graph_traits<G>::halfedge_descriptor               halfedge_descriptor;
  typedef typename boost::graph_traits<G>::face_descriptor                   face_descriptor;

  typedef typename PMP::Face_location<G, FT>                                 Face_location;

  face_descriptor f = CGAL::internal::random_face_in_mesh(g, rnd);
  halfedge_descriptor h = halfedge(f, g);
  vertex_descriptor v = source(h, g);

  // ---------------------------------------------------------------------------
  Face_location loc(f, CGAL::make_array(FT(1), FT(0), FT(0)));
  assert(PMP::is_on_vertex<FT>(loc, v, g));
  loc = Face_location(f, CGAL::make_array(FT(0), FT(1), FT(0)));
  assert(PMP::is_on_vertex<FT>(loc, target(h, g), g));
  loc = Face_location(f, CGAL::make_array(FT(0), FT(0), FT(1)));
  assert(PMP::is_on_vertex<FT>(loc, target(next(h, g), g), g));
  loc = Face_location(f, CGAL::make_array(FT(-1), FT(1), FT(1)));
  assert(!PMP::is_on_vertex<FT>(loc, target(next(h, g), g), g));

  // ---------------------------------------------------------------------------
  loc = Face_location(f, CGAL::make_array(FT(0.5), FT(0.5), FT(0)));
  assert(PMP::is_on_halfedge<FT>(loc, h, g));
  loc = Face_location(f, CGAL::make_array(FT(0), FT(0.5), FT(0.5)));
  assert(PMP::is_on_halfedge<FT>(loc, next(h, g), g));
  loc = Face_location(f, CGAL::make_array(FT(-0.5), FT(1.5), FT(0)));
  assert(!PMP::is_on_halfedge<FT>(loc, h, g));
  loc = Face_location(f, CGAL::make_array(FT(0.1), FT(-0.6), FT(1.5)));
  assert(!PMP::is_on_halfedge<FT>(loc, h, g));

  // ---------------------------------------------------------------------------
  loc = Face_location(f, CGAL::make_array(FT(0.3), FT(0.3), FT(0.4)));
  assert(PMP::is_in_face<FT>(loc, g));
  loc = Face_location(f, CGAL::make_array(FT(0), FT(0), FT(1)));
  assert(PMP::is_in_face<FT>(loc, g));
  loc = Face_location(f, CGAL::make_array(FT(0), FT(2), FT(-1)));
  assert(!PMP::is_in_face<FT>(loc, g));

  // ---------------------------------------------------------------------------
  loc = Face_location(f, CGAL::make_array(FT(0.3), FT(0.3), FT(0.4)));
  assert(!PMP::is_on_face_border<FT>(loc, g));
  loc = Face_location(f, CGAL::make_array(FT(0), FT(0.6), FT(0.4)));
  assert(PMP::is_on_face_border<FT>(loc, g));
  loc = Face_location(f, CGAL::make_array(FT(0), FT(0), FT(1)));
  assert(PMP::is_on_face_border<FT>(loc, g));
  loc = Face_location(f, CGAL::make_array(FT(-0.2), FT(0), FT(1.2)));
  assert(!PMP::is_on_face_border(loc, g));

  // ---------------------------------------------------------------------------
  // overloads taking only barycentric coordinates, or a location without a specific simplex
  assert(PMP::is_on_vertex(CGAL::make_array(FT(1), FT(0), FT(0))));
  assert(!PMP::is_on_vertex(CGAL::make_array(FT(0.5), FT(0.5), FT(0))));
  assert(!PMP::is_on_vertex(CGAL::make_array(FT(1), FT(0.5), FT(-0.5))));

  assert(PMP::is_on_halfedge(CGAL::make_array(FT(0.5), FT(0.5), FT(0))));
  assert(PMP::is_on_halfedge(CGAL::make_array(FT(0), FT(0), FT(1))));
  assert(!PMP::is_on_halfedge(CGAL::make_array(FT(0.3), FT(0.3), FT(0.4))));
  assert(!PMP::is_on_halfedge(CGAL::make_array(FT(0), FT(2), FT(-1))));

  assert(PMP::is_in_face(CGAL::make_array(FT(0.3), FT(0.3), FT(0.4))));
  assert(!PMP::is_in_face(CGAL::make_array(FT(0), FT(2), FT(-1))));

  const FT bars[][3] = { { FT(1), FT(0), FT(0) },
                         { FT(0.5), FT(0.5), FT(0) },
                         { FT(0.3), FT(0.3), FT(0.4) },
                         { FT(1), FT(0.5), FT(-0.5) },
                         { FT(0), FT(2), FT(-1) },
                         { FT(-0.2), FT(0), FT(1.2) } };

  for(const auto& bar : bars)
  {
    loc = Face_location(f, CGAL::make_array(bar[0], bar[1], bar[2]));

    assert(PMP::is_in_face(loc, g) == PMP::is_in_face(loc.second));
    assert(PMP::is_on_vertex(loc, g) == PMP::is_on_vertex(loc.second));
    assert(PMP::is_on_halfedge(loc, g) == PMP::is_on_halfedge(loc.second));
    assert(PMP::is_on_halfedge(loc, g) == PMP::is_on_face_border(loc, g));

    // consistency with the overloads taking a specific simplex
    bool on_some_vertex = false;
    for(vertex_descriptor vd : vertices_around_face(halfedge(f, g), g))
      on_some_vertex = (on_some_vertex || PMP::is_on_vertex(loc, vd, g));
    assert(PMP::is_on_vertex(loc, g) == on_some_vertex);

    bool on_some_halfedge = false;
    for(halfedge_descriptor hd : halfedges_around_face(halfedge(f, g), g))
      on_some_halfedge = (on_some_halfedge || PMP::is_on_halfedge(loc, hd, g));
    assert(PMP::is_on_halfedge(loc, g) == on_some_halfedge);
  }

  // ---------------------------------------------------------------------------
  int max = 1000, counter = 0;
  typename boost::graph_traits<G>::halfedge_iterator hit, hend;
  std::tie(hit, hend) = halfedges(g);
  for(; hit!=hend; ++hit)
  {
    const halfedge_descriptor h = *hit;
    if(face(h, g) == boost::graph_traits<G>::null_face())
      continue;

    const int id_of_h = CGAL::halfedge_index_in_face(h, g);
    const face_descriptor f = face(h, g);
    loc.first = f;

    loc.second[id_of_h] = FT(1);
    loc.second[(id_of_h+1)%3] = FT(0);
    loc.second[(id_of_h+2)%3] = FT(0);
    std::optional<halfedge_descriptor> opt_hd = CGAL::is_border(source(h, g), g);
    assert(PMP::is_on_mesh_border<FT>(loc, g) == (opt_hd != std::nullopt));

    loc.second[id_of_h] = FT(0.5);
    loc.second[(id_of_h+1)%3] = FT(0.5);
    assert(PMP::is_on_mesh_border<FT>(loc, g) == CGAL::is_border(edge(h, g), g));

    // Even if the point does lie on the border of the mesh, 'false' is returned because
    // another face descriptor should be used.
    loc.second[id_of_h] = -0.5;
    loc.second[(id_of_h+1)%3] = 1.5;
    assert(!PMP::is_on_mesh_border<FT>(loc, g));

    if(++counter > max)
      break;
  }
}

template<typename K, typename G, typename VPM>
void test_locate_in_face(const G& g,
                         const VPM vpm,
                         CGAL::Random& rnd)
{
  std::cout << "  test locate_in_face()..." << std::endl;

  typedef typename boost::property_traits<VPM>::reference                    Point_reference;
  typedef typename K::FT                                                     FT;

  typedef typename boost::graph_traits<G>::vertex_descriptor                 vertex_descriptor;
  typedef typename boost::graph_traits<G>::halfedge_descriptor               halfedge_descriptor;
  typedef typename boost::graph_traits<G>::face_descriptor                   face_descriptor;

  typedef typename PMP::Face_location<G, FT>                                 Face_location;

  const face_descriptor f = CGAL::internal::random_face_in_mesh(g, rnd);
  const halfedge_descriptor h = halfedge(f, g);
  const vertex_descriptor v = target(h, g);

  Face_location loc;
  FT a = 0.1;
  Point_reference p = get(vpm, v);

  loc = PMP::locate_vertex<FT>(v, g);

  assert(is_equal(loc.second[CGAL::vertex_index_in_face(v, loc.first, g)], FT(1)));
  assert(is_equal(loc.second[(CGAL::vertex_index_in_face(v, loc.first, g) + 1) % 3], FT(0)));
  assert(is_equal(loc.second[(CGAL::vertex_index_in_face(v, loc.first, g) + 2) % 3], FT(0)));

  loc = PMP::locate_vertex<FT>(v, f, g);
  assert(loc.first == f);
  assert(is_equal(loc.second[0], FT(0)) && is_equal(loc.second[1], FT(1)) && is_equal(loc.second[2], FT(0)));

  loc = PMP::locate_on_halfedge<FT>(h, a, g);
  const int h_id = CGAL::halfedge_index_in_face(h, g);
  assert(loc.first == f && is_equal(loc.second[(h_id + 2) % 3], FT(0)));

  loc = PMP::locate_in_face(p, f, g, CGAL::parameters::vertex_point_map(vpm).geom_traits(K()));
  int v_id = CGAL::vertex_index_in_face(v, f, g);
  assert(loc.first == f && is_equal(loc.second[v_id], FT(1)));

  // Internal vertex point pmap
  typedef typename boost::property_map_value<G, CGAL::vertex_point_t>::type     Point;

  Point p2 = get(CGAL::vertex_point, g, v);
  PMP::locate_in_face(p2, f, g);
  assert(loc.first == f && is_equal(loc.second[v_id], FT(1)));

  // ---------------------------------------------------------------------------
  loc.second[0] = FT(0.2);
  loc.second[1] = FT(0.8);
  loc.second[2] = FT(0);

  halfedge_descriptor neigh_hd = opposite(halfedge(f, g), g);
  face_descriptor neigh_f = face(neigh_hd, g);

  // Want to check good correspondence seen from one side and the other. If unfortunately
  // we have selected a border face, can't do anything!
  if(neigh_f != boost::graph_traits<G>::null_face())
  {
    int neigh_hd_id = CGAL::halfedge_index_in_face(neigh_hd, g);
    Face_location neigh_loc;
    neigh_loc.first = neigh_f;
    neigh_loc.second[neigh_hd_id] = FT(0.3);
    neigh_loc.second[(neigh_hd_id+1)%3] = FT(0.7);
    neigh_loc.second[(neigh_hd_id+2)%3] = FT(0);

    PMP::locate_in_adjacent_face(loc, neigh_f, g);
    assert(PMP::locate_in_common_face<FT>(loc, neigh_loc, g));

    if (has_exact_constructions<K>()) {
      assert(PMP::locate_in_common_face<FT>(loc, p, neigh_loc, g, CGAL::parameters::vertex_point_map(vpm).geom_traits(K())));
    }
    assert(PMP::locate_in_common_face<FT>(loc, p, neigh_loc, g, CGAL::parameters::vertex_point_map(vpm).geom_traits(K()), 1e-7));
  }
}

template <typename K, typename VPM,
          int dim = CGAL::Ambient_dimension<typename boost::property_traits<VPM>::value_type>::value>
struct Locate_with_AABB_tree_Tester // 2D case
{
  template <typename G>
  void test(const G& g, const VPM vpm, CGAL::Random& rnd) const
  {
    std::cout << "  test locate_with_AABB_tree (2D)..." << std::endl;

    typedef typename boost::property_traits<VPM>::reference                    Point_reference;

    typedef typename K::FT                                                     FT;
    typedef typename K::Point_2                                                Point_2;
    typedef typename K::Vector_2                                               Vector_2;
    typedef typename K::Ray_2                                                  Ray_2;
    typedef typename K::Ray_3                                                  Ray_3;
    typedef typename K::Point_3                                                Point_3;

    typedef typename boost::graph_traits<G>::vertex_descriptor                 vertex_descriptor;
    typedef typename boost::graph_traits<G>::halfedge_descriptor               halfedge_descriptor;
    typedef typename boost::graph_traits<G>::face_descriptor                   face_descriptor;

    typedef typename PMP::Face_location<G, FT>                                 Face_location;

    face_descriptor f = CGAL::internal::random_face_in_mesh(g, rnd);
    halfedge_descriptor h = halfedge(f, g);
    vertex_descriptor v = target(h, g);

    // ---------------------------------------------------------------------------
    typedef typename boost::property_traits<VPM>::value_type                   Point;
    typedef typename CGAL::Kernel_traits<Point>::Kernel                        PK;
    typedef PMP::internal::Point_to_Point_3<PK>                                Point_to_Point_3;
    typedef PMP::internal::Point_to_Point_3_VPM<G, VPM>                        WrappedVPM;
    typedef CGAL::AABB_face_graph_triangle_primitive<G, WrappedVPM>            AABB_face_graph_primitive;
    typedef CGAL::AABB_traits_3<K, AABB_face_graph_primitive>                  AABB_face_graph_traits;

    static_assert(std::is_same<typename AABB_face_graph_traits::Point_3, Point_3>::value);

    Point_to_Point_3 to_p3;

    CGAL::AABB_tree<AABB_face_graph_traits> tree_a;
    Point_reference p_a = get(vpm, v);
    const Point_3& p3_a = to_p3(p_a);

    CGAL::AABB_tree<AABB_face_graph_traits> tree_b;
    WrappedVPM vpm_b(vpm);
    // ---------------------------------------------------------------------------

    PMP::build_AABB_tree(g, tree_a, CGAL::parameters::vertex_point_map(vpm));
    PMP::build_AABB_tree(g, tree_b, CGAL::parameters::vertex_point_map(vpm_b));
    assert(tree_b.size() == num_faces(g));

    Face_location loc = PMP::locate_with_AABB_tree(p_a, tree_a, g, CGAL::parameters::vertex_point_map(vpm));

    // sanitize otherwise some test platforms fail
    PMP::internal::snap_location_to_border(loc, g, FT(1e-7));
    assert(PMP::is_on_vertex(loc, v, g)); // might fail due to precision issues...
    assert(is_equal(loc.second[CGAL::vertex_index_in_face(v, loc.first, g)], FT(1)));
    assert(is_equal(loc.second[(CGAL::vertex_index_in_face(v, loc.first, g) + 1) % 3], FT(0)));
    assert(is_equal(loc.second[(CGAL::vertex_index_in_face(v, loc.first, g) + 2) % 3], FT(0)));
    assert(is_equal(CGAL::squared_distance(to_p3(
      PMP::construct_point<FT>(loc, g, CGAL::parameters::vertex_point_map(vpm))), p3_a), FT(0)));

    loc = PMP::locate_with_AABB_tree(p_a, tree_a, g, CGAL::parameters::vertex_point_map(vpm));
    assert(is_equal(CGAL::squared_distance(to_p3(
      PMP::construct_point<FT>(loc, g, CGAL::parameters::vertex_point_map(vpm))), p3_a), FT(0)));

    // ---------------------------------------------------------------------------
    loc = PMP::locate(p_a, g, CGAL::parameters::vertex_point_map(vpm));
    assert(is_equal(CGAL::squared_distance(to_p3(
      PMP::construct_point(loc, g, CGAL::parameters::vertex_point_map(vpm))), p3_a), FT(0)));

    if (has_exact_constructions<K>()) {
      assert(PMP::is_in_face(loc, g));
    }

    loc = PMP::locate_with_AABB_tree(CGAL::ORIGIN, tree_b, g, CGAL::parameters::vertex_point_map(vpm_b));
    if (has_exact_constructions<K>()) {
      assert(PMP::is_in_face(loc, g));
    }

    loc = PMP::locate(CGAL::ORIGIN, g, CGAL::parameters::vertex_point_map(vpm_b));
    if (has_exact_constructions<K>()) {
      assert(PMP::is_in_face(loc, g));
    }

    // ---------------------------------------------------------------------------
    Ray_2 r2 = random_2D_ray<CGAL::AABB_tree<AABB_face_graph_traits> >(tree_a, rnd);
    loc = PMP::locate_with_AABB_tree(r2, tree_a, g, CGAL::parameters::vertex_point_map(vpm));
    if(loc.first != boost::graph_traits<G>::null_face() && has_exact_constructions<K>())
      assert(PMP::is_in_face(loc, g));

    Face_location loc_no_tree = PMP::locate(r2, g, CGAL::parameters::vertex_point_map(vpm));
    assert(loc_no_tree.first == loc.first);
    loc_no_tree = PMP::locate(r2, g, CGAL::parameters::vertex_point_map(vpm).snapping_tolerance(1e-7));
    assert(loc_no_tree.first == loc.first);

    Ray_3 r3 = random_3D_ray<CGAL::AABB_tree<AABB_face_graph_traits> >(tree_b, rnd);
    loc = PMP::locate_with_AABB_tree(r3, tree_b, g, CGAL::parameters::vertex_point_map(vpm_b)
                                                                     .geom_traits(K()));

    // ---------------------------------------------------------------------------
    // A ray starting inside a face
    const Point_3 c3 = CGAL::centroid(to_p3(get(vpm, source(h, g))),
                                      to_p3(get(vpm, target(h, g))),
                                      to_p3(get(vpm, target(next(h, g), g))));
    const Point_2 c(c3.x(), c3.y());
    loc = PMP::locate_with_AABB_tree(Ray_2(c, Vector_2(1, 0.123)), tree_a, g, CGAL::parameters::vertex_point_map(vpm));
    assert(loc.first == f);
    assert(is_equal(CGAL::squared_distance(to_p3(PMP::construct_point(loc, g, CGAL::parameters::vertex_point_map(vpm))), c3), FT(0)));

    // A ray starting outside of the mesh
    const CGAL::Bbox_3& bbox = tree_a.bbox();
    const Point_2 outside(bbox.xmin() - 1, bbox.ymin() - 1);
    const Point_3 outside_3(outside.x(), outside.y(), 0);
    loc = PMP::locate(Ray_2(outside, c), g, CGAL::parameters::vertex_point_map(vpm));
    assert(loc.first != boost::graph_traits<G>::null_face());
    const Point_3 entry = to_p3(PMP::construct_point(loc, g, CGAL::parameters::vertex_point_map(vpm)));
    assert(CGAL::squared_distance(outside_3, entry) <= CGAL::squared_distance(outside_3, c3));
    if (has_exact_constructions<K>()) {
      assert(CGAL::collinear(outside_3, c3, entry));
      assert(PMP::is_on_mesh_border(loc, g));
    }
  }
};

template <typename K>
struct My_3D_Point
{
  typedef typename K::FT FT;

  typedef K R; // so that we can use Kernel_traits
  typedef CGAL::Dimension_tag<3>  Ambient_dimension;
  typedef CGAL::Dimension_tag<0>  Feature_dimension;

  My_3D_Point() { }
  My_3D_Point(const CGAL::Origin& /*o*/) : cx(0), cy(0), cz(0) { }
  My_3D_Point(const FT x, const FT y, const FT z) : cx(x), cy(y), cz(z) { }

  FT x() const { return cx; }
  FT y() const { return cy; }
  FT z() const { return cz; }

private:
  FT cx, cy, cz;
};

template <typename K, typename VPM>
struct Locate_with_AABB_tree_Tester<K, VPM, 3> // 3D
{
  template <typename G>
  void test(const G& g, const VPM vpm, CGAL::Random& rnd) const
  {
    std::cout << "  test locate_with_AABB_tree (3D)..." << std::endl;

    typedef typename boost::property_traits<VPM>::reference                    Point_reference;

    typedef typename K::FT                                                     FT;
    typedef typename K::Ray_3                                                  Ray_3;

    typedef typename boost::graph_traits<G>::vertex_descriptor                 vertex_descriptor;
    typedef typename boost::graph_traits<G>::halfedge_descriptor               halfedge_descriptor;
    typedef typename boost::graph_traits<G>::face_descriptor                   face_descriptor;

    typedef typename PMP::Face_location<G, FT>                                 Face_location;

    face_descriptor f = CGAL::internal::random_face_in_mesh(g, rnd);
    halfedge_descriptor h = halfedge(f, g);
    vertex_descriptor v = target(h, g);

    // ---------------------------------------------------------------------------
    typedef CGAL::AABB_face_graph_triangle_primitive<G, VPM>                   AABB_face_graph_primitive;
    typedef CGAL::AABB_traits_3<K, AABB_face_graph_primitive>                  AABB_face_graph_traits;

    typedef typename K::Point_3                            Point_3;
    static_assert(std::is_same<typename AABB_face_graph_traits::Point_3, Point_3>::value);

    CGAL::AABB_tree<AABB_face_graph_traits> tree_a;
    Point_reference p3_a = get(vpm, v);

    // below tests the case where the value type of the VPM is not Kernel::Point_3
    typedef My_3D_Point<K>                                                     Custom_point;
    typedef std::map<vertex_descriptor, Custom_point>                          Custom_map;
    typedef boost::associative_property_map<Custom_map>                        Custom_VPM;
    typedef PMP::internal::Point_to_Point_3_VPM<G, Custom_VPM>                 WrappedVPM;
    typedef CGAL::AABB_face_graph_triangle_primitive<G, WrappedVPM>            AABB_face_graph_primitive_with_WVPM;
    typedef CGAL::AABB_traits_3<K, AABB_face_graph_primitive_with_WVPM>        AABB_face_graph_traits_with_WVPM;

    CGAL::AABB_tree<AABB_face_graph_traits_with_WVPM> tree_b;
    Custom_map custom_map;
    for(vertex_descriptor vd : vertices(g))
    {
      const Point_reference p = get(vpm, vd);
      custom_map[vd] = Custom_point(p.x(), p.y(), p.z());
    }

    Custom_VPM custom_vpm(custom_map);
    WrappedVPM custom_vpm_3D(custom_vpm);
    // ---------------------------------------------------------------------------

    PMP::build_AABB_tree(g, tree_a); // just for the API
    assert(tree_a.size() == num_faces(g));

    PMP::build_AABB_tree(g, tree_a, CGAL::parameters::vertex_point_map(vpm));
    PMP::build_AABB_tree(g, tree_b, CGAL::parameters::vertex_point_map(custom_vpm_3D));
    assert(tree_b.size() == num_faces(g));

    Face_location loc = PMP::locate_with_AABB_tree(p3_a, tree_a, g, CGAL::parameters::vertex_point_map(vpm));
    if (has_exact_constructions<K>()) {
      assert(is_equal(loc.second[CGAL::vertex_index_in_face(v, loc.first, g)], FT(1)));
      assert(is_equal(loc.second[(CGAL::vertex_index_in_face(v, loc.first, g) + 1) % 3], FT(0)));
      assert(is_equal(loc.second[(CGAL::vertex_index_in_face(v, loc.first, g) + 2) % 3], FT(0)));
      assert(is_equal(CGAL::squared_distance(PMP::construct_point(loc, g), p3_a), FT(0)));
    }

    loc = PMP::locate_with_AABB_tree(p3_a, tree_a, g, CGAL::parameters::vertex_point_map(vpm));
    if (has_exact_constructions<K>()) {
      assert(is_equal(CGAL::squared_distance(PMP::construct_point(loc, g), p3_a), FT(0)));
    }

    // ---------------------------------------------------------------------------
    loc = PMP::locate(p3_a, g, CGAL::parameters::snapping_tolerance(1e-7));
    if (has_exact_constructions<K>()) {
      assert(is_equal(CGAL::squared_distance(PMP::construct_point(loc, g), p3_a), FT(0)));
      assert(PMP::is_in_face(loc, g));
#ifndef CGAL_NO_DEPRECATED_CODE
      assert(PMP::is_in_face(loc.second, g));
#endif
    }

    if (std::is_same<typename boost::property_traits<VPM>::value_type, Point_3>::value) {
      vertex_descriptor v0 = source(halfedge(f, g), g);
      const Point_3 p0 = get(vpm, v0);
      vertex_descriptor v1 = target(halfedge(f, g), g);
      const Point_3 p1 = get(vpm, v1);
      vertex_descriptor v2 = target(next(halfedge(f, g), g), g);
      const Point_3 p2 = get(vpm, v2);

      const FT tiny = FT(1e-9);
      const Point_3 near_vertex_query = CGAL::barycenter(p0, FT(1) - tiny, p1, tiny, p2, -tiny);

      auto loc_with_tree = PMP::locate_with_AABB_tree(near_vertex_query, tree_a, g,
                             CGAL::parameters::vertex_point_map(vpm).snapping_tolerance(1e-7));
      auto loc_without_tree = PMP::locate(near_vertex_query, g,
                                CGAL::parameters::vertex_point_map(vpm).snapping_tolerance(1e-7));

      assert(PMP::is_on_face_border(loc_with_tree, g));
      assert(PMP::is_on_face_border(loc_without_tree, g));

      // no snapping by default
      loc_with_tree = PMP::locate_with_AABB_tree(near_vertex_query, tree_a, g, CGAL::parameters::vertex_point_map(vpm));
      assert(!PMP::is_on_vertex(loc_with_tree, v0, g));

      loc_with_tree = PMP::locate_with_AABB_tree(near_vertex_query, tree_a, g,
                                                 CGAL::parameters::vertex_point_map(vpm).snapping_tolerance(1e-7));
      assert(PMP::is_on_vertex(loc_with_tree, v0, g));
      assert(PMP::is_on_vertex(loc_with_tree, g));
    }

    loc = PMP::locate_with_AABB_tree(CGAL::ORIGIN, tree_b, g, CGAL::parameters::vertex_point_map(custom_vpm_3D));
    if (has_exact_constructions<K>()) {
      assert(PMP::is_in_face(loc, g));
    }

    // Doesn't necessarily have to wrap with a P_to_P3: it can be done automatically internally
    loc = PMP::locate(CGAL::ORIGIN, g, CGAL::parameters::vertex_point_map(custom_vpm));
    if (has_exact_constructions<K>()) {
      assert(PMP::is_in_face(loc, g));
    }

    // ---------------------------------------------------------------------------
    Ray_3 r3 = random_3D_ray<CGAL::AABB_tree<AABB_face_graph_traits_with_WVPM> >(tree_b, rnd);
    loc = PMP::locate_with_AABB_tree(r3, tree_b, g, CGAL::parameters::vertex_point_map(custom_vpm_3D));
  }
};


// The intersection of a ray and a face is a segment if they are coplanar: always the case for a mesh
// with 2D points, and for a ray that is in the plane of a face for a mesh with 3D points
template <typename K, typename Point>
void test_rays_on_unit_square()
{
  typedef typename K::FT                                                          FT;
  typedef CGAL::Surface_mesh<Point>                                               Mesh;
  typedef typename boost::property_map<Mesh, CGAL::vertex_point_t>::const_type    VPM;
  typedef typename PMP::internal::Location_traits<Mesh>::Ray                      Ray;

  typedef PMP::internal::Point_to_Point_3_VPM<Mesh, VPM>                          WrappedVPM;
  typedef CGAL::AABB_face_graph_triangle_primitive<Mesh, WrappedVPM>              AABB_face_graph_primitive;
  typedef CGAL::AABB_traits_3<K, AABB_face_graph_primitive>                       AABB_face_graph_traits;

  static constexpr bool is_3D = (CGAL::Ambient_dimension<Point>::value == 3);

  auto make_point = [](const FT x, const FT y) {
    if constexpr(is_3D)
      return Point(x, y, 0);
    else
      return Point(x, y);
  };

  Mesh m;
  const auto a = m.add_vertex(make_point(0, 0)),
             b = m.add_vertex(make_point(1, 0)),
             c = m.add_vertex(make_point(1, 1)),
             d = m.add_vertex(make_point(0, 1));
  m.add_face(a, b, c);
  m.add_face(a, c, d);

  CGAL::AABB_tree<AABB_face_graph_traits> tree;
  PMP::build_AABB_tree(m, tree);

  // enters through the edge [d, a]
  auto loc = PMP::locate_with_AABB_tree(Ray(make_point(-1, 0.25), make_point(2, 0.25)), tree, m);
  assert(loc.first != Mesh::null_face());
  assert(is_equal(CGAL::squared_distance(PMP::construct_point(loc, m), make_point(0, 0.25)), FT(0)));

  // starts on the boundary of the mesh
  loc = PMP::locate(Ray(make_point(0.25, 0.), make_point(2, 0.)), m);
  assert(loc.first != Mesh::null_face());
  assert(is_equal(CGAL::squared_distance(PMP::construct_point(loc, m), make_point(0.25, 0.)), FT(0)));

  // starts inside of the mesh
  loc = PMP::locate(Ray(make_point(0.25, 0.5), make_point(2, 0.5)), m);
  assert(loc.first != Mesh::null_face());
  assert(is_equal(CGAL::squared_distance(PMP::construct_point(loc, m), make_point(0.25, 0.5)), FT(0)));

  // goes through the vertex `c`: the nearest point to the source is `c`
  loc = PMP::locate(Ray(make_point(2, 2), make_point(-1, -1)), m);
  assert(loc.first != Mesh::null_face());
  assert(is_equal(CGAL::squared_distance(PMP::construct_point(loc, m), make_point(1, 1)), FT(0)));

  // misses the mesh
  loc = PMP::locate(Ray(make_point(-1, 2), make_point(2, 2)), m);
  assert(loc.first == Mesh::null_face());

  if constexpr(is_3D)
  {
    // not coplanar
    loc = PMP::locate(Ray(Point(0.5, 0.25, 1), Point(0.5, 0.25, -1)), m);
    assert(is_equal(CGAL::squared_distance(PMP::construct_point(loc, m), make_point(0.5, 0.25)), FT(0)));
  }
}

template <typename K>
void test_rays_on_unit_square()
{
  std::cout << "  test rays on a unit square..." << std::endl;
  test_rays_on_unit_square<K, typename K::Point_2>();
  test_rays_on_unit_square<K, typename K::Point_3>();
}

// The vertex point map provides points of another kernel than the internal points of the mesh
template <typename Mesh_kernel, typename K>
void test_vertex_point_map_of_another_kernel()
{
  std::cout << "test a vertex point map of another kernel..." << std::endl;

  typedef typename K::FT                                                          FT;
  typedef typename K::Point_2                                                     Point_2;
  typedef typename K::Point_3                                                     Point_3;
  typedef typename K::Vector_2                                                    Vector_2;
  typedef typename K::Vector_3                                                    Vector_3;

  typedef CGAL::Surface_mesh<typename Mesh_kernel::Point_3>                       Mesh;
  typedef typename boost::graph_traits<Mesh>::vertex_descriptor                   vertex_descriptor;
  typedef typename Mesh::template Property_map<vertex_descriptor, Point_3>        VPM_3;
  typedef typename Mesh::template Property_map<vertex_descriptor, Point_2>        VPM_2;

  Mesh m;
  const vertex_descriptor a = m.add_vertex(typename Mesh_kernel::Point_3(0, 0, 0)),
                          b = m.add_vertex(typename Mesh_kernel::Point_3(1, 0, 0)),
                          c = m.add_vertex(typename Mesh_kernel::Point_3(1, 1, 0)),
                          d = m.add_vertex(typename Mesh_kernel::Point_3(0, 1, 0));
  m.add_face(a, b, c);
  m.add_face(a, c, d);

  VPM_3 vpm_3 = m.template add_property_map<vertex_descriptor, Point_3>("v:K_point_3").first;
  VPM_2 vpm_2 = m.template add_property_map<vertex_descriptor, Point_2>("v:K_point_2").first;
  for(vertex_descriptor v : vertices(m))
  {
    const auto& p = m.point(v);
    put(vpm_3, v, Point_3(p.x(), p.y(), p.z()));
    put(vpm_2, v, Point_2(p.x(), p.y()));
  }

  // 3D points
  {
    const auto np = CGAL::parameters::vertex_point_map(vpm_3);
    const Point_3 query(0.25, 0.5, 0), entry(0, 0.25, 0);
    const typename K::Ray_3 ray(Point_3(-1, 0.25, 0), Vector_3(1, 0, 0));

    CGAL::AABB_tree<CGAL::AABB_traits_3<K, CGAL::AABB_face_graph_triangle_primitive<Mesh, VPM_3> > > tree;
    PMP::build_AABB_tree(m, tree, np);

    auto loc = PMP::locate(query, m, np);
    assert(is_equal(CGAL::squared_distance(PMP::construct_point(loc, m, np), query), FT(0)));
    loc = PMP::locate_in_face(query, loc.first, m, np);
    assert(is_equal(CGAL::squared_distance(PMP::construct_point(loc, m, np), query), FT(0)));
    loc = PMP::locate_with_AABB_tree(query, tree, m, np);
    assert(is_equal(CGAL::squared_distance(PMP::construct_point(loc, m, np), query), FT(0)));

    loc = PMP::locate(ray, m, np);
    assert(is_equal(CGAL::squared_distance(PMP::construct_point(loc, m, np), entry), FT(0)));
    loc = PMP::locate_with_AABB_tree(ray, tree, m, np);
    assert(is_equal(CGAL::squared_distance(PMP::construct_point(loc, m, np), entry), FT(0)));
  }

  // 2D points
  {
    const auto np = CGAL::parameters::vertex_point_map(vpm_2);
    const Point_2 query(0.25, 0.5), entry(0, 0.25);
    const typename K::Ray_2 ray(Point_2(-1, 0.25), Vector_2(1, 0));

    typedef PMP::internal::Point_to_Point_3_VPM<Mesh, VPM_2>                      WrappedVPM;
    CGAL::AABB_tree<CGAL::AABB_traits_3<K, CGAL::AABB_face_graph_triangle_primitive<Mesh, WrappedVPM> > > tree;
    PMP::build_AABB_tree(m, tree, np);

    auto loc = PMP::locate(query, m, np);
    assert(is_equal(CGAL::squared_distance(PMP::construct_point(loc, m, np), query), FT(0)));
    loc = PMP::locate_in_face(query, loc.first, m, np);
    assert(is_equal(CGAL::squared_distance(PMP::construct_point(loc, m, np), query), FT(0)));
    loc = PMP::locate_with_AABB_tree(query, tree, m, np);
    assert(is_equal(CGAL::squared_distance(PMP::construct_point(loc, m, np), query), FT(0)));

    loc = PMP::locate(ray, m, np);
    assert(is_equal(CGAL::squared_distance(PMP::construct_point(loc, m, np), entry), FT(0)));
    loc = PMP::locate_with_AABB_tree(ray, tree, m, np);
    assert(is_equal(CGAL::squared_distance(PMP::construct_point(loc, m, np), entry), FT(0)));
  }
}

template<typename K, typename G, typename VPM>
void test_locate(const G& g,
                 const VPM vpm,
                 CGAL::Random& rnd)
{
  assert(num_vertices(g) != 0 && num_faces(g) != 0);

  test_snappers<K>(g);
  test_constructions<K>(g, vpm, rnd);
  test_random_entities<K>(g, rnd);
  test_helpers<K>(g, rnd);
  test_predicates<K>(g, rnd);
  test_locate_in_face<K>(g, vpm, rnd);

  // This test has slight syntax changes between 2D and 3D (e.g. testing ray_2 in 3D makes no sense)
  Locate_with_AABB_tree_Tester<K, VPM> AABB_tester;
  AABB_tester.test(g, vpm, rnd);
}

template<typename K, typename G>
void test_locate(const G& g, CGAL::Random& rnd)
{
  return test_locate<K>(g, CGAL::get_const_property_map(boost::vertex_point, g), rnd);
}

template<typename K>
void test_2D_triangulation(const std::string fname, CGAL::Random& rnd)
{
  typedef CGAL::Regular_triangulation_2<K>                    RT;

  std::cout << "Testing Regular_triangulation_2 " << fname;

  std::ifstream in(fname);
  assert(in.good());

  RT tr;
  double x, y;
  while(in >> x >> y)
    tr.insert(typename RT::Point(x, y));

  std::ofstream out("triangulation.off");
  out << "OFF\n";
  out << tr.number_of_vertices() << " " << std::distance(tr.finite_faces_begin(), tr.finite_faces_end()) << " 0\n";

  std::size_t counter = 0;
  std::map<typename RT::Point_2, std::size_t> ids;
  for(const auto& v : CGAL::make_range(tr.finite_vertices_begin(), tr.finite_vertices_end()))
  {
    out << v.point().point() << " 0\n";
    if(ids.insert(std::make_pair(v.point().point(), counter)).second)
      ++counter;
  }

  for(const auto& fd : CGAL::make_range(tr.finite_faces_begin(), tr.finite_faces_end()))
  {
    out << "3 " << ids[fd.vertex(0)->point().point()] << " " << ids[fd.vertex(1)->point().point()] << " " << ids[fd.vertex(2)->point().point()] << "\n";
  }

  out.close();

  std::cout << " (" << tr.number_of_vertices() << " vertices)..." << std::endl;
  std::cout << "Kernel: " << typeid(K()).name() << std::endl;

  test_locate<K>(tr, rnd);
}

template<typename K>
void test_2D_surface_mesh(const std::string fname, CGAL::Random& rnd)
{
  typedef typename K::Point_2                                 Point;
  typedef CGAL::Surface_mesh<Point>                           Mesh;

  std::cout << "Testing Surface_mesh " << fname << "..." << std::endl;
  std::cout << "Kernel: " << typeid(K()).name() << std::endl;

  std::ifstream input(fname);
  assert(input.good());

  Mesh tm;
  if(!input || !(input >> tm))
  {
    std::cerr << "Error: cannot read file.";
    exit(1);
  }

  test_locate<K>(tm, rnd);
}

template<typename K>
void test_surface_mesh_3D(const std::string fname, CGAL::Random& rnd)
{
  typedef typename K::Point_3                                 Point;
  typedef CGAL::Surface_mesh<Point>                           Mesh;

  std::cout << "Testing (3D) Surface_mesh " << fname << "..." << std::endl;
  std::cout << "Kernel: " << typeid(K()).name() << std::endl;

  std::ifstream input(fname);
  Mesh tm;
  if(!input || !(input >> tm))
  {
    std::cerr << "Error: cannot read file.";
    exit(1);
  }

  typedef typename boost::property_map<Mesh, CGAL::vertex_point_t>::const_type  VertexPointMap;
  VertexPointMap vpm = CGAL::get_const_property_map(boost::vertex_point, tm);

  test_locate<K>(tm, vpm, rnd);
}

template<typename K>
void test_surface_mesh_projection(const std::string fname, CGAL::Random& rnd)
{
  typedef typename K::Point_3                                       Point;
  typedef CGAL::Surface_mesh<Point>                                 Mesh;
  typedef typename K::Point_2                                       Projected_point;

  typedef typename boost::graph_traits<Mesh>::vertex_descriptor     vertex_descriptor;

  std::cout << "Testing Projected Surface_mesh " << fname << "..." << std::endl;
  std::cout << "Kernel: " << typeid(K()).name() << std::endl;

  std::ifstream input(fname);
  Mesh tm;
  if(!input || !(input >> tm))
  {
    std::cerr << "Error: cannot read file.";
    exit(1);
  }

  const auto& proj_vpm = tm.template add_property_map<typename Mesh::Vertex_index,
                                                      Projected_point>("P2", Projected_point()).first;

  for(vertex_descriptor v : vertices(tm))
  {
    const Point& p = tm.point(v);
    put(proj_vpm, v, Projected_point(p.x(), p.y()));
  }

  test_locate<K>(tm, proj_vpm, rnd);
}

template<typename K>
void test_polyhedron(const std::string fname, CGAL::Random& rnd)
{
  typedef CGAL::Polyhedron_3<K>                               Polyhedron;

  std::cout << "Testing Polyhedron_3 " << fname << "..." << std::endl;
  std::cout << "Kernel: " << typeid(K()).name() << std::endl;

  std::ifstream input(fname);
  Polyhedron poly;
  if(!input || !(input >> poly))
  {
    std::cerr << "Error: cannot read file.";
    exit(1);
  }

  test_locate<K>(poly, rnd);
}

template <typename K>
void test(CGAL::Random& rnd)
{
  test_degenerate_barycentric_coordinates<K>();
  test_rays_on_unit_square<K>();
  test_2D_triangulation<K>("data/stair.xy", rnd);
//  test_2D_surface_mesh<K>("data/blobby_2D.off", rnd); // temporarily disabled, until Surface_mesh's IO is "fixed"
  test_surface_mesh_3D<K>(CGAL::data_file_path("meshes/mech-holes-shark.off"), rnd);
  test_surface_mesh_projection<K>("data/unit-grid.off", rnd);
  test_polyhedron<K>(CGAL::data_file_path("meshes/bull.off"), rnd);
  test_vertex_point_map_of_another_kernel<EPICK, K>();
}

int main()
{
  CGAL::Set_ieee_double_precision pfr;

  std::cout.precision(17);
  std::cout << std::fixed;

//  CGAL::Random rnd(1557332474); // if needed to debug with a fixed seed
  CGAL::Random rnd(CGAL::get_default_random());

  std::cout << "The seed is " << rnd.get_seed() << std::endl;

  test<EPICK>(rnd);
  test<Exact_kernel>(rnd);

  std::cout << "Done" << std::endl;
  return EXIT_SUCCESS;
}
