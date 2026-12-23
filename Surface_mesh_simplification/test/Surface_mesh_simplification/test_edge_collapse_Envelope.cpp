#include <CGAL/Simple_cartesian.h>
#include <CGAL/Surface_mesh.h>
#include <CGAL/Timer.h>

// Simplification function
#include <CGAL/Surface_mesh_simplification/edge_collapse.h>
#include <CGAL/Surface_mesh_simplification/Edge_collapse_visitor_base.h>


#include <CGAL/Surface_mesh_simplification/Policies/Edge_collapse/Edge_count_stop_predicate.h>
#include <CGAL/Surface_mesh_simplification/Policies/Edge_collapse/LindstromTurk_cost.h>
#include <CGAL/Surface_mesh_simplification/Policies/Edge_collapse/LindstromTurk_placement.h>

#include <CGAL/Surface_mesh_simplification/Policies/Edge_collapse/Bounded_normal_change_filter.h>
#include <CGAL/Surface_mesh_simplification/Policies/Edge_collapse/Polyhedral_envelope_filter.h>

//bbox
#include <CGAL/Polygon_mesh_processing/bbox.h>

#include <iostream>
#include <sstream>


namespace SMS = CGAL::Surface_mesh_simplification;

typedef CGAL::Simple_cartesian<double>                        Kernel;

typedef Kernel::Point_3                                       Point_3;
typedef CGAL::Surface_mesh<Point_3>                           Surface;

typedef SMS::LindstromTurk_cost<Surface>                      Cost;
typedef SMS::LindstromTurk_placement<Surface>                 Placement;
typedef SMS::Polyhedral_envelope_filter<Kernel,SMS::Bounded_normal_change_filter<> > Filter;

struct Stats
{
  std::size_t collected = 0;
  std::size_t processed = 0;
  std::size_t collapsed = 0;
  std::size_t non_collapsable = 0;
  std::size_t cost_uncomputable = 0;
  std::size_t placement_uncomputable = 0;
};

struct My_visitor : SMS::Edge_collapse_visitor_base<Surface>
{
  My_visitor(Stats* s) : stats(s) {}

  // Called during the collecting phase for each edge collected.
  void OnCollected(const Profile&, const std::optional<double>&)
  {
    ++(stats->collected);
  }

  // Called during the processing phase for each edge selected.
  // If cost is absent the edge won't be collapsed.
  void OnSelected(const Profile&,
                  std::optional<double> cost,
                  std::size_t /* initial */,
                  std::size_t /* current */)
  {
    ++(stats->processed);
    if(!cost)
      ++(stats->cost_uncomputable);
  }

  // Called during the processing phase for each edge being collapsed.
  // If placement is absent the edge is left uncollapsed.
  void OnCollapsing(const Profile&,
                    std::optional<Point> placement)
  {
    if(!placement)
      ++(stats->placement_uncomputable);
  }

  // Called for each edge which failed the so called link-condition,
  // that is, which cannot be collapsed because doing so would
  // turn the surface mesh into a non-manifold.
  void OnNonCollapsable(const Profile&)
  {
    ++(stats->non_collapsable);
  }

  // Called after each edge has been collapsed
  void OnCollapsed(const Profile&, vertex_descriptor)
  {
    ++(stats->collapsed);
  }

  Stats* stats;
};

int main(int argc, char** argv)
{
  Surface input_mesh;
  std::ifstream is(argc > 1 ? argv[1] : "data/helmet.off");
  is >> input_mesh;

  SMS::Edge_count_stop_predicate<Surface> stop(0); // go as far as you can while in the envelope

  Stats stats;
  My_visitor vis(&stats);

  std::cout << "Input has " << num_vertices(input_mesh) << " vertices and " << num_edges(input_mesh) << " edges" << std::endl;
  CGAL::Iso_cuboid_3<Kernel> bbox(CGAL::Polygon_mesh_processing::bbox(input_mesh));

  Point_3 cmin = (bbox.min)();
  Point_3 cmax = (bbox.max)();
  const double diag = CGAL::approximate_sqrt(CGAL::squared_distance(cmin, cmax));

  Surface mesh_cpy = input_mesh; // need a copy to keep the AABB tree valid
  Surface small_envelope_mesh = input_mesh;
  Surface big_envelope_mesh = input_mesh;
  Surface huge_envelope_mesh = input_mesh;

  CGAL::Timer t;
  t.start();

  {
    std::cout << "eps = " << 0.005*diag << std::endl;
    Placement placement;
    Filter filter(0.005*diag);
    SMS::edge_collapse(small_envelope_mesh, stop, CGAL::parameters::get_cost(Cost()).filter(filter).get_placement(placement));
    std::cout << "Output has " << vertices(small_envelope_mesh).size() << " vertices and " << edges(small_envelope_mesh).size() << " edges" << std::endl;
    std::cout << t.time() << "sec\n";
    t.reset();
  }

  {
    std::cout << "eps = " << 0.01*diag << std::endl;
    Placement placement;
    Filter filter(0.01*diag);
    SMS::edge_collapse(big_envelope_mesh, stop, CGAL::parameters::get_cost(Cost()).filter(filter).visitor(vis).get_placement(placement));
    std::cout << "Output has " << vertices(big_envelope_mesh).size() << " vertices and " << edges(big_envelope_mesh).size() << " edges" << std::endl;
    std::cout << t.time() << "sec\n";
    t.reset();
  }

  {
    std::cout << "eps = " << 0.02*diag << std::endl;
    Placement placement;
    Filter filter(0.02*diag);
    SMS::edge_collapse(huge_envelope_mesh, stop, CGAL::parameters::get_cost(Cost()).filter(filter).get_placement(placement));
    std::cout << "Output has " << vertices(huge_envelope_mesh).size() << " vertices and " << edges(huge_envelope_mesh).size() << " edges" << std::endl;
    std::cout << t.time() << "sec\n";
  }



  std::cout << "\nEdges collected: "  << stats.collected
            << "\nEdges processed: "  << stats.processed
            << "\nEdges collapsed: "  << stats.collapsed
            << std::endl
            << "\nEdges not collapsed due to topological constraints: "  << stats.non_collapsable
            << "\nEdge not collapsed due to cost computation constraints: "  << stats.cost_uncomputable
            << "\nEdge not collapsed due to placement computation constraints: " << stats.placement_uncomputable
            << std::endl;

  assert(vertices(input_mesh).size() > vertices(small_envelope_mesh).size());
  assert(vertices(small_envelope_mesh).size() > vertices(big_envelope_mesh).size());
  assert(vertices(big_envelope_mesh).size() > vertices(huge_envelope_mesh).size());

  // Regression test: input mesh containing a zero-area (collinear) face
  {
    Surface deg_mesh;
    std::istringstream deg_in(
      "OFF\n5 6 0\n"
      "0 0 0\n1 0 0\n0 1 0\n0 0 1\n0.5 0 0\n"
      "3 0 4 1\n3 0 1 3\n3 1 2 3\n3 2 0 3\n3 0 2 4\n3 4 2 1\n");
    deg_in >> deg_mesh;
    assert(num_faces(deg_mesh) == 6);
    Placement placement;
    SMS::Polyhedral_envelope_filter<Kernel> env_filter(0.05);
    SMS::edge_collapse(deg_mesh, stop,
                       CGAL::parameters::get_cost(Cost()).filter(env_filter).get_placement(placement));
    assert(vertices(deg_mesh).size() == 4);
  }

  // Regression test: zero-length edge collapsed during collect() before filter
  // initialization leaves non-contiguous vertex indices in Surface_mesh
  {
    Surface zero_edge_mesh = input_mesh;
    auto h0 = halfedge(*edges(zero_edge_mesh).begin(), zero_edge_mesh);
    zero_edge_mesh.point(target(h0, zero_edge_mesh)) =
      zero_edge_mesh.point(source(h0, zero_edge_mesh));

    // Reference: collapse the zero-length edge first and compact vertex indices
    Surface ref_mesh = zero_edge_mesh;
    auto stop_immediately = [](const auto&, const auto&, std::size_t, std::size_t) { return true; };
    SMS::edge_collapse(ref_mesh, stop_immediately);
    ref_mesh.collect_garbage();
    assert(vertices(ref_mesh).size() == vertices(input_mesh).size() - 1);

    Placement placement;
    Filter filter_dirty(0.01 * diag);
    SMS::edge_collapse(zero_edge_mesh, stop,
                       CGAL::parameters::get_cost(Cost()).filter(filter_dirty).get_placement(placement));

    Filter filter_clean(0.01 * diag);
    SMS::edge_collapse(ref_mesh, stop,
                       CGAL::parameters::get_cost(Cost()).filter(filter_clean).get_placement(placement));

    assert(vertices(zero_edge_mesh).size() == vertices(ref_mesh).size());
    assert(edges(zero_edge_mesh).size() == edges(ref_mesh).size());
    assert(faces(zero_edge_mesh).size() == faces(ref_mesh).size());
  }

  return EXIT_SUCCESS;
}
