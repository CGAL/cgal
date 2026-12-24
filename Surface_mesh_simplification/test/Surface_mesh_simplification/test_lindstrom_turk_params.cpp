#include <CGAL/Simple_cartesian.h>
#include <CGAL/Surface_mesh.h>
#include <CGAL/boost/graph/helpers.h>
#include <CGAL/IO/polygon_mesh_io.h>

#include <CGAL/Surface_mesh_simplification/edge_collapse.h>
#include <CGAL/Surface_mesh_simplification/Policies/Edge_collapse/Edge_count_ratio_stop_predicate.h>
#include <CGAL/Surface_mesh_simplification/Policies/Edge_collapse/LindstromTurk.h>
#include <CGAL/Surface_mesh_simplification/Policies/Edge_collapse/internal/LindstromTurk_params.h>

#include <cstdlib>
#include <iostream>
#include <string>
#include <type_traits>

namespace SMS = CGAL::Surface_mesh_simplification;

using Kernel = CGAL::Simple_cartesian<double>;
using Surface = CGAL::Surface_mesh<Kernel::Point_3>;

static_assert(std::is_same_v<SMS::LindstromTurk_params,
                             SMS::LindstromTurk_cost<Surface>::LindstromTurk_params>);
static_assert(std::is_same_v<SMS::LindstromTurk_params,
                             SMS::LindstromTurk_placement<Surface>::LindstromTurk_params>);
static_assert(std::is_same_v<SMS::LindstromTurk_params,
                             SMS::internal::LindstromTurk_params>);

int main(int argc, char** argv)
{
  const SMS::LindstromTurk_params default_params;
  if(default_params.m_volume_weight != 0.5 ||
     default_params.m_boundary_weight != 0.5 ||
     default_params.m_shape_weight != 0.0)
  {
    std::cerr << "Unexpected default LindstromTurk_params weights" << std::endl;
    return EXIT_FAILURE;
  }

  const SMS::LindstromTurk_params custom_params(0.25, 0.75, 0.1);
  if(custom_params.m_volume_weight != 0.25 ||
     custom_params.m_boundary_weight != 0.75 ||
     custom_params.m_shape_weight != 0.1)
  {
    std::cerr << "Unexpected custom LindstromTurk_params weights" << std::endl;
    return EXIT_FAILURE;
  }

  const SMS::LindstromTurk_cost<Surface>::LindstromTurk_params cost_params(0.8, 0.2, 0.05);
  const SMS::LindstromTurk_placement<Surface>::LindstromTurk_params placement_params(0.8, 0.2, 0.05);

  const std::string filename = (argc > 1) ? argv[1] : "data/helmet.off";
  Surface input_mesh;
  if(!CGAL::IO::read_polygon_mesh(filename, input_mesh))
  {
    std::cerr << "Failed to read input mesh: " << filename << std::endl;
    return EXIT_FAILURE;
  }

  SMS::Edge_count_ratio_stop_predicate<Surface> stop(0.5);

  {
    Surface mesh = input_mesh;
    const SMS::LindstromTurk_cost<Surface> cost(custom_params);
    const SMS::LindstromTurk_placement<Surface> placement(custom_params);
    const int removed = SMS::edge_collapse(mesh, stop,
                                           CGAL::parameters::get_cost(cost)
                                                            .get_placement(placement));
    if(removed <= 0 || !CGAL::is_valid_polygon_mesh(mesh))
    {
      std::cerr << "Simplification failed with SMS::LindstromTurk_params (removed="
                << removed << ")" << std::endl;
      return EXIT_FAILURE;
    }
  }

  {
    Surface mesh = input_mesh;
    const SMS::LindstromTurk_cost<Surface> cost(cost_params);
    const SMS::LindstromTurk_placement<Surface> placement(placement_params);
    const int removed = SMS::edge_collapse(mesh, stop,
                                           CGAL::parameters::get_cost(cost)
                                                            .get_placement(placement));
    if(removed <= 0 || !CGAL::is_valid_polygon_mesh(mesh))
    {
      std::cerr << "Simplification failed with nested LindstromTurk_params typedefs (removed="
                << removed << ")" << std::endl;
      return EXIT_FAILURE;
    }
  }

  return EXIT_SUCCESS;
}
