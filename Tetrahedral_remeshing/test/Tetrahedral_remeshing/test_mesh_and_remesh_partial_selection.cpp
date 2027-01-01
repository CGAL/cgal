// Issue #8382: tetrahedral_isotropic_remeshing() crashed when
// `cell_is_selected_map` selects only a part of the cells of a subdomain

#include <CGAL/Exact_predicates_inexact_constructions_kernel.h>

#include <CGAL/Mesh_triangulation_3.h>
#include <CGAL/Mesh_complex_3_in_triangulation_3.h>
#include <CGAL/Mesh_criteria_3.h>

#include <CGAL/Labeled_mesh_domain_3.h>
#include <CGAL/make_mesh_3.h>
#include <CGAL/Image_3.h>

#include <CGAL/tetrahedral_remeshing.h>
#include <CGAL/property_map.h>

#include <boost/functional/hash.hpp>

#include <cassert>
#include <cmath>
#include <cstdlib>
#include <iostream>
#include <string>
#include <unordered_set>

using K = CGAL::Exact_predicates_inexact_constructions_kernel;
using Mesh_domain = CGAL::Labeled_mesh_domain_3<K>;

using Tr = CGAL::Mesh_triangulation_3<Mesh_domain>::type;
using C3t3 = CGAL::Mesh_complex_3_in_triangulation_3<Tr>;
using Mesh_criteria = CGAL::Mesh_criteria_3<Tr>;

using Cell_handle = Tr::Cell_handle;
using Cell_set = std::unordered_set<Cell_handle, boost::hash<Cell_handle>>;

namespace params = CGAL::parameters;

int main()
{
  const std::filesystem::path filename = CGAL::data_file_path("images/skull_2.9.inr");
  CGAL::Image_3 image;
  if (!image.read(filename))
  {
    std::cerr << "Error: Cannot read file " << filename << std::endl;
    return EXIT_FAILURE;
  }

  Mesh_domain domain = Mesh_domain::create_gray_image_mesh_domain(image,
                         params::iso_value(2.9f).value_outside(0.f));

  const CGAL::Bbox_3 bb = domain.bbox();
  const K::Point_3 bbmin(bb.xmin(), bb.ymin(), bb.zmin());
  const K::Point_3 bbmax(bb.xmax(), bb.ymax(), bb.zmax());
  const double size = 0.02 * std::sqrt(CGAL::squared_distance(bbmin, bbmax));

  Mesh_criteria criteria(params::facet_angle(27).facet_size(size).facet_distance(0.1 * size));
  C3t3 c3t3 = CGAL::make_mesh_3<C3t3>(domain, criteria);

  // select the cells on one side of a plane
  const K::Plane_3 plane(CGAL::midpoint(bbmin, bbmax), K::Vector_3(0, -1, 0));
  Cell_set selected_cells;
  CGAL::Boolean_property_map<Cell_set> selected_pmap(selected_cells);
  for (Cell_handle c : c3t3.cells_in_complex())
  {
    if (plane.has_on_positive_side(CGAL::centroid(c3t3.triangulation().tetrahedron(c))))
      put(selected_pmap, c, true);
  }

  const std::size_t nb_cells = c3t3.number_of_cells_in_complex();
  const std::size_t nb_selected = selected_cells.size();
  std::cout << "Meshing done: " << nb_cells << " cells, "
            << nb_selected << " selected" << std::endl;
  assert(0 < nb_selected && nb_selected < nb_cells);

  CGAL::tetrahedral_isotropic_remeshing(c3t3, 0.5 * size,
    params::cell_is_selected_map(selected_pmap));

  // the selection must have been updated, and the selected part refined
  std::size_t nb_selected_after = 0;
  for (Cell_handle c : c3t3.cells_in_complex())
  {
    if (get(selected_pmap, c))
      ++nb_selected_after;
  }
  std::cout << "Remeshing done: " << c3t3.number_of_cells_in_complex() << " cells, "
            << nb_selected_after << " selected" << std::endl;

  assert(c3t3.triangulation().tds().is_valid());
  assert(nb_selected_after > 2 * nb_selected);
  // only cells of the complex are selected (not the peeled slivers)
  assert(nb_selected_after == selected_cells.size());

  return EXIT_SUCCESS;
}
