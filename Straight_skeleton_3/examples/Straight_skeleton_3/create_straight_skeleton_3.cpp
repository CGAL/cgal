#include <CGAL/Exact_predicates_exact_constructions_kernel.h>
#include <CGAL/Surface_mesh.h>

#include <CGAL/create_straight_skeleton_3.h>
#include <CGAL/Straight_skeleton_3.h>
#include <CGAL/Straight_skeleton_3/IO/OBJ.h>

#include <CGAL/IO/polygon_mesh_io.h>
#include <CGAL/Polygon_mesh_processing/triangulate_faces.h>
#include <CGAL/property_map.h>
#include <CGAL/Real_timer.h>

#include <algorithm>
#include <cstdlib>
#include <filesystem>
#include <iostream>
#include <memory>
#include <string>
#include <vector>

namespace PMP = CGAL::Polygon_mesh_processing;

using K = CGAL::Exact_predicates_exact_constructions_kernel;
using FT = K::FT;
using Point_3 = K::Point_3;

using Mesh = CGAL::Surface_mesh<Point_3>;
using face_descriptor = boost::graph_traits<Mesh>::face_descriptor;

using Straight_skeleton_3 = CGAL::Straight_skeleton_3<K>;
using NodeSPtr = Straight_skeleton_3::NodeSPtr;
using SpokeSPtr = Straight_skeleton_3::SpokeSPtr;
using SheetSPtr = Straight_skeleton_3::SheetSPtr;
using SpokeWPtr = Straight_skeleton_3::SpokeWPtr;

int main(int argc, char** argv)
{
  const std::filesystem::path filename = (argc > 1) ? argv[1] : CGAL::data_file_path("meshes/cross.off");
  const FT max_time = (argc > 2) ? std::stod(argv[2]) : 1;

  Mesh sm;
  if(!CGAL::IO::read_polygon_mesh(filename, sm) || CGAL::is_empty(sm) || !is_valid_face_graph(sm)) {
    std::cerr << "Error: failed to read input " << filename << std::endl;
    return EXIT_FAILURE;
  }

  // the input must be a triangle mesh
  if (!CGAL::is_triangle_mesh(sm)) {
    std::cout << "Triangulating input mesh..." << std::endl;
    PMP::triangulate_faces(sm);
  }

  std::cout << "Input mesh: " << vertices(sm).size() << " vertices, " << faces(sm).size() << " faces" << std::endl;

  CGAL::Real_timer timer;
  timer.start();

  // Main call: with the default weights (-1), faces move inward at unit speed,
  // and the complete interior straight skeleton is constructed
  std::shared_ptr<Straight_skeleton_3> straight_skeleton = CGAL::create_straight_skeleton_3(sm);

  timer.stop();
  std::cout << "Elapsed: " << timer.time() << std::endl;

  if (!straight_skeleton) {
    std::cerr << "Error: failed to create the interior straight skeleton." << std::endl;
    return EXIT_FAILURE;
  }

  // The vertices, edges, and facets of the polyhedron are the contour nodes, spokes, and sheets
  auto is_contour = [](const auto& element) { return element->is_contour(); };
  std::cout << "Interior straight skeleton with "
            << straight_skeleton->nodes().size() << " nodes, "
            << straight_skeleton->spokes().size() << " spokes, and "
            << straight_skeleton->sheets().size() << " sheets, of which "
            << std::count_if(straight_skeleton->nodes().begin(), straight_skeleton->nodes().end(), is_contour) << ", "
            << std::count_if(straight_skeleton->spokes().begin(), straight_skeleton->spokes().end(), is_contour) << ", and "
            << std::count_if(straight_skeleton->sheets().begin(), straight_skeleton->sheets().end(), is_contour)
            << " are contour elements" << std::endl;

  // The node of the last event, where the fronts of four contour sheets meet
  const NodeSPtr& node = *std::max_element(straight_skeleton->nodes().begin(), straight_skeleton->nodes().end(),
                                           [](const NodeSPtr& lhs, const NodeSPtr& rhs) { return lhs->time() < rhs->time(); });
  std::cout << "Node " << node->id() << " at time " << node->time() << " @ " << node->point() << std::endl;
  std::cout << "  incident spokes:";
  for (const SpokeWPtr& spoke_wptr : node->spokes()) {
    if (SpokeSPtr spoke = spoke_wptr.lock()) {
      std::cout << " " << spoke->id();
    }
  }
  std::cout << std::endl << "  defining contour sheets:";
  for (const SheetSPtr& s : node->defining_contour_facets()) {
    std::cout << " " << s->id();
  }
  std::cout << std::endl;

  // A contour sheet is a facet of the polyhedron: adjacent coplanar faces of the input mesh form a single facet.
  // The faces are given by their indices, here the indices of the faces of the Surface_mesh.
  const SheetSPtr contour_sheet = node->defining_contour_facets().front();
  std::cout << "Contour sheet " << contour_sheet->id() << " formed by the input faces";
  for (std::size_t i : contour_sheet->input_faces()) {
    std::cout << " " << face_descriptor(static_cast<Mesh::size_type>(i));
  }
  std::cout << std::endl;

  // The region of a contour sheet is bounded by the contour sheet, and by the sheets between this region
  // and the region of another contour sheet. The normal of the supporting plane of a sheet points
  // out of the region of its first defining contour sheet.
  std::size_t region_sheets = 0;
  for (const SheetSPtr& s : straight_skeleton->sheets()) {
    if (s->is_contour()) {
      continue;
    }
    const std::vector<SheetSPtr> facets = s->defining_contour_facets();
    if (facets[0] == contour_sheet || facets[1] == contour_sheet) {
      ++region_sheets;
    }
  }
  std::cout << "The region of contour sheet " << contour_sheet->id() << " is bounded by "
            << region_sheets + 1 << " sheets" << std::endl;

  // Walking along the boundary of a sheet. The spokes of a sheet are neither ordered nor consistently oriented.
  // In a complete skeleton, the walk is a cycle; in a skeleton constructed up to a maximum time,
  // the walk can end at an unbounded spoke.
  const SheetSPtr& sheet = *std::find_if_not(straight_skeleton->sheets().begin(),
                                             straight_skeleton->sheets().end(), is_contour);
  std::cout << "Sheet " << sheet->id() << " between the regions of contour sheets "
            << sheet->defining_contour_facets()[0]->id() << " and "
            << sheet->defining_contour_facets()[1]->id() << ", with "
            << sheet->spokes().size() << " spokes" << std::endl;

  const SpokeSPtr first_spoke = sheet->spokes().front();
  SpokeSPtr current_spoke = first_spoke;
  NodeSPtr current_node = first_spoke->source();
  std::cout << "  walk from node " << current_node->id() << std::endl;
  do {
    current_node = current_spoke->other(current_node);
    if (!current_node) {
      break; // unbounded spoke
    }
    std::cout << "  along " << (current_spoke->is_contour() ? "contour spoke " : "spoke ") << current_spoke->id()
              << " to node " << current_node->id() << std::endl;
    current_spoke = current_spoke->next(sheet, current_node);
  } while (current_spoke && current_spoke != first_spoke);

  // the skeleton is written up to a given time: the time of its last node, to write the complete skeleton
  const FT last_time = node->time();

  if (!CGAL::Straight_skeletons_3::IO::write_OBJ("interior_skeleton.obj", *straight_skeleton, last_time,
                                                 CGAL::parameters::stream_precision(17))) {
    std::cerr << "Error: failed to write the interior skeleton" << std::endl;
    return EXIT_FAILURE;
  }

  // With positive weights, faces move outward, and the straight skeleton is exterior.
  // As it is unbounded, it is only constructed up to a maximum time.
  CGAL::Constant_property_map<face_descriptor, FT> outward_weights(1);
  std::shared_ptr<Straight_skeleton_3> exterior_skeleton =
    CGAL::create_straight_skeleton_3(sm, max_time, CGAL::parameters::face_weight_map(outward_weights));

  if (!exterior_skeleton) {
    std::cerr << "Error: failed to create the exterior straight skeleton." << std::endl;
    return EXIT_FAILURE;
  }

  std::cout << "Exterior straight skeleton with " << exterior_skeleton->nodes().size() << " nodes, "
                                                  << exterior_skeleton->spokes().size() << " spokes, and "
                                                  << exterior_skeleton->sheets().size() << " sheets" << std::endl;

  // The velocity of a spoke gives the position of its vertex at any time, here at the maximum time
  // for an unbounded spoke
  for (const SpokeSPtr& spoke : exterior_skeleton->spokes()) {
    if (!spoke->is_contour() && !spoke->has_target()) {
      std::cout << "Unbounded spoke " << spoke->id() << " from node " << spoke->source()->id()
                << ", at time " << max_time << " @ "
                << spoke->source()->point() + (max_time - spoke->source()->time()) * spoke->velocity() << std::endl;
      break;
    }
  }

  if (!CGAL::Straight_skeletons_3::IO::write_OBJ("exterior_skeleton.obj", *exterior_skeleton, max_time,
                                                 CGAL::parameters::stream_precision(17))) {
    std::cerr << "Error: failed to write the exterior skeleton" << std::endl;
    return EXIT_FAILURE;
  }

  std::cout << "Done" << std::endl;
  return EXIT_SUCCESS;
}
