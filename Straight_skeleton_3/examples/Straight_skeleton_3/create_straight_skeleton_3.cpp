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
using SheetWPtr = Straight_skeleton_3::SheetWPtr;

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

  std::cout << "Interior straight skeleton with " << straight_skeleton->nodes().size() << " nodes, "
                                                  << straight_skeleton->spokes().size() << " spokes, and "
                                                  << straight_skeleton->sheets().size() << " sheets" << std::endl;

  if (straight_skeleton->sheets().empty()) {
    std::cerr << "Error: empty straight skeleton." << std::endl;
    return EXIT_FAILURE;
  }

  const NodeSPtr& node = straight_skeleton->nodes().front();
  std::cout << "Node " << node->id() << " at time " << node->time() << " @ " << node->point() << std::endl;
  std::cout << "  incident spokes:";
  for (const SpokeWPtr& spoke_wptr : node->spokes()) {
    if (SpokeSPtr spoke = spoke_wptr.lock()) {
      std::cout << " " << spoke->id();
    }
  }
  std::cout << std::endl;

  const SpokeSPtr& spoke = straight_skeleton->spokes().front();
  std::cout << "Spoke " << spoke->id() << " from node " << spoke->source()->id();
  if (spoke->has_target()) {
    std::cout << " to node " << spoke->target()->id();
  } else {
    std::cout << " (unbounded)";
  }
  std::cout << std::endl;
  std::cout << "  incident sheets:";
  for (const SheetWPtr& sheet_wptr : spoke->sheets()) {
    if (SheetSPtr sheet = sheet_wptr.lock()) {
      std::cout << " " << sheet->id();
    }
  }
  std::cout << std::endl;

  // Walking along the boundary of a sheet.
  // The spokes of a sheet are neither ordered nor consistently oriented, and the contours of the sheet
  // (edges of the input polyhedron) are not spokes: starting from an endpoint of a contour,
  // we follow the spokes of the sheet until reaching the endpoint of a contour.
  // In a skeleton constructed up to a maximum time, the walk must also stop at unbounded spokes.
  const SheetSPtr& sheet = straight_skeleton->sheets().front();
  std::cout << "Sheet " << sheet->id() << " with " << sheet->nodes().size() << " nodes, "
                                       << sheet->spokes().size() << " spokes, and "
                                       << sheet->contours().size() << " contour(s)" << std::endl;

  NodeSPtr current_node = sheet->contours().front()->source();
  SpokeSPtr current_spoke;
  for (const SpokeSPtr& s : sheet->spokes()) {
    if (s->source() == current_node || s->target() == current_node) {
      current_spoke = s;
      break;
    }
  }

  std::cout << "  walk from node " << current_node->id() << std::endl;
  while (current_spoke) {
    current_node = current_spoke->other(current_node);
    std::cout << "  along spoke " << current_spoke->id() << " to node " << current_node->id() << std::endl;

    // returns a null pointer when 'current_node' is the endpoint of a contour
    current_spoke = current_spoke->next(sheet, current_node);
  }

  // the skeleton is written up to a given time: the time of its last node, to write the complete skeleton
  FT last_time = 0;
  for (const NodeSPtr& n : straight_skeleton->nodes()) {
    last_time = (std::max)(last_time, n->time());
  }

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

  if (!CGAL::Straight_skeletons_3::IO::write_OBJ("exterior_skeleton.obj", *exterior_skeleton, max_time,
                                                 CGAL::parameters::stream_precision(17))) {
    std::cerr << "Error: failed to write the exterior skeleton" << std::endl;
    return EXIT_FAILURE;
  }

  std::cout << "Done" << std::endl;
  return EXIT_SUCCESS;
}
