#include <CGAL/Exact_predicates_exact_constructions_kernel.h>
#include <CGAL/Polyhedron_3.h>
#include <CGAL/Surface_mesh.h>

#include <CGAL/create_offset_polyhedra_3.h>
#include <CGAL/create_straight_skeleton_3.h>
#include <CGAL/Straight_skeleton_3.h>
#include <CGAL/Straight_skeleton_3/IO/OBJ.h>

#include <CGAL/boost/graph/IO/OBJ.h>

#include <CGAL/Polygon_mesh_processing/compute_normal.h>
#include <CGAL/Polygon_mesh_processing/connected_components.h>
#include <CGAL/Polygon_mesh_processing/corefinement.h>
#include <CGAL/Polygon_mesh_processing/measure.h>
#include <CGAL/Polygon_mesh_processing/orientation.h>
#include <CGAL/Polygon_mesh_processing/triangulate_faces.h>
#include <CGAL/property_map.h>

#include <algorithm>
#include <cstdlib>
#include <filesystem>
#include <iostream>
#include <map>
#include <set>
#include <sstream>
#include <string>
#include <vector>

namespace PMP = CGAL::Polygon_mesh_processing;

using K = CGAL::Exact_predicates_exact_constructions_kernel;
using FT = K::FT;
using Point_3 = K::Point_3;

using Mesh = CGAL::Surface_mesh<Point_3>;
using Polyhedron = CGAL::Polyhedron_3<K>;

using Straight_skeleton_3 = CGAL::Straight_skeleton_3<K>;
using NodeSPtr = std::shared_ptr<Straight_skeleton_3::Node>;
using SpokeSPtr = std::shared_ptr<Straight_skeleton_3::Spoke>;
using SheetSPtr = std::shared_ptr<Straight_skeleton_3::Sheet>;

bool check(bool b, const std::string& msg)
{
  if (!b)
    std::cerr << "Error: " << msg << std::endl;
  return b;
}

template <typename PolygonMesh>
PolygonMesh read_triangle_mesh(const std::filesystem::path& filename)
{
  PolygonMesh pmesh;
  if (!CGAL::IO::read_polygon_mesh(filename, pmesh) || CGAL::is_empty(pmesh)) {
    std::cerr << "Error: failed to read " << filename << std::endl;
    std::exit(EXIT_FAILURE);
  }
  if (!CGAL::is_triangle_mesh(pmesh))
    PMP::triangulate_faces(pmesh);
  return pmesh;
}

bool test_API(const Mesh& sm)
{
  std::cout << "== API" << std::endl;

  // faces move inward if weights are negative, and outward if weights are positive
  CGAL::Constant_property_map<Mesh::Face_index, FT> inward_weights(-2);
  CGAL::Constant_property_map<Mesh::Face_index, FT> outward_weights(2);
  bool ok = true;

  ok &= check(CGAL::create_straight_skeleton_3(sm) != nullptr, "(tmesh)");
  ok &= check(CGAL::create_straight_skeleton_3(sm, CGAL::parameters::face_weight_map(inward_weights)) != nullptr, "(tmesh, np)");
  ok &= check(CGAL::create_straight_skeleton_3(sm, FT(0.5)) != nullptr, "(tmesh, FT)");
  ok &= check(CGAL::create_straight_skeleton_3(sm, FT(0.5), CGAL::parameters::face_weight_map(outward_weights)) != nullptr, "(tmesh, FT, np)");
  ok &= check(CGAL::create_straight_skeleton_3(sm, 0.5) != nullptr, "(tmesh, double)");
  ok &= check(CGAL::create_straight_skeleton_3(sm, 0.5, CGAL::parameters::face_weight_map(outward_weights)) != nullptr, "(tmesh, double, np)");

  std::vector<double> times = { 0.25, 0.5 };
  std::vector<Mesh> results;
  ok &= check(CGAL::create_straight_skeleton_and_offset_polyhedra_3(sm, times, results), "offsets with double times");
  ok &= check(results.size() == times.size(), "number of offsets with double times");

  return ok;
}

// Inputs that are not index-based (here, Polyhedron_3) must be supported, as input and as output
bool test_polyhedron_3(const std::filesystem::path& filename)
{
  std::cout << "== test polyhedron_3" << std::endl;

  const Mesh sm = read_triangle_mesh<Mesh>(filename);
  const Polyhedron poly = read_triangle_mesh<Polyhedron>(filename);
  bool ok = true;

  auto ss_sm = CGAL::create_straight_skeleton_3(sm);
  auto ss_poly = CGAL::create_straight_skeleton_3(poly);
  ok &= check(ss_poly != nullptr, "skeleton of a Polyhedron_3");
  if (ss_sm && ss_poly)
    ok &= check(ss_sm->nodes().size() == ss_poly->nodes().size(), "same skeleton for Surface_mesh and Polyhedron_3");

  CGAL::Constant_property_map<boost::graph_traits<Polyhedron>::face_descriptor, FT> weights(-1);
  std::vector<FT> times = { 0.25 };

  std::vector<Mesh> results_sm;
  ok &= check(CGAL::create_straight_skeleton_and_offset_polyhedra_3(sm, times, results_sm), "offset of a Surface_mesh");

  std::vector<Polyhedron> results_poly;
  std::map<boost::graph_traits<Polyhedron>::face_descriptor,
           std::vector<boost::graph_traits<Polyhedron>::face_descriptor> > f2fs;
  ok &= check(CGAL::create_straight_skeleton_and_offset_polyhedra_3(poly, times, results_poly,
                                                                    CGAL::parameters::face_weight_map(weights),
                                                                    CGAL::parameters::face_to_faces_map(boost::make_assoc_property_map(f2fs))),
              "offset of a Polyhedron_3");

  if (!results_sm.empty() && !results_poly.empty()) {
    ok &= check(PMP::volume(results_sm[0]) == PMP::volume(results_poly[0]), "same offset for Surface_mesh and Polyhedron_3");
    ok &= check(f2fs.size() == num_faces(results_poly[0]), "face_to_faces_map filled for every output face");
    // the quadrangular base of the pyramid is formed by two coplanar input triangles
    std::size_t max_size = 0;
    for (const auto& [fo, fis] : f2fs)
      max_size = (std::max)(max_size, fis.size());
    ok &= check(max_size == 2, "face_to_faces_map gives the merged faces");
  }

  return ok;
}

bool is_close(const FT& a, const FT& b)
{
  return CGAL::abs(a - b) < FT(1e-6);
}

FT max_node_time(const Straight_skeleton_3& ss)
{
  FT max_time = 0;
  for (const NodeSPtr& node : ss.nodes())
    max_time = (std::max)(max_time, node->time());
  return max_time;
}

// all node times are in [0; max_time], and time increases from the source to the target of spokes
bool check_times(const Straight_skeleton_3& ss, const FT& max_time)
{
  for (const NodeSPtr& node : ss.nodes()) {
    if (node->time() < 0 || node->time() > max_time + FT(1e-6))
      return false;
  }
  for (const SpokeSPtr& spoke : ss.spokes()) {
    if (spoke->has_target() && spoke->source()->time() > spoke->target()->time())
      return false;
  }
  return true;
}

// Time is positive, and the sign of the weights gives the direction. 'sm' is the cube [-1;1]^3.
bool test_time_and_weights(const Mesh& sm)
{
  std::cout << "== time and weights" << std::endl;

  using face_descriptor = Mesh::Face_index;
  CGAL::Constant_property_map<face_descriptor, FT> inward_weights(-2);
  CGAL::Constant_property_map<face_descriptor, FT> outward_weights(2);
  CGAL::Constant_property_map<face_descriptor, FT> zero_weights(0);

  std::map<face_descriptor, FT> mixed_weights;
  for (face_descriptor f : faces(sm))
    mixed_weights[f] = (f.idx() % 2 == 0) ? 1 : -1;

  bool ok = true;

  // interior skeletons: the cube collapses at t = 1 / |weight|
  auto ss = CGAL::create_straight_skeleton_3(sm);
  ok &= check(ss && check_times(*ss, 1) && is_close(max_node_time(*ss), 1), "interior skeleton times in [0;1]");
  ss = CGAL::create_straight_skeleton_3(sm, CGAL::parameters::face_weight_map(inward_weights));
  ok &= check(ss && check_times(*ss, 0.5) && is_close(max_node_time(*ss), 0.5), "interior skeleton with weight -2 collapses at 0.5");
  ss = CGAL::create_straight_skeleton_3(sm, FT(0.5));
  ok &= check(ss && check_times(*ss, 0.5), "partial interior skeleton times in [0;0.5]");

  // exterior skeleton
  ss = CGAL::create_straight_skeleton_3(sm, FT(1), CGAL::parameters::face_weight_map(outward_weights));
  ok &= check(ss && check_times(*ss, 1), "exterior skeleton times in [0;1]");
  if (ss)
    ok &= check(CGAL::Straight_skeletons_3::IO::write_OBJ("exterior_skeleton.obj", *ss, FT(1)), "write exterior skeleton");

  // offsets: the cube has side 2 - 2*0.25 inward (weight -1), and 2 + 2*2*0.25 outward (weight 2)
  std::vector<FT> times = { 0.25 };
  std::vector<Mesh> results;
  ok &= check(CGAL::create_straight_skeleton_and_offset_polyhedra_3(sm, times, results) &&
              results.size() == 1 && is_close(PMP::volume(results[0]), FT(3.375)) &&
              PMP::is_outward_oriented(results[0]), "inward offset");
  results.clear();
  ok &= check(CGAL::create_straight_skeleton_and_offset_polyhedra_3(sm, times, results,
                                                                    CGAL::parameters::face_weight_map(outward_weights)) &&
              results.size() == 1 && is_close(PMP::volume(results[0]), FT(27)) &&
              PMP::is_outward_oriented(results[0]), "outward offset");
  results.clear();

  // invalid times and weights are precondition violations of the construction functions,
  // which check them with the following function
  using CGAL::Straight_skeletons_3::internal::are_valid_times_and_weights;
  const std::vector<FT> no_time, negative_time = { -1 }, zero_time = { 0 }, positive_time = { 1 };
  ok &= check(are_valid_times_and_weights(sm, no_time, CGAL::parameters::default_values()) &&
              are_valid_times_and_weights(sm, positive_time, CGAL::parameters::face_weight_map(outward_weights)),
              "valid times and weights are accepted");
  ok &= check(!are_valid_times_and_weights(sm, negative_time, CGAL::parameters::default_values()),
              "negative time is rejected");
  ok &= check(!are_valid_times_and_weights(sm, zero_time, CGAL::parameters::default_values()),
              "zero time is rejected");
  ok &= check(!are_valid_times_and_weights(sm, no_time, CGAL::parameters::face_weight_map(outward_weights)),
              "positive weights without a maximum time are rejected");
  ok &= check(!are_valid_times_and_weights(sm, no_time, CGAL::parameters::face_weight_map(zero_weights)),
              "zero weights are rejected");
  ok &= check(!are_valid_times_and_weights(sm, positive_time, CGAL::parameters::face_weight_map(
                                                                boost::make_assoc_property_map(mixed_weights))),
              "weights of different signs are rejected");

  return ok;
}

std::size_t number_of_connected_components(Mesh sm)
{
  auto fcc = sm.add_property_map<Mesh::Face_index, std::size_t>("f:cc", 0).first;
  return PMP::connected_components(sm, fcc);
}

// The input is made of two convex polyhedra that collide as they grow, which creates an event
// between elements of different connected components (e.g., a pierce or an edge split event).
// An outward offset is then the union of the outward offsets of the two polyhedra.
bool test_outward_collision(const std::filesystem::path& filename)
{
  std::cout << "== outward collision: " << filename << std::endl;

  const Mesh sm = read_triangle_mesh<Mesh>(filename);

  std::vector<Mesh> ccs;
  PMP::split_connected_components(sm, ccs);
  if (!check(ccs.size() == 2, "two connected components"))
    return false;

  CGAL::Constant_property_map<Mesh::Face_index, FT> outward_weights(1);
  const auto np = CGAL::parameters::face_weight_map(outward_weights);

  // before, and after the collision
  const std::vector<FT> times = { 0.1, 0.3 };
  std::vector<Mesh> results, results_0, results_1;
  if (!check(CGAL::create_straight_skeleton_and_offset_polyhedra_3(sm, times, results, np) &&
             CGAL::create_straight_skeleton_and_offset_polyhedra_3(ccs[0], times, results_0, np) &&
             CGAL::create_straight_skeleton_and_offset_polyhedra_3(ccs[1], times, results_1, np) &&
             results.size() == 2 && results_0.size() == 2 && results_1.size() == 2, "outward offsets"))
    return false;

  bool ok = true;
  ok &= check(number_of_connected_components(results[0]) == 2, "two connected components before the collision");
  ok &= check(number_of_connected_components(results[1]) == 1, "one connected component after the collision");

  for (std::size_t i=0; i<times.size(); ++i) {
    Mesh union_mesh;
    ok &= check(PMP::corefine_and_compute_union(results_0[i], results_1[i], union_mesh), "union of the offsets");
    ok &= check(PMP::is_outward_oriented(results[i]), "outward-oriented offset");
    ok &= check(is_close(PMP::volume(results[i]), PMP::volume(union_mesh)), "offset is the union of the offsets");
  }

  return ok;
}

// contour elements, defining contour facets, and correspondence with the faces of the input mesh
bool test_contour_elements(const std::filesystem::path& filename)
{
  std::cout << "== contour elements" << std::endl;
  bool ok = true;

  using face_descriptor = boost::graph_traits<Mesh>::face_descriptor;

  const Mesh sm = read_triangle_mesh<Mesh>(filename);
  const std::size_t nf = num_faces(sm);

  // horizontal faces move four times more slowly
  std::map<face_descriptor, FT> weights;
  for (face_descriptor f : faces(sm))
    weights[f] = (PMP::compute_face_normal(f, sm).z() == 0) ? FT(-1) : FT(-0.25);
  const auto wm = boost::make_assoc_property_map(weights);

  // the face index map of the second skeleton reverses the order of the faces
  std::map<face_descriptor, std::size_t> reversed_ids;
  for (face_descriptor f : faces(sm))
    reversed_ids[f] = nf - 1 - static_cast<std::size_t>(f);

  auto ss = CGAL::create_straight_skeleton_3(sm, CGAL::parameters::face_weight_map(wm));
  auto ss_r = CGAL::create_straight_skeleton_3(sm, CGAL::parameters::face_weight_map(wm)
                                                                    .face_index_map(boost::make_assoc_property_map(reversed_ids)));
  if (!check(ss != nullptr && ss_r != nullptr, "skeletons with contour elements"))
    return false;

  auto weight = [&](const SheetSPtr& contour_sheet) {
    return weights.at(face_descriptor(static_cast<Mesh::size_type>(contour_sheet->input_faces().front())));
  };

  int id = 0;
  for (const NodeSPtr& node : ss->nodes()) {
    ok &= check(node->id() == id++, "node identifiers are positions");
    ok &= check(node->defining_contour_facets().size() == (node->is_contour() ? 3u : 4u), "contour facets of a node");
  }

  id = 0;
  for (const SpokeSPtr& spoke : ss->spokes()) {
    ok &= check(spoke->id() == id++, "spoke identifiers are positions");
    ok &= check(spoke->defining_contour_facets().size() == (spoke->is_contour() ? 2u : 3u), "contour facets of a spoke");
    if (!spoke->is_contour() && spoke->has_target()) {
      const FT duration = spoke->target()->time() - spoke->source()->time();
      ok &= check(spoke->source()->point() + duration * spoke->velocity() == spoke->target()->point(), "velocity");
    }
  }

  id = 0;
  for (const SheetSPtr& sheet : ss->sheets()) {
    ok &= check(sheet->id() == id++, "sheet identifiers are positions");
    const std::vector<SheetSPtr> facets = sheet->defining_contour_facets();
    if (sheet->is_contour()) {
      ok &= check(facets.size() == 1 && facets[0] == sheet, "contour facet of a contour sheet");
      continue;
    }

    // the plane of the sheet is f_0 / w_0 - f_1 / w_1 = 0, up to a positive factor
    if (!check(facets.size() == 2, "contour facets of a sheet")) {
      continue;
    }
    const K::Vector_3 expected = facets[0]->supporting_plane().orthogonal_vector() / weight(facets[0]) -
                                 facets[1]->supporting_plane().orthogonal_vector() / weight(facets[1]);
    const K::Vector_3 normal = sheet->supporting_plane().orthogonal_vector();
    ok &= check(CGAL::cross_product(normal, expected) == CGAL::NULL_VECTOR && normal * expected > 0, "sheet orientation");
    for (const NodeSPtr& node : sheet->nodes())
      ok &= check(sheet->supporting_plane().has_on(node->point()), "nodes of a sheet on its plane");
  }

  // all input faces are faces of contour sheets, and follow the face index map
  auto input_faces = [&](const Straight_skeleton_3& skeleton, const bool reversed) {
    std::set<std::vector<std::size_t> > result;
    for (const SheetSPtr& sheet : skeleton.sheets()) {
      if (!sheet->is_contour()) {
        continue;
      }
      std::vector<std::size_t> ids;
      for (std::size_t i : sheet->input_faces())
        ids.push_back(reversed ? nf - 1 - i : i);
      std::sort(ids.begin(), ids.end());
      result.insert(ids);
    }
    return result;
  };
  const std::set<std::vector<std::size_t> > ids = input_faces(*ss, false);
  std::set<std::size_t> all_ids;
  for (const std::vector<std::size_t>& v : ids)
    all_ids.insert(v.begin(), v.end());
  ok &= check(all_ids.size() == nf, "input faces of contour sheets");
  ok &= check(ids == input_faces(*ss_r, true), "input faces and face index map");

  // at time 0, only the contour is written: the perturbed polyhedron
  std::stringstream contour_obj;
  Mesh contour;
  ok &= check(CGAL::Straight_skeletons_3::IO::write_OBJ(contour_obj, *ss, FT(0), CGAL::parameters::stream_precision(17)) &&
              CGAL::IO::read_OBJ(contour_obj, contour) && CGAL::is_closed(contour) &&
              is_close(PMP::volume(contour), PMP::volume(sm)), "write_OBJ at time 0");

  return ok;
}

int main(int argc, char** argv)
{
  const std::filesystem::path cube_filename = (argc > 1) ? argv[1] : CGAL::data_file_path("meshes/cube.off");
  const std::filesystem::path pyramid_filename = (argc > 2) ? argv[2] : "data/pyramid.off";

  const Mesh cube = read_triangle_mesh<Mesh>(cube_filename);
  const Mesh pyramid = read_triangle_mesh<Mesh>(pyramid_filename);

  bool ok = true;
  ok &= test_API(cube);
  ok &= test_polyhedron_3(pyramid_filename);
  ok &= test_time_and_weights(cube);
  ok &= test_outward_collision("data/events_old/EdgeSplitEvent_outward.off");
  ok &= test_outward_collision("data/events_old/PierceEvent_outward.off");
  ok &= test_contour_elements(cube_filename);

  std::cout << (ok ? "Done" : "FAILED") << std::endl;
  return ok ? EXIT_SUCCESS : EXIT_FAILURE;
}
