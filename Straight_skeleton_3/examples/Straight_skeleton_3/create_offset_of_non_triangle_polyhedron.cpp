#include <CGAL/Exact_predicates_exact_constructions_kernel.h>
#include <CGAL/Surface_mesh.h>

#include <CGAL/create_offset_polyhedra_3.h>

#include <CGAL/IO/Color.h>
#include <CGAL/IO/polygon_mesh_io.h>
#include <CGAL/Polygon_mesh_processing/remesh_planar_patches.h>
#include <CGAL/Polygon_mesh_processing/triangulate_faces.h>
#include <CGAL/property_map.h>
#include <CGAL/Real_timer.h>
#include <CGAL/unordered_flat_map.h>

#include <cstdlib>
#include <filesystem>
#include <iostream>
#include <set>
#include <sstream>
#include <vector>

using K = CGAL::Exact_predicates_exact_constructions_kernel;
using FT = K::FT;
using Point_3 = K::Point_3;

using Mesh = CGAL::Surface_mesh<Point_3>;
using edge_descriptor = boost::graph_traits<Mesh>::edge_descriptor;
using halfedge_descriptor = boost::graph_traits<Mesh>::halfedge_descriptor;
using face_descriptor = boost::graph_traits<Mesh>::face_descriptor;

namespace PMP = CGAL::Polygon_mesh_processing;

// Generate a unique color based on face index
CGAL::IO::Color generate_color(const std::size_t index)
{
  // simple hash-like coloring scheme to generate distinct colors
  unsigned char r = (index * 73) % 256;
  unsigned char g = (index * 127) % 256;
  unsigned char b = (index * 181) % 256;
  return { r, g, b };
}

// visitor to preserve face colors during triangulation
template <typename ColorMap>
struct Color_preserving_visitor
  : public PMP::Triangulate_faces::Default_visitor<Mesh>
{
  ColorMap color_map;
  CGAL::IO::Color original_color;

  Color_preserving_visitor(ColorMap cm) : color_map(cm) {}

  void before_subface_creations(face_descriptor f_old)
  {
    original_color = get(color_map, f_old);
  }

  void after_subface_created(face_descriptor f_new)
  {
    put(color_map, f_new, original_color);
  }
};

int main(int argc, char** argv)
{
  const std::filesystem::path filename = (argc > 1) ? argv[1] : CGAL::data_file_path("meshes/3torus.off");

  Mesh sm;
  if(!CGAL::IO::read_polygon_mesh(filename, sm) || CGAL::is_empty(sm) || !is_valid_face_graph(sm)) {
    std::cerr << "Error: failed to read input " << filename << std::endl;
    return EXIT_FAILURE;
  }

  std::cout << "Input mesh: " << vertices(sm).size() << " vertices, " << faces(sm).size() << " faces" << std::endl;

  // Color the original mesh with unique colors *before* triangulation
  auto input_color_map = get(CGAL::dynamic_face_property_t<CGAL::IO::Color>(), sm);
  std::size_t face_index = 0;
  for (face_descriptor f : faces(sm))
    put(input_color_map, f, generate_color(face_index++));

  CGAL::IO::write_OFF("colored_input.off", sm, CGAL::parameters::face_color_map(input_color_map).stream_precision(17));

  // the input must be a triangle mesh
  if (!CGAL::is_triangle_mesh(sm)) {
    std::cout << "Triangulating input mesh..." << std::endl;
    Color_preserving_visitor color_visitor(input_color_map);
    PMP::triangulate_faces(sm, CGAL::parameters::visitor(color_visitor));
  }

  std::cout << "Triangulated input mesh: " << vertices(sm).size() << " vertices, " << faces(sm).size() << " faces" << std::endl;

  // sorted times: the i-th result is the offset polyhedron at time offset_times[i]
  const std::vector<FT> offset_times = { 0.1, 0.2, 0.3 };

  // weights are positive: faces move outward
  CGAL::Constant_property_map<face_descriptor, FT> face_weight_map(1);

  std::vector<Mesh> results;
  results.reserve(offset_times.size());

  CGAL::Real_timer timer;
  timer.start();

  // correspondence maps from output faces to input faces, one per offset time
  std::vector<CGAL::unordered_flat_map<face_descriptor, std::vector<face_descriptor>>> offset_faces_to_input_faces(offset_times.size());

  // Main call
  bool success = CGAL::create_straight_skeleton_and_offset_polyhedra_3(
    sm, offset_times, results,
    CGAL::parameters::face_weight_map(face_weight_map),
    CGAL::parameters::face_to_faces_map(boost::make_assoc_property_map(offset_faces_to_input_faces[0])),
    CGAL::parameters::face_to_faces_map(boost::make_assoc_property_map(offset_faces_to_input_faces[1])),
    CGAL::parameters::face_to_faces_map(boost::make_assoc_property_map(offset_faces_to_input_faces[2])));

  timer.stop();
  std::cout << "Elapsed: " << timer.time() << std::endl;

  if (!success) {
    std::cerr << "Error: failed to create offset polyhedra." << std::endl;
    return EXIT_FAILURE;
  }

  // save the results
  for (std::size_t i=0; i<results.size(); ++i) {
    const FT offset_time = offset_times[i];
    const Mesh& result_sm = results[i];

    std::cout << "Offset polyhedron @ " << offset_time << ": " << vertices(result_sm).size() << " vertices, "
                                                                << faces(result_sm).size() << " faces (triangulated)" << std::endl;

    // Create a color property map for this result using the face to faces map.
    // An output face can originate from several coplanar input faces: we use the color of the first one.
    auto result_color_map = get(CGAL::dynamic_face_property_t<CGAL::IO::Color>(), result_sm);
    for (face_descriptor f : faces(result_sm))
      put(result_color_map, f, get(input_color_map, offset_faces_to_input_faces[i][f].front()));

    std::stringstream out_ss;
    out_ss << "result_" << offset_time << ".off";

    if (!CGAL::IO::write_OFF(out_ss.str(), result_sm,
                             CGAL::parameters::face_color_map(result_color_map)
                                              .stream_precision(17))) {
      std::cerr << "Error: failed to write result " << out_ss.str() << std::endl;
      return EXIT_FAILURE;
    }

    // Now, let's simplify the mesh to go back to the original (non-triangulated) faces.
    //
    // We proceed by flooding the output mesh, assigning the same region ID to faces that
    // are edge-adjacent and that have the same input faces as ancestors (using the face to faces map).
    // Note that input faces can thus correspond to several regions in the output.
    std::vector<std::size_t> region_ids(num_faces(result_sm));
    std::vector<face_descriptor> region_to_input_face;
    std::vector<bool> visited(num_faces(result_sm), false);
    for (face_descriptor f : faces(result_sm)) {
      if (visited[f])
        continue;

      const std::size_t current_region_id = region_to_input_face.size();
      const std::vector<face_descriptor>& input_faces = offset_faces_to_input_faces[i][f];
      region_to_input_face.push_back(input_faces.front());

      std::vector<face_descriptor> stack = { f };
      while (!stack.empty()) {
        face_descriptor current = stack.back();
        stack.pop_back();
        if (visited[current])
          continue;
        visited[current] = true;
        region_ids[current] = current_region_id;
        for (halfedge_descriptor h : halfedges_around_face(halfedge(current, result_sm), result_sm)) {
          face_descriptor neighbor = face(opposite(h, result_sm), result_sm);
          if (neighbor != Mesh::null_face() && !visited[neighbor] &&
              offset_faces_to_input_faces[i][neighbor] == input_faces)
            stack.push_back(neighbor);
        }
      }
    }

    // Identify corners. As the construction is performed in general position, each vertex
    // of an offset polyhedron is incident to exactly three facets of the offset polyhedron:
    // corners are the vertices whose three incident facets belong to three different regions.
    std::vector<std::size_t> corner_ids(num_vertices(result_sm), std::size_t(-1));
    std::size_t nb_corners = 0;
    for (auto v : vertices(result_sm)) {
      std::set<std::size_t> incident_regions;
      for (face_descriptor f : faces_around_target(halfedge(v, result_sm), result_sm)) {
        incident_regions.insert(region_ids[f]);
      }

      if (incident_regions.size() == 3) {
        corner_ids[v] = nb_corners++;
      }
    }

    // Identify patch borders: edges whose incident faces have different regions
    std::vector<bool> patch_borders(num_edges(result_sm), false);
    for (edge_descriptor e : edges(result_sm)) {
      halfedge_descriptor h = halfedge(e, result_sm);
      patch_borders[e] = (region_ids[face(h, result_sm)] != region_ids[face(opposite(h, result_sm), result_sm)]);
    }

    const std::size_t nb_regions = region_to_input_face.size();
    std::cout << "Identified " << nb_regions << " regions and " << nb_corners << " corners" << std::endl;

    // Now, let's remesh
    Mesh remeshed_sm;
    std::vector<std::size_t> remesh_face_patches(num_faces(result_sm));

    PMP::remesh_almost_planar_patches(result_sm, remeshed_sm,
                                      nb_regions, nb_corners,
                                      CGAL::make_random_access_property_map(region_ids),
                                      CGAL::make_random_access_property_map(corner_ids),
                                      CGAL::make_random_access_property_map(patch_borders),
                                      CGAL::parameters::default_values(),
                                      CGAL::parameters::do_not_triangulate_faces(true)
                                                       .face_patch_map(CGAL::make_random_access_property_map(remesh_face_patches)));

    std::cout << "Remeshed offset polyhedron @ " << offset_time << ": " << vertices(remeshed_sm).size() << " vertices, "
                                                                        << faces(remeshed_sm).size() << " faces" << std::endl;

    // Reassign colors to remeshed faces based on their patch IDs
    auto remeshed_color_map = get(CGAL::dynamic_face_property_t<CGAL::IO::Color>(), remeshed_sm);
    for (face_descriptor f : faces(remeshed_sm)) {
      const face_descriptor input_face = region_to_input_face[remesh_face_patches[f]];
      put(remeshed_color_map, f, get(input_color_map, input_face));
    }

    std::stringstream out_rss;
    out_rss << "remeshed_result_" << offset_time << ".off";

    if (!CGAL::IO::write_OFF(out_rss.str(), remeshed_sm,
                             CGAL::parameters::face_color_map(remeshed_color_map)
                                              .stream_precision(17))) {
      std::cerr << "Error: failed to write result " << out_rss.str() << std::endl;
      return EXIT_FAILURE;
    }
  }

  std::cout << "Done" << std::endl;
  return EXIT_SUCCESS;
}
