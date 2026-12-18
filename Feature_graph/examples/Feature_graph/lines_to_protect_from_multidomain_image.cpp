#include <filesystem>

#include <CGAL/Image_3.h>
#include <CGAL/Exact_predicates_inexact_constructions_kernel.h>

// Multidomain lines detection
#include <CGAL/Mesh_3/Detect_features_in_image.h>

// Meshing definition
#include <CGAL/Mesh_triangulation_3.h>
#include <CGAL/Mesh_complex_3_in_triangulation_3.h>
#include <CGAL/Mesh_criteria_3.h>

#include <CGAL/make_mesh_3.h>
#include <CGAL/Mesh_domain_with_polyline_features_3.h>
#include <CGAL/Labeled_mesh_domain_3.h>

// #include <CGAL/Mesh_3/polylines_to_protect.h>
#include <CGAL/boost/graph/split_graph_into_polylines.h>
#include <CGAL/Feature_graph/detect_sharp_features.h>
// Undocumented headers
#include <CGAL/Feature_graph/internal/graph_merger.h>
#include <CGAL/Feature_graph/internal/graph_property_compacter.h>

/// [Meshing definition]
#ifdef CGAL_CONCURRENT_MESH_3
typedef CGAL::Parallel_tag Concurrency_tag;
#else
typedef CGAL::Sequential_tag Concurrency_tag;
#endif

typedef CGAL::Exact_predicates_inexact_constructions_kernel K;
typedef CGAL::Labeled_mesh_domain_3<K> Image_domain;
typedef CGAL::Mesh_domain_with_polyline_features_3<Image_domain> Mesh_domain;

typedef CGAL::Mesh_triangulation_3<Mesh_domain,CGAL::Default,Concurrency_tag>::type Tr;
typedef CGAL::Mesh_complex_3_in_triangulation_3<Tr> C3t3;

typedef CGAL::Mesh_criteria_3<Tr> Mesh_criteria;
/// [Meshing definition]

/// [Detector definition]
typedef CGAL::Feature_graph::Detect_sharp_features_on_labeled_image<K> Feature_graph_detector;
/// [Detector definition]

// To avoid verbose function and named parameters call
namespace params = CGAL::parameters;

template<typename P, typename G>
struct Polyline_visitor
{
  std::vector<std::vector<P> >& polylines;
  G& graph;
  Polyline_visitor(typename std::vector<std::vector<P> >& lines, G& p_graph)
    : polylines(lines), graph(p_graph)
  {}

  void start_new_polyline()
  {
    std::vector<P> V;
    polylines.push_back(V);
  }

  void add_node(typename boost::graph_traits<G>::vertex_descriptor vd)
  {
    std::vector<P>& polyline = polylines.back();
    polyline.push_back(graph[vd]);
  }

  void end_polyline()
  {
    // ignore degenerated polylines
    if(polylines.back().size() < 2)
      polylines.resize(polylines.size() - 1);
  }
};

template <typename Graph, typename GraphPointPropertyMap>
void make_graph_from_lines(const std::vector<std::vector<K::Point_3>>& lines,
                           Graph& graph, GraphPointPropertyMap& graph_points)
{
  using vertex_descriptor = typename boost::graph_traits<Graph>::vertex_descriptor;
  std::map<K::Point_3, vertex_descriptor> corner_to_vertex;
  std::size_t next_vertex_index = 0;
  auto add_vertex_to_graph = [&](const K::Point_3& p) {
    vertex_descriptor vd = boost::add_vertex(next_vertex_index++, graph);
    put(graph_points, vd, p);
    return vd;
  };
  for(const auto& line : lines)
  {
    auto [it, inserted] = corner_to_vertex.try_emplace(line.front(), vertex_descriptor{});
    if(inserted)
    {
      it->second = add_vertex_to_graph(line.front());
    }
    vertex_descriptor prev_vd = it->second;
    for(std::size_t i = 1; i + 1 < line.size(); ++i)
    {
      vertex_descriptor vd = add_vertex_to_graph(line[i]);
      boost::add_edge(prev_vd, vd, graph);
      prev_vd = vd;
    }
    auto [it_back, inserted_back] = corner_to_vertex.try_emplace(line.back(), vertex_descriptor{});
    if(inserted_back)
    {
      it_back->second = add_vertex_to_graph(line.back());
    }
    boost::add_edge(prev_vd, it_back->second, graph);
  }
}

int main(int argc, char* argv[])
{
  const std::filesystem::path filename =
    (argc > 1) ? argv[1] : CGAL::data_file_path("images/quadDomainCube.inr");

  /// [Loads image]
  CGAL::Image_3 image;
  if(!image.read(filename.string()))
  {
    std::cerr << "Error: Cannot read file " <<  filename << std::endl;
    return EXIT_FAILURE;
  }
  /// [Loads image]

  /// [Feature detection]
  Feature_graph_detector feature_graph_detector;
  const auto& feature_graph = feature_graph_detector(image);
  /// [Feature detection]

  /// [Multidomain lines detection]
  CGAL::Mesh_3::Detect_features_in_image triple_lines_detector;
  std::vector<std::vector<K::Point_3>> triple_lines
    = triple_lines_detector.template operator()<K::Point_3>(image);
  /// [Multidomain lines detection]

  /// [Feature merging]
  // Create a merged construction feature graph with points stored in a property map
  boost::adjacency_list<boost::listS, boost::listS, boost::undirectedS,
    boost::property<boost::vertex_index_t, std::size_t>> merged_construction_feature_graph;
  auto merged_feature_points = boost::make_vector_property_map<K::Point_3>(
    get(boost::vertex_index, merged_construction_feature_graph));
  make_graph_from_lines(triple_lines, merged_construction_feature_graph, merged_feature_points);
  std::size_t next_vertex_index = boost::num_vertices(merged_construction_feature_graph);
  // call to undocumented internal function for merging graphs with distance snapping
  CGAL::Feature_graph::internal::merge_graphs_with_distance_snapping<K>(
    std::max({image.vx(), image.vy(), image.vz()}),
    merged_construction_feature_graph, merged_feature_points,
    feature_graph, get(boost::vertex_bundle, feature_graph),
    next_vertex_index);
  // as elements are deleted, re-index the graph and associated property maps
  CGAL::Feature_graph::internal::compact_graph_and_property(merged_construction_feature_graph, merged_feature_points);
  boost::adjacency_list<boost::vecS, boost::vecS, boost::undirectedS, K::Point_3> merged_feature_graph;
  auto copy_points_to_merged = [&] (const auto& construction_vertex, const auto& merged_vertex) {
    merged_feature_graph[merged_vertex] = get(merged_feature_points, construction_vertex);
  };
  // Copy the merged construction graph into the final merged feature graph
  boost::copy_graph(merged_construction_feature_graph, merged_feature_graph,
      boost::vertex_copy(copy_points_to_merged));
  /// [Feature merging]

  /// [Domain creation from graph]
  std::vector<std::vector<K::Point_3>> lines_to_protect;
  Polyline_visitor visitor(lines_to_protect, merged_feature_graph);
  split_graph_into_polylines(merged_feature_graph, visitor);
  Mesh_domain domain
    = Mesh_domain::create_labeled_image_mesh_domain(image,
      params::input_features = lines_to_protect);
  /// [Domain creation from graph]

  CGAL::Bbox_3 bbox = domain.bbox();
  double diag = CGAL::sqrt(CGAL::square(bbox.xmax() - bbox.xmin()) +
                           CGAL::square(bbox.ymax() - bbox.ymin()) +
                           CGAL::square(bbox.zmax() - bbox.zmin()));
  double sizing_default = diag * 0.05;

  /// [Mesh criteria]
  /// Note that `edge_size` is needed with 1D-features, and should be larger than min(vx, vy, vz)
  Mesh_criteria criteria(params::edge_size(sizing_default)
    .edge_min_size(std::max({image.vx(), image.vy(), image.vz()}))
    .facet_angle(30)
    .facet_size(sizing_default)
    .facet_distance(sizing_default / 10)
    .cell_radius_edge_ratio(0)
    .cell_size(0)
  );
  /// [Mesh criteria]

  /// [Meshing]
  C3t3 c3t3 = CGAL::make_mesh_3<C3t3>(domain, criteria,
                                      params::no_exude(),
                                      params::no_perturb());
  /// [Meshing]

  // Output
  CGAL::dump_c3t3(c3t3, "out");

  return 0;
}