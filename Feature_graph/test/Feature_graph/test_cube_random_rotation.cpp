// Benchmarking
#define CGAL_FEATURE_GRAPH_BENCHMARK
// Debugging
#define CGAL_FEATURE_GRAPH_DEBUG_OUTPUT_FILES
#include <CGAL/Feature_graph/internal/debugging_methods.h>

#include <CGAL/Image_3.h>
#include <CGAL/Exact_predicates_inexact_constructions_kernel.h>

#include <boost/graph/adjacency_list.hpp>

#include <CGAL/Feature_graph/detect_sharp_features.h>
#include "image_generator.h"

typedef CGAL::Exact_predicates_inexact_constructions_kernel K;

typedef CGAL::Feature_graph::Detect_sharp_features_on_labeled_image<K> Feature_graph_detector;

namespace params = CGAL::parameters;

// preserves order
template <typename FT, typename Point_3, typename Vector_3>
void rotate_points(
  const std::vector<Point_3>& points,
  std::vector<Point_3>& rotated_points,
  const FT& yaw, const FT& pitch, const FT& roll, const Vector_3& rotation_center)
{
  rotated_points.clear();
  rotated_points.reserve(points.size());
  for (const auto& point : points)
  {
    const Vector_3& rotated_point = rotate_vector_around(yaw, pitch, roll, Vector_3(CGAL::ORIGIN, point), rotation_center);
    rotated_points.push_back(CGAL::ORIGIN + rotated_point);
  }
}

template <typename FT, typename Point_3, typename Vector_3>
void rotate_polylines(
  const std::vector<std::vector<Point_3>>& polylines,
  std::vector<std::vector<Point_3>>& rotated_lines,
  const FT& yaw, const FT& pitch, const FT& roll, const Vector_3& rotation_center)
{
  rotated_lines.clear();
  rotated_lines.reserve(polylines.size());
  for (const auto& line : polylines)
  {
    std::vector<Point_3>& rotated_line = rotated_lines.emplace_back();
    rotate_points(line, rotated_line, yaw, pitch, roll, rotation_center);
  }
}


template <typename K, typename Feature_graph>
std::pair<typename K::FT, typename K::Point_3>
feature_graph_maximum_squared_distance_to_corners(
  const Feature_graph& feature_graph, const std::vector<typename K::Point_3>& corners)
{
  using FT = typename K::FT;
  using Point_3 = typename K::Point_3;
  using Vector_3 = typename K::Vector_3;
  using Segment_3 = typename K::Segment_3;
  FT max_squared_distance = 0.0;
  Point_3 max_point;
  for (const auto& feature_vertex : boost::make_iterator_range(boost::vertices(feature_graph)))
  {
    if (boost::out_degree(feature_vertex, feature_graph) == 2)
      continue;
    FT min_squared_distance = std::numeric_limits<FT>::max();
    for (const auto& point : corners)
    {
      const Point_3 feature_point = feature_graph[feature_vertex];
      const FT& squared_distance = CGAL::squared_distance(feature_point, point);
      if (squared_distance < min_squared_distance)
        min_squared_distance = squared_distance;
    }
    if (min_squared_distance > max_squared_distance)
    {
      max_squared_distance = min_squared_distance;
      max_point = feature_graph[feature_vertex];
    }
  }
  return {max_squared_distance, max_point};
}

// subdivides the feature graph edges into points to measure long edges
template <typename K, typename Feature_graph>
std::pair<typename K::FT, typename K::Point_3>
feature_graph_maximum_squared_distance_to_polylines(
  const Feature_graph& feature_graph, const std::vector<std::vector<typename K::Point_3>>& polylines,
  const std::size_t subdivision = 4)
{
  using FT = typename K::FT;
  using Point_3 = typename K::Point_3;
  using Vector_3 = typename K::Vector_3;
  using Segment_3 = typename K::Segment_3;
  FT max_squared_distance = 0.0;
  Point_3 max_point;
  for (const auto& feature_edge : boost::make_iterator_range(boost::edges(feature_graph)))
  {
    const Point_3& feature_source = feature_graph[boost::source(feature_edge, feature_graph)];
    const Point_3& feature_target = feature_graph[boost::target(feature_edge, feature_graph)];
    for (std::size_t i = 0; i < subdivision; ++i)
    {
      // linear interpolation
      const FT t = FT(i) / FT(subdivision-1);
      const Point_3 subdivided_point = CGAL::ORIGIN + (Vector_3(CGAL::ORIGIN, feature_source) * (FT(1) - t) +
                                                       Vector_3(CGAL::ORIGIN, feature_target) * t);
      FT min_distance = std::numeric_limits<FT>::max();
      for (const auto& line : polylines)
        for (std::size_t point_index = 1; point_index < line.size(); ++point_index)
        {
          const Point_3& point = line[point_index - 1];
          const Point_3& next_point = line[point_index];
          const Segment_3 segment(point, next_point);
          const FT& squared_distance = CGAL::squared_distance(subdivided_point, segment);
          if (squared_distance < min_distance)
            min_distance = squared_distance;
        }
      if (min_distance > max_squared_distance)
      {
        max_squared_distance = min_distance;
        max_point = subdivided_point;
      }
    }
  }
  return {max_squared_distance, max_point};
}

template <typename Feature_graph>
std::size_t count_feature_graph_corners(const Feature_graph& feature_graph)
{
  std::size_t corner_count = 0;
  for (const auto& vertex : boost::make_iterator_range(boost::vertices(feature_graph)))
  {
    if (boost::out_degree(vertex, feature_graph) != 2)
      ++corner_count;
  }
  return corner_count;
}

#ifdef CGAL_FEATURE_GRAPH_DEBUG_OUTPUT_FILES
template <typename Point_3>
void output_polylines(const std::string& filename, const std::vector<std::vector<Point_3>>& polylines)
{
  std::ofstream ofs(filename);
  for (const auto& line : polylines)
  {
    ofs << line.size() << " ";
    for (const auto& point : line)
      ofs << point << " ";
    ofs << std::endl;
  }
  ofs.close();
}
#endif

int main(int argc, char* argv[])
{
  using FT = typename K::FT;
  using Vector_3 = typename K::Vector_3;
  using Point_3 = typename K::Point_3;
  std::size_t iterations = argc > 1 ? std::stoul(argv[1]) : 10;
  std::size_t image_dimension = argc > 2 ? std::stoul(argv[2]) : 32;
  int random_seed = argc > 3 ? std::stoi(argv[3]) : 0; // -1 means use current time as seed

  const FT& max_angle = FT(3.14159265358979323846) * FT(2);

  unsigned int seed = static_cast<unsigned int>(random_seed < 0 ? std::time(0) : random_seed);
  std::srand(seed);
  if (random_seed < 0)
    std::cout << "random seed is " << seed << std::endl;

  // Put image between (0,0,0) and (1,1,1)
  // since the image is shifted by .5, subtract 1 from the dimension to get the correct voxel size
  const FT& image_vx = FT(1) / FT(image_dimension-1);
  const FT& image_vy = FT(1) / FT(image_dimension-1);
  const FT& image_vz = FT(1) / FT(image_dimension-1);

  std::cout << "Image dimensions: " << image_dimension << "x" << image_dimension << "x" << image_dimension << " (" << image_vx << "," << image_vy << "," << image_vz << ")" << std::endl;

  std::vector<std::vector<Point_3>> default_expected_lines;
  default_expected_lines.push_back({Point_3(0,0,0), Point_3(1,0,0)});
  default_expected_lines.push_back({Point_3(1,0,0), Point_3(1,1,0)});
  default_expected_lines.push_back({Point_3(1,1,0), Point_3(0,1,0)});
  default_expected_lines.push_back({Point_3(0,1,0), Point_3(0,0,0)});
  default_expected_lines.push_back({Point_3(0,0,1), Point_3(1,0,1)});
  default_expected_lines.push_back({Point_3(1,0,1), Point_3(1,1,1)});
  default_expected_lines.push_back({Point_3(1,1,1), Point_3(0,1,1)});
  default_expected_lines.push_back({Point_3(0,1,1), Point_3(0,0,1)});
  default_expected_lines.push_back({Point_3(0,0,0), Point_3(0,0,1)});
  default_expected_lines.push_back({Point_3(0,1,0), Point_3(0,1,1)});
  default_expected_lines.push_back({Point_3(1,0,0), Point_3(1,0,1)});
  default_expected_lines.push_back({Point_3(1,1,0), Point_3(1,1,1)});
  std::vector<std::vector<Point_3>> rotated_expected_lines;

  std::vector<Point_3> expected_corners = {
    Point_3(0,0,0), Point_3(0,0,1), Point_3(0,1,0), Point_3(0,1,1),
    Point_3(1,0,0), Point_3(1,0,1), Point_3(1,1,0), Point_3(1,1,1)
  };
  std::vector<Point_3> rotated_expected_corners;

  const FT resampling_error = 2 * CGAL::sqrt(FT(2)); // take diagonal of a surfel to cover unlucky cases (rotation resampling is on a grid).
  const FT& max_distance_threshold = image_vx * resampling_error;
  const FT& max_squared_distance_threshold = max_distance_threshold * max_distance_threshold;

#ifdef CGAL_FEATURE_GRAPH_DEBUG_OUTPUT_FILES
    output_polylines("out/expected_lines.polylines.txt", default_expected_lines);
    CGAL::Image_3 image = create_cube_image(image_dimension, image_dimension, image_dimension, 1.,
                                            image_vx, image_vy, image_vz);
    CGAL::_writeImage(image.image(), "out/input_image.inr");
#endif

  FT measured_max_distance = 0;
  std::size_t measured_max_distance_index = 0;
  Point_3 measured_max_distance_point;
  FT measured_max_corner_distance = 0;
  std::size_t measured_max_corner_distance_index = 0;
  Point_3 measured_max_corner_distance_point;
  for (std::size_t iter = 0; iter < iterations; ++iter)
  {
    std::cout << "Iteration " << iter << ":" << std::endl;
    CGAL::Feature_graph::internal::debug::debug_output_file_prefix = "out/iter_" + std::to_string(iter) + "_";
    // make input and expected
    const FT& rand_yaw = std::rand() / (static_cast<FT>(RAND_MAX) / max_angle);
    const FT& rand_pitch = std::rand() / (static_cast<FT>(RAND_MAX) / max_angle);
    const FT& rand_roll = std::rand() / (static_cast<FT>(RAND_MAX) / max_angle);
    const Vector_3 rotation_center(.5, .5, .5);
    rotated_expected_lines.clear();
    rotate_polylines(default_expected_lines, rotated_expected_lines, rand_yaw, rand_pitch, rand_roll, rotation_center);
    rotated_expected_corners.clear();
    rotate_points(expected_corners, rotated_expected_corners, rand_yaw, rand_pitch, rand_roll, rotation_center);
    CGAL::Image_3 image = create_rotated_cube_image<K>(
      image_dimension, image_dimension, image_dimension, .5,
      image_vx, image_vy, image_vz,
      rand_yaw, rand_pitch, rand_roll,
      rotation_center
    );
#ifdef CGAL_FEATURE_GRAPH_DEBUG_OUTPUT_FILES
    CGAL::_writeImage(image.image(), (CGAL::Feature_graph::internal::debug::debug_output_file_prefix + "rotated_input_image.inr").c_str());
    output_polylines(CGAL::Feature_graph::internal::debug::debug_output_file_prefix + "rotated_lines.polylines.txt", rotated_expected_lines);
#endif
    // compute feature graph
    Feature_graph_detector feature_graph_detector;
    const auto& feature_graph = feature_graph_detector(image);
    // check result
    const auto& [max_squared_distance, max_point] = feature_graph_maximum_squared_distance_to_polylines<K>(feature_graph, rotated_expected_lines);
    const FT& max_distance = CGAL::sqrt(max_squared_distance);
    std::cout << iter << ": max squared distance = " << max_distance << " / " << max_distance_threshold << " at point " << max_point << " (" << static_cast<int>(max_distance / max_distance_threshold * 100) << "%)" << std::endl;
    assert(max_squared_distance <= max_squared_distance_threshold);
    if (max_distance > measured_max_distance)
    {
      measured_max_distance = max_distance;
      measured_max_distance_index = iter;
      measured_max_distance_point = max_point;
    }
    const auto& [max_squared_distance_corners, max_corner_point] = feature_graph_maximum_squared_distance_to_corners<K>(feature_graph, rotated_expected_corners);
    const FT& max_corner_distance = CGAL::sqrt(max_squared_distance_corners);
    std::cout << iter << ": max corner squared distance = " << max_corner_distance << " / " << max_distance_threshold << " at point " << max_corner_point << " (" << static_cast<int>(max_corner_distance / max_distance_threshold * 100) << "%)" << std::endl;
    assert(max_squared_distance_corners <= max_squared_distance_threshold);
    if (max_corner_distance > measured_max_corner_distance)
    {
      measured_max_corner_distance = max_corner_distance;
      measured_max_corner_distance_index = iter;
      measured_max_corner_distance_point = max_corner_point;
    }
    const std::size_t corner_count = count_feature_graph_corners(feature_graph);
    std::cout << iter << ": corner count = " << corner_count << " / " << rotated_expected_corners.size() << std::endl;
    assert(corner_count == rotated_expected_corners.size());
  }

  std::cout << "Over " << iterations << " iterations:" << std::endl;
  std::cout << "Measured max distance = " << measured_max_distance << " / " << max_distance_threshold << " at iteration " << measured_max_distance_index << " at point " << measured_max_distance_point << " (" << static_cast<int>(measured_max_distance / max_distance_threshold * 100) << "%)" << std::endl;
  std::cout << "Measured max corner distance = " << measured_max_corner_distance << " / " << max_distance_threshold << " at iteration " << measured_max_corner_distance_index << " at point " << measured_max_corner_distance_point << " (" << static_cast<int>(measured_max_corner_distance / max_distance_threshold * 100) << "%)" << std::endl;
  return EXIT_SUCCESS;
}