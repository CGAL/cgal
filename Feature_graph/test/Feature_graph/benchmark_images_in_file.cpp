// This file is a helper to launching the feature graph method using precomputed sharpness and normal data
// Benchmarking
#define CGAL_FEATURE_GRAPH_BENCHMARK
// Debugging
#define CGAL_FEATURE_GRAPH_DEBUG_OUTPUT_FILES

#include <cstdlib>
#include <filesystem>
#include <iostream>

#include <CGAL/Image_3.h>
#include <CGAL/Exact_predicates_inexact_constructions_kernel.h>

#include <CGAL/Feature_graph/detect_sharp_features.h>
#include <CGAL/Feature_graph/Image_AmbrosioTortorelli.h>

#ifdef CGAL_FEATURE_GRAPH_DEBUG_OUTPUT_FILES
#include <CGAL/Feature_graph/internal/debugging_methods.h>
#endif

typedef CGAL::Exact_predicates_inexact_constructions_kernel K;

typedef CGAL::Feature_graph::Detect_sharp_features_on_labeled_image<K> Feature_graph_detector;

int main(int argc, char* argv[])
{
  if (argc != 2)
  {
    std::cerr << "Usage: " << argv[0] << " <image-file>" << std::endl;
    return EXIT_FAILURE;
  }

  const std::filesystem::path filename(argv[1]);

#ifdef CGAL_FEATURE_GRAPH_DEBUG_OUTPUT_FILES
  CGAL::Feature_graph::internal::debug::debug_output_file_prefix = "out/" + filename.stem().string() + "_";
#endif

  std::cout << "Processing image: " << filename << std::endl;

  CGAL::Image_3 image;
  if (!image.read(filename.string()))
  {
    std::cerr << "Error: Cannot read file " << filename << std::endl;
    return EXIT_FAILURE;
  }
  // Cache sharpness measure and normal estimation for the image
  std::filesystem::path chache_filename_prefix = filename;
  chache_filename_prefix.replace_extension("");
  const std::string chache_filename_prefix_str = chache_filename_prefix.string();
  const std::filesystem::path sharpness_point_set_filename = chache_filename_prefix_str + "_sharpness";
  const std::filesystem::path normal_point_set_filename = chache_filename_prefix_str + "_normals";
  CGAL::Feature_graph::Image_AmbrosioTortorelli<K::Vector_3> estimator;
  bool sharpness_exists = std::filesystem::exists(sharpness_point_set_filename);
  bool normal_exists = std::filesystem::exists(normal_point_set_filename);
  if (!sharpness_exists || !normal_exists)
  {
    estimator = CGAL::Feature_graph::Image_AmbrosioTortorelli<K::Vector_3>(image);
    if (!sharpness_exists)
    {
      std::ofstream sharpness_out(sharpness_point_set_filename, std::ios::binary);
      estimator.write_sharpness(sharpness_out);
    }
    if (!normal_exists)
    {
      std::ofstream normal_out(normal_point_set_filename, std::ios::binary);
      estimator.write_normals(normal_out);
    }
  }
  else
  {
    std::ifstream sharpness_in(sharpness_point_set_filename, std::ios::binary);
    estimator.read_sharpness(sharpness_in);
    std::ifstream normal_in(normal_point_set_filename, std::ios::binary);
    estimator.read_normals(normal_in);
  }

  Feature_graph_detector feature_graph_detector;
  feature_graph_detector(image,
    CGAL::parameters::sharpness_estimator(estimator.sharpness_estimator())
                   .normal_estimator(estimator.normal_estimator()));
  return 0;
}