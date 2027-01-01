// Detect cones whose inliers are, on average, behind the apex.
//
// `Cone::parameters()` then scaled the u coordinates by a negative factor:
// max[0] < min[0], and `Shape_base::connected_component()` tried to allocate
// a bitmap of about 2^64 elements (std::length_error).

#include <CGAL/Simple_cartesian.h>
#include <CGAL/Random.h>
#include <CGAL/number_utils.h>
#include <CGAL/property_map.h>
#include <CGAL/Shape_detection/Efficient_RANSAC.h>

#include <cstdlib>
#include <exception>
#include <iostream>
#include <utility>
#include <vector>

using Kernel = CGAL::Simple_cartesian<double>;
using Point_with_normal = std::pair<Kernel::Point_3, Kernel::Vector_3>;
using Pwn_vector = std::vector<Point_with_normal>;
using Point_map = CGAL::First_of_pair_property_map<Point_with_normal>;
using Normal_map = CGAL::Second_of_pair_property_map<Point_with_normal>;
using Traits = CGAL::Shape_detection::Efficient_RANSAC_traits<
  Kernel, Pwn_vector, Point_map, Normal_map>;
using Efficient_ransac = CGAL::Shape_detection::Efficient_RANSAC<Traits>;
using Cone = CGAL::Shape_detection::Cone<Traits>;

int main()
{
  // Coordinates of the points (times 10), then directions of the normals
  const int data[][6] = {
    {  2,   3,  -9,    0,   1,   4},
    { -3,  -7,  -7,    5,   0,   1},
    { -7,  -1,  -9,    4,  -2,   3},
    { -1,   1,  -6,  -10,  -8,   0},
    { -7,   3,   1,   -4,  -5,   5},
    {  4,   1,  -3,   -1,  -9,  10},
    { -5,  -7,  10,   -4,  -3,   9},
    {  3,   8,  -6,    6,  -3,   3},
    {  7,   1,  -6,   -7,   8,   5},
    { -9,  -3,   1,   -1,   4,  -6},
    {  5,   1,  -8,    7,   3,  10},
    {-10,   5,   9,   -8,  -4, -10}
  };

  int nb_failures = 0;
  for(unsigned int seed = 0; seed < 100; ++seed) {
    CGAL::get_default_random() = CGAL::Random(seed);

    // `Efficient_RANSAC` reorders its input: fill it again for each seed
    Pwn_vector points;
    for(const auto& d : data) {
      const Kernel::Vector_3 n(d[3], d[4], d[5]);
      points.emplace_back(Kernel::Point_3(d[0] / 10., d[1] / 10., d[2] / 10.),
                          n / CGAL::approximate_sqrt(n.squared_length()));
    }

    Efficient_ransac ransac;
    ransac.set_input(points);
    ransac.add_shape_factory<Cone>();

    Efficient_ransac::Parameters parameters;
    parameters.probability = 0.01;
    parameters.min_points = 3;
    parameters.epsilon = 1.;
    parameters.cluster_epsilon = 0.1;
    parameters.normal_threshold = 0.3;

    try {
      ransac.detect(parameters);
    } catch(const std::exception& e) {
      std::cerr << "seed " << seed << ": exception: " << e.what() << std::endl;
      ++nb_failures;
    }
  }

  std::cout << nb_failures << " failure(s)" << std::endl;
  return nb_failures == 0 ? EXIT_SUCCESS : EXIT_FAILURE;
}
