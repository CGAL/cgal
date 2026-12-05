#include <CGAL/Exact_predicates_inexact_constructions_kernel.h>

#include <CGAL/Delaunay_triangulation_2.h>
#include <CGAL/IO/read_points.h>
#include <CGAL/Timer.h>

#include <boost/iterator/function_output_iterator.hpp>

#include <iostream>
#include <fstream>
#include <string>
#include <vector>

typedef CGAL::Exact_predicates_inexact_constructions_kernel  K;
typedef CGAL::Delaunay_triangulation_2<K> Delaunay;
typedef K::Point_3                                     Point_3;
typedef K::Point_2                                     Point;



int main(int argc, char **argv)
{
  std::vector<Point> points;
  /*
  auto out = boost::make_function_output_iterator(
    [&points](const Point_3& p) { points.emplace_back(p.x(), p.y()); });

  // The value type can't be deduced from a function_output_iterator,
  // so pass it explicitly as the first template argument.
  if (!CGAL::IO::read_points<Point_3>(argv[1], out)) {
    std::cerr << "Error: cannot read " << argv[1] << '\n';
    return EXIT_FAILURE;
  }
    */

  std::vector<Point_3> points_3;
  CGAL::IO::read_points<Point_3>(argv[1], std::back_inserter(points_3));
  points.resize(points_3.size());
  for(int i = 0; i < points_3.size(); ++i){
    points[i] = Point(points_3[i].x(), points_3[i].y());
  }
  CGAL::Timer t;
  t.start();
  Delaunay delaunay;
  delaunay.insert(points.begin(), points.end());
  t.stop();
  std::cout << t.time() << " seconds\n";

 return 0;
}
