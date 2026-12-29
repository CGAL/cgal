/*! \file relatively_simple.cpp
 * Inserting a polygon with holes, the outer boundary of which is relatively
 * simple, into a polygon set. The polygon consists of nested triangles, which
 * are alternately filled and empty. The apex of each triangle touches the
 * midpoint of the base of the enclosing triangle. The number of triangles can be
 * given on the command line.
 */

#include <cstdlib>
#include <iostream>
#include <iterator>
#include <vector>

#include <CGAL/Exact_predicates_exact_constructions_kernel.h>
#include <CGAL/Polygon_2.h>
#include <CGAL/Polygon_with_holes_2.h>
#include <CGAL/Polygon_set_2.h>
#include <CGAL/draw_polygon_set_2.h>

#include "print_utils.h"

using Kernel = CGAL::Exact_predicates_exact_constructions_kernel;
using FT = Kernel::FT;
using Point_2 = Kernel::Point_2;
using Polygon_2 = CGAL::Polygon_2<Kernel>;
using Polygon_with_holes_2 = CGAL::Polygon_with_holes_2<Kernel>;
using Polygon_set_2 = CGAL::Polygon_set_2<Kernel>;

int main(int argc, char* argv[]) {
  const int n = (argc > 1) ? std::atoi(argv[1]) : 5;
  if (n <= 0) {
    std::cerr << "The number of triangles must be positive." << std::endl;
    return EXIT_FAILURE;
  }

  // Each triangle is scaled by 3/7 with respect to the enclosing one. (The ratio
  // must be smaller than 1/2.) Start with a size that yields integers only.
  FT size = 1;                          // half the base; the height is 2 * size
  for (int i = 1; i < n; ++i) size *= 7;

  // Construct the outermost triangle.
  FT x = 2 * size;                      // the base
  Polygon_2 outer;
  if (n > 1) outer.push_back(Point_2(x, 0));
  outer.push_back(Point_2(x, size));
  outer.push_back(Point_2(0, 0));
  outer.push_back(Point_2(x, -size));
  if (n > 1) outer.push_back(Point_2(x, 0));

  // Traverse the lower halves inwards, and then the upper halves outwards.
  std::vector<Point_2> upper;
  int dir = -1;
  for (int i = 1; i < n; ++i) {
    size = size * 3 / 7;
    x += dir * 2 * size;
    outer.push_back(Point_2(x, -size));
    upper.push_back(Point_2(x, size));
    if (i < n - 1) {
      outer.push_back(Point_2(x, 0));
      upper.push_back(Point_2(x, 0));
    }
    dir = -dir;
  }
  outer.insert(outer.vertices_end(), upper.rbegin(), upper.rend());

  // Construct a polygon that has a single boundary and no holes.
  Polygon_with_holes_2 P(outer);
  std::cout << "P = "; print_polygon_with_holes(P);

  // Insert the polygon into a set, and extract the polygons with holes.
  Polygon_set_2 S;
  S.insert(P);
  std::vector<Polygon_with_holes_2> res;
  S.polygons_with_holes(std::back_inserter(res));
  std::cout << "The set contains " << res.size() << " polygon(s) with holes:" << std::endl;
  for (const auto& pwh : res) print_polygon_with_holes(pwh);

  CGAL::draw(S);

  return EXIT_SUCCESS;
}
