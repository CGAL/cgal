#include <CGAL/Epick_d.h>
#include <CGAL/Exact_rational.h>
#include <CGAL/determinant.h>
#include <CGAL/Random.h>

#include <array>
#include <cassert>
#include <iostream>
#include <vector>

typedef CGAL::Epick_d<CGAL::Dimension_tag<6> >  K;
typedef K::Point_d                              Point;
typedef CGAL::Exact_rational                    ET;
typedef std::array<std::array<double, 6>, 7>    Coordinates;

CGAL::Orientation exact_orientation(const Coordinates& c)
{
  ET m[6][6];
  for(int i = 0; i < 6; ++i)
    for(int j = 0; j < 6; ++j)
      m[i][j] = ET(c[j+1][i]) - ET(c[0][i]);

  return CGAL::sign(CGAL::determinant(
    m[0][0], m[0][1], m[0][2], m[0][3], m[0][4], m[0][5],
    m[1][0], m[1][1], m[1][2], m[1][3], m[1][4], m[1][5],
    m[2][0], m[2][1], m[2][2], m[2][3], m[2][4], m[2][5],
    m[3][0], m[3][1], m[3][2], m[3][3], m[3][4], m[3][5],
    m[4][0], m[4][1], m[4][2], m[4][3], m[4][4], m[4][5],
    m[5][0], m[5][1], m[5][2], m[5][3], m[5][4], m[5][5]));
}

int main()
{
  CGAL::Random random(0);
  K k;

  int nb_errors = 0;
  for(int column = 0; column < 5; ++column) {
    for(int row = 0; row < 6; ++row) {
      for(int n = 0; n < 50; ++n) {
        Coordinates c;
        for(std::array<double, 6>& p : c)
          for(double& x : p)
            x = random.get_double(-1., 1.);
        c[0].fill(0.);

        // The entry (row, column) dominates its column.
        for(int i = 0; i < 6; ++i)
          if(i != row)
            c[column+1][i] *= 1e-9;

        // The last point is, up to rounding, in the hyperplane of the others.
        c[6].fill(0.);
        for(int j = 1; j < 6; ++j) {
          const double w = random.get_double(-1., 1.);
          for(int i = 0; i < 6; ++i)
            c[6][i] += w * c[j][i];
        }

        std::vector<Point> points;
        for(const std::array<double, 6>& p : c)
          points.emplace_back(p.begin(), p.end());

        if(k.orientation_d_object()(points.begin(), points.end()) != exact_orientation(c))
          ++nb_errors;
      }
    }
  }

  std::cout << nb_errors << " wrong orientations" << std::endl;
  assert(nb_errors == 0);
  return nb_errors == 0 ? 0 : 1;
}
