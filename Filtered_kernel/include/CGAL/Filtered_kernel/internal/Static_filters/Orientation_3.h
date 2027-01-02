// Copyright (c) 2001,2004  INRIA Sophia-Antipolis (France).
// All rights reserved.
//
// This file is part of CGAL (www.cgal.org)
//
// $URL$
// $Id$
// SPDX-License-Identifier: LGPL-3.0-or-later OR LicenseRef-Commercial
//
//
// Author(s)     : Sylvain Pion

#ifndef CGAL_INTERNAL_STATIC_FILTERS_ORIENTATION_3_H
#define CGAL_INTERNAL_STATIC_FILTERS_ORIENTATION_3_H

#include <CGAL/determinant.h>
#include <CGAL/enum.h>
#include <CGAL/Filtered_kernel/internal/Static_filters/Static_filter_error.h>
#include <CGAL/Filtered_kernel/internal/Static_filters/tools.h>
#include <CGAL/Profile_counter.h>
#include <CGAL/utils_classes.h>
#include <cmath>
#include <algorithm>
#include <array>

namespace CGAL { namespace internal { namespace Static_filters_predicates {


#include <iostream>


template < typename K_base >
class Orientation_3
  : public K_base::Orientation_3
{
  typedef typename K_base::Orientation      Orientation;
  typedef typename K_base::Point_3          Point_3;
  typedef typename K_base::Vector_3         Vector_3;
  typedef typename K_base::Sphere_3         Sphere_3;
  typedef typename K_base::Tetrahedron_3    Tetrahedron_3;

  typedef typename K_base::Orientation_3    Base;

public:
  using Base::operator();

  std::array<Orientation,2>
  operator()(const Point_3 &p, const Point_3 &q,
             const Point_3 &r, const Point_3 &s, const Point_3 &t) const
  {
      CGAL_BRANCH_PROFILER_3("semi-static failures/attempts/calls to   : Orientation_3", tmp);

      double px, py, pz, qx, qy, qz, rx, ry, rz, sx, sy, sz, tx, ty, tz;

      Get_approx<Point_3> get_approx; // Identity functor for all objects but lazy ones
      if (fit_in_double(get_approx(p).x(), px) && fit_in_double(get_approx(p).y(), py) &&
          fit_in_double(get_approx(p).z(), pz) &&
          fit_in_double(get_approx(q).x(), qx) && fit_in_double(get_approx(q).y(), qy) &&
          fit_in_double(get_approx(q).z(), qz) &&
          fit_in_double(get_approx(r).x(), rx) && fit_in_double(get_approx(r).y(), ry) &&
          fit_in_double(get_approx(r).z(), rz) &&
          fit_in_double(get_approx(s).x(), sx) && fit_in_double(get_approx(s).y(), sy) &&
          fit_in_double(get_approx(s).z(), sz) &&
          fit_in_double(get_approx(t).x(), tx) && fit_in_double(get_approx(t).y(), ty) &&
          fit_in_double(get_approx(t).z(), tz))
      {
          CGAL_BRANCH_PROFILER_BRANCH_1(tmp);

          double pqx = qx - px;
          double pqy = qy - py;
          double pqz = qz - pz;
          double prx = rx - px;
          double pry = ry - py;
          double prz = rz - pz;
          double psx = sx - px;
          double psy = sy - py;
          double psz = sz - pz;
          double ptx = tx - px;
          double pty = ty - py;
          double ptz = tz - pz;

          // CGAL::abs uses fabs on platforms where it is faster than (a<0)?-a:a
          // Then semi-static filter, applied independently to the two determinants
          // det(pq, pr, ps) and det(pq, pr, pt), with the same bounds as the 4-point version.

          // Maximum absolute value of each row, over the columns pq and pr (shared)...
          double maxx = max_double(CGAL::abs(pqx), CGAL::abs(prx));
          double maxy = max_double(CGAL::abs(pqy), CGAL::abs(pry));
          double maxz = max_double(CGAL::abs(pqz), CGAL::abs(prz));

          // ... then with the third column: ps for the first determinant, pt for the second one.
          const double maxxs = max_double(maxx, CGAL::abs(psx));
          const double maxys = max_double(maxy, CGAL::abs(psy));
          const double maxzs = max_double(maxz, CGAL::abs(psz));

          const double maxxt = max_double(maxx, CGAL::abs(ptx));
          const double maxyt = max_double(maxy, CGAL::abs(pty));
          const double maxzt = max_double(maxz, CGAL::abs(ptz));

          const std::array<double,2> det = CGAL::determinants(pqx, prx, psx, ptx,
                                                              pqy, pry, psy, pty,
                                                              pqz, prz, psz, ptz);

          // Returns true if the sign of `d` is certified, and sets `o` accordingly.
          auto filter = [](double d, double mx, double my, double mz, Orientation& o) -> bool
          {
            const double eps = 5.1107127829973299e-15 * mx * my * mz;
            const double lo = min_double(mx, my, mz);
            const double hi = max_double(mx, my, mz);

            // Protect against underflow in the computation of eps.
            if (lo < 1e-97) /* cbrt(DBL_MIN/eps) */ {
              if (lo == 0) { // a whole row of the matrix is zero
                o = ZERO;
                return true;
              }
            }
            // Protect against overflow in the computation of det.
            else if (hi < 1e102) /* cbrt(DBL_MAX/4) (Hadamard bound) */ {
              if (d > eps)  { o = POSITIVE; return true; }
              if (d < -eps) { o = NEGATIVE; return true; }
            }
            return false;
          };

          std::array<Orientation,2> res = {ZERO, ZERO};
          bool pqrs_OK = filter(det[0], maxxs, maxys, maxzs, res[0]);
          bool pqrt_OK = filter(det[1], maxxt, maxyt, maxzt, res[1]);
          if (pqrs_OK && pqrt_OK)
            return res;
          if (pqrt_OK)
          {
            res[0] = Base::operator()(p, q, r, s);
            return res;
          }
          if (pqrs_OK)
          {
            res[1] = Base::operator()(p, q, r, t);
            return res;
          }

          CGAL_BRANCH_PROFILER_BRANCH_2(tmp);
      }

    return Base::operator()(p, q, r, s, t);
  }



  Orientation
  operator()(const Point_3 &p, const Point_3 &q,
             const Point_3 &r, const Point_3 &s) const
  {
      CGAL_BRANCH_PROFILER_3("semi-static failures/attempts/calls to   : Orientation_3", tmp);

      double px, py, pz, qx, qy, qz, rx, ry, rz, sx, sy, sz;

      Get_approx<Point_3> get_approx; // Identity functor for all objects but lazy ones
      if (fit_in_double(get_approx(p).x(), px) && fit_in_double(get_approx(p).y(), py) &&
          fit_in_double(get_approx(p).z(), pz) &&
          fit_in_double(get_approx(q).x(), qx) && fit_in_double(get_approx(q).y(), qy) &&
          fit_in_double(get_approx(q).z(), qz) &&
          fit_in_double(get_approx(r).x(), rx) && fit_in_double(get_approx(r).y(), ry) &&
          fit_in_double(get_approx(r).z(), rz) &&
          fit_in_double(get_approx(s).x(), sx) && fit_in_double(get_approx(s).y(), sy) &&
          fit_in_double(get_approx(s).z(), sz))
      {
          CGAL_BRANCH_PROFILER_BRANCH_1(tmp);

          double pqx = qx - px;
          double pqy = qy - py;
          double pqz = qz - pz;
          double prx = rx - px;
          double pry = ry - py;
          double prz = rz - pz;
          double psx = sx - px;
          double psy = sy - py;
          double psz = sz - pz;

          // CGAL::abs uses fabs on platforms where it is faster than (a<0)?-a:a
          // Then semi-static filter.

          double maxx = max_double(CGAL::abs(pqx), CGAL::abs(prx), CGAL::abs(psx));
          double maxy = max_double(CGAL::abs(pqy), CGAL::abs(pry), CGAL::abs(psy));
          double maxz = max_double(CGAL::abs(pqz), CGAL::abs(prz), CGAL::abs(psz));

          double det = CGAL::determinant(pqx, pqy, pqz,
                                         prx, pry, prz,
                                         psx, psy, psz);

          double eps = 5.1107127829973299e-15 * maxx * maxy * maxz;

          double lo = min_double(maxx, maxy, maxz);
          double hi = max_double(maxx, maxy, maxz);

          // Protect against underflow in the computation of eps.
          if (lo < 1e-97) /* cbrt(DBL_MIN/eps) */ {
            if (lo == 0)
              return ZERO;
          }
          // Protect against overflow in the computation of det.
          else if (hi < 1e102) /* cbrt(DBL_MAX/4) (Hadamard bound) */ {

            if (det > eps)  return POSITIVE;
            if (det < -eps) return NEGATIVE;
          }
          CGAL_BRANCH_PROFILER_BRANCH_2(tmp);
      }

      return Base::operator()(p, q, r, s);
  }

  // Computes the epsilon for Orientation_3.
  static double compute_epsilon()
  {
    typedef Static_filter_error F;
    F t1 = F(1, F::ulp()/2);         // First translation
    F det = CGAL::determinant(t1, t1, t1,
                              t1, t1, t1,
                              t1, t1, t1); // Full det
    double err = det.error();
    err += err * 2 * F::ulp(); // Correction due to "eps * maxx * maxy...".
    std::cerr << "*** epsilon for Orientation_3 = " << err << std::endl;
    return err;
  }

};

} } } // namespace CGAL::internal::Static_filters_predicates

#endif // CGAL_INTERNAL_STATIC_FILTERS_ORIENTATION_3_H
