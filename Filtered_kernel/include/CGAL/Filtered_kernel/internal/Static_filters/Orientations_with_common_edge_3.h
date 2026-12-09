// Copyright (c) 2026  GeometryFactory (France).
// All rights reserved.
//
// This file is part of CGAL (www.cgal.org)
//
// $URL$
// $Id$
// SPDX-License-Identifier: LGPL-3.0-or-later OR LicenseRef-Commercial
//
//
// Author(s)     : Sylvain Pion, Andreas Fabri

#ifndef CGAL_INTERNAL_STATIC_FILTERS_ORIENTATIONS_WITH_COMMON_EDGE_3_H
#define CGAL_INTERNAL_STATIC_FILTERS_ORIENTATIONS_WITH_COMMON_EDGE_3_H

#include <CGAL/determinant.h>
#include <CGAL/enum.h>
#include <CGAL/Filtered_kernel/internal/Static_filters/Static_filter_error.h>
#include <CGAL/Filtered_kernel/internal/Static_filters/tools.h>
#include <CGAL/Profile_counter.h>

#include <algorithm>
#include <array>
#include <cmath>
#include <iostream>
#include <utility>

namespace CGAL { namespace internal { namespace Static_filters_predicates {

// Semi-static filter for the computation of the orientations of
// (p, q, r, s), (p, q, s, t), and (p, q, t, r).
// Each determinant is computed with the same arithmetic operations
// as in Orientation_3 (up to an exact sign change), hence the same error bound applies.
template < typename K_base >
class Orientations_with_common_edge_3
  : public K_base::Orientations_with_common_edge_3
{
  typedef typename K_base::Orientation      Orientation;
  typedef typename K_base::Point_3          Point_3;

  typedef typename K_base::Orientations_with_common_edge_3    Base;

public:
  using Base::operator();

  std::array<Orientation,3>
  operator()(const Point_3 &p, const Point_3 &q,
             const Point_3 &r, const Point_3 &s, const Point_3 &t) const
  {
    CGAL_BRANCH_PROFILER_3("semi-static failures/attempts/calls to   : Orientations_with_common_edge_3", tmp);

    double px, py, pz, qx, qy, qz, rx, ry, rz, sx, sy, sz, tx, ty, tz;

    if (fit_in_double(p.x(), px) && fit_in_double(p.y(), py) &&
        fit_in_double(p.z(), pz) &&
        fit_in_double(q.x(), qx) && fit_in_double(q.y(), qy) &&
        fit_in_double(q.z(), qz) &&
        fit_in_double(r.x(), rx) && fit_in_double(r.y(), ry) &&
        fit_in_double(r.z(), rz) &&
        fit_in_double(s.x(), sx) && fit_in_double(s.y(), sy) &&
        fit_in_double(s.z(), sz) &&
        fit_in_double(t.x(), tx) && fit_in_double(t.y(), ty) &&
        fit_in_double(t.z(), tz))
    {
      CGAL_BRANCH_PROFILER_BRANCH_1(tmp);

      const double pqx = qx - px;
      const double pqy = qy - py;
      const double pqz = qz - pz;
      const double prx = rx - px;
      const double pry = ry - py;
      const double prz = rz - pz;
      const double psx = sx - px;
      const double psy = sy - py;
      const double psz = sz - pz;
      const double ptx = tx - px;
      const double pty = ty - py;
      const double ptz = tz - pz;

      // CGAL::abs uses fabs on platforms where it is faster than (a<0)?-a:a
      // Then semi-static filter.

      const double apqx = CGAL::abs(pqx);
      const double apqy = CGAL::abs(pqy);
      const double apqz = CGAL::abs(pqz);
      const double aprx = CGAL::abs(prx);
      const double apry = CGAL::abs(pry);
      const double aprz = CGAL::abs(prz);
      const double apsx = CGAL::abs(psx);
      const double apsy = CGAL::abs(psy);
      const double apsz = CGAL::abs(psz);
      const double aptx = CGAL::abs(ptx);
      const double apty = CGAL::abs(pty);
      const double aptz = CGAL::abs(ptz);

      // determinants (pq, pr, ps), (pq, ps, pt), (pq, pt, pr)
      const std::array<double,3> det =
        CGAL::determinants_with_common_edge(pqx, prx, psx, ptx,
                                            pqy, pry, psy, pty,
                                            pqz, prz, psz, ptz);

      // maxima of the absolute values of the coordinates of the 3 columns of each determinant
      const std::array<std::array<double,3>,3> maxima = {{
        { (std::max)({apqx, aprx, apsx}), (std::max)({apqy, apry, apsy}), (std::max)({apqz, aprz, apsz}) },
        { (std::max)({apqx, apsx, aptx}), (std::max)({apqy, apsy, apty}), (std::max)({apqz, apsz, aptz}) },
        { (std::max)({apqx, aptx, aprx}), (std::max)({apqy, apty, apry}), (std::max)({apqz, aptz, aprz}) } }};

      std::array<Orientation,3> res;
      int i = 0;
      for (; i<3; ++i)
      {
        double maxx = maxima[i][0];
        double maxy = maxima[i][1];
        double maxz = maxima[i][2];

        const double eps = 5.1107127829973299e-15 * maxx * maxy * maxz;

        // Sort maxx < maxy < maxz.
        if (maxx > maxz) std::swap(maxx, maxz);
        if (maxy > maxz) std::swap(maxy, maxz);
        else if (maxy < maxx) std::swap(maxx, maxy);

        // Protect against underflow in the computation of eps.
        if (maxx < 1e-97) /* cbrt(min_double/eps) */ {
          if (maxx == 0) {
            res[i] = ZERO;
            continue;
          }
          break;
        }
        // Protect against overflow in the computation of det.
        if (maxz < 1e102) /* cbrt(max_double [hadamard]/4) */ {
          if (det[i] > eps)  { res[i] = POSITIVE; continue; }
          if (det[i] < -eps) { res[i] = NEGATIVE; continue; }
        }
        break;
      }

      if (i == 3)
        return res;

      CGAL_BRANCH_PROFILER_BRANCH_2(tmp);
    }

    return Base::operator()(p, q, r, s, t);
  }

  // Computes the epsilon for Orientations_with_common_edge_3.
  static double compute_epsilon()
  {
    typedef Static_filter_error F;
    F t1 = F(1, F::ulp()/2);         // First translation
    std::array<F,3> det = CGAL::determinants_with_common_edge(t1, t1, t1, t1,
                                                              t1, t1, t1, t1,
                                                              t1, t1, t1, t1);
    double err = (std::max)({det[0].error(), det[1].error(), det[2].error()});
    err += err * 2 * F::ulp(); // Correction due to "eps * maxx * maxy...".
    std::cerr << "*** epsilon for Orientations_with_common_edge_3 = " << err << std::endl;
    return err;
  }
};

} } } // namespace CGAL::internal::Static_filters_predicates

#endif // CGAL_INTERNAL_STATIC_FILTERS_ORIENTATIONS_WITH_COMMON_EDGE_3_H
