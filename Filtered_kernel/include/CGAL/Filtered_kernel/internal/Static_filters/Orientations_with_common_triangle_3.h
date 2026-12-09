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

#ifndef CGAL_INTERNAL_STATIC_FILTERS_ORIENTATIONS_WITH_COMMON_TRIANGLE_3_H
#define CGAL_INTERNAL_STATIC_FILTERS_ORIENTATIONS_WITH_COMMON_TRIANGLE_3_H

#include <CGAL/determinant.h>
#include <CGAL/enum.h>
#include <CGAL/Filtered_kernel/internal/Static_filters/Static_filter_error.h>
#include <CGAL/Filtered_kernel/internal/Static_filters/tools.h>
#include <CGAL/Profile_counter.h>

#include <array>
#include <cmath>
#include <iostream>
#include <tuple>
#include <type_traits>
#include <utility>

namespace CGAL { namespace internal { namespace Static_filters_predicates {

// Semi-static filter for the computation of the orientations of
// (p, q, r, s_i), for each s_i.
// Each determinant is computed with exactly the same arithmetic operations
// as in Orientation_3, hence the same error bound applies.
template < typename K_base >
class Orientations_with_common_triangle_3
  : public K_base::Orientations_with_common_triangle_3
{
  typedef typename K_base::Orientation      Orientation;
  typedef typename K_base::Point_3          Point_3;

  typedef typename K_base::Orientations_with_common_triangle_3    Base;

public:
  using Base::operator();

  template <class ... P,
            typename = std::enable_if_t<(sizeof...(P) > 0) &&
                                        (std::is_same_v<P, Point_3> && ...)> >
  std::array<Orientation, sizeof...(P)>
  operator()(const Point_3 &p, const Point_3 &q, const Point_3 &r,
             const P&... s) const
  {
    CGAL_BRANCH_PROFILER_3("semi-static failures/attempts/calls to   : Orientations_with_common_triangle_3", tmp);

    constexpr std::size_t N = sizeof...(P);

    double px, py, pz, qx, qy, qz, rx, ry, rz;
    std::array<double, N> sx, sy, sz;

    if (fit_in_double(p.x(), px) && fit_in_double(p.y(), py) &&
        fit_in_double(p.z(), pz) &&
        fit_in_double(q.x(), qx) && fit_in_double(q.y(), qy) &&
        fit_in_double(q.z(), qz) &&
        fit_in_double(r.x(), rx) && fit_in_double(r.y(), ry) &&
        fit_in_double(r.z(), rz) &&
        fit_all_in_double(sx, sy, sz, s...))
    {
      CGAL_BRANCH_PROFILER_BRANCH_1(tmp);

      const double pqx = qx - px;
      const double pqy = qy - py;
      const double pqz = qz - pz;
      const double prx = rx - px;
      const double pry = ry - py;
      const double prz = rz - pz;

      std::array<std::array<double,3>, N> ps;
      for (std::size_t i=0; i<N; ++i)
        ps[i] = { sx[i] - px, sy[i] - py, sz[i] - pz };

      // CGAL::abs uses fabs on platforms where it is faster than (a<0)?-a:a
      // Then semi-static filter.

      // maxima for the two common columns
      double maxx_pqr = CGAL::abs(pqx);
      double maxy_pqr = CGAL::abs(pqy);
      double maxz_pqr = CGAL::abs(pqz);

      const double aprx = CGAL::abs(prx);
      const double apry = CGAL::abs(pry);
      const double aprz = CGAL::abs(prz);

      if (maxx_pqr < aprx) maxx_pqr = aprx;
      if (maxy_pqr < apry) maxy_pqr = apry;
      if (maxz_pqr < aprz) maxz_pqr = aprz;

      // The 2x2 minors of the common columns are computed once.
      const std::array<double, N> det =
        std::apply([&](const auto&... c) {
                     return CGAL::determinants_with_common_columns(pqx, prx,
                                                                   pqy, pry,
                                                                   pqz, prz,
                                                                   c...);
                   }, ps);

      std::array<Orientation, N> res;
      std::size_t i = 0;
      for (; i<N; ++i)
      {
        double maxx = maxx_pqr;
        double maxy = maxy_pqr;
        double maxz = maxz_pqr;

        const double apsx = CGAL::abs(ps[i][0]);
        const double apsy = CGAL::abs(ps[i][1]);
        const double apsz = CGAL::abs(ps[i][2]);

        if (maxx < apsx) maxx = apsx;
        if (maxy < apsy) maxy = apsy;
        if (maxz < apsz) maxz = apsz;

        const double eps = 5.1107127829973299e-15 * maxx * maxy * maxz;

        // Sort maxx < maxy < maxz.
        if (maxx > maxz)
          std::swap(maxx, maxz);
        if (maxy > maxz)
          std::swap(maxy, maxz);
        else if (maxy < maxx)
          std::swap(maxx, maxy);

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

      if (i == N)
        return res;

      CGAL_BRANCH_PROFILER_BRANCH_2(tmp);
    }

    return Base::operator()(p, q, r, s...);
  }

  // Computes the epsilon for Orientations_with_common_triangle_3.
  // Each determinant is computed as in Orientation_3.
  static double compute_epsilon()
  {
    typedef Static_filter_error F;
    F t1 = F(1, F::ulp()/2);         // First translation
    std::array<F,1> det = CGAL::determinants_with_common_columns(t1, t1,
                                                                 t1, t1,
                                                                 t1, t1,
                                                                 std::array<F,3>{t1, t1, t1});
    double err = det[0].error();
    err += err * 2 * F::ulp(); // Correction due to "eps * maxx * maxy...".
    std::cerr << "*** epsilon for Orientations_with_common_triangle_3 = " << err << std::endl;
    return err;
  }

private:
  template <std::size_t N, class ... P>
  static bool fit_all_in_double(std::array<double, N>& sx,
                                std::array<double, N>& sy,
                                std::array<double, N>& sz,
                                const P&... s)
  {
    std::size_t i = 0;
    // `&&` guarantees left-to-right evaluation and short-circuits on failure.
    return ( ( fit_in_double(s.x(), sx[i]) &&
               fit_in_double(s.y(), sy[i]) &&
               fit_in_double(s.z(), sz[i]) &&
               (++i, true) ) && ... );
  }
};

} } } // namespace CGAL::internal::Static_filters_predicates

#endif // CGAL_INTERNAL_STATIC_FILTERS_ORIENTATIONS_WITH_COMMON_TRIANGLE_3_H
