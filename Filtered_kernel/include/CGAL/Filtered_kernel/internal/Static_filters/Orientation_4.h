// Copyright (c) 2025  GeometryFactory (France).
// All rights reserved.
//
// This file is part of CGAL (www.cgal.org)
//
// $URL$
// $Id$
// SPDX-License-Identifier: LGPL-3.0-or-later OR LicenseRef-Commercial
//
//
// Author(s)     : Andreas Fabri

#ifndef CGAL_INTERNAL_STATIC_FILTERS_ORIENTATION_4_H
#define CGAL_INTERNAL_STATIC_FILTERS_ORIENTATION_4_H

#include <CGAL/Profile_counter.h>
#include <CGAL/utils_classes.h>
#include <CGAL/Filtered_kernel/internal/Static_filters/Static_filter_error.h>
#include <CGAL/Filtered_kernel/internal/Static_filters/tools.h>
#include <CGAL/determinant.h>
#include <cmath>

namespace CGAL { namespace internal { namespace Static_filters_predicates {



template < typename K_base >
class Orientation_4
  : public K_base::Orientation_4
{
  typedef typename K_base::Orientation      Orientation;
  typedef typename K_base::Point_4          Point_4;
  typedef typename K_base::Orientation_4    Base;

public:
  using Base::operator();

  Orientation
  operator()(const Point_4 &p, const Point_4 &q,
             const Point_4 &r, const Point_4 &s,
             const Point_4 &t) const
  {
      CGAL_BRANCH_PROFILER_3("semi-static failures/attempts/calls to   : Orientation_4", tmp);

      double p0, p1, p2, p3, q0, q1, q2, q3, r0, r1, r2, r3, s0, s1, s2, s3, t0, t1, t2, t3;

      Get_approx<Point_4> get_approx; // Identity functor for all objects but lazy ones
      if (fit_in_double(get_approx(p).c0(), p0) && fit_in_double(get_approx(p).c1(), p1) &&
          fit_in_double(get_approx(p).c2(), p2) && fit_in_double(get_approx(p).c3(), p3) &&
          fit_in_double(get_approx(q).c0(), q0) && fit_in_double(get_approx(q).c1(), q1) &&
          fit_in_double(get_approx(q).c2(), q2) && fit_in_double(get_approx(q).c3(), q3) &&
          fit_in_double(get_approx(r).c0(), r0) && fit_in_double(get_approx(r).c1(), r1) &&
          fit_in_double(get_approx(r).c2(), r2) && fit_in_double(get_approx(r).c3(), r3) &&
          fit_in_double(get_approx(s).c0(), s0) && fit_in_double(get_approx(s).c1(), s1) &&
          fit_in_double(get_approx(s).c2(), s2) && fit_in_double(get_approx(s).c3(), s3) &&
          fit_in_double(get_approx(t).c0(), t0) && fit_in_double(get_approx(t).c1(), t1) &&
          fit_in_double(get_approx(t).c2(), t2) && fit_in_double(get_approx(t).c3(), t3)  )
      {
        CGAL_assertion_code(Orientation should_be = Base::operator()(p, q, r, s, t));
double m01;
    m01 = (q0 - p0);
    double m02;
    m02 = (r0 - p0);
    double m03;
    m03 = (s0 - p0);
    double m04;
    m04 = (t0 - p0);
    double m11;
    m11 = (q1 - p1);
    double m12;
    m12 = (r1 - p1);
    double m13;
    m13 = (s1 - p1);
    double m14;
    m14 = (t1 - p1);
    double m21;
    m21 = (q2 - p2);
    double m22;
    m22 = (r2 - p2);
    double m23;
    m23 = (s2 - p2);
    double m24;
    m24 = (t2 - p2);
    double m31;
    m31 = (q3 - p3);
    double m32;
    m32 = (r3 - p3);
    double m33;
    m33 = (s3 - p3);
    double m34;
    m34 = (t3 - p3);
    double det;
    det = ::CGAL::determinant( m01, m02, m03, m04, m11, m12, m13, m14, m21, m22, m23, m24, m31, m32, m33, m34 );
    double eps;
    double max1 = max_double(max_double(CGAL::abs(m01), CGAL::abs(m02), CGAL::abs(m03), CGAL::abs(m11)),
                             max_double(CGAL::abs(m12), CGAL::abs(m13), CGAL::abs(m23)));
    double max2 = max_double(max_double(CGAL::abs(m01), CGAL::abs(m02), CGAL::abs(m11), CGAL::abs(m12)),
                             max_double(CGAL::abs(m21), CGAL::abs(m22), CGAL::abs(m23), CGAL::abs(m33)));
    double max3 = max_double(CGAL::abs(m04), CGAL::abs(m14), CGAL::abs(m24), CGAL::abs(m34));
    double max4 = max_double(max_double(CGAL::abs(m11), CGAL::abs(m12), CGAL::abs(m21)),
                             max_double(CGAL::abs(m22), CGAL::abs(m31), CGAL::abs(m32)));

    double lower_bound_1 = min_double(max1, max2, max3, max4);
    double upper_bound_1 = max_double(max1, max2, max3, max4);
    if( (lower_bound_1 < 2.89273249588395272840e-74) )
    {
        return Base::operator()(p, q, r, s, t);
    }
    else
    {
        if( (upper_bound_1 > 7.23700557733225900010e+75) )
        {
            return Base::operator()(p, q, r, s, t);
        }
        eps = (3.17768858673611327578e-14 * (((max4 * max2) * max1) * max3));
        if( (det > eps) )
        {
            CGAL_assertion(should_be == POSITIVE);
            return POSITIVE;
        }
        else
        {
            if( (det < -eps) )
            {
                CGAL_assertion(should_be == NEGATIVE);
                return NEGATIVE;
            }
            else
            {
                return Base::operator()(p, q, r, s, t);
            }
        }
    }
}
    return Base::operator()(p, q, r, s, t);

  }

};

} } } // namespace CGAL::internal::Static_filters_predicates

#endif // CGAL_INTERNAL_STATIC_FILTERS_ORIENTATION_4_H
