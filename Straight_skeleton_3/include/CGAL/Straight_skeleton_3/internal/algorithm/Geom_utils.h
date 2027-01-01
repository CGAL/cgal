// Copyright (c) 2024-2025 GeometryFactory (France)
//
// This file is part of CGAL (www.cgal.org)
//
// $URL$
// $Id$
// SPDX-License-Identifier: GPL-3.0-or-later OR LicenseRef-Commercial
//
// Author(s)     : Mael Rouxel-Labbé

#ifndef CGAL_STRAIGHT_SKELETON_3_INTERNAL_ALGORITHM_GEOM_UTILS_H
#define CGAL_STRAIGHT_SKELETON_3_INTERNAL_ALGORITHM_GEOM_UTILS_H

#include <CGAL/license/Straight_skeleton_3.h>

#include <CGAL/Straight_skeleton_3/internal/debug.h>
#include <CGAL/Straight_skeleton_3/internal/kernel/Kernel_wrapper.h>

#include <CGAL/assertions.h>
#include <CGAL/enum.h>
#include <CGAL/determinant.h>
#include <CGAL/number_utils.h>

#include <cmath>
#include <optional>
#include <utility>

namespace CGAL {
namespace Straight_skeletons_3 {
namespace internal {
namespace algorithm {

template <typename K>
class Geom_utils
{
  using FT = typename K::FT;
  using Point_3 = typename K::Point_3;
  using Plane_3 = typename K::Plane_3;

  using Kernel_wrapper = kernel::Kernel_wrapper<K>;

public:
  static Plane_3 offset_plane(const Plane_3& plane, const FT& shift)
  {
    CGAL_precondition(Kernel_wrapper::has_normalized_plane(plane));

    CGAL_SS3_TRAITS_TRACE_V(64, "Plane offset from: " << plane);
    const FT& a = plane.a();
    const FT& b = plane.b();
    const FT& c = plane.c();
    const FT& d = plane.d();
    Plane_3 result { a, b, c, d - shift };
    CGAL_SS3_TRAITS_TRACE_V(64, "Plane offset to: " << result);

    return result;
  }

  static Point_3 intersection_point_offset_planes(const Plane_3& plane_0, const FT& w0,
                                                  const Plane_3& plane_1, const FT& w1,
                                                  const Plane_3& plane_2, const FT& w2,
                                                  const Plane_3& plane_3, const FT& w3)
  {
    const FT& a0 = plane_0.a();
    const FT& b0 = plane_0.b();
    const FT& c0 = plane_0.c();
    const FT& d0 = plane_0.d();
    const FT& a1 = plane_1.a();
    const FT& b1 = plane_1.b();
    const FT& c1 = plane_1.c();
    const FT& d1 = plane_1.d();
    const FT& a2 = plane_2.a();
    const FT& b2 = plane_2.b();
    const FT& c2 = plane_2.c();
    const FT& d2 = plane_2.d();
    const FT& a3 = plane_3.a();
    const FT& b3 = plane_3.b();
    const FT& c3 = plane_3.c();
    const FT& d3 = plane_3.d();

    CGAL_SS3_TRAITS_TRACE_V(64, "Coefficients\n" << a0 << " " << b0 << " " << c0 << " " << d0 << "\n"
                                           << a1 << " " << b1 << " " << c1 << " " << d1 << "\n"
                                           << a2 << " " << b2 << " " << c2 << " " << d2 << "\n"
                                           << a3 << " " << b3 << " " << c3 << " " << d3);
    CGAL_SS3_TRAITS_TRACE_V(64, "Weights\n" << w0 << " " << w1 << " " << w2 << " " << w3);
    CGAL_SS3_TRAITS_TRACE_V(64, "CHECK det " << CGAL::determinant(a0, b0, c0, d0,
                                                            a1, b1, c1, d1,
                                                            a2, b2, c2, d2,
                                                            a3, b3, c3, d3));

    CGAL_assertion(Kernel_wrapper::has_normalized_plane(plane_0));
    CGAL_assertion(Kernel_wrapper::has_normalized_plane(plane_1));
    CGAL_assertion(Kernel_wrapper::has_normalized_plane(plane_2));
    CGAL_assertion(Kernel_wrapper::has_normalized_plane(plane_3));

    const FT bc01 = b0*c1 - b1*c0,
             bc02 = b0*c2 - b2*c0,
             bc03 = b0*c3 - b3*c0;
    const FT bc12 = b1*c2 - b2*c1,
             bc13 = b1*c3 - b3*c1,
             bc23 = b2*c3 - b3*c2;
    const FT C0 = a1*bc23 - a2*bc13 + a3*bc12;
    const FT C1 = a0*bc23 - a2*bc03 + a3*bc02;
    const FT C2 = a0*bc13 - a1*bc03 + a3*bc01;
    const FT C3 = a0*bc12 - a1*bc02 + a2*bc01;

    FT den = w0*C0 - w1*C1 + w2*C2 - w3*C3;

    // @fixme abusing the fact that we should never be there if the event time has not been OK
    // but it should probably return an optional still? Anyway, get rid of all point computations...
    CGAL_assertion(den != 0);

    // note that below is only valid for normalized coefficients

    // the numerators are 4x4 determinants with the columns d and w: Laplace expansion along these two columns,
    // with the 2x2 minors of the same pairs of rows (dw01 = d0*w1 - d1*w0, etc.)
    const FT dw01 = d0*w1 - d1*w0,
             dw02 = d0*w2 - d2*w0,
             dw03 = d0*w3 - d3*w0;
    const FT dw12 = d1*w2 - d2*w1,
             dw13 = d1*w3 - d3*w1,
             dw23 = d2*w3 - d3*w2;
    const FT ac01 = a0*c1 - a1*c0,
             ac02 = a0*c2 - a2*c0,
             ac03 = a0*c3 - a3*c0;
    const FT ac12 = a1*c2 - a2*c1,
             ac13 = a1*c3 - a3*c1,
             ac23 = a2*c3 - a3*c2;
    const FT ab01 = a0*b1 - a1*b0,
             ab02 = a0*b2 - a2*b0,
             ab03 = a0*b3 - a3*b0;
    const FT ab12 = a1*b2 - a2*b1,
             ab13 = a1*b3 - a3*b1,
             ab23 = a2*b3 - a3*b2;

    FT x = (bc01*dw23 + bc03*dw12 + bc12*dw03 + bc23*dw01 - bc02*dw13 - bc13*dw02) / den;
    FT y = (ac02*dw13 + ac13*dw02 - ac01*dw23 - ac03*dw12 - ac12*dw03 - ac23*dw01) / den;
    FT z = (ab01*dw23 + ab03*dw12 + ab12*dw03 + ab23*dw01 - ab02*dw13 - ab13*dw02) / den;

    return Point_3{ x, y, z };
  }

  static std::optional<FT> intersection_time_offset_planes(const Plane_3& plane_0, const FT& w0,
                                                           const Plane_3& plane_1, const FT& w1,
                                                           const Plane_3& plane_2, const FT& w2,
                                                           const Plane_3& plane_3, const FT& w3)
  {
    const FT& a0 = plane_0.a();
    const FT& b0 = plane_0.b();
    const FT& c0 = plane_0.c();
    const FT& d0 = plane_0.d();
    const FT& a1 = plane_1.a();
    const FT& b1 = plane_1.b();
    const FT& c1 = plane_1.c();
    const FT& d1 = plane_1.d();
    const FT& a2 = plane_2.a();
    const FT& b2 = plane_2.b();
    const FT& c2 = plane_2.c();
    const FT& d2 = plane_2.d();
    const FT& a3 = plane_3.a();
    const FT& b3 = plane_3.b();
    const FT& c3 = plane_3.c();
    const FT& d3 = plane_3.d();

    CGAL_SS3_TRAITS_TRACE_V(64, "Coefficients\n" << a0 << " " << b0 << " " << c0 << " " << d0 << "\n"
                                           << a1 << " " << b1 << " " << c1 << " " << d1 << "\n"
                                           << a2 << " " << b2 << " " << c2 << " " << d2 << "\n"
                                           << a3 << " " << b3 << " " << c3 << " " << d3);
    CGAL_SS3_TRAITS_TRACE_V(64, "Weights\n" << w0 << " " << w1 << " " << w2 << " " << w3);
    CGAL_SS3_TRAITS_TRACE_V(64, "CHECK det " << CGAL::determinant(a0, b0, c0, d0,
                                                            a1, b1, c1, d1,
                                                            a2, b2, c2, d2,
                                                            a3, b3, c3, d3));

    CGAL_assertion(Kernel_wrapper::has_normalized_plane(plane_0));
    CGAL_assertion(Kernel_wrapper::has_normalized_plane(plane_1));
    CGAL_assertion(Kernel_wrapper::has_normalized_plane(plane_2));
    CGAL_assertion(Kernel_wrapper::has_normalized_plane(plane_3));

    // both the numerator and denominator detemrinants share the three first columns (a, b, c):
    const FT bc01 = b0*c1 - b1*c0,
             bc02 = b0*c2 - b2*c0,
             bc03 = b0*c3 - b3*c0;
    const FT bc12 = b1*c2 - b2*c1,
             bc13 = b1*c3 - b3*c1,
             bc23 = b2*c3 - b3*c2;
    const FT C0 = a1*bc23 - a2*bc13 + a3*bc12;
    const FT C1 = a0*bc23 - a2*bc03 + a3*bc02;
    const FT C2 = a0*bc13 - a1*bc03 + a3*bc01;
    const FT C3 = a0*bc12 - a1*bc02 + a2*bc01;

    FT den = w0*C0 - w1*C1 + w2*C2 - w3*C3;

    if (is_zero(den)) {
      return std::nullopt;
    }

    FT tn = d0*C0 - d1*C1 + d2*C2 - d3*C3;

    return FT{tn / den};
  }
};

} // namespace algorithm
} // namespace internal
} // namespace Straight_skeletons_3
} // namespace CGAL

#endif /* CGAL_STRAIGHT_SKELETON_3_INTERNAL_ALGORITHM_GEOM_UTILS_H */
