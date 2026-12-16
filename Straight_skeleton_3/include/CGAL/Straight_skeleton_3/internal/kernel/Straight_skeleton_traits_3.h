// Copyright (c) 2025 GeometryFactory (France)
//
// This file is part of CGAL (www.cgal.org)
//
// $URL$
// $Id$
// SPDX-License-Identifier: GPL-3.0-or-later OR LicenseRef-Commercial
//
// Author(s)     : Mael Rouxel-Labbé

#ifndef CGAL_STRAIGHT_SKELETON_3_INTERNAL_KERNEL_STRAIGHT_SKELETON_TRAITS_3_H
#define CGAL_STRAIGHT_SKELETON_3_INTERNAL_KERNEL_STRAIGHT_SKELETON_TRAITS_3_H

#include <CGAL/license/Straight_skeleton_3.h>

#include <CGAL/Filtered_predicate.h>
#include <CGAL/Fraction_traits.h>
#include <CGAL/Kernel_23/internal/Has_boolean_tags.h>
#include <CGAL/number_utils.h>
#include <CGAL/predicates/sign_of_determinant.h>
#include <CGAL/tags.h>

#include <array>

namespace CGAL {
namespace Straight_skeletons_3 {
namespace internal {
namespace kernel {

// The orientation of four planes is the sign of the determinant of their coefficients.
// It is zero iff the planes have a common point, possibly at infinity.
// If the planes h0, h1, h2 have a single common point p, it is the orientation of their normals
// multiplied by the side of h3 on which p lies.
template <typename K>
class Orientation_of_planes_3
{
  using Plane_3 = typename K::Plane_3;
  using Fraction_traits = CGAL::Fraction_traits<typename K::FT>;
  using Integer_coefficients = std::array<typename Fraction_traits::Numerator_type, 4>;

public:
  using result_type = typename K::Orientation;

  result_type operator()(const Plane_3& h0, const Plane_3& h1, const Plane_3& h2, const Plane_3& h3) const
  {
    return orientation(h0, h1, h2, h3, typename Fraction_traits::Is_fraction());
  }

private:
  result_type orientation(const Plane_3& h0, const Plane_3& h1, const Plane_3& h2, const Plane_3& h3, Tag_false) const
  {
    return CGAL::sign_of_determinant(h0.a(), h0.b(), h0.c(), h0.d(),
                                     h1.a(), h1.b(), h1.c(), h1.d(),
                                     h2.a(), h2.b(), h2.c(), h2.d(),
                                     h3.a(), h3.b(), h3.c(), h3.d());
  }

  // With fractions, the determinant is evaluated with integers, which is much faster
  result_type orientation(const Plane_3& h0, const Plane_3& h1, const Plane_3& h2, const Plane_3& h3, Tag_true) const
  {
    const Integer_coefficients c0 = integer_coefficients(h0), c1 = integer_coefficients(h1),
                               c2 = integer_coefficients(h2), c3 = integer_coefficients(h3);
    return CGAL::sign_of_determinant(c0[0], c0[1], c0[2], c0[3],
                                     c1[0], c1[1], c1[2], c1[3],
                                     c2[0], c2[1], c2[2], c2[3],
                                     c3[0], c3[1], c3[2], c3[3]);
  }

  // the coefficients of the plane multiplied by the lcm of their denominators
  static Integer_coefficients integer_coefficients(const Plane_3& h)
  {
    typename Fraction_traits::Decompose decompose;
    Integer_coefficients num, den;
    decompose(h.a(), num[0], den[0]);
    decompose(h.b(), num[1], den[1]);
    decompose(h.c(), num[2], den[2]);
    decompose(h.d(), num[3], den[3]);

    typename Fraction_traits::Numerator_type lcm = den[0];
    for (int i=1; i<4; ++i) {
      lcm *= CGAL::integral_division(den[i], CGAL::gcd(lcm, den[i]));
    }
    for (int i=0; i<4; ++i) {
      num[i] *= CGAL::integral_division(lcm, den[i]);
    }
    return num;
  }
};

} // namespace kernel

// The kernel, with the predicates above. They are filtered if the predicates of the kernel are.
template <typename K,
          bool has_filtered_predicates = CGAL::internal::Has_filtered_predicates<K>::value>
class Straight_skeleton_traits_3
  : public K
{
public:
  using Orientation_of_planes_3 = kernel::Orientation_of_planes_3<K>;

  Orientation_of_planes_3 orientation_of_planes_3_object() const { return Orientation_of_planes_3(); }
};

template <typename K>
class Straight_skeleton_traits_3<K, true>
  : public K
{
  using Exact_kernel = typename K::Exact_kernel;
  using Approximate_kernel = typename K::Approximate_kernel;
  using C2E = typename K::C2E;
  using C2F = typename K::C2F;

public:
  using Orientation_of_planes_3 = CGAL::Filtered_predicate<kernel::Orientation_of_planes_3<Exact_kernel>,
                                                           kernel::Orientation_of_planes_3<Approximate_kernel>,
                                                           C2E, C2F>;

  Orientation_of_planes_3 orientation_of_planes_3_object() const { return Orientation_of_planes_3(); }
};

} // namespace internal
} // namespace Straight_skeletons_3
} // namespace CGAL

#endif // CGAL_STRAIGHT_SKELETON_3_INTERNAL_KERNEL_STRAIGHT_SKELETON_TRAITS_3_H
