// Copyright (c) 2026  GeometryFactory (France).
// All rights reserved.
//
// This file is part of CGAL (www.cgal.org)
//
// $URL$
// $Id$
// SPDX-License-Identifier: LGPL-3.0-or-later OR LicenseRef-Commercial
//
// Author(s)     : Andreas Fabri

#ifndef CGAL_SPATIAL_SORTING_INTERNAL_FAST_HILBERT_SORT_POLICY_H
#define CGAL_SPATIAL_SORTING_INTERNAL_FAST_HILBERT_SORT_POLICY_H

#include <CGAL/Hilbert_policy_tags.h>
#include <CGAL/tags.h>

#include <type_traits>
#include <utility>

// The fastest Hilbert policy that a traits class supports, for algorithms such as
// the range insertions of triangulations, which may choose the policy themselves.
//
// `Hilbert_sort_guarded_middle_policy` reads coordinates with `Compute_x_2` etc.,
// which `Hilbert_sort_median_policy` does not use. Although `SpatialSortingTraits_2`
// and `SpatialSortingTraits_3` require them, some traits classes do not provide them,
// for example `Projection_traits_xy_3`. The guarded middle policy is also sequential.
// So it is chosen only if the traits provide the coordinates and the sort is sequential;
// otherwise the median policy is.
//
// `Traits` must be the traits class of the points, not a `Spatial_sort_traits_adapter_2/3`
// built on it: an adapter declares the coordinate functors even if its base does not provide them.

namespace CGAL {
namespace internal {

template <class Traits, class = void>
struct Has_coordinates_2 : std::false_type {};

template <class Traits>
struct Has_coordinates_2<Traits, std::void_t<decltype(std::declval<const Traits&>().compute_x_2_object()),
                                             decltype(std::declval<const Traits&>().compute_y_2_object())> >
  : std::true_type {};

template <class Traits, class = void>
struct Has_coordinates_3 : std::false_type {};

template <class Traits>
struct Has_coordinates_3<Traits, std::void_t<decltype(std::declval<const Traits&>().compute_x_3_object()),
                                             decltype(std::declval<const Traits&>().compute_y_3_object()),
                                             decltype(std::declval<const Traits&>().compute_z_3_object())> >
  : std::true_type {};

template <class Traits, class ConcurrencyTag = Sequential_tag>
using Fast_hilbert_sort_policy_2 =
  std::conditional_t<Has_coordinates_2<Traits>::value && !std::is_same_v<ConcurrencyTag, Parallel_tag>,
                     Hilbert_sort_guarded_middle_policy,
                     Hilbert_sort_median_policy>;

template <class Traits, class ConcurrencyTag = Sequential_tag>
using Fast_hilbert_sort_policy_3 =
  std::conditional_t<Has_coordinates_3<Traits>::value && !std::is_same_v<ConcurrencyTag, Parallel_tag>,
                     Hilbert_sort_guarded_middle_policy,
                     Hilbert_sort_median_policy>;

} // namespace internal
} // namespace CGAL

#endif // CGAL_SPATIAL_SORTING_INTERNAL_FAST_HILBERT_SORT_POLICY_H
