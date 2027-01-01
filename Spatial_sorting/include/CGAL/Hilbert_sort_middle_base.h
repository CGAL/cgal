// Copyright (c) 2011  INRIA Sophia-Antipolis (France).
// All rights reserved.
//
// This file is part of CGAL (www.cgal.org)
//
// $URL$
// $Id$
// SPDX-License-Identifier: LGPL-3.0-or-later OR LicenseRef-Commercial
//
// Author(s)     :  Olivier Devillers

#ifndef CGAL_HILBERT_SORT_MIDDLE_BASE_H
#define CGAL_HILBERT_SORT_MIDDLE_BASE_H

#include <CGAL/config.h>
#include <CGAL/Spatial_sorting/internal/block_partition.h>

namespace CGAL {

namespace internal {

template <class RandomAccessIterator, class Cmp>
RandomAccessIterator
fixed_hilbert_split (RandomAccessIterator begin, RandomAccessIterator end,
                     Cmp cmp = Cmp ())
{
  if (begin >= end)
    return begin;

  return block_partition (begin, end, cmp);
}

// The number of levels of recursion after which the guarded middle policy switches
// to the median policy, as introsort switches to heapsort: floor(log2(n)) + 8.
// With well distributed points the middle policy needs about log2(n)/2 levels in 2D
// and log2(n)/3 in 3D, so the budget leaves a wide margin for irregular point sets.
template <class Difference>
int hilbert_sort_level_budget (Difference n)
{
  int budget = 8;
  for (; n > 1; n /= 2)
    ++budget;
  return budget;
}

} // namespace internal

} // namespace CGAL

#endif//CGAL_HILBERT_SORT_MIDDLE_BASE_H
