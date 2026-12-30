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

#ifndef CGAL_SPATIAL_SORTING_INTERNAL_BLOCK_PARTITION_H
#define CGAL_SPATIAL_SORTING_INTERNAL_BLOCK_PARTITION_H

#include <CGAL/config.h>
#include <CGAL/algorithm.h>

#include <algorithm>
#include <iterator>

// The splits of the Hilbert sorts: a partition and a selection that avoid
// mispredicted branches. With shuffled points the outcome of each comparison
// is unpredictable, which makes std::partition and std::nth_element pay a
// mispredicted branch for about every second element.
//
// Both functions only use the range they are given and local variables, so that
// they can run concurrently on disjoint ranges, as in the parallel Hilbert sorts.
// They do the same on all platforms, apart from the fallback to std::nth_element,
// which is CGAL::nth_element with CGAL_HILBERT_SORT_WITH_MEDIAN_POLICY_CROSS_PLATFORM_BEHAVIOR.

namespace CGAL {
namespace internal {

// Partition in blocks, after Edelkamp and Weiss, "BlockQuicksort: Avoiding Branch
// Mispredictions in Quicksort", ACM JEA 2019. On each side, the positions of the
// misplaced elements of a block of `block_size` elements are collected without
// branches, then only those elements are swapped.
// The elements for which `pred` is true come first; returns the first one for which it is false.
template <class RandomAccessIterator, class Predicate>
RandomAccessIterator
block_partition(RandomAccessIterator begin, RandomAccessIterator end, Predicate pred)
{
  constexpr int block_size = 64;
  unsigned char offsets_l[block_size], offsets_r[block_size];
  // [begin, l) satisfy pred and [r, end) do not.
  // The blocks being processed are in [l, l + block_size) and [r - block_size, r).
  RandomAccessIterator l = begin, r = end;
  int num_l = 0, num_r = 0, start_l = 0, start_r = 0;
  while(r - l > 2 * block_size) {
    if(num_l == 0) {
      start_l = 0;
      for(int i = 0; i < block_size; ++i) {
        offsets_l[num_l] = static_cast<unsigned char>(i);
        num_l += !pred(l[i]);
      }
    }
    if(num_r == 0) {
      start_r = 0;
      for(int i = 0; i < block_size; ++i) {
        offsets_r[num_r] = static_cast<unsigned char>(i);
        num_r += bool(pred(*(r - 1 - i)));
      }
    }
    const int num = (std::min)(num_l, num_r);
    for(int k = 0; k < num; ++k)
      std::iter_swap(l + offsets_l[start_l + k], r - 1 - offsets_r[start_r + k]);
    num_l -= num; num_r -= num;
    start_l += num; start_r += num;
    if(num_l == 0) l += block_size;
    if(num_r == 0) r -= block_size;
  }

  // At most 3 blocks are left, which may contain the unfinished blocks.
  for(;;) {
    while(l < r && pred(*l)) ++l;
    while(l < r && !pred(*(r - 1))) --r;
    if(r - l < 2)
      return l;
    std::iter_swap(l, r - 1);
    ++l; --r;
  }
}

template <class RandomAccessIterator, class Compare>
void fallback_nth_element(RandomAccessIterator begin, RandomAccessIterator nth,
                          RandomAccessIterator end, Compare& cmp)
{
#if defined(CGAL_HILBERT_SORT_WITH_MEDIAN_POLICY_CROSS_PLATFORM_BEHAVIOR)
  CGAL::nth_element(begin, nth, end, cmp);
#else
  std::nth_element(begin, nth, end, cmp);
#endif
}

// Quickselect over `block_partition()`. The pivot is a median of three medians of
// three, taken around the position of `nth`, so that the parts get small fast.
// After `max_rounds` rounds, and for small ranges, it uses `fallback_nth_element()`.
// On return, as for `std::nth_element()`: no element before `nth` is greater than
// `*nth`, and no element after it is smaller.
template <class RandomAccessIterator, class Compare>
void block_nth_element(RandomAccessIterator begin, RandomAccessIterator nth,
                       RandomAccessIterator end, Compare cmp)
{
  using Diff = typename std::iterator_traits<RandomAccessIterator>::difference_type;
  using Value = typename std::iterator_traits<RandomAccessIterator>::value_type;
  constexpr Diff small_range = 32;
  constexpr int max_rounds = 64;

  auto median_of_3 = [&cmp](RandomAccessIterator a, RandomAccessIterator b, RandomAccessIterator c) {
    if(cmp(*b, *a)) std::swap(a, b);
    if(cmp(*c, *b)) {
      std::swap(b, c);
      if(cmp(*b, *a)) std::swap(a, b);
    }
    return b;
  };

  for(int round = 0; round < max_rounds && end - begin > small_range; ++round) {
    const Diff n = end - begin;
    RandomAccessIterator pivot_it;
    if(n > 512) {
      const Diff k = nth - begin, s = n / 16;
      auto at = [&](Diff i) { return begin + (std::min)(n - 1, (std::max)(Diff(0), i)); };
      pivot_it = median_of_3(median_of_3(at(k - 4*s), at(k - 3*s), at(k - 2*s)),
                             median_of_3(at(k - s), at(k), at(k + s)),
                             median_of_3(at(k + 2*s), at(k + 3*s), at(k + 4*s)));
    } else {
      pivot_it = median_of_3(begin, begin + n / 2, end - 1);
    }
    const Value pivot = *pivot_it; // the partition moves the elements

    RandomAccessIterator m = block_partition(begin, end, [&](const Value& v) { return cmp(v, pivot); });
    if(m == begin) {
      // The pivot is the smallest element. Moving the elements equal to it
      // aside makes progress even if all elements are equal.
      m = block_partition(begin, end, [&](const Value& v) { return !cmp(pivot, v); });
      if(nth < m)
        return;
      begin = m;
    } else if(nth < m) {
      end = m;
    } else {
      begin = m;
    }
  }
  if(end - begin > 1)
    fallback_nth_element(begin, nth, end, cmp);
}

} // namespace internal
} // namespace CGAL

#endif // CGAL_SPATIAL_SORTING_INTERNAL_BLOCK_PARTITION_H
