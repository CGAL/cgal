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

#ifndef CGAL_HILBERT_SORT_MIDDLE_2_H
#define CGAL_HILBERT_SORT_MIDDLE_2_H

#include <CGAL/config.h>
#include <CGAL/Bbox_2.h>
#include <functional>
#include <cstddef>
#include <utility>
#include <CGAL/Hilbert_sort_middle_base.h>
#include <CGAL/Hilbert_sort_median_2.h>
#include <CGAL/FPU.h>
#include <CGAL/number_utils.h>

namespace CGAL {

namespace internal {
template <class K, int x, bool up> struct Fixed_hilbert_cmp_2;

template <class K, int x>
struct Fixed_hilbert_cmp_2<K,x,true>
    : public CGAL::cpp98::binary_function<typename K::Point_2,
    typename K::Point_2, bool>
{
  typedef typename K::Point_2 Point;
  K k;
  double value;
  Fixed_hilbert_cmp_2 (double v, const K &_k) : k(_k),value(v) {}
  bool operator() (const Point &p) const
  {
    return ! Fixed_hilbert_cmp_2<K,x,false> (value, k) (p);
  }
};

template <class K>
struct Fixed_hilbert_cmp_2<K,0,false>
    : public CGAL::cpp98::binary_function<typename K::Point_2,
    typename K::Point_2, bool>
{
  typedef typename K::Point_2 Point;
  K k;
  double value;
  Fixed_hilbert_cmp_2 (double v, const K &_k) : k(_k),value(v) {}
  bool operator() (const Point &p) const
  {
    return to_double(k.compute_x_2_object()(p)) < value;
  }
};

template <class K>
struct Fixed_hilbert_cmp_2<K,1,false>
    : public CGAL::cpp98::binary_function<typename K::Point_2,
    typename K::Point_2, bool>
{
  typedef typename K::Point_2 Point;
  K k;
  double value;
  Fixed_hilbert_cmp_2 (double v, const K &_k) : k(_k),value(v) {}
  bool operator() (const Point &p) const
  {
    return to_double(k.compute_y_2_object()(p)) < value;
  }
};

template<class Kernel>
struct Approximate_point_bbox_traits_2
{
  Kernel _k;
  Approximate_point_bbox_traits_2(Kernel k) : _k(k) {}

  struct Construct_bbox_2
  {
    Kernel _k;
    explicit Construct_bbox_2(Kernel k) : _k(k){}

    template <typename T>
    Bbox_2 operator()(const T& obj) const
    {
      auto x = to_double(_k.compute_x_2_object()(obj));
      auto y = to_double(_k.compute_y_2_object()(obj));
      return Bbox_2(x, y, x, y);
    }
  };
  Construct_bbox_2 construct_bbox_2_object() const { return Construct_bbox_2(_k); }
};

} // namespace internal

// With `Guarded`, the sort has a budget of levels, as in introsort: a cell that is
// reached when the budget is spent is sorted with the median policy, so that inputs
// that make the splits at the middle very unbalanced cannot make the sort deep and slow.
// Without `Guarded`, the budget is ignored.
template <class K, bool Guarded = false>
class Hilbert_sort_middle_2
{
public:
  typedef K Kernel;
  typedef typename Kernel::Point_2 Point;

private:
  Kernel _k;
  std::ptrdiff_t _limit;

  template <int x, bool up>
  struct Cmp
    : public internal::Fixed_hilbert_cmp_2<Kernel,x,up>
  {
    Cmp (double v, const Kernel &k) : internal::Fixed_hilbert_cmp_2<Kernel,x,up> (v, k) {}
  };

  template <class RandomAccessIterator>
  void dispatch_sort (int x, bool upx, bool upy,
                      RandomAccessIterator begin, RandomAccessIterator end,
                      double xmin, double ymin, double xmax, double ymax, int budget) const
  {
    switch ((x << 2) | (int(upx) << 1) | int(upy)) {
      case 0:  sort<0, false, false>(begin, end, xmin, ymin, xmax, ymax, budget); break;
      case 1:  sort<0, false, true >(begin, end, xmin, ymin, xmax, ymax, budget); break;
      case 2:  sort<0, true,  false>(begin, end, xmin, ymin, xmax, ymax, budget); break;
      case 3:  sort<0, true,  true >(begin, end, xmin, ymin, xmax, ymax, budget); break;
      case 4:  sort<1, false, false>(begin, end, xmin, ymin, xmax, ymax, budget); break;
      case 5:  sort<1, false, true >(begin, end, xmin, ymin, xmax, ymax, budget); break;
      case 6:  sort<1, true,  false>(begin, end, xmin, ymin, xmax, ymax, budget); break;
      default: sort<1, true,  true >(begin, end, xmin, ymin, xmax, ymax, budget); break;
    }
  }

  // Descends through the cells containing all the points without recursion:
  // reaching a cell of denormal size can take ~1075 levels.
  template <class RandomAccessIterator>
  void skip_empty_cells (int x, bool upx, bool upy,
                         RandomAccessIterator begin, RandomAccessIterator end,
                         double xmin, double ymin, double xmax, double ymax, const Bbox_2& bb,
                         int budget) const
  {
    const double lo[2] = { bb.xmin(), bb.ymin() };
    const double hi[2] = { bb.xmax(), bb.ymax() };
    for(;;)
    {
      const int y = (x + 1) % 2;
      const double xmed= CGAL_IA_FORCE_TO_DOUBLE((xmin+xmax)/2);
      const double ymed= CGAL_IA_FORCE_TO_DOUBLE((ymin+ymax)/2);

      // x_lower: all points are on the `>= xmed` side; x_upper: all points are on the `< xmed` side
      const bool x_lower = xmed <= lo[x], x_upper = hi[x] < xmed;
      const bool y_lower = ymed <= lo[y], y_upper = hi[y] < ymed;

      if( (!x_lower && !x_upper) || (!y_lower && !y_upper) ){
        // Not contained in one quarter
        dispatch_sort(x, upx, upy, begin, end, xmin, ymin, xmax, ymax, budget);
        return;
      }

      // The cell cannot be split anymore
      if( (xmin == xmed || xmed == xmax) && (ymin == ymed || ymed == ymax) )
        return;

      if( x_lower == upx )
      {
        if( y_lower == upy ) {          // first quarter
          std::swap(xmin, ymin);
          xmax = ymed;
          ymax = xmed;
          std::swap(upx, upy);
          x = y;
        } else {                        // second quarter
          ymin = ymed;
          xmax = xmed;
        }
      }
      else
      {
        if( y_lower == upy ) {          // fourth quarter
          xmin = ymed;
          std::swap(xmax, ymin);
          ymax = xmed;
          std::swap(upx, upy);
          upx = !upx;
          upy = !upy;
          x = y;
        } else {                        // third quarter
          xmin = xmed;
          ymin = ymed;
        }
      }
    }
  }

public:
  Hilbert_sort_middle_2 (const Kernel &k, std::ptrdiff_t limit = 1)
    : _k(k), _limit (limit)
  {}

  // `budget` is the number of levels left, see `Guarded`
  template <int x, bool upx, bool upy, class RandomAccessIterator>
  void sort (RandomAccessIterator begin, RandomAccessIterator end,
             double xmin, double ymin, double xmax, double ymax, int budget = 0) const
  {
    const int y = (x + 1) % 2;
    if (end - begin <= _limit) return;

    if constexpr (Guarded) {
      if (budget <= 0) {
        // same curve orientation, so that the order stays a Hilbert order
        Hilbert_sort_median_2<Kernel, Sequential_tag> (_k, _limit).template recursive_sort<x, upx, upy> (begin, end);
        return;
      }
      --budget; // this level partitions the cell
    }

    double xmed= CGAL_IA_FORCE_TO_DOUBLE((xmin+xmax)/2);
    double ymed= CGAL_IA_FORCE_TO_DOUBLE((ymin+ymax)/2);

    RandomAccessIterator m0 = begin, m4 = end;

    RandomAccessIterator m2 = internal::fixed_hilbert_split (m0, m4, Cmp< x,  upx> (xmed,_k));
    RandomAccessIterator m1 = internal::fixed_hilbert_split (m0, m2, Cmp< y,  upy> (ymed,_k));
    RandomAccessIterator m3 = internal::fixed_hilbert_split (m2, m4, Cmp< y, !upy> (ymed,_k));

    if( ((m2 == m4) && ((m1 == m0) || (m1 == m2))) ||
        ((m2 == m0) && ((m3 == m2) || (m3 == m4))) )
    {
      // All elements are in one quarter.
      // The sort only looks at the double approximations of the coordinates: if they are
      // all the same (degenerate box), the points cannot be separated, so we stop here.
      Bbox_2 bb=bbox_2(begin, end, internal::Approximate_point_bbox_traits_2(_k));
      if(bb.xmin() == bb.xmax() && bb.ymin() == bb.ymax())
        return;
      skip_empty_cells (x, upx, upy, begin, end, xmin, ymin, xmax, ymax, bb, budget);
    }
    else
    {
      sort<y, upy, upx> (m0, m1, ymin, xmin, ymed, xmed, budget);
      sort<x, upx, upy> (m1, m2, xmin, ymed, xmed, ymax, budget);
      sort<x, upx, upy> (m2, m3, xmed, ymed, xmax, ymax, budget);
      sort<y,!upy,!upx> (m3, m4, ymed, xmax, ymin, xmed, budget);
    }
  }

  template <class RandomAccessIterator>
  void operator() (RandomAccessIterator begin, RandomAccessIterator end) const
  {
    if (begin == end) return;
    Bbox_2 box=bbox_2(begin, end, internal::Approximate_point_bbox_traits_2(_k));
    sort <0, false, false> (begin, end, box.xmin(), box.ymin(), box.xmax(), box.ymax(),
                            internal::hilbert_sort_level_budget (end - begin));
  }
};

} // namespace CGAL

#endif//CGAL_HILBERT_SORT_MIDDLE_2_H
