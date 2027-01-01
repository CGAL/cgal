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

#ifndef CGAL_HILBERT_SORT_MIDDLE_3_H
#define CGAL_HILBERT_SORT_MIDDLE_3_H

#include <CGAL/config.h>
#include <CGAL/Bbox_3.h>
#include <functional>
#include <cstddef>
#include <array>
#include <utility>
#include <CGAL/Hilbert_sort_middle_base.h>
#include <CGAL/Hilbert_sort_median_3.h>
#include <CGAL/FPU.h>
#include <CGAL/number_utils.h>

namespace CGAL {

namespace internal {
    template <class K, int x, bool up> struct Fixed_hilbert_cmp_3;

    template <class K, int x>
    struct Fixed_hilbert_cmp_3<K,x,true>
        : public CGAL::cpp98::binary_function<typename K::Point_3,
                                              typename K::Point_3, bool>
    {
        typedef typename K::Point_3 Point;
        K k;
        double value;
        Fixed_hilbert_cmp_3 (double v, const K &_k) : k(_k),value(v) {}
        bool operator() (const Point &p) const
        {
          return ! Fixed_hilbert_cmp_3<K,x,false> (value,k) (p);
        }
    };

    template <class K>
    struct Fixed_hilbert_cmp_3<K,0,false>
        : public CGAL::cpp98::binary_function<typename K::Point_3,
                                              typename K::Point_3, bool>
    {
        typedef typename K::Point_3 Point;
        K k;
        double value;
        Fixed_hilbert_cmp_3 (double v, const K &_k) : k(_k),value(v) {}
        bool operator() (const Point &p) const
        {
          return to_double(k.compute_x_3_object()(p)) < value;
        }
    };

    template <class K>
    struct Fixed_hilbert_cmp_3<K,1,false>
        : public CGAL::cpp98::binary_function<typename K::Point_3,
                                              typename K::Point_3, bool>
    {
        typedef typename K::Point_3 Point;
        K k;
        double value;
        Fixed_hilbert_cmp_3 (double v, const K &_k) : k(_k),value(v) {}
        bool operator() (const Point &p) const
        {
          return to_double(k.compute_y_3_object()(p)) < value;
        }
    };

    template <class K>
    struct Fixed_hilbert_cmp_3<K,2,false>
        : public CGAL::cpp98::binary_function<typename K::Point_3,
                                              typename K::Point_3, bool>
    {
        typedef typename K::Point_3 Point;
        K k;
        double value;
        Fixed_hilbert_cmp_3 (double v, const K &_k) : k(_k),value(v) {}
        bool operator() (const Point &p) const
        {
          return to_double(k.compute_z_3_object()(p)) < value ;
        }
    };

    template<class Kernel>
    struct Approximate_point_bbox_traits_3
    {
      Kernel _k;
      Approximate_point_bbox_traits_3(Kernel k) : _k(k) {}

      struct Construct_bbox_3
      {
        Kernel _k;
        explicit Construct_bbox_3(Kernel k) : _k(k){}

        template <typename T>
        Bbox_3 operator()(const T& obj) const
        {
          auto x = to_double(_k.compute_x_3_object()(obj));
          auto y = to_double(_k.compute_y_3_object()(obj));
          auto z = to_double(_k.compute_z_3_object()(obj));
          return Bbox_3(x, y, z, x, y, z);
        }
      };
      Construct_bbox_3 construct_bbox_3_object() const { return Construct_bbox_3(_k); }
    };
} // namespace internal

// With `Guarded`, the sort has a budget of levels, as in introsort: a cell that is
// reached when the budget is spent is sorted with the median policy, so that inputs
// that make the splits at the middle very unbalanced cannot make the sort deep and slow.
// Without `Guarded`, the budget is ignored.
template <class K, bool Guarded = false>
class Hilbert_sort_middle_3
{
public:
    typedef K Kernel;
    typedef typename Kernel::Point_3 Point;

private:
    Kernel _k;
    std::ptrdiff_t _limit;

    template <int x, bool up> struct Cmp : public internal::Fixed_hilbert_cmp_3<Kernel,x,up>
      { Cmp (double v,const Kernel &k) : internal::Fixed_hilbert_cmp_3<Kernel,x,up> (v,k) {} };

    // Make a sort table to avoid a switch of 24 cases
    template <class RandomAccessIterator>
    using Sort_fn = void (Hilbert_sort_middle_3::*)(RandomAccessIterator, RandomAccessIterator,
                                                     double, double, double, double, double, double, int) const;

    template <class RandomAccessIterator, std::size_t... I>
    static std::array<Sort_fn<RandomAccessIterator>, sizeof...(I)>
    make_sort_table(std::index_sequence<I...>)
    {
      return {{ &Hilbert_sort_middle_3::template sort<int(I/8), bool(I&4), bool(I&2), bool(I&1), RandomAccessIterator>... }};
    }

    template <class RandomAccessIterator>
    void dispatch_sort (int x, bool upx, bool upy, bool upz,
                        RandomAccessIterator begin, RandomAccessIterator end,
                        double xmin, double ymin, double zmin, double xmax, double ymax, double zmax,
                        int budget) const
    {
      static const auto table = make_sort_table<RandomAccessIterator>(std::make_index_sequence<24>());
      (this->*table[x*8 + int(upx)*4 + int(upy)*2 + int(upz)])(begin, end, xmin, ymin, zmin, xmax, ymax, zmax, budget);
    }

    // Descends through the cells containing all the points without recursion:
    // reaching a cell of denormal size can take ~1075 levels.
    template <class RandomAccessIterator>
    void skip_empty_cells (int x, bool upx, bool upy, bool upz,
                           RandomAccessIterator begin, RandomAccessIterator end,
                           double xmin, double ymin, double zmin, double xmax, double ymax, double zmax,
                           const Bbox_3& bb, int budget) const
    {
      const double lo[3] = { bb.xmin(), bb.ymin(), bb.zmin() };
      const double hi[3] = { bb.xmax(), bb.ymax(), bb.zmax() };
      for(;;)
      {
        const int y = (x + 1) % 3, z = (x + 2) % 3;
        const double xmed= CGAL_IA_FORCE_TO_DOUBLE((xmin+xmax)/2);
        const double ymed= CGAL_IA_FORCE_TO_DOUBLE((ymin+ymax)/2);
        const double zmed= CGAL_IA_FORCE_TO_DOUBLE((zmin+zmax)/2);

        const bool x_lower = xmed <= lo[x], x_upper = hi[x] < xmed;
        const bool y_lower = ymed <= lo[y], y_upper = hi[y] < ymed;
        const bool z_lower = zmed <= lo[z], z_upper = hi[z] < zmed;

        if( (!x_lower && !x_upper) || (!y_lower && !y_upper) || (!z_lower && !z_upper) ){
          // Not contained in one octant
          dispatch_sort(x, upx, upy, upz, begin, end, xmin, ymin, zmin, xmax, ymax, zmax, budget);
          return;
        }

        // the cell cannot be split anymore
        if( (xmin == xmed || xmed == xmax) && (ymin == ymed || ymed == ymax) && (zmin == zmed || zmed == zmax) )
          return;

        // new state: axis, flags, and cell (same transitions as in sort())
        auto set = [&](int d, bool u0, bool u1, bool u2, double min0, double min1, double min2, double max0, double max1, double max2) {
          x = d;
          upx = u0; upy = u1; upz = u2;
          xmin = min0; ymin = min1; zmin = min2;
          xmax = max0; ymax = max1; zmax = max2;
        };

        if(x_lower == upx)
        {
          if(y_lower == upy)
          {
            if(z_lower == upz) set(z, upz, upx, upy,  zmin, xmin, ymin, zmed, xmed, ymed);
            else               set(y, upy, upz, upx,  ymin, zmed, xmin, ymed, zmax, xmed);
          }
          else
          {
            if(z_lower == upz) set(x, upx, !upy, !upz, xmin, ymax, zmed, xmed, ymed, zmin);
            else               set(y, upy, upz, upx,   ymed, zmed, xmin, ymax, zmax, xmed);
          }
        }
        else
        {
          if(y_lower == upy)
          {
            if(z_lower == upz) set(z, !upz, !upx, upy, zmed, xmax, ymin, zmin, xmed, ymed);
            else               set(y, !upy, upz, !upx, ymed, zmed, xmax, ymin, zmax, xmed);
          }
          else
          {
            if(z_lower == upz) set(x, upx, !upy, !upz, xmed, ymax, zmed, xmax, ymed, zmin);
            else               set(y, !upy, upz, !upx, ymax, zmed, xmax, ymed, zmax, xmed);
          }
        }
      }
    }

public:
    Hilbert_sort_middle_3 (const Kernel &k, std::ptrdiff_t limit = 1)
      : _k(k), _limit (limit)
    {}

    // `budget` is the number of levels left, see `Guarded`
    template <int x, bool upx, bool upy, bool upz, class RandomAccessIterator>
      void sort (RandomAccessIterator begin, RandomAccessIterator end,
                 double xmin, double ymin, double zmin,
                 double xmax, double ymax, double zmax, int budget = 0) const
    {
        const int y = (x + 1) % 3, z = (x + 2) % 3;
        if (end - begin <= _limit) return;

        if constexpr (Guarded) {
          if (budget <= 0) {
            // same curve orientation, so that the order stays a Hilbert order
            Hilbert_sort_median_3<Kernel, Sequential_tag> (_k, _limit).template recursive_sort<x, upx, upy, upz> (begin, end);
            return;
          }
          --budget; // this level partitions the cell
        }

        double xmed= CGAL_IA_FORCE_TO_DOUBLE((xmin+xmax)/2);
        double ymed= CGAL_IA_FORCE_TO_DOUBLE((ymin+ymax)/2);
        double zmed= CGAL_IA_FORCE_TO_DOUBLE((zmin+zmax)/2);


        RandomAccessIterator m0 = begin, m8 = end;

        RandomAccessIterator m4 = internal::fixed_hilbert_split (m0, m8, Cmp< x,  upx> (xmed,_k));
        RandomAccessIterator m2 = internal::fixed_hilbert_split (m0, m4, Cmp< y,  upy> (ymed,_k));
        RandomAccessIterator m6 = internal::fixed_hilbert_split (m4, m8, Cmp< y, !upy> (ymed,_k));
        RandomAccessIterator m1 = internal::fixed_hilbert_split (m0, m2, Cmp< z,  upz> (zmed,_k));
        RandomAccessIterator m3 = internal::fixed_hilbert_split (m2, m4, Cmp< z, !upz> (zmed,_k));
        RandomAccessIterator m5 = internal::fixed_hilbert_split (m4, m6, Cmp< z,  upz> (zmed,_k));
        RandomAccessIterator m7 = internal::fixed_hilbert_split (m6, m8, Cmp< z, !upz> (zmed,_k));

        bool all_contained_in_one_corner = true;
        if(m1 != m0 && m1 != m8) all_contained_in_one_corner = false;
        if(m2 != m0 && m2 != m8) all_contained_in_one_corner = false;
        if(m3 != m0 && m3 != m8) all_contained_in_one_corner = false;
        if(m4 != m0 && m4 != m8) all_contained_in_one_corner = false;
        if(m5 != m0 && m5 != m8) all_contained_in_one_corner = false;
        if(m6 != m0 && m6 != m8) all_contained_in_one_corner = false;
        if(m7 != m0 && m7 != m8) all_contained_in_one_corner = false;

        if(all_contained_in_one_corner){
          // The sort only looks at the double approximations of the coordinates: if they are
          // all the same (degenerate box), the points cannot be separated, so we stop here.
          Bbox_3 bb=bbox_3(begin, end, internal::Approximate_point_bbox_traits_3(_k));
          if(bb.xmin() == bb.xmax() && bb.ymin() == bb.ymax() && bb.zmin() == bb.zmax())
            return;
          skip_empty_cells (x, upx, upy, upz, begin, end, xmin, ymin, zmin, xmax, ymax, zmax, bb, budget);
        }
        else
        {
          sort<z, upz, upx, upy> (m0, m1, zmin, xmin, ymin, zmed, xmed, ymed, budget);
          sort<y, upy, upz, upx> (m1, m2, ymin, zmed, xmin, ymed, zmax, xmed, budget);
          sort<y, upy, upz, upx> (m2, m3, ymed, zmed, xmin, ymax, zmax, xmed, budget);
          sort<x, upx,!upy,!upz> (m3, m4, xmin, ymax, zmed, xmed, ymed, zmin, budget);
          sort<x, upx,!upy,!upz> (m4, m5, xmed, ymax, zmed, xmax, ymed, zmin, budget);
          sort<y,!upy, upz,!upx> (m5, m6, ymax, zmed, xmax, ymed, zmax, xmed, budget);
          sort<y,!upy, upz,!upx> (m6, m7, ymed, zmed, xmax, ymin, zmax, xmed, budget);
          sort<z,!upz,!upx, upy> (m7, m8, zmed, xmax, ymin, zmin, xmed, ymed, budget);
        }
    }

    template <class RandomAccessIterator>
    void operator() (RandomAccessIterator begin, RandomAccessIterator end) const
    {
      if (begin == end) return;
      Bbox_3 bb = bbox_3(begin, end, internal::Approximate_point_bbox_traits_3(_k));
      sort <0, false, false, false> (begin, end, bb.xmin(),bb.ymin(),bb.zmin(),bb.xmax(),bb.ymax(),bb.zmax(),
                                     internal::hilbert_sort_level_budget (end - begin));
    }
};

} // namespace CGAL

#endif//CGAL_HILBERT_SORT_MIDDLE_3_H
