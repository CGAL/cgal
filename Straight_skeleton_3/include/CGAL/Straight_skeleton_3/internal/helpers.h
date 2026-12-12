// Copyright (c) 2026 GeometryFactory (France)
//
// This file is part of CGAL (www.cgal.org)
//
// $URL$
// $Id$
// SPDX-License-Identifier: GPL-3.0-or-later OR LicenseRef-Commercial
//
// Author(s)     : Mael Rouxel-Labbé

#ifndef CGAL_STRAIGHT_SKELETON_3_INTERNAL_HELPERS_H
#define CGAL_STRAIGHT_SKELETON_3_INTERNAL_HELPERS_H

#include <CGAL/license/Straight_skeleton_3.h>

#include <boost/container/flat_set.hpp>
#include <boost/container/flat_map.hpp>

namespace CGAL {
namespace Straight_skeletons_3 {
namespace internal {

// defining a sorter for maps and sets with T a pointer that sorts using ->id()
// Put higher Ids first
struct ID_sorter
{
  template <typename T>
  bool operator()(const T& a, const T& b) const
  {
    return a->id() > b->id();
  }
};

template <typename T>
using ID_set = boost::container::flat_set<T, ID_sorter>;

template <typename T>
using ID_map = boost::container::flat_map<T, T, ID_sorter>;

} // namespace internal
} // namespace Straight_skeletons_3

namespace STL_Extension {
namespace internal {

// like `a.lock() == b.lock()`, without locking (A and B can be shared or weak pointers)
template <typename A, typename B>
bool same_object(const A& a, const B& b)
{
  // empty and expired pointers have a zero use count
  if (a.use_count() == 0 || b.use_count() == 0) {
    return a.use_count() == 0 && b.use_count() == 0;
  }
  return !a.owner_before(b) && !b.owner_before(a);
}

template <typename I, typename V>
auto weak_find(I begin, I end, const std::weak_ptr<V>& target)
{
  if (target.expired()) {
    return end;
  }
  // compares the control blocks, without locking the pointers
  return std::find_if(begin, end,
                      [&target](const auto& w) {
                        return !w.owner_before(target) && !target.owner_before(w);
                      });
}

} // namespace internal
} // namespace STL_Extension
} // namespace CGAL

#endif /* CGAL_STRAIGHT_SKELETON_3_INTERNAL_HELPERS_H */
