// Copyright (c) 2026 GeometryFactory (France).
// All rights reserved.
//
// This file is part of CGAL (www.cgal.org).
//
// $URL$
// $Id$
// SPDX-License-Identifier: LGPL-3.0-or-later OR LicenseRef-Commercial
//
// Author(s) : Léo Valque

#ifndef CGAL_PARALLEL_IF_AVAILABLE_FOR_H
#define CGAL_PARALLEL_IF_AVAILABLE_FOR_H

#ifdef CGAL_LINKED_WITH_TBB
#include <tbb/parallel_for.h>
#endif // CGAL_LINKED_WITH_TBB

namespace CGAL {

template <class ConcurrencyTag=Sequential_tag, class F>
void parallel_if_available_for(std::size_t i, std::size_t n, const F& f)
{
#ifdef CGAL_LINKED_WITH_TBB
  if constexpr (ConcurrencyTag::is_parallel)
  {
    tbb::parallel_for(i, n, f);
  }
  else
#endif
  {
    for (std::size_t k = i; k < n; ++k)
      f(k);
  }
}

template <class ConcurrencyTag=Sequential_tag, class F>
void parallel_if_available_for(std::size_t n, const F& f)
{
  parallel_if_available_for<ConcurrencyTag>(0, n, f);
}

} // namespace CGAL


#endif // CGAL_PARALLEL_IF_AVAILABLE_FOR_H
