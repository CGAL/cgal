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

#ifndef CGAL_PARALLEL_IF_AVAILABLE_INVOKE_H
#define CGAL_PARALLEL_IF_AVAILABLE_INVOKE_H

#include <CGAL/tags.h>

#ifdef CGAL_LINKED_WITH_TBB
#include <tbb/parallel_invoke.h>
#endif // CGAL_LINKED_WITH_TBB

namespace CGAL {

template <class ConcurrencyTag=Sequential_tag, class... F>
void parallel_if_available_invoke(const F&... f)
{
#ifdef CGAL_LINKED_WITH_TBB
  if constexpr (ConcurrencyTag::is_parallel && sizeof...(F) > 1)
  {
    tbb::parallel_invoke(f...);
  }
  else
#endif
  {
    (f(), ...);
  }
}

} // namespace CGAL

#endif // CGAL_PARALLEL_IF_AVAILABLE_INVOKE_H
