// Copyright (c) 2016 GeometryFactory (France).  All rights reserved.
//
// This file is part of CGAL (www.cgal.org)
//
// $URL$
// $Id$
// SPDX-License-Identifier: LGPL-3.0-or-later OR LicenseRef-Commercial
//
// Author(s) : Jane Tournois


#ifndef CGAL_HAS_MEMBER_ID_H
#define CGAL_HAS_MEMBER_ID_H

#include <type_traits>
#include <utility>

namespace CGAL {
namespace internal {

  template <typename T, typename = void>
  struct Has_member_id : std::false_type {};

  template <typename T>
  struct Has_member_id<T, std::void_t<decltype(std::declval<T>().id())>>
    : std::true_type {};

}  // internal
}  // cgal

#endif /* CGAL_HAS_MEMBER_ID_H */
