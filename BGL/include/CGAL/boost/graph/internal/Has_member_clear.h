// Copyright (c) 2016 GeometryFactory (France).  All rights reserved.
//
// This file is part of CGAL (www.cgal.org)
//
// $URL$
// $Id$
// SPDX-License-Identifier: LGPL-3.0-or-later OR LicenseRef-Commercial
//
// Author(s) : Philipp Moeller


#ifndef CGAL_HAS_MEMBER_CLEAR_H
#define CGAL_HAS_MEMBER_CLEAR_H

#include <type_traits>
#include <utility>

namespace CGAL {
namespace internal {

template <class T, class = void>
struct Has_member_clear : std::false_type {};

template <class T>
struct Has_member_clear<T, std::void_t<decltype(std::declval<T>().clear())>>
  : std::true_type {};

template<class T>
inline constexpr bool Has_member_clear_v = Has_member_clear<T>::value;

}  // internal
}  // cgal

#endif /* CGAL_HAS_MEMBER_CLEAR_H */
