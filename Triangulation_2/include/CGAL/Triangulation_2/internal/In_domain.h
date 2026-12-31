// Copyright (c) 2022  GeometryFactory (France).
// All rights reserved.
//
// This file is part of CGAL (www.cgal.org).
//
// $URL$
// $Id$
// SPDX-License-Identifier: GPL-3.0-or-later OR LicenseRef-Commercial
//
// Author(s)     : Andreas Fabri

#ifndef CGAL_TRIANGULATION_2_IN_DOMAIN_H
#define CGAL_TRIANGULATION_2_IN_DOMAIN_H

#include <CGAL/license/Triangulation_2.h>

#include <boost/property_map/property_map.hpp>
#include <type_traits>
#include <utility>

namespace CGAL {

namespace internal {

// Checks that `f.is_in_domain()` is valid, for an lvalue `f`, and convertible
// to `bool`, including when `is_in_domain()` is inherited from a base class.
template <class T, class = void>
struct Has_member_is_in_domain : std::false_type {};

template <class T>
struct Has_member_is_in_domain<
  T, std::void_t<decltype(static_cast<bool>(std::declval<T&>().is_in_domain()))>>
  : std::true_type {};

template <typename F, typename FH>
inline
std::enable_if_t<Has_member_is_in_domain<F>::value, bool>
get_in_domain_impl(FH fh)
{
  return fh->is_in_domain();
}

template <typename F, typename FH>
inline
std::enable_if_t<!Has_member_is_in_domain<F>::value, bool>
get_in_domain_impl(FH )
{
  return false;
}



template <typename CDT>
struct In_domain {

  typedef typename CDT::Face Face;
  typedef typename CDT::Face_handle key_type;
  typedef bool value_type;
  typedef bool reference;
  typedef boost::read_write_property_map_tag category;

  friend bool get(In_domain, const key_type& k)
  {
      return get_in_domain_impl<Face, key_type>(k);
  }

  friend void put(In_domain, const key_type& k, const value_type& v)
  {
    k->set_in_domain(v);
  }
};

} // namespace internal

} // namespace CGAL

#endif // CGAL_TRIANGULATION_2_IN_DOMAIN_H
