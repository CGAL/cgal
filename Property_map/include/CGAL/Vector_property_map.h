// Copyright (C) Vladimir Prus 2003.
// Copyright 2026, Arnaud Becheler
// Distributed under the Boost Software License, Version 1.0. (See
// accompanying file LICENSE_1_0.txt or copy at
// http://www.boost.org/LICENSE_1_0.txt)
//
// Copy of <boost/property_map/vector_property_map.hpp> (boostorg/property_map
// develop, commit fccce04), moved to namespace CGAL, with one fix: when the
// storage grows, new elements are value-initialized in place
// (`resize(i + 1)`) instead of copy-constructed from a temporary `T()`.
// For types whose default constructor leaves members uninitialized
// (e.g. `CGAL::Point_3`), the original copies uninitialized values and
// triggers -Wmaybe-uninitialized with GCC.
//
// Remove once the minimal Boost version supported by CGAL has the fix.
//
// $URL$
// $Id$
// SPDX-License-Identifier: BSL-1.0

#ifndef CGAL_VECTOR_PROPERTY_MAP_H
#define CGAL_VECTOR_PROPERTY_MAP_H

#include <boost/property_map/property_map.hpp>
#include <cstddef>
#include <iterator>
#include <memory>
#include <vector>

namespace CGAL {

template<typename T, typename IndexMap = boost::identity_property_map>
class Vector_property_map
  : public boost::put_get_helper<
        typename std::iterator_traits<
            typename std::vector<T>::iterator >::reference,
        Vector_property_map<T, IndexMap> >
{
public:
  typedef typename boost::property_traits<IndexMap>::key_type  key_type;
  typedef T value_type;
  typedef typename std::iterator_traits<
      typename std::vector<T>::iterator >::reference reference;
  typedef boost::lvalue_property_map_tag category;

  Vector_property_map(const IndexMap& index = IndexMap())
    : store(std::make_shared<std::vector<T> >()), index(index)
  {}

  Vector_property_map(std::size_t initial_size,
                      const IndexMap& index = IndexMap())
    : store(std::make_shared<std::vector<T> >(initial_size)), index(index)
  {}

  typename std::vector<T>::iterator storage_begin() { return store->begin(); }
  typename std::vector<T>::iterator storage_end() { return store->end(); }
  typename std::vector<T>::const_iterator storage_begin() const { return store->begin(); }
  typename std::vector<T>::const_iterator storage_end() const { return store->end(); }

  IndexMap&       get_index_map()       { return index; }
  const IndexMap& get_index_map() const { return index; }

  reference operator[](const key_type& v) const {
    typename boost::property_traits<IndexMap>::value_type i = get(index, v);
    if (static_cast<unsigned>(i) >= store->size()) {
      store->resize(i + 1); // value-initialize in place, do not copy `T()`
    }
    return (*store)[i];
  }

private:
  // Shared so that copies of the property map see the same storage.
  std::shared_ptr< std::vector<T> > store;
  IndexMap index;
};

template<typename T, typename IndexMap>
Vector_property_map<T, IndexMap>
make_Vector_property_map(IndexMap index)
{
  return Vector_property_map<T, IndexMap>(index);
}

} // namespace CGAL

#endif // CGAL_VECTOR_PROPERTY_MAP_H
