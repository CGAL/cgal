// Copyright (c) 2026 GeometryFactory (France).
// All rights reserved.
//
// This file is part of CGAL (www.cgal.org)
//
// $URL$
// $Id$
// SPDX-License-Identifier: LGPL-3.0-or-later OR LicenseRef-Commercial
//
// Author(s)     : Andreas Fabri

#ifndef CGAL_INDEX_BASE_H
#define CGAL_INDEX_BASE_H

#include <cstddef>
#include <cstdint>
#include <functional>
#include <limits>
#include <type_traits>

namespace CGAL {

/*!
\ingroup PkgPropertyMapContainerRef

A base class for strongly typed indices, such as the indices of the vertices
and of the faces of a data structure built on `Property_container`.

Each index type derives from `Index_base`, with itself as first template
argument, so that each index type is a distinct type:

\code{.cpp}
struct Vertex_index : CGAL::Index_base<Vertex_index> { using Index_base::Index_base; };
struct Face_index   : CGAL::Index_base<Face_index>   { using Index_base::Index_base; };
\endcode

An index converts implicitly to `size_type`, so that it can be used to access a
`std::vector`. The derived index types are models of the concept `Index`, and meet
the requirements of `Property_container` on its index type.

Two indices of the same type can be compared. Comparing an index with an index
of another type, for example a vertex index with a face index, or with an integer,
for example `v == 0`, does not compile. To compare with an integer, convert the
index explicitly, for example `v.idx() == 0`.

\note `Index_base` provides `hash_value()`, so that `boost::hash` works for the
derived index types. `std::hash` cannot be specialized once for all derived
types, so each index type that is used as key of a `std::unordered_map` or
`std::unordered_set` needs its own specialization, which can use `Index_hash`:
\code{.cpp}
namespace std {
  template <> struct hash<Vertex_index> : CGAL::Index_hash<Vertex_index> {};
}
\endcode

\tparam Derived the index type that derives from this class
\tparam SizeType an unsigned integral type. The default, `std::uint32_t`, halves the
memory of the properties that store indices, compared to `std::size_t`.
*/
template <typename Derived, typename SizeType = std::uint32_t>
class Index_base
{
  static_assert(std::is_integral_v<SizeType> && std::is_unsigned_v<SizeType>,
                "SizeType must be an unsigned integral type");

public:
  /// \name Types and Constants
  /// @{

  using size_type = SizeType;

  /// the value of an invalid index
  static constexpr size_type invalid_value = (std::numeric_limits<size_type>::max)();

  /// @}

  /// \name Creation
  /// @{

  /// creates an invalid index.
  constexpr Index_base() = default;

  /// creates the index `i`.
  constexpr explicit Index_base(std::size_t i) : m_idx(static_cast<size_type>(i)) {}

  /// @}

  /// \name Access
  /// @{

  /// returns the underlying integer.
  constexpr operator size_type() const { return m_idx; }

  /// returns the underlying integer.
  constexpr size_type idx() const { return m_idx; }

  /// returns the underlying integer.
  constexpr size_type id() const { return m_idx; }

  /// returns `true` if the index is not `invalid_value`.
  constexpr bool is_valid() const { return m_idx != invalid_value; }

  /// makes the index invalid.
  void reset() { m_idx = invalid_value; }

  /// @}

  /// \name Increment and Decrement
  /// These operations do not check that the index stays valid or refers to an element
  /// that is not removed.
  /// @{

  Derived& operator++() { ++m_idx; return derived(); }
  Derived& operator--() { --m_idx; return derived(); }
  Derived operator++(int) { Derived tmp(derived()); ++m_idx; return tmp; }
  Derived operator--(int) { Derived tmp(derived()); --m_idx; return tmp; }
  Derived& operator+=(std::ptrdiff_t n) { m_idx = size_type(std::ptrdiff_t(m_idx) + n); return derived(); }

  /// @}

  /// \name Comparison
  /// Only indices of the same type are compared.
  /// @{

  friend constexpr bool operator==(const Derived& a, const Derived& b) { return a.m_idx == b.m_idx; }
  friend constexpr bool operator!=(const Derived& a, const Derived& b) { return a.m_idx != b.m_idx; }
  friend constexpr bool operator<(const Derived& a, const Derived& b) { return a.m_idx < b.m_idx; }
  friend constexpr bool operator>(const Derived& a, const Derived& b) { return a.m_idx > b.m_idx; }
  friend constexpr bool operator<=(const Derived& a, const Derived& b) { return a.m_idx <= b.m_idx; }
  friend constexpr bool operator>=(const Derived& a, const Derived& b) { return a.m_idx >= b.m_idx; }

  /// @}

  /// returns the underlying integer, for `boost::hash`.
  friend std::size_t hash_value(const Derived& i) { return std::size_t(i.m_idx); }

#ifndef DOXYGEN_RUNNING
  // Comparing an index with any other type, for example an integer or an index
  // of another type, does not compile. These templates are better matches than
  // the built-in comparisons through the conversion to `size_type`, and worse
  // matches than the comparisons above of two indices of the same type.
  template <typename T> bool operator==(const T&) const = delete;
  template <typename T> bool operator!=(const T&) const = delete;
  template <typename T> bool operator<(const T&) const = delete;
  template <typename T> bool operator>(const T&) const = delete;
  template <typename T> bool operator<=(const T&) const = delete;
  template <typename T> bool operator>=(const T&) const = delete;
#endif

private:
#ifndef DOXYGEN_RUNNING
  Derived& derived() { return static_cast<Derived&>(*this); }
  const Derived& derived() const { return static_cast<const Derived&>(*this); }

  size_type m_idx = invalid_value;
#endif
};

/*!
\ingroup PkgPropertyMapContainerRef

A hash functor for an index type derived from `Index_base`, to be used in a
specialization of `std::hash`, see the note of `Index_base`.

\tparam Index a type derived from `Index_base`
*/
template <typename Index>
struct Index_hash
{
  /// returns the hash value of the underlying integer.
  std::size_t operator()(const Index& i) const
  {
    return std::hash<typename Index::size_type>()(i.idx());
  }
};

} // namespace CGAL

#endif // CGAL_INDEX_BASE_H
