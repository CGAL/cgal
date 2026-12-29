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

#ifndef CGAL_PROPERTY_CONTAINER_H
#define CGAL_PROPERTY_CONTAINER_H

#include <CGAL/assertions.h>

#include <boost/property_map/property_map.hpp>

#include <algorithm>
#include <cstddef>
#include <iterator>
#include <limits>
#include <memory>
#include <numeric>
#include <optional>
#include <string>
#include <type_traits>
#include <typeinfo>
#include <utility>
#include <vector>

namespace CGAL {

/// \ingroup PkgPropertyMapContainerRef
///
/// How `Property_container::collect_garbage()` closes the holes left by removed elements.
enum class Garbage_collection
{
  /// The surviving elements keep their relative order, which also keeps groups contiguous.
  /// Costs \cgalBigO{N + M \cdot P}, for N indices, P properties and M elements
  /// after the first removed one.
  KEEP_ORDER,
  /// The last surviving elements are moved into the holes, as `Surface_mesh` does.
  /// Costs \cgalBigO{N + K \log K + K \cdot P} for few removed elements and
  /// \cgalBigO{N + K \cdot P} otherwise, for K removed elements. The
  /// \cgalBigO{N} part only fills the returned map from old to new indices.
  /// Falls back to `KEEP_ORDER` if the container ever had groups.
  FILL_FROM_END
};

/// \ingroup PkgPropertyMapContainerRef
///
/// Whether a `Property_container` keeps track of removed elements, see
/// \ref Property_mapContainerTracking.
enum class Removal_tracking
{
  /// Elements can be removed. The removal flags are a property of type `bool`.
  ON,
  /// Elements are never removed, and there are no removal flags, for example for
  /// a container whose elements follow those of another container.
  OFF
};

#ifndef DOXYGEN_RUNNING

template <typename Index>
class Property_container;

// Type-erased interface of a property array, used by the container.
template <typename Index>
class Property_array_base
{
public:
  using size_type = std::size_t;

  // Moves `length` elements from `from` to `to`, with `to < from`.
  struct Move { size_type from, to, length; };

  explicit Property_array_base(const std::string& name) : m_name(name) {}
  virtual ~Property_array_base() = default;

  Property_array_base(const Property_array_base&) = delete;
  Property_array_base& operator=(const Property_array_base&) = delete;

  const std::string& name() const { return m_name; }

  virtual const std::type_info& type() const = 0;

  // deep copy, including the data
  virtual std::unique_ptr<Property_array_base> clone() const = 0;
  // same name, type and default value, no data
  virtual std::unique_ptr<Property_array_base> empty_clone() const = 0;

  virtual size_type num_indices() const = 0;
  virtual void reserve(size_type n) = 0;
  // new elements get the default value
  virtual void resize(size_type n) = 0;
  virtual void shrink_to_fit() = 0;
  // appends one element with the default value
  virtual void push_back() = 0;
  // sets to the default value
  virtual void reset(size_type i) = 0;
  virtual void reset(size_type first, size_type n) = 0;
  virtual void swap(size_type i, size_type j) = 0;
  // applies the moves in order, then shrinks to `new_size`
  virtual void apply_moves(const std::vector<Move>& moves, size_type new_size) = 0;
  // `other` must have the same type
  virtual void append(const Property_array_base& other) = 0;
  virtual void copy_element(const Property_array_base& other, size_type from, size_type to) = 0;

private:
  const std::string m_name;
};

#endif // DOXYGEN_RUNNING

/*!
\ingroup PkgPropertyMapContainerRef

The values of one property of all the elements of a `Property_container`,
stored in a `std::vector<T>` and accessed by index.

Arrays are created and owned by a `Property_container`, and accessed through a
`Property_array_handle`. All arrays of a container have the same number of
indices, which grows and shrinks with the container.

\tparam Index the index type of the container
\tparam T the value type
*/
template <typename Index, typename T>
class Property_array
#ifndef DOXYGEN_RUNNING
  final : public Property_array_base<Index>
#endif
{
#ifndef DOXYGEN_RUNNING
  using Base = Property_array_base<Index>;
  using Vector = std::vector<T>;
#endif

public:
  /// \name Types
  /// @{
  using size_type = std::size_t;
  using value_type = T;
  /// `T&`, except for `T = bool` where it is `std::vector<bool>::reference`
  using reference = typename std::vector<T>::reference;
  using const_reference = typename std::vector<T>::const_reference;
  /// a random access iterator over the values of all indices, removed elements included.
  /// For the elements that are not removed, iterate over `Property_container::indices()` instead.
  using iterator = typename std::vector<T>::iterator;
  using const_iterator = typename std::vector<T>::const_iterator;
  /// @}

#ifndef DOXYGEN_RUNNING
  Property_array(const std::string& name, const T& default_value)
    : Base(name), m_default(default_value)
  {}

  const std::type_info& type() const override { return typeid(T); }

  std::unique_ptr<Base> clone() const override
  {
    auto res = std::make_unique<Property_array>(this->name(), m_default);
    res->m_data = m_data;
    return res;
  }

  std::unique_ptr<Base> empty_clone() const override
  {
    return std::make_unique<Property_array>(this->name(), m_default);
  }

  void reserve(size_type n) override { m_data.reserve(n); }
  void resize(size_type n) override { m_data.resize(n, m_default); }
  void shrink_to_fit() override { m_data.shrink_to_fit(); }
  void push_back() override { m_data.push_back(m_default); }

  void reset(size_type i) override
  {
    CGAL_precondition(i < m_data.size());
    m_data[i] = m_default;
  }

  void reset(size_type first, size_type n) override
  {
    CGAL_precondition(first + n <= m_data.size());
    std::fill_n(m_data.begin() + first, n, m_default);
  }

  void swap(size_type i, size_type j) override
  {
    CGAL_precondition(i < m_data.size() && j < m_data.size());
    if constexpr (std::is_same_v<T, bool>) {
      Vector::swap(m_data[i], m_data[j]);
    } else {
      using std::swap;
      swap(m_data[i], m_data[j]);
    }
  }

  void apply_moves(const std::vector<typename Base::Move>& moves, size_type new_size) override
  {
    for(const auto& m : moves) {
      CGAL_precondition(m.to < m.from && m.from + m.length <= m_data.size());
      // a forward move is correct for overlapping ranges, since `to < from`
      std::move(m_data.begin() + m.from, m_data.begin() + m.from + m.length, m_data.begin() + m.to);
    }
    m_data.erase(m_data.begin() + new_size, m_data.end());
  }

  void append(const Base& other) override
  {
    CGAL_precondition(other.type() == typeid(T));
    const Property_array& o = static_cast<const Property_array&>(other);
    m_data.insert(m_data.end(), o.m_data.begin(), o.m_data.end());
  }

  void copy_element(const Base& other, size_type from, size_type to) override
  {
    CGAL_precondition(other.type() == typeid(T));
    const Property_array& o = static_cast<const Property_array&>(other);
    CGAL_precondition(from < o.m_data.size() && to < m_data.size());
    m_data[to] = o.m_data[from];
  }
#endif // DOXYGEN_RUNNING

  /// \name Access
  /// @{

#ifdef DOXYGEN_RUNNING
  /// returns the name of the property.
  const std::string& name() const;
#endif

  /// returns the number of indices, removed elements included.
  size_type num_indices() const
#ifndef DOXYGEN_RUNNING
    override
#endif
  { return m_data.size(); }

  /// returns the number of indices for which memory is allocated.
  size_type capacity() const { return m_data.capacity(); }

  /// returns the value of element `i`.
  /// \pre `i < num_indices()`
  reference operator[](Index i)
  {
    CGAL_precondition(static_cast<size_type>(i) < m_data.size());
    return m_data[static_cast<size_type>(i)];
  }

  /// returns the value of element `i`.
  /// \pre `i < num_indices()`
  const_reference operator[](Index i) const
  {
    CGAL_precondition(static_cast<size_type>(i) < m_data.size());
    return m_data[static_cast<size_type>(i)];
  }

  /// returns an iterator to the value of index 0.
  iterator begin() { return m_data.begin(); }
  /// returns the past-the-end iterator.
  iterator end() { return m_data.end(); }
  /// returns an iterator to the value of index 0.
  const_iterator begin() const { return m_data.begin(); }
  /// returns the past-the-end iterator.
  const_iterator end() const { return m_data.end(); }

  /// returns a pointer to the contiguous values.
  /// \attention Not available for `T = bool`.
  T* data() { return m_data.data(); }
  /// returns a pointer to the contiguous values.
  /// \attention Not available for `T = bool`.
  const T* data() const { return m_data.data(); }

  /// returns the value given to new elements and to reused ones.
  const T& default_value() const { return m_default; }

  /// @}

private:
#ifndef DOXYGEN_RUNNING
  friend class Property_container<Index>;
  Vector m_data;
  T m_default;
#endif
};

/*!
\ingroup PkgPropertyMapContainerRef

A handle to a `Property_array`, which is also a property map with `Index` as key type.

A handle is a non-owning pointer to the array: it is cheap to copy, and it stays
valid when the container grows, is collected or is moved. It becomes invalid
when its property is removed or its container is destroyed. A default
constructed handle is null.

For `T = bool` the handle is only a `ReadWritePropertyMap`, because the values
are stored in a `std::vector<bool>`.

\cgalModels{LvaluePropertyMap}

\tparam Index the index type of the container
\tparam T the value type
*/
template <typename Index, typename T>
class Property_array_handle
{
#ifndef DOXYGEN_RUNNING
  using Array = Property_array<Index, T>;
#endif

public:
  /// \name Types
  /// @{
  using key_type = Index;
  using value_type = T;
  using reference = typename Property_array<Index, T>::reference;
  using const_reference = typename Property_array<Index, T>::const_reference;
  /// `boost::lvalue_property_map_tag`, or `boost::read_write_property_map_tag` for `T = bool`
  using category = std::conditional_t<std::is_same_v<T, bool>,
                                      boost::read_write_property_map_tag,
                                      boost::lvalue_property_map_tag>;
  /// @}

  /// \name Creation
  /// @{

  /// creates a null handle.
  Property_array_handle() = default;

  /// creates a handle to `array`.
  explicit Property_array_handle(Property_array<Index, T>& array) : m_array(&array) {}

  /// @}

  /// \name Access
  /// @{

  /// returns `true` if the handle is not null.
  explicit operator bool() const { return m_array != nullptr; }

  /// returns the value of element `i`.
  /// \pre the handle is not null and `i < num_indices()`
  reference operator[](Index i) const
  {
    CGAL_precondition(m_array != nullptr);
    return (*m_array)[i];
  }

  /// returns the array.
  /// \pre the handle is not null
  Property_array<Index, T>& array() const
  {
    CGAL_precondition(m_array != nullptr);
    return *m_array;
  }

  /// returns the name of the property, for example to retrieve a property
  /// with a generated name later on.
  const std::string& name() const { return array().name(); }

  /// returns the number of indices, removed elements included.
  std::size_t num_indices() const { return array().num_indices(); }

  /// @}

  /// returns `h[i]`.
  friend reference get(const Property_array_handle& h, const Index& i) { return h[i]; }
  /// sets `h[i]` to `v`.
  friend void put(const Property_array_handle& h, const Index& i, const T& v) { h[i] = v; }

  /// returns `true` if both handles refer to the same array.
  friend bool operator==(const Property_array_handle& a, const Property_array_handle& b)
  {
    return a.m_array == b.m_array;
  }
  /// returns `true` if the handles refer to different arrays.
  friend bool operator!=(const Property_array_handle& a, const Property_array_handle& b)
  {
    return a.m_array != b.m_array;
  }

private:
#ifndef DOXYGEN_RUNNING
  friend class Property_container<Index>;
  Array* m_array = nullptr;
#endif
};

/*!
\ingroup PkgPropertyMapContainerRef

A pointer to the values of a property, which its container keeps up to date:
see \link Property_container::bind() `Property_container::bind()`\endlink.

It gives the fastest access to a property, for the inner loops of a data
structure: `p[i]` reads `data()[i]`, one load from the object that holds `p`
and one for the value, where a `Property_array_handle` goes through its array.
The container writes the new address into `p` whenever the values move: when
it grows, in `reserve()`, `shrink_to_fit()` and `swap()`, and in its copy and
move assignments. `p` becomes null when its property is removed.

\note The container keeps the address of `p`: `p` must not be moved, nor
destroyed before the container, while it is bound. A copy of the container is
not bound to `p`.

\tparam Index the index type of the container
\tparam T the value type, not `bool`
*/
template <typename Index, typename T>
class Property_array_pointer
{
public:
  static_assert(!std::is_same_v<T, bool>, "the values of a bool property are not contiguous");

  /// a null pointer
  Property_array_pointer() = default;
  Property_array_pointer(const Property_array_pointer&) = delete;
  Property_array_pointer& operator=(const Property_array_pointer&) = delete;

  /// returns the value of element `i`.
  T& operator[](Index i) const { return m_data[static_cast<std::size_t>(i)]; }

  /// returns the address of the values, or null.
  T* data() const { return m_data; }

  /// returns `true` if the pointer is not null.
  explicit operator bool() const { return m_data != nullptr; }

private:
#ifndef DOXYGEN_RUNNING
  friend class Property_container<Index>;
  T* m_data = nullptr;
#endif
};

/*!
\ingroup PkgPropertyMapContainerRef

A container of named properties of elements that share one index space.

Each property is a `Property_array` that stores its values in a `std::vector`,
so the values of a property are contiguous in memory ("structure of arrays").
The container adds, removes and reuses elements, and keeps all its arrays the
same size.

- <b>Removal is lazy and \cgalBigO{1}.</b> A removed element is only marked as removed;
  its values stay until its index is reused, when they are reset to the default
  values. The removed indices are kept in stacks, so they are reused in
  \cgalBigO{1} and can be iterated over in \cgalBigO{K}, for K removed elements.
- <b>The removal flags are a property</b> of type `bool`, whose name is chosen
  at construction, so that they can be read like any other property. A container
  whose elements are never removed can do without them, see `Removal_tracking`.
  Their array always has `capacity()` entries, those from `num_indices()` on
  being `false`, so that adding an element does not touch them.
- <b>Groups.</b> \link emplace_group() `emplace_group(n)`\endlink returns `n` contiguous indices, for example
  the children of a node in an orthtree. A group removed with `erase_group()`
  is reused as a whole.
- <b>Garbage collection</b> removes the removed elements and returns the map from
  old to new indices, so that index-valued properties can be updated.
  By default it keeps the order of the elements.
- <b>Growth.</b> The container decides the capacity and reserves it in every
  array, so all arrays always have the same capacity.
- <b>Bound pointers.</b> For the inner loops of a data structure, `bind()`
  gives a `Property_array_pointer` to the values of a property, which the
  container updates whenever they move: one indirection less than a handle.
- <b>Names are unique.</b> A name maps to one property, whatever its type.
  Adding a property with an empty name generates a unique name, which starts
  with the reserved prefix `"cgal:"`.

The container provides three sizes, with `size() <= num_indices() <= capacity()`:
`size()` is the number of elements that are not removed, `num_indices()` is an
upper bound on the indices, and `capacity()` is the number of indices for which
memory is allocated.

\tparam Index the index type. It must be constructible from `std::size_t`
(explicitly is enough) and convertible to `std::size_t` with `static_cast`.
The default is `std::size_t`.
*/
template <typename Index = std::size_t>
class Property_container
{
#ifndef DOXYGEN_RUNNING
  using Base = Property_array_base<Index>;
  using Base_ptr = std::unique_ptr<Base>;
  using Move = typename Base::Move;
  using Group_stack = std::pair<std::size_t, std::vector<std::size_t>>; // group size, first indices
#endif

public:
  /// \name Types
  /// @{

  using size_type = std::size_t;
  using index_type = Index;

  /// the property array with value type `T`
  template <typename T>
  using Array = Property_array<Index, T>;

  /// the handle to a property with value type `T`
  template <typename T>
  using Handle = Property_array_handle<Index, T>;

  /// value of the map returned by `collect_garbage()` for removed elements
  static constexpr size_type removed_index = (std::numeric_limits<size_type>::max)();

  /// a move of `length` consecutive elements from index `from` to index `to`,
  /// with `to < from`, see `move_elements()`.
  /// It has the members `size_type from, to, length`.
  using Element_move = typename Base::Move;

  /// prefix of the generated property names. Names starting with it are reserved.
  static constexpr const char* generated_name_prefix = "cgal:";

  /// default name of the removal flags
  static constexpr const char* default_removal_flags_name = "cgal:removed";

#ifdef DOXYGEN_RUNNING
  /// a range of the indices of the elements that are not removed, in increasing order,
  /// with a forward iterator whose value type is `Index`
  typedef unspecified_type Index_range;

  /// a range of the indices of the removed elements, in no particular order,
  /// with a forward iterator whose value type is `Index`
  typedef unspecified_type Removed_index_range;
#endif

  /// @}

  /// \name Creation, Copy and Move
  /// @{

  /// creates an empty container whose only property is the removal flags,
  /// named `default_removal_flags_name`.
  Property_container() { add_removal_flags(default_removal_flags_name); }

  /// creates an empty container whose only property is the removal flags, named `name`.
  /// \pre `name` is not empty
  explicit Property_container(const std::string& name) { add_removal_flags(name); }

  /// creates an empty container that keeps track of removed elements or not.
  /// With `Removal_tracking::ON` the removal flags are named `default_removal_flags_name`,
  /// with `Removal_tracking::OFF` the container has no property.
  explicit Property_container(Removal_tracking tracking)
  {
    if(tracking == Removal_tracking::ON)
      add_removal_flags(default_removal_flags_name);
  }

  /// copy constructor. Copies all properties and their values.
  /// The capacity of the copy is its number of indices.
  Property_container(const Property_container& other)
    : m_free(other.m_free),
      m_free_groups(other.m_free_groups),
      m_num_indices(other.m_num_indices),
      m_num_removed(other.m_num_removed),
      m_capacity(other.num_indices()),
      m_next_generated(other.m_next_generated),
      m_has_groups(other.m_has_groups),
      m_recycle(other.m_recycle)
  {
    m_arrays.reserve(other.m_arrays.size());
    for(const Base_ptr& a : other.m_arrays)
      m_arrays.push_back(a->clone());
    if(other.m_flags != nullptr) {
      m_flags = static_cast<Array<bool>*>(m_arrays.front().get());
      flags().resize(m_capacity);
    }
  }

  /// assignment operator. Afterwards `*this` has exactly the properties of `other`,
  /// and all handles into `*this` are invalid.
  Property_container& operator=(const Property_container& other)
  {
    if(this != &other) {
      Property_container tmp(other);
      swap(tmp);
    }
    return *this;
  }

  /// move constructor. Handles into `other` stay valid and refer to `*this`.
  /// Afterwards `other` is empty, and has new removal flags with the same name, if it had some.
  /// \note Not `noexcept`, because creating the new removal flags of `other` allocates memory.
  Property_container(Property_container&& other)
  {
    if(other.m_flags != nullptr)
      add_removal_flags(other.m_flags->name());
    swap(other);
  }

  /// move assignment operator. Handles into `other` stay valid and refer to `*this`.
  /// Afterwards `other` is as after the move constructor.
  Property_container& operator=(Property_container&& other)
  {
    if(this != &other) {
      Property_container tmp(std::move(other));
      swap(tmp);
    }
    return *this;
  }

  /// swaps `*this` and `other` in \cgalBigO{1}. Handles follow their arrays.
  void swap(Property_container& other) noexcept
  {
    using std::swap;
    swap(m_arrays, other.m_arrays);
    swap(m_flags, other.m_flags);
    swap(m_num_indices, other.m_num_indices);
    swap(m_free, other.m_free);
    swap(m_free_groups, other.m_free_groups);
    swap(m_num_removed, other.m_num_removed);
    swap(m_capacity, other.m_capacity);
    swap(m_next_generated, other.m_next_generated);
    swap(m_has_groups, other.m_has_groups);
    swap(m_recycle, other.m_recycle);
    // The bound pointers belong to the owners of the containers, which stay:
    // each binding moves to the property of the same name and type in its
    // container, if there is one.
    retarget_bindings();
    other.retarget_bindings();
  }

  /// swaps `a` and `b`.
  friend void swap(Property_container& a, Property_container& b) noexcept { a.swap(b); }

  /// @}

  /// \name Sizes
  /// All sizes are computed in \cgalBigO{1}.
  /// @{

  /// returns the number of elements that are not removed.
  size_type size() const { return num_indices() - m_num_removed; }

  /// returns `size() == 0`.
  bool empty() const { return size() == 0; }

  /// returns an upper bound on the indices: every index of an element, removed
  /// or not, is in `[0, num_indices())`. A `std::vector` of this size can be
  /// used as a property map keyed by index.
  /// This is not the number of elements, see `size()`.
  size_type num_indices() const { return m_num_indices; }

  /// returns the number of removed elements.
  size_type number_of_removed_elements() const { return m_num_removed; }

  /// returns `true` if there are removed elements.
  bool has_garbage() const { return m_num_removed != 0; }

  /// returns `true` if elements can be removed, that is, if the container has removal flags.
  bool tracks_removal() const { return m_flags != nullptr; }

  /// returns the number of indices for which every array has memory.
  size_type capacity() const { return m_capacity; }

  /// @}

  /// \name Memory
  /// @{

  /// makes sure that every array has memory for `n` indices.
  void reserve(size_type n)
  {
    if(n > m_capacity)
      set_capacity(n);
  }

  /// releases the memory that no index uses: afterwards `capacity() == num_indices()`.
  /// Removed elements are kept, see `collect_garbage()`.
  void shrink_to_fit()
  {
    if(m_flags != nullptr)
      flags().resize(num_indices());
    for(Base_ptr& a : m_arrays)
      a->shrink_to_fit();
    m_free.shrink_to_fit();
    m_capacity = num_indices();
    update_bindings();
  }

  /// removes all elements. Keeps the properties and the capacity.
  void clear()
  {
    resize_values(0);
    clear_flags(0, num_indices());
    m_num_indices = 0;
    m_free.clear();
    m_free_groups.clear();
    m_num_removed = 0;
    m_has_groups = false;
  }

  /// sets the number of indices to `n`.
  /// New elements are not removed and have the default values.
  /// Elements with an index `n` or larger are dropped, removed or not. The part of
  /// a removed group below `n` becomes removed single elements.
  void resize(size_type n)
  {
    const size_type old = num_indices();
    if(n >= old) {
      grow(n - old);
      resize_values(n);
      m_num_indices = n;
      return;
    }

    m_free.erase(std::remove_if(m_free.begin(), m_free.end(),
                                [n](size_type i) { return i >= n; }),
                 m_free.end());
    for(auto& [gn, stack] : m_free_groups) {
      std::vector<size_type> kept;
      for(size_type first : stack) {
        if(first + gn <= n)
          kept.push_back(first);
        else
          for(size_type i = first; i < n; ++i)
            m_free.push_back(i);
      }
      stack.swap(kept);
    }
    if(m_num_removed != 0)
      for(size_type i = n; i < old; ++i)
        if(flags()[i])
          --m_num_removed;
    clear_flags(n, old);
    resize_values(n);
    m_num_indices = n;
  }

  /// @}

  /// \name Adding and Removing Elements
  /// @{

  /// adds an element and returns its index. Its properties have their default values.
  /// Reuses the index of a removed element if possible, in \cgalBigO{P} for P properties.
  /// Otherwise appends, in amortized \cgalBigO{P}.
  Index emplace()
  {
    if(m_recycle && !m_free.empty()) {
      const size_type i = m_free.back();
      m_free.pop_back();
      CGAL_assertion(flags()[i]);
      flags()[i] = false;
      --m_num_removed;
      for(size_type k = first_value_array(); k < m_arrays.size(); ++k)
        m_arrays[k]->reset(i);
      return Index(i);
    }
    return emplace_back();
  }

  /// adds an element at index `num_indices()`, never reusing an index,
  /// and returns its index.
  Index emplace_back()
  {
    const size_type i = num_indices();
    grow(1);
    // the removal flags already have an entry for `i`, which is false
    for(size_type k = first_value_array(); k < m_arrays.size(); ++k)
      m_arrays[k]->push_back();
    ++m_num_indices;
    return Index(i);
  }

  /// adds `n` elements with contiguous indices and returns the first one.
  /// Reuses a group of `n` elements removed with `erase_group()` if possible.
  /// \pre `n > 0`
  Index emplace_group(size_type n)
  {
    CGAL_precondition(n > 0);
    if(m_recycle) {
      std::vector<size_type>* stack = free_groups(n);
      if(stack != nullptr && !stack->empty()) {
        const size_type first = stack->back();
        stack->pop_back();
        for(size_type i = first; i < first + n; ++i) {
          CGAL_assertion(flags()[i]);
          flags()[i] = false;
        }
        m_num_removed -= n;
        for(size_type k = first_value_array(); k < m_arrays.size(); ++k)
          m_arrays[k]->reset(first, n);
        return Index(first);
      }
    }
    return emplace_group_back(n);
  }

  /// adds `n` elements at the indices starting at `num_indices()`, never reusing
  /// indices, and returns the first one.
  /// \pre `n > 0`
  Index emplace_group_back(size_type n)
  {
    CGAL_precondition(n > 0);
    const size_type first = num_indices();
    grow(n);
    resize_values(first + n);
    m_num_indices = first + n;
    m_has_groups = true;
    return Index(first);
  }

  /// removes element `i`, in \cgalBigO{1}. Its values are kept until its index is
  /// reused or collected.
  /// \pre `tracks_removal()`, `i < num_indices()` and `i` is not removed
  void erase(Index i)
  {
    const size_type k = static_cast<size_type>(i);
    CGAL_precondition(tracks_removal());
    CGAL_precondition(k < num_indices() && !flags()[k]);
    flags()[k] = true;
    ++m_num_removed;
    m_free.push_back(k);
  }

  /// removes the group of `n` elements starting at `first`, in \cgalBigO{n}.
  /// Its indices are reused by \link emplace_group() `emplace_group(n)`\endlink, not by `emplace()`.
  /// \pre `tracks_removal()`, and the `n` elements exist and are not removed.
  void erase_group(Index first, size_type n)
  {
    const size_type f = static_cast<size_type>(first);
    CGAL_precondition(tracks_removal());
    CGAL_precondition(n > 0 && f + n <= num_indices());
    for(size_type i = f; i < f + n; ++i) {
      CGAL_precondition(!flags()[i]);
      flags()[i] = true;
    }
    m_num_removed += n;
    free_groups_or_create(n).push_back(f);
  }

  /// returns `true` if element `i` is removed, in \cgalBigO{1}.
  /// Always `false` if `tracks_removal()` is `false`.
  /// \pre `i < num_indices()`
  bool is_removed(Index i) const
  {
    CGAL_precondition(static_cast<size_type>(i) < num_indices());
    return m_flags != nullptr && flags()[static_cast<size_type>(i)];
  }

  /// If `b` is `false`, `emplace()` and `emplace_group()` always append, and the
  /// indices of removed elements are only reclaimed by `collect_garbage()`.
  /// The default is `true`.
  void set_recycle_garbage(bool b) { m_recycle = b; }

  /// returns `true` if the indices of removed elements are reused.
  bool does_recycle_garbage() const { return m_recycle; }

  /// @}

  /// \name Element Values
  /// @{

  /// swaps the values of the elements `a` and `b` in every property.
  /// \pre `a` and `b` are not removed
  void swap(Index a, Index b)
  {
    const size_type i = static_cast<size_type>(a), j = static_cast<size_type>(b);
    CGAL_precondition(i < num_indices() && j < num_indices());
    CGAL_precondition(!is_removed(a) && !is_removed(b));
    for(size_type k = first_value_array(); k < m_arrays.size(); ++k)
      m_arrays[k]->swap(i, j);
  }

  /// sets the values of the `n` elements starting at `first` to the default values,
  /// in every property.
  /// \pre The `n` elements exist and are not removed.
  void reset(Index first, size_type n = 1)
  {
    const size_type f = static_cast<size_type>(first);
    CGAL_precondition(f + n <= num_indices());
    CGAL_precondition_code(for(size_type i = f; i < f + n; ++i)
                             CGAL_precondition(!is_removed(Index(i)));)
    for(size_type k = first_value_array(); k < m_arrays.size(); ++k)
      m_arrays[k]->reset(f, n);
  }

  /// copies the values of element `from` of `other` to element `to` of `*this`,
  /// for each property of `*this` that `other` has with the same name and type.
  /// The other properties of `to` get their default values. `other` may be `*this`.
  /// Whether `to` is removed does not change.
  void copy_element(const Property_container& other, Index from, Index to)
  {
    const size_type f = static_cast<size_type>(from), t = static_cast<size_type>(to);
    CGAL_precondition(f < other.num_indices() && t < num_indices());
    for(size_type k = first_value_array(); k < m_arrays.size(); ++k) {
      Base_ptr& a = m_arrays[k];
      const Base* o = other.find(a->name());
      if(o != nullptr && o->type() == a->type())
        a->copy_element(*o, f, t);
      else
        a->reset(t);
    }
  }

  /// appends the elements of `other`, removed ones included, and returns the
  /// offset added to their indices. Properties of `*this` that `other` has with
  /// the same name and type are copied, the others get their default values.
  /// Properties of `other` that `*this` does not have are ignored.
  /// The removal flags are appended, whatever their names.
  /// \pre `tracks_removal() || !other.has_garbage()`
  size_type append(const Property_container& other)
  {
    CGAL_precondition(tracks_removal() || !other.has_garbage());
    const size_type offset = num_indices();
    const size_type n = other.num_indices();
    grow(n);
    for(size_type k = first_value_array(); k < m_arrays.size(); ++k) {
      Base_ptr& a = m_arrays[k];
      const Base* o = other.find(a->name());
      if(o != nullptr && o != other.m_flags && o->type() == a->type())
        a->append(*o);
      else
        a->resize(offset + n);
    }
    if(m_flags != nullptr && other.m_flags != nullptr)
      std::copy(other.flags().begin(), other.flags().begin() + n, flags().begin() + offset);
    m_num_indices = offset + n;
    for(size_type i : other.m_free)
      m_free.push_back(i + offset);
    for(const auto& [gn, stack] : other.m_free_groups) {
      std::vector<size_type>& s = free_groups_or_create(gn);
      for(size_type i : stack)
        s.push_back(i + offset);
    }
    m_num_removed += other.m_num_removed;
    m_has_groups = m_has_groups || other.m_has_groups;
    return offset;
  }

  /// gives `*this` the elements of `other`: their number and which ones are
  /// removed. Keeps the properties of `*this`, with their default values.
  /// Typically followed by copying some properties of `other`.
  /// \pre `tracks_removal() || !other.has_garbage()`
  void assign_elements(const Property_container& other)
  {
    if(this == &other)
      return;
    CGAL_precondition(tracks_removal() || !other.has_garbage());
    const size_type n = other.num_indices();
    resize_values(0);
    clear_flags(0, num_indices());
    reserve(n);
    resize_values(n);
    if(m_flags != nullptr && other.m_flags != nullptr)
      std::copy(other.flags().begin(), other.flags().begin() + n, flags().begin());
    m_num_indices = n;
    m_free = other.m_free;
    m_free_groups = other.m_free_groups;
    m_num_removed = other.m_num_removed;
    m_has_groups = other.m_has_groups;
    m_recycle = other.m_recycle;
  }

  /// @}

  /// \name Garbage Collection
  /// @{

  /// removes the removed elements, so that afterwards `num_indices() == size()`,
  /// and returns the map from old to new indices. The map has the size of
  /// `num_indices()` before the call, and maps removed elements to `removed_index`.
  ///
  /// Index-valued properties, for example connectivity, are not updated:
  /// the caller does that with the returned map.
  ///
  /// \note The capacity is unchanged: also call `shrink_to_fit()` to release the memory.
  std::vector<size_type> collect_garbage(Garbage_collection policy = Garbage_collection::KEEP_ORDER)
  {
    const size_type n = num_indices();
    std::vector<size_type> old_to_new(n);
    std::iota(old_to_new.begin(), old_to_new.end(), size_type(0));
    if(m_num_removed == 0)
      return old_to_new;

    if(policy == Garbage_collection::FILL_FROM_END && !m_has_groups)
      fill_holes_from_end(old_to_new);
    else
      compact_keeping_order(old_to_new);

    m_free.clear();
    m_free_groups.clear();
    m_num_removed = 0;
    return old_to_new;
  }

  /// same as \link collect_garbage(Garbage_collection) `collect_garbage(policy)`\endlink, and calls `visitor(old_index, new_index)`
  /// for each element whose index changed, in increasing order of `old_index`,
  /// after the values were moved.
  ///
  /// \note The capacity is unchanged: also call `shrink_to_fit()` to release the memory.
  template <typename Visitor>
  std::vector<size_type> collect_garbage(Visitor&& visitor,
                                         Garbage_collection policy = Garbage_collection::KEEP_ORDER)
  {
    std::vector<size_type> old_to_new = collect_garbage(policy);
    for(size_type i = 0; i < old_to_new.size(); ++i)
      if(old_to_new[i] != removed_index && old_to_new[i] != i)
        visitor(Index(i), Index(old_to_new[i]));
    return old_to_new;
  }

  /// moves the values of elements as given by `moves`, in this order, then drops the
  /// elements with an index `new_num_indices` or larger. This is for a container whose
  /// elements follow those of another container, for example two halfedges per edge,
  /// to follow the garbage collection of the other container, see
  /// \ref Property_mapContainerTracking.
  /// Costs \cgalBigO{M \cdot P + R}, for M moved elements, P properties and R runs.
  /// \pre `!has_garbage()` and `new_num_indices <= num_indices()`. In each move,
  /// `to < from` and `from + length <= num_indices()`.
  void move_elements(const std::vector<Element_move>& moves, size_type new_num_indices)
  {
    CGAL_precondition(!has_garbage() && new_num_indices <= num_indices());
    for(size_type k = first_value_array(); k < m_arrays.size(); ++k)
      m_arrays[k]->apply_moves(moves, new_num_indices);
    // the removal flags are all false, as there is no garbage
    m_num_indices = new_num_indices;
  }

  /// @}

#ifndef DOXYGEN_RUNNING
  class Index_iterator
  {
  public:
    using iterator_category = std::forward_iterator_tag;
    using value_type = Index;
    using difference_type = std::ptrdiff_t;
    using pointer = const Index*;
    using reference = Index;

    Index_iterator() = default;
    // `removed == nullptr` means that there is no removed element
    Index_iterator(const std::vector<bool>* removed, size_type i, size_type n)
      : m_removed(removed), m_i(i), m_n(n)
    {
      skip();
    }

    Index operator*() const { return Index(m_i); }
    Index_iterator& operator++() { ++m_i; skip(); return *this; }
    Index_iterator operator++(int) { Index_iterator tmp(*this); ++*this; return tmp; }

    friend bool operator==(const Index_iterator& a, const Index_iterator& b) { return a.m_i == b.m_i; }
    friend bool operator!=(const Index_iterator& a, const Index_iterator& b) { return a.m_i != b.m_i; }

  private:
    void skip()
    {
      if(m_removed != nullptr)
        while(m_i < m_n && (*m_removed)[m_i])
          ++m_i;
    }

    const std::vector<bool>* m_removed = nullptr;
    size_type m_i = 0;
    size_type m_n = 0;
  };

  // Walks the stack of removed single elements, then the stacks of removed
  // groups, expanding each group into its indices.
  class Removed_iterator
  {
  public:
    using iterator_category = std::forward_iterator_tag;
    using value_type = Index;
    using difference_type = std::ptrdiff_t;
    using pointer = const Index*;
    using reference = Index;

    Removed_iterator() = default;
    Removed_iterator(const Property_container* c, bool end)
      : m_c(c)
    {
      if(end) {
        m_s = c->m_free.size();
        m_g = c->m_free_groups.size();
      }
      normalize();
    }

    Index operator*() const
    {
      if(m_s < m_c->m_free.size())
        return Index(m_c->m_free[m_s]);
      return Index(m_c->m_free_groups[m_g].second[m_e] + m_o);
    }

    Removed_iterator& operator++()
    {
      if(m_s < m_c->m_free.size()) {
        ++m_s;
      } else if(++m_o == m_c->m_free_groups[m_g].first) {
        m_o = 0;
        ++m_e;
      }
      normalize();
      return *this;
    }

    Removed_iterator operator++(int) { Removed_iterator tmp(*this); ++*this; return tmp; }

    friend bool operator==(const Removed_iterator& a, const Removed_iterator& b)
    {
      return a.m_s == b.m_s && a.m_g == b.m_g && a.m_e == b.m_e && a.m_o == b.m_o;
    }
    friend bool operator!=(const Removed_iterator& a, const Removed_iterator& b) { return !(a == b); }

  private:
    // once the single elements are done, moves to the next non-empty group stack
    void normalize()
    {
      if(m_s < m_c->m_free.size())
        return;
      while(m_g < m_c->m_free_groups.size() && m_e >= m_c->m_free_groups[m_g].second.size()) {
        ++m_g;
        m_e = 0;
      }
    }

    const Property_container* m_c = nullptr;
    size_type m_s = 0; // position in the stack of single elements
    size_type m_g = 0; // group size entry
    size_type m_e = 0; // position in the stack of that group size
    size_type m_o = 0; // offset inside the group
  };

  template <typename Iterator>
  class Range
  {
  public:
    Range(Iterator b, Iterator e) : m_begin(b), m_end(e) {}
    Iterator begin() const { return m_begin; }
    Iterator end() const { return m_end; }
  private:
    Iterator m_begin, m_end;
  };

  using Index_range = Range<Index_iterator>;
  using Removed_index_range = Range<Removed_iterator>;
#endif // DOXYGEN_RUNNING

  /// \name Iteration
  /// @{

  /// returns the indices of the elements that are not removed, in increasing order.
  /// Traversing the range costs \cgalBigO{N}, with N = `num_indices()`, and nothing is tested
  /// when there are no removed elements.
  /// The range is invalidated by adding or removing elements.
  Index_range indices() const
  {
    const std::vector<bool>* removed = has_garbage() ? &flags() : nullptr;
    const size_type n = num_indices();
    return { Index_iterator(removed, 0, n), Index_iterator(removed, n, n) };
  }

  /// returns the indices of the removed elements, in no particular order.
  /// Traversing the range costs \cgalBigO{K}, with K = `number_of_removed_elements()`.
  /// The range is invalidated by adding or removing elements, and by garbage collection.
  Removed_index_range removed_indices() const
  {
    return { Removed_iterator(this, false), Removed_iterator(this, true) };
  }

  /// @}

  /// \name Properties
  /// A name refers to at most one property, whatever its type. Finding a
  /// property by name costs \cgalBigO{P}, for P properties.
  /// @{

  /// returns the property `name` of type `T` and `false` if it exists.
  /// Otherwise, if `name` is not used, adds it with `default_value` for all
  /// elements and returns it with `true`. If `name` is used by a property of
  /// another type, returns a null handle and `false`.
  /// If `name` is empty, a unique name is generated and the property is always added.
  /// \pre `name` does not start with `generated_name_prefix`, unless it is the name of an existing property.
  template <typename T>
  std::pair<Handle<T>, bool> get_or_add_property(const std::string& name, const T& default_value = T())
  {
    if(Base* b = find(name)) {
      if(b->type() == typeid(T))
        return { Handle<T>(static_cast<Array<T>&>(*b)), false };
      return { Handle<T>(), false };
    }
    return { add_new<T>(name, default_value), true };
  }

  /// adds the property `name` of type `T`, with `default_value` for all elements,
  /// and returns it. Returns `std::nullopt` if `name` is used.
  /// If `name` is empty, a unique name is generated, which `Property_array_handle::name()` returns.
  /// \pre `name` does not start with `generated_name_prefix`.
  template <typename T>
  std::optional<Handle<T>> add_property(const std::string& name, const T& default_value = T())
  {
    if(find(name) != nullptr)
      return std::nullopt;
    return add_new<T>(name, default_value);
  }

  /// returns the property `name` of type `T`, or `std::nullopt` if there is
  /// no property `name` or if it has another type.
  template <typename T>
  std::optional<Handle<T>> get_property(const std::string& name) const
  {
    Base* b = find(name);
    if(b == nullptr || b->type() != typeid(T))
      return std::nullopt;
    return Handle<T>(static_cast<Array<T>&>(*b));
  }

  /// returns `true` if there is a property `name`.
  bool property_exists(const std::string& name) const { return find(name) != nullptr; }

  /// returns the value type of the property `name`, or `typeid(void)` if there is none.
  const std::type_info& property_type(const std::string& name) const
  {
    const Base* b = find(name);
    return (b == nullptr) ? typeid(void) : b->type();
  }

  /// removes the property of `h` and makes `h` null. Other handles to it become invalid.
  /// Returns `false` if `h` does not refer to a property of `*this`, or refers to the removal flags.
  template <typename T>
  bool remove_property(Handle<T>& h)
  {
    auto it = std::find_if(m_arrays.begin() + first_value_array(), m_arrays.end(),
                           [&](const Base_ptr& a) { return a.get() == h.m_array; });
    if(it == m_arrays.end())
      return false;
    m_arrays.erase(it);
    h.m_array = nullptr;
    drop_bindings_of_removed_arrays();
    return true;
  }

  /// removes the property `name`. Handles to it become invalid.
  /// Returns `false` if there is no property `name`, or if it is the removal flags.
  bool remove_property(const std::string& name)
  {
    auto it = std::find_if(m_arrays.begin() + first_value_array(), m_arrays.end(),
                           [&](const Base_ptr& a) { return a->name() == name; });
    if(it == m_arrays.end())
      return false;
    m_arrays.erase(it);
    drop_bindings_of_removed_arrays();
    return true;
  }

  /// removes all properties, except the removal flags.
  void remove_all_properties()
  {
    m_arrays.resize(first_value_array());
    drop_bindings_of_removed_arrays();
  }

  /// removes all properties whose name is not in `kept`, for example to keep
  /// only the built-in properties of a data structure. The removal flags are kept.
  void remove_all_properties_except(const std::vector<std::string>& kept)
  {
    m_arrays.erase(std::remove_if(m_arrays.begin() + first_value_array(), m_arrays.end(),
                                  [&](const Base_ptr& a) {
                                    return std::find(kept.begin(), kept.end(), a->name()) == kept.end();
                                  }),
                   m_arrays.end());
    drop_bindings_of_removed_arrays();
  }

  /// returns the number of properties, the removal flags included.
  size_type number_of_properties() const { return m_arrays.size(); }

  /// returns the names of the properties, in the order in which they were added.
  /// The removal flags come first.
  std::vector<std::string> properties() const
  {
    std::vector<std::string> res;
    res.reserve(m_arrays.size());
    for(const Base_ptr& a : m_arrays)
      res.push_back(a->name());
    return res;
  }

  /// adds the properties of `other` whose name `*this` does not use, with
  /// their default values. The removal flags of `other` are not added.
  void copy_properties(const Property_container& other)
  {
    for(size_type k = other.first_value_array(); k < other.m_arrays.size(); ++k) {
      const Base_ptr& o = other.m_arrays[k];
      if(find(o->name()) != nullptr)
        continue;
      Base_ptr a = o->empty_clone();
      a->reserve(m_capacity);
      a->resize(num_indices());
      m_arrays.push_back(std::move(a));
    }
  }

  /// @}

  /// \name Bound Pointers
  /// @{

  /// binds `p` to the property of `h`: `p.data()` is the address of its values,
  /// and the container updates it whenever they move. `p` is unbound from any
  /// other property first.
  /// \pre `h` refers to a property of `*this`
  template <typename T>
  void bind(const Handle<T>& h, Property_array_pointer<Index, T>& p)
  {
    CGAL_precondition(h && std::any_of(m_arrays.begin(), m_arrays.end(),
                                       [&](const Base_ptr& a) { return a.get() == h.m_array; }));
    unbind(p);
    m_bindings.push_back({ h.m_array, &p.m_data,
                           [](Base* a, void* location) {
                             *static_cast<T**>(location) = static_cast<Array<T>*>(a)->data();
                           } });
    m_bindings.back().update();
  }

  /// unbinds `p`, which becomes null. Does nothing if `p` is not bound to `*this`.
  template <typename T>
  void unbind(Property_array_pointer<Index, T>& p)
  {
    unbind_location(&p.m_data);
    p.m_data = nullptr;
  }

  /// @}

  /// \name Validity
  /// @{

  /// returns `true` if the arrays, the removed flags and the stacks of removed
  /// indices agree: every removed element is in exactly one stack, and nothing
  /// else is. Costs \cgalBigO{N + P}, with N = `num_indices()` and P the number of properties.
  bool is_valid() const
  {
    const size_type n = num_indices();
    if(m_capacity < n)
      return false;
    for(size_type k = first_value_array(); k < m_arrays.size(); ++k)
      if(m_arrays[k]->num_indices() != n)
        return false;
    if(m_flags == nullptr)
      return m_num_removed == 0 && m_free.empty() && m_free_groups.empty();
    if(m_flags != m_arrays.front().get() || flags().size() != m_capacity)
      return false;
    // with the stacks checked below, this also checks that the flags from n on are false
    if(size_type(std::count(flags().begin(), flags().end(), true)) != m_num_removed)
      return false;

    std::vector<bool> seen(n, false);
    size_type count = 0;
    auto visit = [&](size_type i) {
      if(i >= n || !flags()[i] || seen[i])
        return false;
      seen[i] = true;
      ++count;
      return true;
    };
    for(size_type i : m_free)
      if(!visit(i))
        return false;
    for(const auto& [gn, stack] : m_free_groups)
      for(size_type first : stack)
        for(size_type i = first; i < first + gn; ++i)
          if(!visit(i))
            return false;
    return count == m_num_removed;
  }

  /// @}

private:
#ifndef DOXYGEN_RUNNING
  // The removal flags are the first array, so that the loops over the values
  // of the elements start after them.
  void add_removal_flags(const std::string& name)
  {
    CGAL_precondition(!name.empty() && m_arrays.empty());
    auto a = std::make_unique<Array<bool>>(name, false);
    a->resize(m_capacity);
    m_flags = a.get();
    m_arrays.push_back(std::move(a));
  }

  std::vector<bool>& flags() { return m_flags->m_data; }
  const std::vector<bool>& flags() const { return m_flags->m_data; }

  // the first array that holds values of the elements, after the removal flags
  size_type first_value_array() const { return m_flags != nullptr ? 1 : 0; }

  // resizes the arrays of values, not the removal flags, which always have `m_capacity` entries
  void resize_values(size_type n)
  {
    for(size_type k = first_value_array(); k < m_arrays.size(); ++k)
      m_arrays[k]->resize(n);
  }

  // sets the removal flags of `[first, last)` to false, restoring the invariant
  // that the flags from `num_indices()` on are false
  void clear_flags(size_type first, size_type last)
  {
    if(m_flags != nullptr && first < last)
      std::fill(flags().begin() + first, flags().begin() + last, false);
  }

  static bool is_generated_name(const std::string& name)
  {
    const std::string prefix(generated_name_prefix);
    return name.compare(0, prefix.size(), prefix) == 0;
  }

  // an empty name is never found
  Base* find(const std::string& name) const
  {
    if(name.empty())
      return nullptr;
    for(const Base_ptr& a : m_arrays)
      if(a->name() == name)
        return a.get();
    return nullptr;
  }

  template <typename T>
  Handle<T> add_new(const std::string& user_name, const T& default_value)
  {
    std::string name = user_name;
    if(name.empty()) {
      // the loop only matters if a user ignored the reserved prefix
      do {
        name = generated_name_prefix + std::to_string(m_next_generated++);
      } while(find(name) != nullptr);
    } else {
      CGAL_precondition(!is_generated_name(name));
    }
    auto a = std::make_unique<Array<T>>(name, default_value);
    a->reserve(m_capacity);
    a->resize(num_indices());
    Handle<T> h(*a);
    m_arrays.push_back(std::move(a));
    return h;
  }

  // makes room for `n` more indices, growing geometrically
  void grow(size_type n)
  {
    const size_type needed = num_indices() + n;
    if(needed <= m_capacity)
      return;
    set_capacity((std::max)({ needed, 2 * m_capacity, size_type(16) }));
  }

  void set_capacity(size_type c)
  {
    for(size_type k = first_value_array(); k < m_arrays.size(); ++k)
      m_arrays[k]->reserve(c);
    if(m_flags != nullptr)
      flags().resize(c, false);
    m_capacity = c;
    update_bindings();
  }

  // smallest removed index, found from the stacks in O(K)
  size_type first_removed() const
  {
    size_type first = num_indices();
    for(size_type i : m_free)
      first = (std::min)(first, i);
    for(const auto& [gn, stack] : m_free_groups)
      for(size_type i : stack)
        first = (std::min)(first, i);
    return first;
  }

  // One pass over the removed flags builds the runs of surviving elements,
  // then each array moves whole runs. The prefix before the first hole stays.
  void compact_keeping_order(std::vector<size_type>& old_to_new)
  {
    const size_type n = num_indices();
    const size_type first = first_removed();
    std::vector<Move> moves;
    size_type next = first;
    size_type i = first;
    while(i < n) {
      if(flags()[i]) {
        old_to_new[i++] = removed_index;
        continue;
      }
      const size_type from = i;
      while(i < n && !flags()[i]) {
        old_to_new[i] = next + (i - from);
        ++i;
      }
      moves.push_back({ from, next, i - from });
      next += i - from;
    }
    CGAL_assertion(next == n - m_num_removed);
    for(size_type k = first_value_array(); k < m_arrays.size(); ++k)
      m_arrays[k]->apply_moves(moves, next);
    clear_flags(0, n);
    m_num_indices = next;
  }

  // Moves the last surviving elements into the holes below the new size.
  // Few holes: sorts the stack of removed elements, O(K log K).
  // Many holes: scans the removed flags, O(N).
  // Without groups, the removed elements are exactly the stack of single elements.
  void fill_holes_from_end(std::vector<size_type>& old_to_new)
  {
    CGAL_precondition(m_free.size() == m_num_removed);
    const size_type n = num_indices();
    const size_type new_size = n - m_num_removed;
    std::vector<Move> moves;
    size_type last = n;
    auto fill = [&](size_type h) {
      old_to_new[h] = removed_index;
      if(h >= new_size)
        return;
      do { --last; } while(flags()[last]);
      moves.push_back({ last, h, 1 });
      old_to_new[last] = h;
    };

    if(m_num_removed <= n / 64) {
      std::vector<size_type> holes(m_free);
      std::sort(holes.begin(), holes.end());
      for(size_type h : holes)
        fill(h);
    } else {
      for(size_type h = 0; h < n; ++h)
        if(flags()[h])
          fill(h);
    }
    for(size_type k = first_value_array(); k < m_arrays.size(); ++k)
      m_arrays[k]->apply_moves(moves, new_size);
    clear_flags(0, n);
    m_num_indices = new_size;
  }

  std::vector<size_type>* free_groups(size_type n)
  {
    for(auto& [gn, stack] : m_free_groups)
      if(gn == n)
        return &stack;
    return nullptr;
  }

  std::vector<size_type>& free_groups_or_create(size_type n)
  {
    if(std::vector<size_type>* s = free_groups(n))
      return *s;
    m_free_groups.emplace_back(n, std::vector<size_type>());
    return m_free_groups.back().second;
  }

  // A bound pointer: its location in the client, and how to write the address
  // of the values of its array there.
  struct Binding
  {
    Base* array;
    void* location;
    void (*write)(Base*, void*);
    void update() const { write(array, location); }
  };

  void update_bindings() const
  {
    for(const Binding& b : m_bindings)
      b.update();
  }

  void unbind_location(void* location)
  {
    m_bindings.erase(std::remove_if(m_bindings.begin(), m_bindings.end(),
                                    [&](const Binding& b) { return b.location == location; }),
                     m_bindings.end());
  }

  // makes null and unbinds the pointers bound to the arrays that are not in
  // the container anymore
  void drop_bindings_of_removed_arrays()
  {
    m_bindings.erase(std::remove_if(m_bindings.begin(), m_bindings.end(),
                                    [&](const Binding& b) {
                                      const bool gone = std::none_of(m_arrays.begin(), m_arrays.end(),
                                                                     [&](const Base_ptr& a) { return a.get() == b.array; });
                                      if(gone) *static_cast<void**>(b.location) = nullptr;
                                      return gone;
                                    }),
                     m_bindings.end());
  }

  // after a swap of the arrays: binds each pointer to the array of the same
  // name and type, or makes it null; `b.array` is still alive (in the other
  // container) when this is called
  void retarget_bindings()
  {
    m_bindings.erase(std::remove_if(m_bindings.begin(), m_bindings.end(),
                                    [&](Binding& b) {
                                      Base* a = find(b.array->name());
                                      if(a == nullptr || a->type() != b.array->type()) {
                                        *static_cast<void**>(b.location) = nullptr;
                                        return true;
                                      }
                                      b.array = a;
                                      b.update();
                                      return false;
                                    }),
                     m_bindings.end());
  }

  std::vector<Base_ptr> m_arrays;           // the removal flags first, if any
  std::vector<Binding> m_bindings;          // not copied, not swapped: they belong to the owner
  Array<bool>* m_flags = nullptr;           // the removal flags, or null without tracking
  std::vector<size_type> m_free;            // stack of removed single elements
  std::vector<Group_stack> m_free_groups;   // per group size, stack of first indices
  size_type m_num_indices = 0;
  size_type m_num_removed = 0;
  size_type m_capacity = 0;
  size_type m_next_generated = 0;           // for generated names
  bool m_has_groups = false;                // `emplace_group*()` was called
  bool m_recycle = true;
#endif // DOXYGEN_RUNNING
};

} // namespace CGAL

#endif // CGAL_PROPERTY_CONTAINER_H
