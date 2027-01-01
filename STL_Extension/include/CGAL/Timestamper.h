// Copyright (c) 2014 GeometryFactory Sarl (France)
// All rights reserved.
//
// This file is part of CGAL (www.cgal.org)
//
// $URL$
// $Id$
// SPDX-License-Identifier: LGPL-3.0-or-later OR LicenseRef-Commercial
//
// Author(s)     : Jane Tournois

#ifndef CGAL_TIMESTAMPER_H
#define CGAL_TIMESTAMPER_H

#include <CGAL/Has_timestamp.h>
#include <CGAL/assertions.h>
#include <cstddef>
#include <iterator>
#include <string>

namespace CGAL {

namespace internal {

constexpr size_t rounded_down_log2(size_t n)
{
  return ( (n<2) ? 0 : 1+rounded_down_log2(n/2));
}
} // namespace internal

template <typename T>
struct Timestamper
{
  static constexpr bool has_timestamp = true;
  static constexpr std::size_t invalid_timestamp = static_cast<std::size_t>(-2);
  static constexpr std::size_t not_yet_used_timestamp = static_cast<std::size_t>(-1);

  static bool is_valid(const T* pt) {
    return pt != nullptr && pt->timestamp() != invalid_timestamp;
  }

  static void initialize_timestamp(T* pt) {
    pt->set_timestamp(not_yet_used_timestamp);
  }

  template <typename timestamp_t>
  static void set_timestamp(T* pt, timestamp_t& timestamp_) {
    CGAL_assertion(is_valid(pt));
    if(pt->timestamp() == not_yet_used_timestamp) {
      const std::size_t new_ts = timestamp_++;
      pt->set_timestamp(new_ts);
    }
    else {
      // else: the timestamp is reused

      // Enforces that the timestamp is greater than the current value.
      // That is used when a TDS_3 is copied: in that case, the
      // timestamps are copied from the old element to the new one,
      // but the timestamper does not know.
#ifdef CGAL_NO_ATOMIC
      timestamp_ = (std::max)(timestamp_, pt->timestamp() + 1);
#else
      // How to atomically update a maximum value?
      //   https://stackoverflow.com/a/16190791/1728537
      const std::size_t new_value = pt->timestamp() + 1;
      std::size_t prev_value = timestamp_;
      while(prev_value < new_value &&
            !timestamp_.compare_exchange_weak(prev_value, new_value))
        ;
#endif // atomic
    }
  }

  static std::size_t timestamp(const T* pt)
  {
    CGAL_assertion(is_valid(pt));
    if(pt == nullptr){
      return not_yet_used_timestamp;
    }
    return pt->timestamp();
  }

  static void restore_timestamp(T* pt, std::size_t ts)
  {
    pt->set_timestamp(ts);
  }

  static auto display_id(const T* pt, int offset = 0)
  {
    if(pt == nullptr)
      return std::string("nullptr");
    else
      return std::string("#") + std::to_string(pt->timestamp() + offset);
  }

  static std::size_t hash_value(const T* p) {
    CGAL_assertion(nullptr== p || is_valid(p));
    if(nullptr == p)
      return not_yet_used_timestamp;
    else
      return p->timestamp();
  }

  static bool less(const T* p_t1, const T* p_t2) {
    if(p_t1 == nullptr)      return (p_t2 != nullptr);
    else if(p_t2 == nullptr) return false;
    else {
      CGAL_assertion((p_t1 == p_t2) == (timestamp(p_t1) == timestamp(p_t2)));
      return timestamp(p_t1) < timestamp(p_t2);
    }
  }
}; // end class template Timestamper<T>

template <typename T>
struct No_timestamp
{
  static constexpr bool has_timestamp = false;
public:
  template <typename timestamp_t>
  static void set_timestamp(T*, timestamp_t&)  {}
  static bool less(const T* p_t1,const T* p_t2) {
    return p_t1 < p_t2;
  }

  static void initialize_timestamp(T*) {
  }

  static std::size_t timestamp(const T*)
  {
    return 0;
  }

  static void restore_timestamp(T*, std::size_t)
  {
  }

  static auto display_id(const T* pt, int = 0)
  {
    return static_cast<const void*>(pt);
  }

  static std::size_t hash_value(const T* p) {

    constexpr std::size_t shift = internal::rounded_down_log2(sizeof(T));
    return reinterpret_cast<std::size_t>(p) >> shift;
  }
}; // end class template No_timestamp<T>

// That class template is an auxiliary class.  It has a
// specialization for the case where `T::Has_timestamp` does not exists.
// The non-specialized template, when `T::Has_timestamp` exists, derives
// from `Timestamper<T>` or `No_timestamp<T>` depending on the
// value of the Boolean constant `T::Has_timestamp`.
// The declaration of that class template requires `T` to be a complete type.
template <class T, bool has_timestamp = internal::Has_timestamp<T>::value>
struct Get_timestamper{
  typedef Timestamper<T> type;
};

// Specialization when `T::Has_timestamp` does not exist, derives from
// from `No_timestamp<T>`.
template <class T>
struct Get_timestamper<T,false>{
  typedef No_timestamp<T> type;
};

// Implementation of the timestamp policy. It is very important that the
// declaration of that class template does not require `T` to be a complete
// type.  That way, the declaration of a pointer of type `Timestamper_impl<T, Ts>
// in `Compact_container` for example is possible with an incomplete type.
template <class T>
struct Timestamper_impl : public Get_timestamper<T>::type {};

struct Hash_handles_with_or_without_timestamps
{
  template <typename Handle>
  std::size_t operator()(const Handle h) const
  {
    typedef typename std::iterator_traits<Handle>::value_type Type;

    return Get_timestamper<Type>::type::hash_value(&*h);
  }
};

} //end of namespace CGAL

#endif // CGAL_TIMESTAMPER_H
