// Copyright (c) 2023  GeometryFactory Sarl (France).
// All rights reserved.
//
// $URL$
// $Id$
// SPDX-License-Identifier: LGPL-3.0-or-later OR LicenseRef-Commercial
//
// Author(s)     : Laurent Rineau

#ifndef CGAL_SIMPLEX_BASE_WITH_TIMESTAMP_H
#define CGAL_SIMPLEX_BASE_WITH_TIMESTAMP_H

#include <CGAL/config.h> // for CGAL_DEPRECATED_MSG
#include <CGAL/tags.h> // for Tag_true
#include <cstddef>     // for std::size_t
#include <string>


namespace CGAL {

template <class T> struct Get_io_signature;

/// @brief A base class with a timestamp.
///
/// This class is a base class that can be used to add a timestamp to any class.
/// \cgalModels{BaseWithTimestamp}
template <typename BaseWithTSBase>
class Triangulation_simplex_base_with_timestamp
  : public BaseWithTSBase
 {
  std::size_t timestamp_ = static_cast<std::size_t>(-2);

public:
  using BaseWithTSBase::BaseWithTSBase;

  using Has_timestamp = CGAL::Tag_true;

  std::size_t timestamp() const {
    return timestamp_;
  }
  void set_timestamp(const std::size_t& ts) {
    timestamp_ = ts;
  }

#if !defined(CGAL_NO_DEPRECATED_CODE) && !defined(DOXYGEN_RUNNING)
  CGAL_DEPRECATED_MSG("use timestamp() instead")
  std::size_t time_stamp() const {
    return timestamp();
  }
  CGAL_DEPRECATED_MSG("use set_timestamp() instead")
  void set_time_stamp(const std::size_t& ts) {
    set_timestamp(ts);
  }
#endif

  template < class TDS >
  struct Rebind_TDS {
    typedef typename BaseWithTSBase::template Rebind_TDS<TDS>::Other Base2;
    typedef Triangulation_simplex_base_with_timestamp<Base2> Other;
  };

  static std::string io_signature() {
    return Get_io_signature<BaseWithTSBase>()();
  }
};

} // namespace CGAL

#endif // CGAL_SIMPLEX_BASE_WITH_TIMESTAMP_H
