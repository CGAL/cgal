// Copyright (c) 2006-2008  Max-Planck-Institute Saarbruecken (Germany)
// All rights reserved.
//
// This file is part of CGAL (www.cgal.org)
//
// $URL$
// $Id$
// SPDX-License-Identifier: LGPL-3.0-or-later OR LicenseRef-Commercial
//
//
// Author(s)     : Michael Hemmer <hemmer@mpi-sb.mpg.de>

#ifndef CGAL_UTILS_CLASSES_H
#define CGAL_UTILS_CLASSES_H

#include <CGAL/config.h>
#include <functional> // for std::less
#include <algorithm>  // for std::min and max

// Compilers that do not reliably compile std::min and std::max to minsd and maxsd:
// MSVC, and Clang with -frounding-math.
#if (defined(_MSC_VER) && (defined(_M_X64) || (defined(_M_IX86_FP) && _M_IX86_FP >= 2))) || \
    (defined(__clang__) && defined(__SSE2__))
#include <emmintrin.h>
#define CGAL_USE_SSE2_MINMAX
#endif

namespace CGAL {

template < class A, class B = A >
struct Equal_to : public CGAL::cpp98::binary_function< A, B, bool > {
  bool operator()( const A& x, const B& y) const
  { return x == y; }
};

template < class A, class B = A >
struct Not_equal_to : public CGAL::cpp98::binary_function< A, B, bool > {
  bool operator()( const A& x, const B& y) const
  { return x != y; }
};

template < class A, class B = A >
struct Greater : public CGAL::cpp98::binary_function< A, B, bool > {
  bool operator()( const A& x, const B& y) const
  { return x > y; }
};

template < class A, class B = A >
struct Less : public CGAL::cpp98::binary_function< A, B, bool > {
  bool operator()( const A& x, const B& y) const
  { return x < y; }
};

template < class A, class B = A >
struct Greater_equal : public CGAL::cpp98::binary_function< A, B, bool > {
  bool operator()( const A& x, const B& y) const
  { return x >= y; }
};

template < class A, class B = A >
struct Less_equal : public CGAL::cpp98::binary_function< A, B, bool > {
  bool operator()( const A& x, const B& y) const
  { return x <= y; }
};

template < class NT, class Less = std::less< NT > >
struct Min :public CGAL::cpp98::binary_function< NT, NT, NT > {
 Min() {}
 Min(const Less& c_) : c(c_) {}
 NT operator()( const NT& x, const NT& y) const
    { return (std::min)( x, y, c); }
protected:
 Less c;
};

template < class NT, class Less = std::less< NT > >
struct Max :public CGAL::cpp98::binary_function< NT, NT, NT > {
 Max() {}
 Max(const Less& c_) : c(c_) {}
 NT operator()( const NT& x, const NT& y) const
    { return (std::max)( x, y, c); }
protected:
 Less c;
};

namespace internal {

// The versions with two arguments return exactly std::max(a, b) / std::min(a, b),
// also if an argument is NaN. With more arguments, the result is unspecified
// if one of them is NaN.
inline double max_double(double a, double b)
{
#ifdef CGAL_USE_SSE2_MINMAX
  return _mm_cvtsd_f64(_mm_max_sd(_mm_set_sd(b), _mm_set_sd(a)));   // (a < b) ? b : a
#else
  return (std::max)(a, b);
#endif
}

inline double min_double(double a, double b)
{
#ifdef CGAL_USE_SSE2_MINMAX
  return _mm_cvtsd_f64(_mm_min_sd(_mm_set_sd(b), _mm_set_sd(a)));   // (b < a) ? b : a
#else
  return (std::min)(a, b);
#endif
}

inline double max_double(double a, double b, double c)
{
  return max_double(max_double(a, b), c);
}

inline double max_double(double a, double b, double c, double d)
{
  return max_double(max_double(a, b), max_double(c, d));   // tree: depth 2 instead of 3
}

inline double max_double(double a, double b, double c, double d, double e)
{
  return max_double(max_double(a, b, c, d), e);   // depth 3, the minimum for 5 values
}

inline double min_double(double a, double b, double c)
{
  return min_double(min_double(a, b), c);
}

inline double min_double(double a, double b, double c, double d)
{
  return min_double(min_double(a, b), min_double(c, d));
}

inline double min_double(double a, double b, double c, double d, double e)
{
  return min_double(min_double(a, b, c, d), e);
}

} // namespace internal

template <>
struct Max<double> :public CGAL::cpp98::binary_function< double, double, double > {
 Max() {}

 double operator()( double x, double y) const
    {
      return internal::max_double(x,y);
 }

  double operator()( double x, double y, double z) const
  {
    return internal::max_double(x,y,z);
  }

  double operator()( double w,double x, double y, double z) const
  {
    return internal::max_double(w,x,y,z);
  }
};

template <>
struct Min<double> :public CGAL::cpp98::binary_function< double, double, double > {
 Min() {}

 double operator()( double x, double y) const
    {
      return internal::min_double(x,y);
 }

  double operator()( double x, double y, double z) const
  {
    return internal::min_double(x,y,z);
  }

  double operator()( double w,double x, double y, double z) const
  {
    return internal::min_double(w,x,y,z);
  }
};
template< class T >
class Is_valid
  : public CGAL::cpp98::unary_function< T, bool > {
  public:
    bool operator()( const T& ) const {
      return true;
    };
};

namespace internal
{
// utility class to be used for calling exact(Lazy) when doing accumulation with EPECK
template <class NT>
struct Evaluate
{
  template <class T>
  void operator()(const T&)
  {}
};
} // internal namespace

} //namespace CGAL

#endif // CGAL_UTILS_CLASSES_H
