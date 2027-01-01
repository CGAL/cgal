// Copyright (c) 1997-2020
//
// Utrecht University (The Netherlands),
// ETH Zurich (Switzerland),
// INRIA Sophia-Antipolis (France),
// Max-Planck-Institute Saarbruecken (Germany),
// and Tel-Aviv University (Israel).  All rights reserved.
//
// This file is part of CGAL (www.cgal.org)
//
// $URL$
// $Id$
// SPDX-License-Identifier: LGPL-3.0-or-later OR LicenseRef-Commercial
//
//
// Author(s)     : Andreas Fabri

#ifndef CGAL_IO_H
#define CGAL_IO_H

#include <CGAL/disable_warnings.h>
#include <CGAL/config.h>
#include <CGAL/IO/io_tags.h>
#include <CGAL/IO/Color.h>

#include <CGAL/assertions.h>
#include <CGAL/Fraction_traits.h>
#include <CGAL/tags.h>

#ifdef CGAL_USE_FASTFLOAT
#include <fast_float/fast_float.h>
#endif

#include <charconv>
#include <cmath>
#include <cstdio>
#include <cctype>
#include <string>
#include <locale>
#include <iostream>
#include <optional>
#include <type_traits>
#include <variant>

#ifdef CGAL_USE_FASTFLOAT
#define CGAL_FROM_CHARS_NAMESPACE fast_float
#else
#define CGAL_FROM_CHARS_NAMESPACE  std
#endif

// Apple clang does not have std::from_chars
#if !defined(CGAL_USE_FASTFLOAT) && !defined(CGAL_DISABLE_FROM_CHARS)
#if defined(__APPLE__) && defined(__clang__)
#if __clang_major__ < 17
  #define CGAL_DISABLE_FROM_CHARS
#endif
#endif
#endif

// std::to_chars for floating-point types is not provided by all standard libraries
#if !defined(CGAL_DISABLE_TO_CHARS) && defined(__cpp_lib_to_chars) && __cpp_lib_to_chars >= 201611L
#define CGAL_HAS_FLOATING_POINT_TO_CHARS 1
#endif


namespace CGAL {

namespace IO {

class Static
{
public:
  static int get_mode()
  {
    static const int mode = std::ios::xalloc();
    return mode;
  }

  static int get_exact_mode()
  {
    static const int exact_mode = std::ios::xalloc();
    return exact_mode;
  }
};

/*!
\ingroup PkgStreamSupportEnumRef

All classes in the \cgal `Kernel` provide input and output operators for
IOStreams.  The basic task of such an operator is to produce a
representation of an object that can be written as a sequence of
characters on devices as a console, a file, or a pipe. The enum `Mode` distinguish between three different printing formats.

In `ASCII` mode, numbers
e.g. the coordinates of a point or
the coefficients of a line, are written
in a machine independent format.
In `BINARY` mode, data are written
in a binary format, e.g. a double is represented
as a sequence of four byte. The format depends on the machine.
 The mode `PRETTY` serves mainly for debugging as the type of the geometric
object is written, as well as the data defining the object. For example
for a point at the origin with %Cartesian double coordinates, the output
would be `PointC2(0.0, 0.0)`.  At the moment \cgal does not
provide input operations for pretty printed data. By default a stream
is in `ASCII` mode.

\sa `CGAL::IO::set_mode()`
\sa `CGAL::IO::set_ascii_mode()`
\sa `CGAL::IO::set_binary_mode()`
\sa `CGAL::IO::set_pretty_mode()`
\sa `CGAL::IO::get_mode()`
\sa `CGAL::IO::is_ascii()`
\sa `CGAL::IO::is_binary()`
\sa `CGAL::IO::is_pretty()`
*/
enum Mode {ASCII = 0, PRETTY, BINARY};

} // namespace IO

#ifdef DOXYGEN_RUNNING
/*!
\ingroup IOstreamOperators

\brief Inserts object `c` in the stream `os`. Returns `os`.
\cgal defines output operators for classes that are derived
from the class `ostream`. This allows to write to ostreams
as `std::cout` or `std::cerr`, as well as to `std::ostringstream`
and `std::ofstream`.
The output operator is defined for all classes in the \cgal `Kernel` and for the class `Color` as well.

\sa `CGAL::IO::set_mode()`
\sa `CGAL::IO::set_ascii_mode()`
\sa `CGAL::IO::set_binary_mode()`
\sa `CGAL::IO::set_pretty_mode()`
\sa `CGAL::IO::get_mode()`
\sa `CGAL::IO::is_ascii()`
\sa `CGAL::IO::is_binary()`
\sa `CGAL::IO::is_pretty()`
*/
ostream& operator<<(ostream& os, Class c);

/*!
\ingroup IOstreamOperators

\brief \cgal defines input operators for classes that are derived
from the class `istream`. This allows to read from istreams
as `std::cin`, as well as from `std::istringstream` and `std::ifstream`.
The input operator is defined for all classes in the \cgal `Kernel`.

\sa `CGAL::IO::set_mode()`
\sa `CGAL::IO::set_ascii_mode()`
\sa `CGAL::IO::set_binary_mode()`
\sa `CGAL::IO::set_pretty_mode()`
\sa `CGAL::IO::get_mode()`
\sa `CGAL::IO::is_ascii()`
\sa `CGAL::IO::is_binary()`
\sa `CGAL::IO::is_pretty()`
*/
istream& operator>>(istream& is, Class c);
#endif

template <typename Dummy>
struct IO_rep_is_specialized_aux
{
  static const bool is_specialized = true;
};

template< class Dummy >
const bool IO_rep_is_specialized_aux<Dummy>::is_specialized;

template <typename Dummy>
struct IO_rep_is_not_specialized_aux
{
  static const bool is_specialized = false;
};

template< class Dummy >
const bool IO_rep_is_not_specialized_aux<Dummy>::is_specialized;

typedef IO_rep_is_specialized_aux<void> IO_rep_is_specialized;
typedef IO_rep_is_not_specialized_aux<void> IO_rep_is_not_specialized;

/*!
\ingroup PkgStreamSupportRef

The purpose of `Output_rep` is to provide a way to control output formatting that works independently of the object's stream output operator.

If you don't specialize `Output_rep` for `T`, `T`'s stream output operator is called from within `Output_rep`, by default. If you want another behavior for your type `T`, you have to provide a specialization for that type. Furthermore, you can provide specializations with a second template parameter (a formatting tag). The second template parameter defaults to `Null_tag` and means *default behavior*.

Specializations of `Output_rep` should provide the following features:

\code{.cpp}

template< class F >
struct Output_rep< Some_type, F > {
  static const bool is_specialized = true;
  Output_rep( const Some_type& t );
  std::ostream& operator()( std::ostream& os ) const;
};

\endcode

You can also specialize for a formatting tag `F`.

The constant `is_specialized` can be tested by meta-programming tools to
verify that a given type can be used with `IO::oformat()`. Its value has to be
`true` in a specialization of `Output_rep`. When there is no specialization
for a type, the class template `Output_rep` defines `is_specialized` to the
default value `false`.
*/
template <class T, class F = ::CGAL::Null_tag >
class Output_rep
  : public IO_rep_is_not_specialized
{
  const T& t;

public:
  //! initialize with a const reference to \a t.
  Output_rep( const T& tt, F = {}) : t(tt) {}
  //! perform the output, calls \c operator\<\< by default.
  std::ostream& operator()( std::ostream& os) const { return (os << t); }
};

template <class T, class F>
class Output_rep<std::optional<T>, F>
{
  const std::optional<T>& t;

public:
  Output_rep( const std::optional<T>& tt) : t(tt) {}
  std::ostream& operator()( std::ostream& os) const
  {
    if (t==std::nullopt) return (os << "--");
    return (os << t.value());
  }
};

template <class ... T, class F>
class Output_rep<std::variant<T...>, F>
{
   const std::variant<T...>& t;

public:
  Output_rep( const std::variant<T...>& tt) : t(tt) {}
  std::ostream& operator()( std::ostream& os) const
  {
    std::visit([&os](auto&& v) { os << v; }, t);
    return os;
  }
};

template <class Func>
class Output_rep<Func, IO_manip_tag>
{
  Func f;

public:
  Output_rep(Func f) : f(f) {}
  std::ostream& operator()(std::ostream& os) const
  {
    return f(os);
  }
};

#ifndef CGAL_DISABLE_TO_CHARS

namespace internal {

// Writes a number of type T with to_chars. The output is the same as that of
// `os << t`, which is called when the formatting state of the stream cannot
// be reproduced with to_chars.
template <class T>
std::ostream& to_chars_output(std::ostream& os, const T& t)
{
  const std::ios_base::fmtflags flags = os.flags();

  char buffer[128];
  std::to_chars_result result{buffer, std::errc::invalid_argument};

  if (os.width() == 0 && !(flags & std::ios_base::showpos))
  {
    char* const end_buffer = buffer + sizeof(buffer);

    if constexpr (std::is_integral_v<T>) {
      if ((flags & std::ios_base::basefield) == std::ios_base::dec) {
        result = std::to_chars(buffer, end_buffer, t);
      }
    } else {
      const std::ios_base::fmtflags floatfield = flags & std::ios_base::floatfield;
      const std::streamsize precision = os.precision();

      // a hexfloat, and the output of infinities and NaNs, are left to operator<<
      if (!(flags & (std::ios_base::showpoint | std::ios_base::uppercase)) &&
          floatfield != (std::ios_base::fixed | std::ios_base::scientific) &&
          precision > 0 && precision <= 1024 && std::isfinite(t))
      {
        const std::chars_format format =
          floatfield == std::ios_base::fixed      ? std::chars_format::fixed :
          floatfield == std::ios_base::scientific ? std::chars_format::scientific :
                                                    std::chars_format::general;
        result = std::to_chars(buffer, end_buffer, t, format, static_cast<int>(precision));
      }
    }
  }

  // also reached when the buffer is too small
  if (result.ec != std::errc{}) {
    return os << t;
  }

  return os.write(buffer, result.ptr - buffer);
}

// Character types and bool are excluded: `os << c` writes a character, not a number.
template <class T>
inline constexpr bool is_to_chars_type_v =
  (std::is_integral_v<T>
#ifdef CGAL_HAS_FLOATING_POINT_TO_CHARS
   || std::is_same_v<T, float> || std::is_same_v<T, double>
#endif
  ) &&
  !std::is_same_v<T, bool> && !std::is_same_v<T, char> &&
  !std::is_same_v<T, signed char> && !std::is_same_v<T, unsigned char> &&
  !std::is_same_v<T, wchar_t> && !std::is_same_v<T, char16_t> &&
  !std::is_same_v<T, char32_t>
#ifdef __cpp_char8_t
  && !std::is_same_v<T, char8_t>
#endif
  ;

} // namespace internal

template <class T>
class Output_rep<T, std::enable_if_t<internal::is_to_chars_type_v<T>, Null_tag>>
  : public IO_rep_is_specialized
{
  const T& t;

public:
  //! initialize with a const reference to \a t.
  Output_rep(const T& tt, Null_tag = {}) : t(tt) {}

  std::ostream& operator()(std::ostream& os) const
  {
    return internal::to_chars_output(os, t);
  }
};

#endif

/*!
  \relates Output_rep
  \brief stream output of the \c Output_rep calls its \c operator().

  \cgal defines output operators for classes that are derived from the class `std::ostream`.
  This enables to write to output streams as `std::cout` or `std::cerr`, as well as to `std::ostringstream`
  and `std::ofstream`.
  The output operator is defined for all classes in the \cgal `Kernel` and for the class `IO::Color` as well.
*/
template <class T, class F>
std::ostream& operator<<( std::ostream& os, Output_rep<T,F> rep) { return rep(os); }

namespace IO {

/*!
\ingroup PkgStreamSupportRef

Convenience function to construct an output representation (`Output_rep`) for type `T`.

Generic IO for type `T`.
*/
template <class T>
Output_rep<T> oformat(const T& t) { return Output_rep<T>(t); }

/*!
\ingroup PkgStreamSupportRef

Convenience function to construct an output representation (`Output_rep`) for type `T`.

Generic IO for type `T` with formatting tag.
*/
template <class T, class F>
Output_rep<T,F> oformat( const T& t, F format) {
  if constexpr (std::is_constructible_v<Output_rep<T,F>, const T&, F>)
    return Output_rep<T,F>(t, format);
  else
    return Output_rep<T,F>(t);
}

} // namespace IO

/*!
\ingroup PkgStreamSupportRef

The definition of `Input_rep` is completely symmetric to `Output_rep`.
*/
template <class T, class Enable = void>
class Input_rep
  : public IO_rep_is_not_specialized
{
  T& t;

public:
  //! initialize with a reference to \a t.
  Input_rep( T& tt) : t(tt) {}

  //! perform the input, calls \c operator\>\> by default.
  std::istream& operator()( std::istream& is) const { return (is >> t); }
};

template <class T>
class Input_rep<std::optional<T>>
{
  std::optional<T>& t;

public:
  //! initialize with a reference to \a t.
  Input_rep( std::optional<T>& tt) : t(tt) {}

  //! perform the input, calls \c operator\>\> by default.
  std::istream& operator()( std::istream& is) const {
    // an empty optional is written as "--" (see `Output_rep<std::optional<T>>`)
    is >> std::ws;
    if(is.peek() == '-') {
      is.get();
      if(is.peek() == '-') {
        is.get();
        t = std::nullopt;
        return is;
      }
      is.putback('-');
    }
    T v;
    if(is >> v) t = v;
    return is;
  }
};

#ifndef CGAL_DISABLE_FROM_CHARS

namespace internal {

// Characters that may be part of a number; reading stops at any other
// character, which is left in the stream.
inline bool is_number_char(char c, bool allow_dot)
{
  return (c >= '0' && c <= '9') ||
         (c >= 'a' && c <= 'f') || (c >= 'A' && c <= 'F') ||
         c == '-' || c == '+' || c == 'x' || c == 'X' ||
         (allow_dot && c == '.');
}

// Reads a number of type T with from_chars, skipping leading whitespace.
template <class T, bool allow_dot>
std::istream& from_chars_input(std::istream& is, T& t)
{
  using Iterator = std::istreambuf_iterator<char>;

  // do nothing on a stream that is already in a failed or eof state
  if (!is.good()) {
    is.setstate(std::ios_base::failbit);
    return is;
  }

  Iterator it(is);
  Iterator end;

  while (it != end && std::isspace(static_cast<unsigned char>(*it))) {
    ++it;
  }

  if (it == end) {
    // like the standard extractors: reaching the end while skipping
    // whitespace sets both eofbit and failbit
    is.setstate(std::ios_base::eofbit | std::ios_base::failbit);
    return is;
  }

  char buffer[256]; // far too big for any int or double (precision 17), but on the safe side
  char* p = buffer;
  char* const end_buffer = buffer + sizeof(buffer);

  while (it != end && is_number_char(*it, allow_dot)) {
    if (p == end_buffer) {
      is.setstate(std::ios_base::failbit);
      return is;
    }

    *p++ = *it;
    ++it;
  }

  // the number ended at the end of the stream: set eofbit (but not failbit)
  if (it == end) {
    is.setstate(std::ios_base::eofbit);
  }

  // from_chars does not accept a leading '+', contrary to operator>>
  const char* first = buffer;
  if (p - first > 1 && first[0] == '+' && first[1] != '+' && first[1] != '-') {
    ++first;
  }

  auto [ptr, ec] = CGAL_FROM_CHARS_NAMESPACE::from_chars(first, p, t);

  if (ec != std::errc{} || ptr != p) {
    while(--p >= buffer) {
      is.putback(*p);
    }
    is.setstate(std::ios_base::failbit);
  }

  return is;
}

template <class T, bool allow_dot>
class From_chars_input_rep
  : public IO_rep_is_specialized
{
  T& t;

public:
  //! initialize with a reference to \a t.
  From_chars_input_rep(T& tt) : t(tt) {}

  std::istream& operator()(std::istream& is) const
  {
    return from_chars_input<T, allow_dot>(is, t);
  }
};

// Character types and bool are excluded: `is >> c` reads a character, not a number.
template <class T>
inline constexpr bool is_from_chars_type_v =
  (std::is_integral_v<T> || std::is_same_v<T, float> || std::is_same_v<T, double>) &&
  !std::is_same_v<T, bool> && !std::is_same_v<T, char> &&
  !std::is_same_v<T, signed char> && !std::is_same_v<T, unsigned char> &&
  !std::is_same_v<T, wchar_t> && !std::is_same_v<T, char16_t> &&
  !std::is_same_v<T, char32_t>
#ifdef __cpp_char8_t
  && !std::is_same_v<T, char8_t>
#endif
  ;

} // namespace internal

template <class T>
class Input_rep<T, std::enable_if_t<internal::is_from_chars_type_v<T>>>
  : public internal::From_chars_input_rep<T, std::is_floating_point_v<T>>
{
public:
  Input_rep(T& tt)
    : internal::From_chars_input_rep<T, std::is_floating_point_v<T>>(tt) {}
};

#endif

/*! \relates Input_rep
    \brief stream input to the \c Input_rep calls its \c operator().

\brief \cgal defines input operators for classes that are derived
from the class `std::istream`. This allows to read from input streams
as `std::cin`, as well as from `std::istringstream` and `std::ifstream`.
The input operator is defined for all classes in the \cgal `Kernel`.
*/
template <class T>
std::istream& operator>>( std::istream& is, Input_rep<T> rep) { return rep(is); }

namespace IO {

/*!
\ingroup PkgStreamSupportRef

The definition of this function is completely symmetric to `oformat()`.
*/
template <class T>
Input_rep<T> iformat( T& t) { return Input_rep<T>(t); }

} // namespace IO

template <class T, class F = Null_tag >
class Benchmark_rep
{
  const T& t;

public:
  //! initialize with a const reference to \a t.
  Benchmark_rep( const T& tt) : t(tt) {}
  //! perform the output, calls \c operator\<\< by default.
  std::ostream& operator()( std::ostream& os) const { return os << t; }

  // static function to get the benchmark name
  static std::string get_benchmark_name() { return ""; }
};

template <class T, class F>
std::ostream& operator<<( std::ostream& os, Benchmark_rep<T,F> rep) { return rep(os); }

namespace IO {

template <class T>
Benchmark_rep<T> bmformat( const T& t) { return Benchmark_rep<T>(t); }

template <class T, class F>
Benchmark_rep<T,F> bmformat( const T& t, F) { return Benchmark_rep<T,F>(t); }

/*!
\ingroup PkgStreamSupportRef

returns the printing mode of the %IO stream `s`.

\link PkgStreamSupportEnumRef `CGAL::IO::Mode`\endlink
\sa `CGAL::IO::set_mode()`
\sa `CGAL::IO::set_ascii_mode()`
\sa `CGAL::IO::set_binary_mode()`
\sa `CGAL::IO::set_pretty_mode()`
\sa `CGAL::IO::is_ascii()`
\sa `CGAL::IO::is_binary()`
\sa `CGAL::IO::is_pretty()`
*/
inline Mode get_mode(std::ios& s)
{
  return static_cast<Mode>(s.iword(Static::get_mode()));
}

/*!
\ingroup PkgStreamSupportRef

sets the mode of the %IO stream `s` to be the `ASCII` mode.
Returns the previous mode of `s`.

\link PkgStreamSupportEnumRef `CGAL::IO::Mode`\endlink
\sa `CGAL::IO::set_mode()`
\sa `CGAL::IO::set_binary_mode()`
\sa `CGAL::IO::set_pretty_mode()`
\sa `CGAL::IO::get_mode()`
\sa `CGAL::IO::is_ascii()`
\sa `CGAL::IO::is_binary()`
\sa `CGAL::IO::is_pretty()`
*/
inline Mode set_ascii_mode(std::ios& s)
{
  Mode m = get_mode(s);
  s.iword(Static::get_mode()) = ASCII;
  return m;
}

/*!
\ingroup PkgStreamSupportRef

sets the mode of the %IO stream `s` to be the `BINARY` mode.
Returns the previous mode of `s`.

\link PkgStreamSupportEnumRef `CGAL::IO::Mode`\endlink
\sa `CGAL::IO::set_mode()`
\sa `CGAL::IO::set_ascii_mode()`
\sa `CGAL::IO::set_pretty_mode()`
\sa `CGAL::IO::get_mode()`
\sa `CGAL::IO::is_ascii()`
\sa `CGAL::IO::is_binary()`
\sa `CGAL::IO::is_pretty()`
*/
inline Mode set_binary_mode(std::ios& s)
{
  Mode m = get_mode(s);
  s.iword(Static::get_mode()) = BINARY;
  return m;
}

/*!
\ingroup PkgStreamSupportRef

sets the mode of the %IO stream `s` to be the `PRETTY` mode.
Returns the previous mode of `s`.

\link PkgStreamSupportEnumRef `CGAL::IO::Mode`\endlink
\sa `CGAL::IO::set_mode()`
\sa `CGAL::IO::set_ascii_mode()`
\sa `CGAL::IO::set_binary_mode()`
\sa `CGAL::IO::get_mode()`
\sa `CGAL::IO::is_ascii()`
\sa `CGAL::IO::is_binary()`
\sa `CGAL::IO::is_pretty()`
*/
inline Mode set_pretty_mode(std::ios& s)
{
  Mode m = get_mode(s);
  s.iword(Static::get_mode()) = PRETTY;
  return m;
}

/*!
\ingroup PkgStreamSupportRef

sets the printing mode of the %IO stream `s`.

\link PkgStreamSupportEnumRef `CGAL::IO::Mode`\endlink
\sa `CGAL::IO::set_ascii_mode()`
\sa `CGAL::IO::set_binary_mode()`
\sa `CGAL::IO::set_pretty_mode()`
\sa `CGAL::IO::get_mode()`
\sa `CGAL::IO::is_ascii()`
\sa `CGAL::IO::is_binary()`
\sa `CGAL::IO::is_pretty()`
*/
inline Mode set_mode(std::ios& s, Mode m)
{
  Mode old = get_mode(s);
  s.iword(Static::get_mode()) = m;
  return old;
}

/*!
\ingroup PkgStreamSupportRef

checks if the %IO stream `s` is in `PRETTY` mode.

\link PkgStreamSupportEnumRef `CGAL::IO::Mode`\endlink
\sa `CGAL::IO::set_mode()`
\sa `CGAL::IO::set_ascii_mode()`
\sa `CGAL::IO::set_binary_mode()`
\sa `CGAL::IO::set_pretty_mode()`
\sa `CGAL::IO::get_mode()`
\sa `CGAL::IO::is_ascii()`
\sa `CGAL::IO::is_binary()`
*/
inline bool is_pretty(std::ios& s) { return s.iword(Static::get_mode()) == PRETTY; }

/*!
\ingroup PkgStreamSupportRef

checks if the %IO stream `s` is in `ASCII` mode.

\link PkgStreamSupportEnumRef `CGAL::IO::Mode`\endlink
\sa `CGAL::IO::set_mode()`
\sa `CGAL::IO::set_ascii_mode()`
\sa `CGAL::IO::set_binary_mode()`
\sa `CGAL::IO::set_pretty_mode()`
\sa `CGAL::IO::get_mode()`
\sa `CGAL::IO::is_binary()`
\sa `CGAL::IO::is_pretty()`
*/
inline bool is_ascii(std::ios& s) { return s.iword(Static::get_mode()) == ASCII; }

/*!
\ingroup PkgStreamSupportRef

checks if the %IO stream `s` is in `BINARY` mode.

\link PkgStreamSupportEnumRef `CGAL::IO::Mode`\endlink
\sa `CGAL::IO::set_mode()`
\sa `CGAL::IO::set_ascii_mode()`
\sa `CGAL::IO::set_binary_mode()`
\sa `CGAL::IO::set_pretty_mode()`
\sa `CGAL::IO::get_mode()`
\sa `CGAL::IO::is_ascii()`
\sa `CGAL::IO::is_pretty()`
*/
inline bool is_binary(std::ios& s) { return s.iword(Static::get_mode()) == BINARY; }

/*!
\ingroup PkgStreamSupportRef

sets the stream `s` so that a number type with a lazy exact representation, such as
`CGAL::Lazy_exact_nt`, is written through its exact value instead of through a
`double` approximation. Returns the previous state.

This flag is only consulted by number types whose default output is an
approximation. At present that is `CGAL::Lazy_exact_nt`, which by default writes a
`double`. Exact number types that are not lazy, such as `CGAL::Gmpq` or
`CGAL::Exact_rational`, always write their exact representation and ignore this
flag. The default output is therefore exact for those types and approximate for
`CGAL::Lazy_exact_nt`.

The round-trip through `operator>>` is exact when the exact type has an exact stream
representation, such as a rational type. It is not exact for an exact type whose
output operator writes an approximation, such as `CORE::Expr`. If the exact type
does not provide the stream operators `<<` and `>>`, the flag is ignored and the
`double` approximation is written.

\sa `CGAL::IO::set_lossy_mode()`
\sa `CGAL::IO::is_exact_mode()`
\sa `CGAL::IO::set_pretty_mode()`
*/
inline bool set_exact_mode(std::ios& s)
{
  const bool old = s.iword(Static::get_exact_mode()) != 0;
  s.iword(Static::get_exact_mode()) = 1;
  return old;
}

/*!
\ingroup PkgStreamSupportRef

sets the stream `s` so that a number type with a lazy exact representation, such as
`CGAL::Lazy_exact_nt`, is written through a `double` approximation. This is the
default for `CGAL::Lazy_exact_nt`. Number types that always write their exact
representation, such as `CGAL::Gmpq`, ignore this flag. Returns the previous state.

\sa `CGAL::IO::set_exact_mode()`
\sa `CGAL::IO::is_exact_mode()`
\sa `CGAL::IO::set_pretty_mode()`
*/
inline bool set_lossy_mode(std::ios& s)
{
  const bool old = s.iword(Static::get_exact_mode()) != 0;
  s.iword(Static::get_exact_mode()) = 0;
  return old;
}

/*!
\ingroup PkgStreamSupportRef

returns `true` if the stream `s` is in exact-output mode, that is if
`CGAL::IO::set_exact_mode()` was called on it.

\sa `CGAL::IO::set_exact_mode()`
\sa `CGAL::IO::set_lossy_mode()`
*/
inline bool is_exact_mode(std::ios& s) { return s.iword(Static::get_exact_mode()) != 0; }

} // namespace IO

template < class T >
inline void write(std::ostream& os, const T& t, const io_Read_write&)
{
  os.write(reinterpret_cast<const char*>(&t), sizeof(t));
}

template < class T >
inline void write(std::ostream& os, const T& t, const io_Operator&)
{
  os << IO::oformat(t);
}

template < class T >
inline void write(std::ostream& os, const T& t, const io_Extract_insert&)
{
  insert(os, t);
}

template < class T >
inline void write(std::ostream& os, const T& t)
{
  write(os, t, typename Io_traits<T>::Io_tag());
}

template < class T >
inline void read(std::istream& is, T& t, const io_Read_write&)
{
  is.read(reinterpret_cast<char*>(&t), sizeof(t));
}

template < class T >
inline void read(std::istream& is, T& t, const io_Operator&)
{
  is >> IO::iformat(t);
}

template < class T >
inline void read(std::istream& is, T& t, const io_Extract_insert&)
{
  extract(is, t);
}

template < class T >
inline void read(std::istream& is, T& t)
{
  read(is, t, typename Io_traits<T>::Io_tag());
}

namespace IO {

inline std::ostream& operator<<( std::ostream& os, const Color& col)
{
  switch(get_mode(os))
  {
    case ASCII :
      return os << static_cast<int>(col.red())   << ' '
                << static_cast<int>(col.green()) << ' '
                << static_cast<int>(col.blue()) << ' '
                << static_cast<int>(col.alpha());
    case BINARY :
      os.write(reinterpret_cast<const char*>(col.to_rgba().data()), 4);
      return os;
    default:
      return os << "Color(" << static_cast<int>(col.red()) << ", "
                << static_cast<int>(col.green()) << ", "
                << static_cast<int>(col.blue()) << ", "
                << static_cast<int>(col.alpha()) << ")";
  }
}

inline std::istream &operator>>(std::istream &is, Color& col)
{
  unsigned char r = 0, g = 0, b = 0, a = 0;
  int ir = 0, ig = 0, ib = 0, ia = 0;

  switch(get_mode(is))
  {
    case ASCII :
      is >> ir >> ig >> ib >> ia;
      r = (unsigned char)ir;
      g = (unsigned char)ig;
      b = (unsigned char)ib;
      a = (unsigned char)ia;
      break;
    case BINARY :
      read(is, r);
      read(is, g);
      read(is, b);
      read(is, a);
      break;
    default:
      std::cerr << "" << std::endl;
      std::cerr << "Stream must be in ASCII or binary mode" << std::endl;
      is.setstate(std::ios_base::failbit);
      break;
  }

  if(is)
    col = Color(r,g,b,a);
  return is;
}

inline const char* mode_name( IO::Mode m )
{
  static const char* const names[] = {"ASCII", "PRETTY", "BINARY" };
  CGAL_assertion( IO::ASCII <= m && m <= IO::BINARY );
  return names[m];
}

namespace internal {

template <class P> constexpr auto has_exact(int) -> decltype(exact(P()), bool()) { return true; }
template <class P> constexpr bool has_exact(...) { return false; }

}

template <class P>
auto
serialize(const P& p) {
  if constexpr (internal::has_exact<P>(0)) {
    return exact(p);
  } else {
    return p;
  }
}


namespace internal {

#if !defined(CGAL_DISABLE_FROM_CHARS)
template <typename OutputIterator>
OutputIterator parse_doubles(const std::string& line, OutputIterator it)
{
  const char* p   = line.data();
  const char* end = p + line.size();

  auto parse = [&](double& v)
  {
    while (p != end &&
          std::isspace(static_cast<unsigned char>(*p)))
      ++p;

    auto r =  CGAL_FROM_CHARS_NAMESPACE::from_chars(p, end, v);

    if (r.ec != std::errc{})
      return false;

    p = r.ptr;
    return true;
  };

  double d;
  while (parse(d)){
        *it++ = d;
  }
  return it;
}

#else
template <typename OutputIterator>
OutputIterator parse_doubles(const std::string& line, OutputIterator it)
{
  std::istringstream issline(line);
  double d;
  while(issline >> CGAL::IO::iformat(d)){
    *it++ = d;
  }
  return it;
}

#endif
} // namespace internal



} // IO namespace


// From polynomial.h TODO: Where to put this?
inline void swallow(std::istream &is, char d)
{
  char c = 0;
  while(is.get(c) && std::isspace(static_cast<unsigned char>(c))) {}
  if(!is || c != d)
  {
    std::stringstream msg;
    msg << "input error: expected '" << d << "' but got '" << c << "'";
    CGAL_error_msg( msg.str().c_str() );
  }
}

inline void swallow(std::istream &is, const std::string& s)
{
  std::string t;
  is >> t;
  if(s != t)
  {
    std::stringstream msg;
    msg << "input error: expected '" << s << "' but got '" << t << "'";
    CGAL_error_msg( msg.str().c_str() );
  }
}

namespace internal {

inline void eat_white_space(std::istream &is)
{
  std::istream::int_type c;
  do
  {
    c = is.peek();
    if(c == std::istream::traits_type::eof())
    {
      return;
    }
    else
    {
      std::istream::char_type cc= static_cast<std::istream::char_type>(c);
      if(std::isspace(cc, std::locale::classic()))
      {
        is.get();
        // since peek succeeded, this should too
        CGAL_assertion(!is.fail());
      }
      else
      {
        return;
      }
    }
  }
  while (true);
}

inline bool is_space(const std::istream& /*is*/, std::istream::int_type c)
{
  return (c == std::istream::traits_type::eof()) ||
          std::isspace(static_cast<std::istream::char_type>(c),
                       std::locale::classic() );
}

inline bool is_eof(const std::istream& /*is*/, std::istream::int_type c)
{
  return c == std::istream::traits_type::eof();
}

inline bool is_digit(const std::istream& /*is*/, std::istream::int_type c)
{
  CGAL_assertion(c != std::istream::traits_type::eof());
  return std::isdigit(static_cast<std::istream::char_type>(c),
                      std::locale::classic());
}

inline std::istream::int_type peek(std::istream& is)
{
  // Workaround for a bug in the version of libc++ that is shipped with
  // Apple-clang-3.2. See the long comment in the function
  // gmpz_new_read() in <CGAL/GMP/Gmpz_type.h>.

  if(is.eof())
    return std::istream::traits_type::eof();
  else
    return is.peek();
}

template <typename ET>
inline void read_float_or_quotient(std::istream & is, ET& et)
{
  is >> et;
}

template <typename Int, typename Rat>
inline void read_float_or_quotient(std::istream& is, Rat &z)
{
  // To build a rational from numerator and denominator. Hope that `Int`
  // and `Fraction_traits::(Numerator|Denominator)_type` are consistent...
  typename Fraction_traits<Rat>::Compose compose;

  // reads rational and floating point literals.
  const std::istream::char_type zero = '0';
  std::istream::int_type c;
  std::ios::fmtflags old_flags = is.flags();

  is.unsetf(std::ios::skipws);
  internal::eat_white_space(is);

  Int n(0); // unsigned number before '/' or '.'
  Int d(1); // number after '/', or denominator (fp-case)
  bool negative = false; // do we have a leading '-'?
  bool digits = false;   // for fp-case: are there any digits at all?

  c = internal::peek(is);
  if(c != '.')
  {
    // is there a sign?
    if(c == '-' || c == '+')
    {
      is.get();
      negative = (c == '-');
      internal::eat_white_space(is);
      c = internal::peek(is);
    }

    // read n (could be empty)
    while (!internal::is_eof(is, c) && internal::is_digit(is, c))
    {
      digits = true;
      n = n*10 + (c-zero);
      is.get();
      c = internal::peek(is);
    }

    // are we done?
    if(internal::is_eof(is, c) || internal::is_space(is, c))
    {
      is.flags(old_flags);
      if(!digits) // nothing (or only a sign) was read
        is.setstate(std::ios_base::failbit);
      else if(!is.fail())
        z = negative? compose(-n,1): compose(n,1);
      return;
    }
  }
  else
  {
    n = 0;
  }

  // now we have read n, we are not done, and c is the next character
  // in the stream
  if(c == '/' || c == '.')
  {
    is.get();
    if(c == '/')
    {
      // rational case
      is >> d;
      is.flags(old_flags);
      if(!is.fail())
        z = negative? compose(-n,d) : compose(n,d);
      return;
    }

    // floating point case; read number after '.' (may be empty)
    for(;;)
    {
      c = internal::peek(is);
      if(internal::is_eof(is, c) || !internal::is_digit(is, c))
        break;
      // now we have a digit
      is.get();
      digits = true;
      d *= 10;
      n = n*10 + (c-zero);
    }
  }

  // now we have read all digits after '.', and c is the next character;
  // read the exponential part (optional)
  int e = 0;
  if(c == 'e' || c == 'E')
  {
    is.get();
    is >> e;
  }

  // now construct the Gmpq
  if(!digits)
  {
    // illegal floating-point number
    is.setstate(std::ios_base::failbit);
    is.flags(old_flags);
    return;
  }

  // handle e
  if(e > 0)
    while (e--) n *= 10;
  else
    while (e++) d *= 10;

  is.flags(old_flags);
  if(!is.fail())
    z = (negative ? compose(-n,d) : compose(n,d));
}

} // namespace internal

} // namespace CGAL

#if CGAL_CAN_USE_CXX20_FORMAT
#  include <format>
#  include <sstream>

namespace std {

template <typename T, typename F, typename CharT>
struct formatter<CGAL::Output_rep<T, F>, CharT> : public std::formatter<std::basic_string<CharT>>
{
  using context = std::basic_format_parse_context<CharT>;
  using context_iterator = typename context::iterator;

  constexpr context_iterator parse_non_precision_chars(context_iterator it, context_iterator end)
  {
    constexpr std::array<CharT, 3> letters = {CharT('A'), CharT('B'), CharT('P')};
    constexpr std::array<CGAL::IO::Mode, 3> modes = {CGAL::IO::ASCII, CGAL::IO::BINARY, CGAL::IO::PRETTY};

    if(it == end)
      throw "it != end is a precondition of `parse_non_precision_chars(it, end)`";

    if(*it == CharT('}'))
      return it;
    if(*it == CharT('.'))
      return it;

    for(const auto& letter : letters) {
      if(*it == letter) {
        mode = modes[std::addressof(letter) - letters.data()];
        return ++it;
      }
    }

    throw std::format_error(R"(
formatter for CGAL::Output_rep only support stream mode and precision, like `{:X.6}` where X is
  - `A` (or missing) for ASCII mode,
  - `B` for BINARY mode, or
  - `P` for PRETTY mode
)");
  }

  constexpr auto parse(std::basic_format_parse_context<CharT>& ctx)
  {
    auto it = ctx.begin();
    const auto end = ctx.end();

    if(it == end) return it;

    {
      auto next = it;
      do {
        next = parse_non_precision_chars(it, end);
      } while(next != it && (it = next) != end);
    }

    if(it == end) return it;

    if(*it != CharT('.')) {
      if(*it == CharT('}')) return it;
      throw std::format_error("formatter for CGAL::Output_rep only support precision, like `{:.6}`");
    }
    if(++it == end)
      throw std::format_error("Missing precision");
    if(*it < CharT('0') || *it > CharT('9'))
      throw std::format_error("Invalid value for precision");
    precision = *it - CharT('0');
    while(++it != end) {
      if(*it < CharT('0') || *it > CharT('9'))
        return it;
      precision = precision * 10 + (*it - CharT('0'));
    }
    return it;
  }

  template <typename FormatContext>
  auto format(const CGAL::Output_rep<T, F> &rep, FormatContext& ctx) const
  {
    std::basic_stringstream<CharT> ss;
    CGAL::IO::set_mode(ss, mode);
    ss.precision(precision);
    ss << rep;
    return std::formatter<std::basic_string<CharT>>::format(ss.str(), ctx);
  }

  int precision = 17;
  CGAL::IO::Mode mode = CGAL::IO::ASCII;
};

} // namespace std
#endif // CGAL_CAN_USE_CXX20_FORMAT

#include <CGAL/enable_warnings.h>

#endif // CGAL_IO_H
