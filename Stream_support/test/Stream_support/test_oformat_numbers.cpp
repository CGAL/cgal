#include <CGAL/IO/io.h>

#include <cassert>
#include <cstdint>
#include <iomanip>
#include <iostream>
#include <limits>
#include <locale>
#include <sstream>
#include <string>
#include <type_traits>

// `os << CGAL::IO::oformat(t)` must write the same characters as `os << t`,
// and leave the stream in the same state.
template <class T, class Setup>
void check(const T& t, const Setup& setup)
{
  std::ostringstream expected, out;
  setup(expected);
  setup(out);

  expected << '[' << t << ']';
  out << '[' << CGAL::IO::oformat(t) << ']';

  if(expected.str() != out.str()) {
    std::cerr << "ERROR: expected \"" << expected.str() << "\" but got \"" << out.str() << "\"\n";
    assert(false);
  }
  assert(expected.width() == out.width());
  assert(expected.rdstate() == out.rdstate());
}

template <class T>
void check_all_formats(const T& t)
{
  using std::ios_base;

  check(t, [](std::ostream&) {});
  check(t, [](std::ostream& os) { os << std::setw(12); });
  check(t, [](std::ostream& os) { os << std::setw(12) << std::left << std::setfill('*'); });
  check(t, [](std::ostream& os) { os << std::showpos; });
  check(t, [](std::ostream& os) { os << std::hex; });
  check(t, [](std::ostream& os) { os << std::oct << std::showbase; });
  check(t, [](std::ostream& os) { os << std::hex << std::uppercase << std::showbase; });
  check(t, [](std::ostream& os) { os.unsetf(ios_base::basefield); });

  for(int precision : {-1, 0, 1, 2, 6, 9, 15, 17, 18, 30, 400, 2000}) {
    check(t, [=](std::ostream& os) { os.precision(precision); });
    check(t, [=](std::ostream& os) { os.precision(precision); os << std::fixed; });
    check(t, [=](std::ostream& os) { os.precision(precision); os << std::scientific; });
    check(t, [=](std::ostream& os) { os.precision(precision); os << std::hexfloat; });
    check(t, [=](std::ostream& os) { os.precision(precision); os << std::showpoint; });
    check(t, [=](std::ostream& os) { os.precision(precision); os << std::uppercase; });
    check(t, [=](std::ostream& os) { os.precision(precision); os << std::scientific << std::uppercase; });
  }
}

template <class T>
void check_integer()
{
  using limits = std::numeric_limits<T>;
  for(T t : {T(0), T(1), T(7), T(10), T(42), T(12345), (limits::min)(), (limits::max)(),
             T((limits::max)() / 3), T((limits::min)() / 3)})
  {
    check_all_formats(t);
    if(limits::is_signed) {
      check_all_formats(T(T(0) - t / 2));
    }
  }
#ifndef CGAL_DISABLE_TO_CHARS
  static_assert(std::is_base_of_v<CGAL::IO_rep_is_specialized, CGAL::Output_rep<T> >);
#else
  static_assert(std::is_base_of_v<CGAL::IO_rep_is_not_specialized, CGAL::Output_rep<T> >);
#endif
}

// Numbers that are exactly halfway between two outputs are rounded to even by `std::to_chars()`,
// but `operator<<` rounds them away from zero with some versions of the Windows runtime.
bool operator_rounds_ties_to_even()
{
  std::ostringstream os;
  os.precision(1);
  os << 2.5;
  return os.str() == "2";
}

template <class T>
void check_floating_point()
{
  using limits = std::numeric_limits<T>;
  const bool skip_ties = !operator_rounds_ties_to_even();
  for(T t : {T(0), T(1), T(1.5), T(0.1), T(1) / T(3), T(2) / T(3), T(100), T(123456), T(1234567),
             T(1e-4), T(1e-5), T(9.9999995e-5), T(0.5), T(2.5), T(0.125), T(999999.5),
             T(1e10), T(1e22), T(1e-30), T(3.14159265358979323846), T(6.02214076e23),
             (limits::min)(), (limits::max)(), limits::denorm_min(), limits::epsilon(),
             limits::infinity(), limits::quiet_NaN()})
  {
    // the only values above for which the rounding of ties changes the compared output
    if(skip_ties && (t == T(2.5) || t == T(0.125) || t == limits::epsilon()))
      continue;

    check_all_formats(t);
    check_all_formats(T(-t));
  }
}

int main()
{
  check_integer<short>();
  check_integer<unsigned short>();
  check_integer<int>();
  check_integer<unsigned int>();
  check_integer<long>();
  check_integer<unsigned long>();
  check_integer<long long>();
  check_integer<unsigned long long>();
  check_integer<std::size_t>();

  check_floating_point<float>();
  check_floating_point<double>();
  // long double is not handled by to_chars and uses the generic operator<<
  check_floating_point<long double>();
  static_assert(std::is_base_of_v<CGAL::IO_rep_is_not_specialized, CGAL::Output_rep<long double> >);

  // char and bool are still written as characters, not numbers
  check('a', [](std::ostream&) {});
  check(true, [](std::ostream& os) { os << std::boolalpha; });
  static_assert(std::is_base_of_v<CGAL::IO_rep_is_not_specialized, CGAL::Output_rep<char> >);
  static_assert(std::is_base_of_v<CGAL::IO_rep_is_not_specialized, CGAL::Output_rep<bool> >);

  // the formatting tag version
  {
    std::ostringstream os;
    os << CGAL::IO::oformat(42, CGAL::Null_tag()) << ' ' << CGAL::IO::oformat(1.5, CGAL::Null_tag());
    assert(os.str() == "42 1.5");
  }

  // a stream in a failed state is left untouched
  {
    std::ostringstream os;
    os.setstate(std::ios_base::failbit);
    os << CGAL::IO::oformat(42) << CGAL::IO::oformat(1.5);
    assert(os.fail() && os.str().empty());
  }

  // round trip
  {
    std::stringstream ss;
    ss.precision(17);
    const double d = 0.1 + 0.2;
    ss << CGAL::IO::oformat(d) << ' ' << CGAL::IO::oformat(-123456789);
    double e = 0; int i = 0;
    ss >> CGAL::IO::iformat(e) >> CGAL::IO::iformat(i);
    assert(ss && e == d && i == -123456789);
  }

  std::cout << "ok" << std::endl;
  return 0;
}
