// Regression test for https://github.com/CGAL/cgal/issues/5982
//
// Building CGAL::Quotient<Integer> from a very small double used to abort:
// Split_double relied on split_numerator_denominator(), whose denominator,
// stored as a double, overflows to infinity once it exceeds 2^1023. That is
// the case for every subnormal double (denorm_min needs 2^1074), and also for
// some normal doubles just above DBL_MIN (for example 1e-300), so
// CGAL_postcondition(d == num/den) failed. The fix decomposes the double with
// internal::split_mantissa_exponent() instead. This test builds
// Quotient<Integer> from such doubles and checks the result is exact, for
// every available big-integer backend.

#include <CGAL/config.h>
#include <CGAL/Quotient.h>

#include <cmath>
#include <cstdlib>
#include <iomanip>
#include <iostream>
#include <limits>

namespace {
int failures = 0;

void check(bool ok, const char* backend, const char* what, double d)
{
  if (ok) return;
  ++failures;
  std::cerr << "  FAILED [" << backend << "] " << what << " for d = "
            << std::setprecision(17) << d << std::endl;
}
} // namespace

#ifdef CGAL_USE_GMP
#include <CGAL/Gmpz.h>
#endif
#ifdef CGAL_USE_GMPXX
#include <CGAL/mpz_class.h>
#endif
#ifdef CGAL_USE_LEDA
#include <CGAL/leda_integer.h>
#endif
#ifdef CGAL_USE_BOOST_MP
#include <CGAL/boost_mp.h>
#endif

// x *= 2^k (k >= 0), using only addition, so that the reference value is not
// computed with the same operator<<= that the code under test uses.
template <typename NT>
void mul_pow2(NT& x, int k)
{
  for (int i = 0; i < k; ++i) x = x + x;
}

// Exact reference decomposition of d into num/den, independent of the
// library's Split_double. The integer is built from the double mantissa
// (|mantissa| < 2^53, hence exact), as every Split_double specialization does.
template <typename NT>
CGAL::Quotient<NT> reference_quotient(double d)
{
  if (d == 0.0) return CGAL::Quotient<NT>(NT(0), NT(1));
  int exp;
  const double frac = std::frexp(d, &exp);      // d == frac * 2^exp
  const double mantissa = std::ldexp(frac, 53); // exact signed integer
  int e = exp - 53;                             // d == mantissa * 2^e
  NT num(mantissa), den(1);
  if (e >= 0) mul_pow2(num, e);
  else        mul_pow2(den, -e);
  return CGAL::Quotient<NT>(num, den);
}

template <typename NT>
void test(const char* name)
{
  typedef std::numeric_limits<double> lim;
  const double values[] = {
    lim::denorm_min(),                 // 2^-1074, the issue #5982 reproducer
    -lim::denorm_min(),
    3.0 * lim::denorm_min(),
    std::nextafter((lim::min)(), 0.0), // largest subnormal
    (lim::min)() / 2.0,                // a subnormal
    (lim::min)(),                      // smallest normal (boundary)
    std::nextafter((lim::min)(), 1.0), // normal, but needs den = 2^1074
    1e-300,                            // normal, but needs den > 2^1023
    -1e-300,
    std::ldexp(1.0, -1000),            // normal, den = 2^1000 (worked before)
    0.0, 1.0, -1.0, 0.5, -0.25, 42.0
  };
  for (double d : values)
  {
    CGAL::Quotient<NT> q(d);           // aborted here before the fix
    check(q == reference_quotient<NT>(d), name, "Quotient(d) == reference", d);
  }

  // Independent anchors that do not go through frexp:
  // denorm_min * 2^1074 == 1, and (2^-1000 + 2^-1052) * 2^1052 == 2^52 + 1,
  // the latter being a normal double that needs a denominator of 2^1052.
  {
    CGAL::Quotient<NT> q(lim::denorm_min());
    NT p(1); mul_pow2(p, 1074);
    check(q * p == CGAL::Quotient<NT>(NT(1)), name,
          "denorm_min * 2^1074 == 1", lim::denorm_min());
  }
  {
    const double d = std::ldexp(1.0, -1000) + std::ldexp(1.0, -1052);
    CGAL::Quotient<NT> q(d);
    NT p(1); mul_pow2(p, 1052);
    NT expected(1); mul_pow2(expected, 52); expected = expected + NT(1);
    check(q * p == CGAL::Quotient<NT>(expected), name,
          "(2^-1000 + 2^-1052) * 2^1052 == 2^52 + 1", d);
  }

  std::cout << "  " << name << ": done" << std::endl;
}

int main()
{
  std::cout << "Testing Split_double for very small doubles (issue #5982)..."
            << std::endl;
#ifdef CGAL_USE_GMP
  test<CGAL::Gmpz>("Gmpz");
#endif
#ifdef CGAL_USE_GMPXX
  test<mpz_class>("mpz_class");
#endif
#ifdef CGAL_USE_LEDA
  test<leda_integer>("leda_integer");
#endif
#ifdef CGAL_USE_BOOST_MP
  test<boost::multiprecision::cpp_int>("cpp_int");
#endif
  if (failures != 0) {
    std::cerr << failures << " check(s) failed." << std::endl;
    return EXIT_FAILURE;
  }
  std::cout << "All tests passed." << std::endl;
  return EXIT_SUCCESS;
}
