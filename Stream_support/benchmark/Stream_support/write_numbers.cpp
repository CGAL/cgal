#include <CGAL/IO/io.h>
#include <CGAL/Random.h>
#include <CGAL/Real_timer.h>

#include <algorithm>
#include <cstdlib>
#include <iomanip>
#include <iostream>
#include <limits>
#include <streambuf>
#include <string>
#include <string_view>
#include <vector>

// Compares `os << t` with `os << CGAL::IO::oformat(t)`, for numbers.
// The two are the same when CGAL_DISABLE_TO_CHARS is defined.

// Writes in a preallocated buffer, so that neither memory allocations
// nor system calls are measured.
class Memory_buffer : public std::streambuf
{
  std::vector<char> m_buffer;

public:
  explicit Memory_buffer(std::size_t size) : m_buffer(size) { clear(); }

  void clear() { setp(m_buffer.data(), m_buffer.data() + m_buffer.size()); }

  std::string_view written() const { return {pbase(), static_cast<std::size_t>(pptr() - pbase())}; }
};

template <class T, class Setup>
void benchmark(const std::string& name, const std::vector<T>& numbers, int repeat, const Setup& setup)
{
  // an upper bound of the length of a number written here, with its separator
  const std::size_t max_length = 32;

  Memory_buffer buffer_operator(max_length * numbers.size());
  Memory_buffer buffer_oformat(max_length * numbers.size());
  double time_operator = (std::numeric_limits<double>::max)();
  double time_oformat = (std::numeric_limits<double>::max)();

  auto run = [&](Memory_buffer& buffer, double& best_time, auto write) {
    buffer.clear();
    std::ostream os(&buffer);
    setup(os);

    CGAL::Real_timer timer;
    timer.start();
    for(const T& t : numbers) {
      write(os, t);
    }
    timer.stop();

    if(!os) {
      std::cerr << "ERROR: cannot write \"" << name << "\"\n";
      std::exit(EXIT_FAILURE);
    }
    best_time = (std::min)(best_time, timer.time());
  };

  for(int i = 0; i < repeat; ++i) {
    run(buffer_operator, time_operator, [](std::ostream& os, const T& t) { os << t << '\n'; });
    run(buffer_oformat, time_oformat, [](std::ostream& os, const T& t) { os << CGAL::IO::oformat(t) << '\n'; });
  }

  if(buffer_operator.written() != buffer_oformat.written()) {
    std::cerr << "ERROR: the outputs differ for \"" << name << "\"\n";
    std::exit(EXIT_FAILURE);
  }

  const double ns_per_number = 1e9 / static_cast<double>(numbers.size());
  std::cout << std::left << std::setw(36) << name << std::right << std::fixed
            << std::setprecision(1) << std::setw(12) << time_operator * ns_per_number
            << std::setw(12) << time_oformat * ns_per_number
            << std::setprecision(2) << std::setw(10) << time_operator / time_oformat << std::endl;
}

int main(int argc, char* argv[])
{
  const std::size_t n = (argc > 1) ? std::stoul(argv[1]) : 1000000;
  const int repeat = (argc > 2) ? std::stoi(argv[2]) : 10;

  CGAL::Random random(0);
  std::vector<double> doubles(n);
  std::vector<float> floats(n);
  std::vector<int> ints(n);
  std::vector<std::size_t> indices(n);
  for(std::size_t i = 0; i < n; ++i) {
    doubles[i] = random.get_double(-1, 1);
    floats[i] = static_cast<float>(doubles[i]);
    ints[i] = random.get_int(-1000000, 1000000);
    indices[i] = static_cast<std::size_t>(random.get_int(0, 10000000));
  }

  std::cout << n << " numbers, best of " << repeat << " runs, in nanoseconds per number\n";
#ifdef CGAL_DISABLE_TO_CHARS
  std::cout << "CGAL_DISABLE_TO_CHARS is defined: oformat calls operator<<\n";
#endif
  std::cout << std::left << std::setw(36) << "" << std::right << std::setw(12) << "operator<<"
            << std::setw(12) << "oformat" << std::setw(10) << "speedup" << std::endl;

  benchmark("double, precision 6", doubles, repeat, [](std::ostream&) {});
  benchmark("double, precision 17", doubles, repeat, [](std::ostream& os) { os.precision(17); });
  benchmark("double, fixed, precision 6", doubles, repeat, [](std::ostream& os) { os << std::fixed; });
  benchmark("double, scientific, precision 17", doubles, repeat,
            [](std::ostream& os) { os.precision(17); os << std::scientific; });
  benchmark("float, precision 9", floats, repeat, [](std::ostream& os) { os.precision(9); });
  benchmark("int", ints, repeat, [](std::ostream&) {});
  benchmark("std::size_t", indices, repeat, [](std::ostream&) {});

  // formatting states for which oformat calls operator<<
  benchmark("double, showpos (no to_chars)", doubles, repeat,
            [](std::ostream& os) { os.precision(17); os << std::showpos; });
  benchmark("int, hex (no to_chars)", ints, repeat, [](std::ostream& os) { os << std::hex; });

  return EXIT_SUCCESS;
}
