#include <CGAL/Exact_predicates_inexact_constructions_kernel.h>
#include <CGAL/IO/polygon_soup_io.h>
#include <CGAL/Real_timer.h>

#include <algorithm>
#include <cstdlib>
#include <functional>
#include <iostream>
#include <limits>
#include <sstream>
#include <string>
#include <vector>

typedef CGAL::Exact_predicates_inexact_constructions_kernel     K;
typedef K::Point_3                                              Point_3;

// Writes a polygon soup in memory, with writers that use `CGAL::IO::oformat()`.
// The timings and the hashes of the outputs are to be compared with the ones of
// the same program compiled with CGAL_DISABLE_TO_CHARS.

template <class Write>
void benchmark(const std::string& name, int repeat, const Write& write)
{
  double best_time = (std::numeric_limits<double>::max)();
  std::string output;

  for(int i = 0; i < repeat; ++i) {
    std::ostringstream os;

    CGAL::Real_timer timer;
    timer.start();
    const bool ok = write(os);
    timer.stop();

    if(!ok) {
      std::cerr << "ERROR: cannot write \"" << name << "\"\n";
      std::exit(EXIT_FAILURE);
    }
    best_time = (std::min)(best_time, timer.time());
    output = os.str();
  }

  std::cout << name << ": " << best_time << " seconds, " << output.size() << " bytes, hash "
            << std::hash<std::string>()(output) << std::endl;
}

int main(int argc, char* argv[])
{
  const std::string filename = (argc > 1) ? argv[1] : CGAL::data_file_path("meshes/refined_elephant.off");
  const int repeat = (argc > 2) ? std::stoi(argv[2]) : 10;

  std::vector<Point_3> points;
  std::vector<std::vector<std::size_t> > polygons;
  if(!CGAL::IO::read_polygon_soup(filename, points, polygons)) {
    std::cerr << "Error reading " << filename << "\n";
    return EXIT_FAILURE;
  }

  std::cout << points.size() << " points and " << polygons.size() << " polygons, best of " << repeat << " runs\n";
#ifdef CGAL_DISABLE_TO_CHARS
  std::cout << "CGAL_DISABLE_TO_CHARS is defined\n";
#endif

  for(int precision : {6, 17}) {
    const std::string suffix = ", precision " + std::to_string(precision);
    const auto np = CGAL::parameters::stream_precision(precision);

    benchmark("write_OFF" + suffix, repeat,
              [&](std::ostream& os) { return CGAL::IO::write_OFF(os, points, polygons, np); });
    benchmark("write_OBJ" + suffix, repeat,
              [&](std::ostream& os) { return CGAL::IO::write_OBJ(os, points, polygons, np); });
  }

  return EXIT_SUCCESS;
}
