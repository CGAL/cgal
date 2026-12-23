// Garbage collection of the new container, with both policies, compared with
// Surface_mesh::collect_garbage() on a mesh made of vertices only.
// The experimental container has no garbage collection.
//
// Usage: bench_garbage_collection [N = 1000000] [repeat = 5]

#include "bench_util.h"

using namespace bench;

int main(int argc, char** argv)
{
  const std::size_t N = argument(argc, argv, 1, 1000000);
  const int repeat = int(argument(argc, argv, 2, 5));

  std::cout << "N = " << N << ", best of " << repeat << "\n\n"
            << "| Removed | new, `KEEP_ORDER` [ms] | new, `FILL_FROM_END` [ms] | Surface_mesh [ms] | Surface_mesh / `KEEP_ORDER` | Surface_mesh / `FILL_FROM_END` |\n"
            << "|---:|---:|---:|---:|---:|---:|\n";

  for(std::size_t percent : { 1, 10, 50, 90 }) {
    const auto removed = random_subset(N, N * percent / 100, 42);
    double keep = best_of(repeat, [&] { return Filled<New_elements>(N, removed); },
                          [&](auto& f) { f.e->c.collect_garbage(CGAL::Garbage_collection::KEEP_ORDER); });
    double fill = best_of(repeat, [&] { return Filled<New_elements>(N, removed); },
                          [&](auto& f) { f.e->c.collect_garbage(CGAL::Garbage_collection::FILL_FROM_END); });
    double sm = best_of(repeat, [&] { return Filled<SM_elements>(N, removed); },
                        [&](auto& f) { f.e->m.collect_garbage(); });
    std::cout << "| " << percent << "% | " << cell(keep) << " | " << cell(fill) << " | " << cell(sm)
              << " | " << ratio(sm, keep) << " | " << ratio(sm, fill) << " |" << std::endl;
  }
  return 0;
}
