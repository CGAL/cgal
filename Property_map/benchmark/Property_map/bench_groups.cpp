// Groups of contiguous elements, as the children of an octree node:
// allocation, allocation after a single removal, and reuse of removed groups.
// Surface_mesh has no groups, so only the new and the experimental containers
// are compared. The experimental container has no `erase_group()`: a group is
// removed by erasing its elements one by one, and found again by its first-fit scan.
//
// Usage: bench_groups [N = 1000000] [group size = 8] [repeat = 3]

#include "bench_util.h"

using namespace bench;

int main(int argc, char** argv)
{
  const std::size_t N = argument(argc, argv, 1, 1000000);
  const std::size_t n = argument(argc, argv, 2, 8);
  const int repeat = int(argument(argc, argv, 3, 3));
  const std::size_t G = N / n;      // number of groups
  const std::size_t R = G / 10;     // groups removed and reused
  const auto removed_groups = random_subset(G, R, 42);

  auto new_with_groups = [&] {
    auto c = std::make_unique<New>();
    c->add_property<int>("depth");
    for(std::size_t g = 0; g < G; ++g)
      c->emplace_group(n);
    return c;
  };
  auto exp_with_groups = [&] {
    auto c = std::make_unique<Experimental>();
    c->add_property<int>("depth");
    for(std::size_t g = 0; g < G; ++g)
      c->emplace_group(n);
    return c;
  };

  // after one erase, each group allocation of the experimental container scans all N flags
  const double after_erase_scans = double(G) * double(N);
  const bool exp_after_erase = after_erase_scans < experimental_scan_limit;
  // reusing R groups: each search scans about N/2 flags
  const double reuse_scans = double(R) * double(N) / 2;
  const bool exp_reuse = reuse_scans < experimental_scan_limit;

  double t[3][2];
  t[0][0] = best_of(repeat, [] { auto c = std::make_unique<New>(); c->add_property<int>("depth"); return c; },
                    [&](auto& c) { for(std::size_t g = 0; g < G; ++g) c->emplace_group(n); });
  t[0][1] = best_of(repeat, [] { auto c = std::make_unique<Experimental>(); c->add_property<int>("depth"); return c; },
                    [&](auto& c) { for(std::size_t g = 0; g < G; ++g) c->emplace_group(n); });

  t[1][0] = best_of(repeat, [&] { auto c = new_with_groups(); c->erase(0); return c; },
                    [&](auto& c) { for(std::size_t g = 0; g < G; ++g) c->emplace_group(n); });
  t[1][1] = exp_after_erase
              ? best_of(repeat_for(after_erase_scans, repeat), [&] { auto c = exp_with_groups(); c->erase(0); return c; },
                        [&](auto& c) { for(std::size_t g = 0; g < G; ++g) c->emplace_group(n); })
              : skipped;

  t[2][0] = best_of(repeat, [&] {
                      auto c = new_with_groups();
                      for(std::size_t g : removed_groups) c->erase_group(g * n, n);
                      return c; },
                    [&](auto& c) { for(std::size_t r = 0; r < R; ++r) c->emplace_group(n); });
  t[2][1] = exp_reuse
              ? best_of(repeat_for(reuse_scans, repeat), [&] {
                          auto c = exp_with_groups();
                          for(std::size_t g : removed_groups)
                            for(std::size_t i = 0; i < n; ++i) c->erase(g * n + i);
                          return c; },
                        [&](auto& c) { for(std::size_t r = 0; r < R; ++r) c->emplace_group(n); })
              : skipped;

  std::cout << "N = " << N << " elements in " << G << " groups of " << n << ", " << R
            << " groups removed and reused, best of " << repeat << "\n\n";
  table_header();
  row("`emplace_group(n)` x N/n", t[0][0], t[0][1], not_applicable);
  row("same, after a single `erase()`", t[1][0], t[1][1], not_applicable);
  row("reuse of " + std::to_string(R) + " removed groups", t[2][0], t[2][1], not_applicable);
  return 0;
}
