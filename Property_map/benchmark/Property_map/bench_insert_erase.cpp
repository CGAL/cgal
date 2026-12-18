// Insertion, removal, reuse of removed indices, size(), iteration and move,
// for the new container, the experimental container and Surface_mesh vertices.
//
// Usage: bench_insert_erase [N = 1000000] [percentage of removed elements = 10] [repeat = 3]

#include "bench_util.h"

using namespace bench;

volatile double sink = 0;

template <typename Elements, typename Move>
std::array<double, 6> measure(std::size_t N, const std::vector<std::size_t>& removed, int repeat,
                              bool reinsert, int reinsert_repeat, Move move)
{
  const std::size_t K = removed.size();
  std::array<double, 6> t;
  t[0] = best_of(repeat, [] { return std::make_unique<Elements>(); },
                 [&](auto& e) { for(std::size_t k = 0; k < N; ++k) e->add(k); });
  t[1] = best_of(repeat, [&] { return Filled<Elements>(N, removed); },
                 [&](auto& f) { for(int r = 0; r < 1000; ++r) sink = sink + double(f.e->size()); });
  t[2] = best_of(repeat, [&] { return Filled<Elements>(N, {}); },
                 [&](auto& f) { for(std::size_t v : removed) f.e->remove(v); });
  t[3] = best_of(repeat, [&] { return Filled<Elements>(N, removed); },
                 [&](auto& f) { sink = sink + f.e->sum(); });
  t[4] = reinsert ? best_of(reinsert_repeat, [&] { return Filled<Elements>(N, removed); },
                            [&](auto& f) { for(std::size_t k = 0; k < K; ++k) f.e->add(k); })
                  : skipped;
  t[5] = best_of(repeat, [&] { return Filled<Elements>(N, removed); },
                 [&](auto& f) { move(*f.e); });
  return t;
}

int main(int argc, char** argv)
{
  const std::size_t N = argument(argc, argv, 1, 1000000);
  const std::size_t percent = argument(argc, argv, 2, 10);
  const int repeat = int(argument(argc, argv, 3, 3));
  const std::size_t K = N * percent / 100;
  const auto removed = random_subset(N, K, 42);

  // re-inserting K elements scans about N/2 flags per insertion in the experimental container
  const double reinsert_scans = double(K) * double(N) / 2;
  const bool experimental_reinsert = reinsert_scans < experimental_scan_limit;

  auto t_new = measure<New_elements>(N, removed, repeat, true, repeat,
                                     [](New_elements& e) { New tmp; tmp = std::move(e.c); });
  auto t_exp = measure<Experimental_elements>(N, removed, repeat, experimental_reinsert,
                                              repeat_for(reinsert_scans, repeat),
                                              [](Experimental_elements& e) { Experimental tmp; tmp = std::move(e.c); });
  auto t_sm = measure<SM_elements>(N, removed, repeat, true, repeat,
                                   [](SM_elements& e) { SM tmp; tmp = std::move(e.m); });

  std::cout << "N = " << N << ", K = " << K << " removed (" << percent << "%), best of " << repeat << "\n\n";
  table_header();
  const char* names[] = { "insert N", "`size()` x 1000", "erase K", "iterate over live elements",
                          "re-insert K into removed slots", "move assignment" };
  for(int r = 0; r < 6; ++r)
    row(names[r], t_new[r], t_exp[r], t_sm[r]);
  return 0;
}
