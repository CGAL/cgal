// Churn: rounds of removing C random live elements and adding C elements,
// then iteration over the live elements.
//
// Usage: bench_churn [N = 1000000] [rounds = 100] [percentage C of N = 1] [repeat = 3]

#include "bench_util.h"

using namespace bench;

volatile double sink = 0;

template <typename Elements>
std::array<double, 2> measure(std::size_t N, std::size_t rounds, std::size_t C, int repeat, bool run)
{
  if(!run)
    return { skipped, skipped };

  auto churn = [&](Elements& e) {
    std::vector<std::size_t> live(N);
    std::iota(live.begin(), live.end(), std::size_t(0));
    std::mt19937 rng(7);
    for(std::size_t r = 0; r < rounds; ++r) {
      for(std::size_t k = 0; k < C; ++k) {
        std::size_t j = std::uniform_int_distribution<std::size_t>(0, live.size() - 1)(rng);
        e.remove(live[j]);
        live[j] = live.back();
        live.pop_back();
      }
      for(std::size_t k = 0; k < C; ++k)
        live.push_back(e.add(k));
    }
  };

  std::array<double, 2> t;
  t[0] = best_of(repeat, [&] { return Filled<Elements>(N, {}); }, [&](auto& f) { churn(*f.e); });
  t[1] = best_of(repeat, [&] { Filled<Elements> f(N, {}); churn(*f.e); return f; },
                 [&](auto& f) { sink = sink + f.e->sum(); });
  return t;
}

int main(int argc, char** argv)
{
  const std::size_t N = argument(argc, argv, 1, 1000000);
  const std::size_t rounds = argument(argc, argv, 2, 100);
  const std::size_t percent = argument(argc, argv, 3, 1);
  const int repeat = int(argument(argc, argv, 4, 3));
  const std::size_t C = (std::max<std::size_t>)(1, N * percent / 100);

  // each insertion of the experimental container scans about N/2 flags
  const double churn_scans = double(rounds) * double(C) * double(N) / 2;
  const bool run_experimental = churn_scans < experimental_scan_limit;

  auto t_new = measure<New_elements>(N, rounds, C, repeat, true);
  auto t_exp = measure<Experimental_elements>(N, rounds, C, repeat_for(churn_scans, repeat), run_experimental);
  auto t_sm = measure<SM_elements>(N, rounds, C, repeat, true);

  std::cout << "N = " << N << ", " << rounds << " rounds of removing and adding C = " << C
            << " elements (" << percent << "%), best of " << repeat << "\n\n";
  table_header();
  row(std::to_string(rounds) + " x (remove C, add C)", t_new[0], t_exp[0], t_sm[0]);
  row("iterate over live elements after churn", t_new[1], t_exp[1], t_sm[1]);
  return 0;
}
