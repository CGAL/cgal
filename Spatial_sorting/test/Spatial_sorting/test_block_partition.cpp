// Tests the partition and the selection used by the Hilbert sorts, on random
// data with few and with many distinct values, and on sorted and reversed data.
#include <CGAL/Spatial_sorting/internal/block_partition.h>

#include <algorithm>
#include <cassert>
#include <functional>
#include <iostream>
#include <random>
#include <vector>

void check(const std::vector<int>& v, std::mt19937& gen)
{
  const int n = int(v.size());
  std::vector<int> sorted(v);
  std::sort(sorted.begin(), sorted.end());

  // block_partition
  std::vector<int> a(v);
  const int pivot = (n == 0) ? 0 : v[gen() % n];
  auto m = CGAL::internal::block_partition(a.begin(), a.end(), [&](int x) { return x < pivot; });
  for(auto it = a.begin(); it != a.end(); ++it)
    assert((*it < pivot) == (it < m));
  std::sort(a.begin(), a.end());
  assert(a == sorted);

  // block_nth_element
  if(n == 0)
    return;
  for(int k : { 0, n / 2, n - 1, int(gen() % n) }) {
    std::vector<int> b(v);
    CGAL::internal::block_nth_element(b.begin(), b.begin() + k, b.end(), std::less<int>());
    assert(b[k] == sorted[k]);
    for(int i = 0; i < k; ++i)
      assert(b[i] <= b[k]);
    for(int i = k + 1; i < n; ++i)
      assert(b[i] >= b[k]);
    std::sort(b.begin(), b.end());
    assert(b == sorted);
  }
}

int main()
{
  std::mt19937 gen(1);
  for(int t = 0; t < 3000; ++t) {
    const int n = int(gen() % 3000);
    const int range = 1 + int(gen() % ((t % 3 == 0) ? 4 : 100000));
    std::vector<int> v(n);
    for(int& x : v)
      x = int(gen() % range);
    check(v, gen);
    std::sort(v.begin(), v.end());
    check(v, gen);
    std::reverse(v.begin(), v.end());
    check(v, gen);
  }
  std::cout << "done" << std::endl;
  return 0;
}
