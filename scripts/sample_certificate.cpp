// Exact Bernstein coefficients for the three-cut bound in probe_report.md.
// All binomial coefficients below count samples of distinct artificial voters.
#include <algorithm>
#include <array>
#include <cstdint>
#include <cstdlib>
#include <iostream>
#include <numeric>
#include <stdexcept>
#include <vector>
using I = std::int64_t;
using Wide = __int128_t;

I choose(int n, int k) {
  if (k < 0 || k > n || n < 0)
    return 0;
  I value = 1;
  for (int i = 1; i <= k; i++)
    value = value * (n + 1 - i) / i;
  return value;
}
struct PairCost {
  I excess;
  I baseline;
};
int main(int argc, char **argv) {
  int L = argc > 1 ? std::atoi(argv[1]) : 40,
      k = argc > 2 ? std::atoi(argv[2]) : 7;
  if (L < 4 || L > 90 || k < 1 || k > 9 || k % 2 != 1 || k >= L)
    throw std::invalid_argument(
        "4 <= L <= 90, odd 1 <= k <= 9, k < L required");
  const I D = choose(L - 1, k);
  std::vector<I> H(L + 1);
  for (int r = 0; r <= L; r++)
    for (int j = (k + 1) / 2; j <= k; j++)
      H[r] += choose(r, j) * choose(L - 1 - r, k - j);
  auto directional = [&](int a, int b, int c, int d) {
    // Outside the reference semicircle in this direction are B,C.
    const int signed_total = L - 2 * (b + c);
    auto weighted = [&](int r, int sign) -> I {
      return (signed_total - sign * r) * H[r] + (r ? sign * r * H[r - 1] : 0);
    };
    return signed_total * D - weighted(a, 1) + weighted(b, -1) +
           weighted(c, -1) - weighted(d, 1);
  };
  // Precompute the costs for each pair of cuts from its four arc counts.
  int stride = L + 1;
  std::vector<PairCost> table(stride * stride * stride);
  auto index = [&](int b, int c, int d) {
    return (b * stride + c) * stride + d;
  };
  for (int b = 0; b <= L; b++)
    for (int c = 0; c <= L - b; c++)
      for (int d = 0; d <= L - b - c; d++) {
        int a = L - b - c - d;
        table[index(b, c, d)] = {directional(a, b, c, d) +
                                     directional(a, d, c, b),
                                 2 * D * (b + 2 * c + d)};
      }
  I num = 0, den = 1, checked = 0;
  std::array<int, 6> worst{};
  // x,y,z,w,v,u count 000,001,011,111,110,100, in circular order.
  for (int x = 0; x <= L; x++)
    for (int y = 0; y <= L - x; y++)
      for (int z = 0; z <= L - x - y; z++)
        for (int w = 0; w <= L - x - y - z; w++)
          for (int v = 0; v <= L - x - y - z - w; v++) {
            int u = L - x - y - z - w - v;
            auto ab = table[index(u, w + v, z)];
            auto bc = table[index(v, z + w, y)];
            auto ac = table[index(u + v, w, y + z)];
            I n = ab.excess + bc.excess + ac.excess;
            I d = ab.baseline + bc.baseline + ac.baseline;
            if (d == 0 && n != 0)
              throw std::logic_error("zero comparator");
            if (Wide(n) * den > Wide(num) * d) {
              num = n;
              den = d;
              worst = {x, y, z, w, v, u};
            }
            checked++;
          }
  if (checked != choose(L + 5, 5))
    throw std::logic_error("coverage");
  I g = std::gcd(num, den);
  std::cout << "iid PCD k=" << k << "  auxiliary L=" << L
            << "  compositions=" << checked
            << "  certified uniform upper=" << (num + den) / g << "/" << den / g
            << "  attaining coefficient:";
  for (int x : worst)
    std::cout << " " << x;
  std::cout << "\n";
}
