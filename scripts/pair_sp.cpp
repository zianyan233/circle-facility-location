// Cubic Bernstein certificate for unilateral SP of Global Pair on the circle.
// Circle length is four. Coordinates of a point relative to truth 0 have
// radius t or 2-t and either sign, with all t's globally sorted in [0,1].
#include <algorithm>
#include <array>
#include <cstdint>
#include <cstdlib>
#include <iostream>
#include <stdexcept>
#include <vector>
using I = std::int64_t;
constexpr int MAXN = 8;
struct Tensor {
  I c[MAXN][MAXN][MAXN]{};
};
int n;
I cells = 0, leaves = 0;

int dist(int x, int y) {
  int d = std::abs(x - y);
  return std::min(d, 4 - d);
}

bool positive(const Tensor &T) {
  for (int i = 0; i <= n; i++)
    for (int j = i; j <= n; j++)
      for (int k = j; k <= n; k++)
        if (T.c[i][j][k] < 0)
          return false;
  leaves++;
  return true;
}

Tensor make_tensor(int pattern, int liar) {
  int loc[MAXN][MAXN]{}, radius[MAXN][MAXN]{}, WplusS[MAXN]{}, delta[MAXN]{};
  I A[MAXN][MAXN]{}, B[MAXN][MAXN]{};
  for (int h = 0; h <= n; h++) {
    for (int i = 0; i < n; i++) {
      int t = i >= h, type = (pattern >> (2 * i)) & 3;
      int r = (type & 1) ? 2 - t : t;
      radius[h][i] = r;
      loc[h][i] = (type & 2) ? (4 - r) % 4 : r;
    }
    for (int i = 0; i < n; i++)
      if (i != liar) {
        WplusS[h] += radius[h][i];
        delta[h] += dist(loc[h][i], loc[h][liar]) - radius[h][i];
        for (int j = 0; j < i; j++)
          if (j != liar)
            WplusS[h] += dist(loc[h][i], loc[h][j]);
      }
  }
  for (int h = 0; h <= n; h++)
    for (int g = 0; g <= n; g++)
      for (int i = 0; i < n; i++)
        if (i != liar) {
          B[h][g] += dist(loc[h][i], loc[h][liar]) *
                     std::min(radius[g][i], radius[g][liar]);
          for (int j = 0; j < i; j++)
            if (j != liar)
              A[h][g] += dist(loc[h][i], loc[h][j]) *
                         std::min(radius[g][i], radius[g][j]);
        }
  Tensor T{};
  auto polar = [&](int i, int j, int k) {
    return B[i][j] * WplusS[k] - A[i][j] * delta[k];
  };
  for (int i = 0; i <= n; i++)
    for (int j = 0; j <= n; j++)
      for (int k = 0; k <= n; k++)
        T.c[i][j][k] = polar(i, j, k) + polar(i, k, j) + polar(j, i, k) +
                       polar(j, k, i) + polar(k, i, j) + polar(k, j, i);
  return T;
}
int main(int argc, char **argv) {
  n = argc == 2 ? std::atoi(argv[1]) : 4;
  if (n < 3 || n > 7)
    throw std::invalid_argument("choose 3..7");
  I unresolved = 0;
  for (int pattern = 0; pattern < (1 << (2 * n)); pattern++)
    for (int liar = 0; liar < n; liar++) {
      if ((pattern >> (2 * liar)) & 2)
        continue; // reflect the misreport to the positive half
      cells++;
      if (!positive(make_tensor(pattern, liar))) {
        if (!unresolved)
          std::cout << "first unresolved pattern " << pattern << ", liar "
                    << liar << "\n";
        unresolved++;
      }
    }
  std::cout << "Global Pair n=" << n << " continuous SP cells=" << cells
            << " positive leaves=" << leaves << " depth=0"
            << " unresolved=" << unresolved << "\n";
  return unresolved != 0;
}
