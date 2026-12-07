// Continuous Global Pair welfare checker. Compile with -O3 -ftrapv -lgmpxx
// -lgmp. Distances on each ray are homogeneous coordinates. The explicit ray
// cap protects all 64-bit bilinear expressions. Determinants use arbitrary
// integers.
#include <algorithm>
#include <array>
#include <cstdlib>
#include <gmpxx.h>
#include <iostream>
#include <numeric>
#include <stdexcept>
using I = long long;
constexpr int N = 6, K = 15;
using Ray = std::array<I, K>;
using Cone = std::array<Ray, N>;
using Mat = std::array<std::array<I, N>, N>;
int n, k, top, bot, edge[N][N], a[K], b[K];
unsigned long long nodes = 0, leaves = 0;
I peak = 0;
mpz_class det(mpz_class M[N][N], int n) {
  mpz_class d = 1;
  int sign = 1;
  for (int i = 0; i < n - 1; i++) {
    int p = i;
    while (p < n && M[p][i] == 0)
      ++p;
    if (p == n)
      return 0;
    if (p != i) {
      for (int j = i; j < n; j++)
        swap(M[p][j], M[i][j]);
      sign = -sign;
    }
    for (int t = i + 1; t < n; t++)
      for (int j = i + 1; j < n; j++)
        M[t][j] = (M[t][j] * M[i][i] - M[t][i] * M[i][j]) / d;
    d = M[i][i];
  }
  return sign * M[n - 1][n - 1];
}
bool copositive(const Mat &M) {
  for (int i = 0; i < n; i++)
    if (M[i][i] < 0)
      return false;
  for (int mask = 1; mask < (1 << n); mask++) {
    int list[N], t = 0;
    for (int i = 0; i < n; i++)
      if (mask >> i & 1)
        list[t++] = i;
    if (t < 2)
      continue;
    bool eligible = true;
    for (int i = 0; i < t; i++) {
      bool negative = false;
      for (int j = 0; j < t; j++)
        negative |= M[list[i]][list[j]] < 0;
      if (!negative) {
        eligible = false;
        break;
      }
    }
    if (!eligible)
      continue;
    bool witness = true;
    int sign = 0;
    for (int col = -1; col < t; col++) {
      mpz_class X[N][N];
      for (int i = 0; i < t; i++)
        for (int j = 0; j < t; j++)
          X[i][j] = j == col ? -1L : static_cast<long>(M[list[i]][list[j]]);
      int s = sgn(det(X, t));
      if (!s || (col >= 0 && s != sign)) {
        witness = false;
        break;
      }
      sign = s;
    }
    if (witness)
      return false;
  }
  return true;
}
void check(const Cone &V, int benchmark, int allocation, int start) {
  ++nodes;
  I W[N]{}, cost[N]{}, total[K]{};
  for (int h = 0; h < n; h++) {
    int t = 0;
    for (int j = 0; j < k; j++) {
      total[j] += V[h][j];
      W[h] += V[h][j];
    }
    for (int i = 0; i < n; i++)
      if (i != a[benchmark] && i != b[benchmark]) {
        int site = (allocation >> t++ & 1) ? a[benchmark] : b[benchmark];
        cost[h] += V[h][edge[site][i]];
      }
  }
  // For each source ray separately, upper-bound each nearest-site cost
  // by assigning an agent to either opened site. Try both the barycenter
  // and the source ray, breaking ties by the barycenter.
  for (int rule = 0; rule < 2; rule++) {
    Mat U{}, M{};
    for (int i = 0; i < n; i++)
      for (int e = 0; e < k; e++)
        if (V[i][e]) {
          for (int q = 0; q < n; q++)
            if (q != a[e] && q != b[e]) {
              int l = edge[q][a[e]], r = edge[q][b[e]];
              int win = total[l] <= total[r] ? l : r;
              if (rule && V[i][l] != V[i][r])
                win = V[i][l] < V[i][r] ? l : r;
              for (int j = 0; j < n; j++)
                U[i][j] += V[i][e] * V[j][win];
            }
        }
    bool simple = true;
    for (int i = 0; i < n; i++)
      for (int j = 0; j < n; j++) {
        M[i][j] =
            top * (W[i] * cost[j] + W[j] * cost[i]) - bot * (U[i][j] + U[j][i]);
        simple &= M[i][j] >= 0;
      }
    if (simple || copositive(M)) {
      leaves++;
      return;
    }
  }
  int id = 0, selected = -1, savep = -1, saveq = -1;
  I best = 0;
  Ray saved{};
  for (int pass = 0; pass < 2 && selected < 0; pass++) {
    id = 0;
    for (int e = 0; e < k; e++)
      for (int i = 0; i < n; i++)
        if (i != a[e] && i != b[e]) {
          int key = id++;
          if (pass == 0 && key != start)
            continue;
          int l = edge[i][a[e]], r = edge[i][b[e]];
          auto f = [&](int t) { return V[t][l] - V[t][r]; };
          for (int p = 0; p < n; p++)
            if (f(p) > 0)
              for (int q = 0; q < n; q++)
                if (f(q) < 0) {
                  Ray mid{};
                  for (int j = 0; j < k; j++)
                    mid[j] = f(p) * V[q][j] - f(q) * V[p][j];
                  I d = std::accumulate(mid.begin(), mid.end(), 0LL,
                                        std::gcd<I, I>);
                  I score = 0;
                  for (I &x : mid) {
                    x /= d;
                    score += x;
                  }
                  if (selected < 0 || score < best) {
                    selected = key;
                    best = score;
                    saved = mid;
                    savep = p;
                    saveq = q;
                  }
                }
        }
  }
  if (selected >= 0) {
    for (I x : saved)
      peak = std::max(peak, x);
    if (peak > 5000000)
      throw std::overflow_error("ray exceeds proven fixed-width bound");
    for (int t : {savep, saveq}) {
      Cone next = V;
      next[t] = saved;
      check(next, benchmark, allocation, selected);
    }
    return;
  }
  throw std::logic_error("negative exact quadratic on a fully resolved cone");
}
int main(int argc, char **argv) {
  if (argc != 4)
    return 1;
  n = std::atoi(argv[1]);
  top = std::atoi(argv[2]);
  bot = std::atoi(argv[3]);
  if (n < 3 || n > N || top < 1 || top > 12 || bot < 1 || bot > 5)
    return 1;
  for (int i = 0; i < n; i++)
    for (int j = i + 1; j < n; j++) {
      a[k] = i;
      b[k] = j;
      edge[i][j] = edge[j][i] = k++;
    }
  for (int bits = 0; bits < (1 << (n - 1)); bits++) {
    Cone V{};
    for (int h = 0; h < n; h++) {
      int loc[N]{};
      for (int i = 1; i < n; i++)
        loc[i] = ((bits >> (i - 1)) & 1) + (i - 1 >= h);
      for (int j = 0; j < k; j++) {
        int d = std::abs(loc[a[j]] - loc[b[j]]);
        V[h][j] = std::min(d, 2 - d);
      }
    }
    for (int e = 0; e < k; e++)
      for (int al = 0; al < (1 << (n - 2)); al++)
        check(V, e, al, -1);
  }
  std::cout << "Global Pair continuous n=" << n << " certified upper=" << top
            << "/" << bot << " nodes=" << nodes << " leaves=" << leaves
            << " max ray entry=" << peak << "\n";
}
