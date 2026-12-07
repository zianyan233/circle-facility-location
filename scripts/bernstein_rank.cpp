// Exact integer Bernstein certificate for a symmetric pair of sampled ranks.
#include <algorithm>
#include <array>
#include <cstdlib>
#include <functional>
#include <gmpxx.h>
#include <iostream>
#include <map>
#include <stdexcept>
#include <vector>
using Counts = std::array<int, 6>;
using Vec = std::vector<mpz_class>;
struct Step {
  int index;
  unsigned long coefficient;
};
struct Table {
  std::vector<int> offsets;
  std::vector<Step> terms;
};
int degree, ranklo, top, bot;
long long leaves = 0;
int maxdepth = 0;
const std::array<std::array<int, 3>, 6> bits = {
    {{0, 0, 0}, {0, 0, 1}, {0, 1, 1}, {1, 1, 1}, {1, 1, 0}, {1, 0, 0}}};
std::vector<Counts> counts;
std::map<Counts, int> ids;
Table maps[6][6];
long choose(int n, int k) {
  long t = 1;
  for (int i = 1; i <= k; i++)
    t = t * (n - i + 1) / i;
  return t;
}
int initial(const Counts &p) {
  int num = 0, base = 0, rankhi = degree - ranklo;
  for (int i = 0; i < 3; i++)
    for (int j = 0; j < 3; j++)
      if (i != j) {
        int cat[4] = {}, outside = 0;
        for (int t = 0; t < 6; t++) {
          int u = bits[t][i], v = bits[t][j];
          outside += p[t] * u;
          cat[v ? (u ? 2 : 3) : u] += p[t];
        }
        base += 4 * outside;
        for (int h = 0; h < 4; h++)
          if (cat[h]) {
            int H[4];
            for (int t = 0; t < 4; t++) {
              int x = cat[t] - (t == h);
              H[t] = (x >= ranklo) + (x >= rankhi);
            }
            int prob = 2 - H[0] + H[1] + H[2] - H[3];
            num += cat[h] * ((h == 1 || h == 2) ? 4 - prob : prob);
          }
      }
  return top * base - bot * num;
}
void visit(const Vec &B, int depth) {
  auto worst = std::min_element(B.begin(), B.end());
  if (*worst >= 0) {
    leaves++;
    maxdepth = std::max(depth, maxdepth);
    return;
  }
  if (depth > 100)
    throw std::logic_error("inconclusive");
  Counts p = counts[worst - B.begin()];
  int a = -1, b = -1;
  mpz_class best = 0;
  for (int i = 0; i < 6; i++)
    if (p[i])
      for (int j = i + 1; j < 6; j++)
        if (p[j]) {
          auto q = p, r = p;
          q[i]++;
          q[j]--;
          r[i]--;
          r[j]++;
          mpz_class s =
              (B[ids.at(q)] + B[ids.at(r)] - 2 * (*worst)) * p[i] * p[j];
          if (a < 0 || s > best) {
            a = i;
            b = j;
            best = s;
          }
        }
  if (a < 0)
    throw std::logic_error("negative vertex");
  for (int t = 0; t < 2; t++) {
    if (t)
      std::swap(a, b);
    Table &T = maps[a][b];
    if (T.offsets.empty()) {
      for (auto p : counts) {
        T.offsets.push_back(T.terms.size());
        int m = p[a];
        for (int j = 0; j <= m; j++) {
          T.terms.push_back({ids.at(p), static_cast<unsigned long>(choose(m, j))
                                            << (degree - m)});
          p[a]--;
          p[b]++;
        }
      }
      T.offsets.push_back(T.terms.size());
    }
    Vec V(counts.size());
    for (unsigned i = 0; i < V.size(); i++)
      for (int j = T.offsets[i]; j < T.offsets[i + 1]; j++) {
        const auto &s = T.terms[j];
        mpz_addmul_ui(V[i].get_mpz_t(), B[s.index].get_mpz_t(), s.coefficient);
      }
    visit(V, depth + 1);
  }
}
int main(int argc, char **argv) {
  if (argc != 5)
    return 1;
  degree = std::atoi(argv[1]) + 1;
  ranklo = std::atoi(argv[2]);
  top = std::atoi(argv[3]);
  bot = std::atoi(argv[4]);
  if (degree < 4 || degree > 22 || degree % 2 || ranklo < 1 ||
      2 * ranklo > degree || top < 1 || top > 100000 || bot < 1 || bot > 100000)
    return 1;
  Counts p{};
  Vec coefficients;
  std::function<void(int, int)> gen = [&](int i, int left) {
    if (i == 5) {
      p[i] = left;
      ids[p] = counts.size();
      counts.push_back(p);
      coefficients.emplace_back(initial(p));
      return;
    }
    for (int x = 0; x <= left; x++) {
      p[i] = x;
      gen(i + 1, left - x);
    }
  };
  gen(0, degree);
  visit(coefficients, 0);
  std::cout << "iid sample=" << degree - 1 << " ranks=" << ranklo << ","
            << degree - ranklo << " continuous upper=" << top << "/" << bot
            << " verified leaves=" << leaves << " maximum depth=" << maxdepth
            << " coefficients=" << counts.size() << "\n";
}
