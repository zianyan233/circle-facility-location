"""Independent exact check of the all-population, sampled-PCD upper certificate.

Compute the directed costs by conditioning on the evaluator's category, then
enumerate the six ordered semicircle membership counts. The default checks the
claimed rational endpoint by integer cross products (no floating arithmetic).
"""

from functools import lru_cache
from fractions import Fraction
from math import comb


def check(population=90, k=9, bound=Fraction(887432267657, 635627275767)):
    assert population > k and k % 2
    D = comb(population - 1, k)

    def C(n, j):
        return comb(n, j) if 0 <= j <= n else 0

    H = [
        sum(C(r, j) * C(population - 1 - r, k - j) for j in range(k // 2 + 1, k + 1))
        for r in range(population)
    ]

    @lru_cache(None)
    def pair(b, c, d):
        # Categories in circle order; bits refer to cuts I and J.
        counts = [population - b - c - d, b, c, d]
        I = [0, 1, 1, 0]
        J = [0, 0, 1, 1]
        comparison = sum(v * (s + t) for v, s, t in zip(counts, I, J))
        twice_cost = 0
        for i, multiplicity in enumerate(counts):
            if multiplicity == 0:
                continue
            other = [v - int(j == i) for j, v in enumerate(counts)]
            a, b1, c1, d1 = map(H.__getitem__, other)
            # For J as starting diameter, the I-outside semicircle is either
            # the middle block B+C or the two end blocks B and C.
            prob_I = D - a - d1 + b1 + c1
            prob_J = D - a - b1 + d1 + c1
            cost_I = 2 * D - prob_I if I[i] else prob_I
            cost_J = 2 * D - prob_J if J[i] else prob_J
            twice_cost += multiplicity * (cost_I + cost_J)
        return bound.numerator * (2 * D) * comparison - bound.denominator * twice_cost

    # For each fixed first four counts, the fifth count ranges over a line.
    # Every composition is included. Comparing integer slacks avoids division.
    table = {
        (b, c, d): pair(b, c, d)
        for b in range(population + 1)
        for c in range(population - b + 1)
        for d in range(population - b - c + 1)
    }
    checked = 0
    for start in range(population + 1):
        for y in range(population - start + 1):
            for z in range(population - start - y + 1):
                for w in range(population - start - y - z + 1):
                    rest = population - start - y - z - w
                    fixed = table[rest, w, y + z]
                    for v in range(rest + 1):
                        slack = table[rest - v, w + v, z] + table[v, w + z, y] + fixed
                        if slack < 0:
                            raise AssertionError((start, y, z, w, v, rest - v, slack))
                    checked += rest + 1
    assert checked == comb(population + 5, 5)
    assert bound < Fraction(7, 5)
    print(
        f"iid PCD({k}), L={population}: {checked} compositions verified; continuous upper {bound} < 7/5"
    )


if __name__ == "__main__":
    check()
