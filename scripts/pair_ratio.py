"""Exact continuous two-facility ratio for Global Pair at a fixed population."""

from fractions import Fraction as F
from functools import reduce
from itertools import combinations, product
from math import gcd
from rank_attribution import negative_witness


def verify(n, bound):
    pairs = list(combinations(range(n), 2))
    index = {edge: k for k, edge in enumerate(pairs)}

    def ix(a, b):
        return index[tuple(sorted((a, b)))]

    comparisons = [
        [(ix(i, a), ix(i, b)) for i in range(n) if i not in (a, b)] for a, b in pairs
    ]
    K = len(pairs)
    leaves = 0

    def check(V):
        nonlocal leaves
        W = [sum(v) for v in V]
        # Each possible opened report pair has one cost per vertex. The
        # downward chord of its concave cost is a valid lower comparator.
        lower = [
            [sum(min(v[i], v[j]) for i, j in terms) for terms in comparisons] for v in V
        ]
        total = [sum(v[j] for v in V) for j in range(K)]
        assignment = [
            [i if total[i] <= total[j] else j for i, j in terms]
            for terms in comparisons
        ]
        # Choosing the nearer site at the sum of vertex rays produces one
        # feasible assignment everywhere and therefore an upper numerator.
        upper = [[sum(v[j] for j in selected) for selected in assignment] for v in V]
        num = [[sum(a * b for a, b in zip(v, u)) for u in upper] for v in V]
        failures = []
        for e in range(K):
            # Homogeneous degree-two matrix; vertex scales need not agree.
            M = tuple(
                tuple(
                    bound.numerator * (W[i] * lower[j][e] + W[j] * lower[i][e])
                    - bound.denominator * (num[i][j] + num[j][i])
                    for j in range(n)
                )
                for i in range(n)
            )
            if min(map(min, M)) < 0 and negative_witness(M) is not None:
                failures.append(e)
        if not failures:
            leaves += 1
            return
        # Where the bound was inconclusive, refine a true nearest-site switch.
        for e in range(K):
            for i, j in comparisons[e]:
                f = [v[i] - v[j] for v in V]
                low, high = min(f), max(f)
                if low >= 0 or high <= 0:
                    continue
                p, q = f.index(low), f.index(high)
                mid = [high * a - low * b for a, b in zip(V[p], V[q])]
                scale = reduce(gcd, mid)
                mid = tuple(t // scale for t in mid)
                for pivot in (p, q):
                    new = V.copy()
                    new[pivot] = mid
                    check(new)
                return
        raise ValueError(f"negative exact quadratic at n={n}, bound={bound}, rays={V}")

    for bits in product(range(2), repeat=n - 1):
        V = []
        for h in range(n):
            loc = [0] + [b + int(i >= h) for i, b in enumerate(bits)]
            V.append(
                tuple(
                    min(abs(loc[a] - loc[b]), 2 - abs(loc[a] - loc[b]))
                    for a, b in pairs
                )
            )
        # The all-zero ray may occur at consensus. Splitting never uses it
        # because every distance comparison is zero there.
        check(V)
    print(
        f"Global Pair continuous n={n} upper={bound} verified leaves={leaves}",
        flush=True,
    )


if __name__ == "__main__":
    import sys

    verify(int(sys.argv[1]), F(sys.argv[2]))
