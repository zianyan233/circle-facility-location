"""Continuous rotation-invariant PL attributions and exact quadratic verification."""

from fractions import Fraction as F
from itertools import product, combinations
from functools import lru_cache


def cells(n):
    # Coordinate 0 is the comparator report. On consecutive folded gaps each
    # other agent switches side just once, in the specified order.
    for bits in product((0, 1), repeat=n - 1):
        masks = [
            sum((b if i < j else 1 - b) << i for i, b in enumerate(bits))
            for j in range(n)
        ]
        yield masks


def matrices(n, weights):
    assert len(weights) == n and weights == weights[::-1] and min(weights) >= 0
    W = sum(weights)
    H = [0]
    for weight in weights:
        H.append(H[-1] + weight)
    for masks in cells(n):
        p = [v.bit_count() for v in masks]
        costs = []
        for i in range(n):
            row = []
            for j in range(n):
                c = (masks[i] & masks[j]).bit_count()
                b, d = p[i] - c, p[j] - c
                a = n - b - c - d
                twice_probability = W - H[a] + H[b] + H[c] - H[d]
                row.append(2 * W * p[i] + (n - 2 * p[i]) * twice_probability)
            costs.append(row)
        yield p, [[(costs[i][j] + costs[j][i]) for j in range(n)] for i in range(n)]


def solve_linear(A, b):
    rows = [list(map(F, row)) + [F(v)] for row, v in zip(A, b)]
    n = len(rows)
    for i in range(n):
        pivot = next((j for j in range(i, n) if rows[j][i]), None)
        if pivot is None:
            return None
        rows[i], rows[pivot] = rows[pivot], rows[i]
        for j in range(i + 1, n):
            if rows[j][i]:
                scale = rows[j][i] / rows[i][i]
                rows[j] = [x - scale * y for x, y in zip(rows[j], rows[i])]
    x = [F(0)] * n
    for i in reversed(range(n)):
        x[i] = (rows[i][-1] - sum(rows[i][j] * x[j] for j in range(i + 1, n))) / rows[
            i
        ][i]
    return x


@lru_cache(maxsize=20000)
def negative_witness(A):
    n = len(A)
    for i in range(n):
        if A[i][i] < 0:
            return tuple(F(j == i) for j in range(n))
    if min(map(min, A)) >= 0:
        return None
    for k in range(2, n + 1):
        for S in combinations(range(n), k):
            if any(all(A[i][j] >= 0 for j in S) for i in S):
                continue
            sub = [[A[i][j] for j in S] for i in S]
            x = solve_linear(sub, [-1] * k)
            if x and min(x) > 0:
                z = [F(0)] * n
                for i, t in zip(S, x):
                    z[i] = t / sum(x)
                return tuple(z)
    return None


def certify(n, weights, factor):
    for cell, (p, M) in enumerate(matrices(n, weights)):
        # M/(4W) is the symmetric cost matrix in units of agent counts.
        Q = tuple(
            tuple(
                factor.numerator * 2 * sum(weights) * (p[i] + p[j])
                - factor.denominator * M[i][j]
                for j in range(n)
            )
            for i in range(n)
        )
        witness = negative_witness(Q)
        if witness:
            return cell, witness
    return None


if __name__ == "__main__":
    for n, w, r in [
        (4, [0, 1, 1, 0], "5/4"),
        (5, [0, 5, 8, 5, 0], "623/500"),
        (6, [0, 0, 1, 1, 0, 0], "503/400"),
    ]:
        assert certify(n, w, F(r)) is None
        print(f"continuous n={n} rank weights={w} certified upper={r}")
