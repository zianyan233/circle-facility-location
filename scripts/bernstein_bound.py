"""Exact adaptive Bernstein certificate on the simplex of six diameter membership counts."""

from fractions import Fraction as F
from functools import cache
from itertools import permutations, combinations
from math import comb


def compositions(total, length):
    if length == 1:
        yield (total,)
    else:
        for j in range(total + 1):
            for other in compositions(total - j, length - 1):
                yield (j,) + other


def verify(bound, slots=9, rank=5):
    # The independent evaluator contributes one more draw than the committee.
    assert slots % 2 == 1 and 1 <= rank <= (slots + 1) // 2
    degree = slots + 1
    types = ((0, 0, 0), (0, 0, 1), (0, 1, 1), (1, 1, 1), (1, 1, 0), (1, 0, 0))
    masks = tuple(compositions(degree, len(types)))
    ix = {p: i for i, p in enumerate(masks)}

    def coefficient(p):
        numerator = baseline = 0
        for i, j in permutations(range(3), 2):
            outside = sum(v for v, t in zip(p, types) if t[i])
            baseline += 4 * outside
            cat = [
                sum(v for v, t in zip(p, types) if (t[i], t[j]) == c)
                for c in [(0, 0), (1, 0), (1, 1), (0, 1)]
            ]
            for h, v in enumerate(cat):
                if not v:
                    continue
                cum = [
                    int(k - (l == h) >= rank) + int(k - (l == h) >= degree - rank)
                    for l, k in enumerate(cat)
                ]
                y = 2 - cum[0] + cum[1] + cum[2] - cum[3]
                numerator += v * (4 - y if h in (1, 2) else y)
        return bound.numerator * baseline - bound.denominator * numerator

    original = [coefficient(p) for p in masks]

    # Each child is obtained by linear substitution in one polar argument.
    # Use a single common factor 2^degree in every child so all signs are exact.
    @cache
    def transfers(i, j):
        rows = []
        for p in masks:
            u = list(p)
            m = u[i]
            terms = []
            for q in range(m + 1):
                terms.append((ix[tuple(u)], comb(m, q) << (degree - m)))
                u[i] -= 1
                u[j] += 1
            rows.append(terms)
        return rows

    leaves = depth_max = 0

    def visit(B, depth):
        nonlocal leaves, depth_max
        z = min(B)
        if z >= 0:
            leaves += 1
            depth_max = max(depth_max, depth)
            return
        if depth >= 80:
            raise ValueError("inconclusive or false bound")
        p = masks[B.index(z)]
        # Use the two directions whose second difference at the lowest
        # coefficient is largest. The center sign test is independent of this heuristic.
        candidate = None
        for i, j in combinations((i for i, v in enumerate(p) if v), 2):
            q = list(p)
            q[i] += 1
            q[j] -= 1
            r = list(p)
            r[i] -= 1
            r[j] += 1
            score = (B[ix[tuple(q)]] + B[ix[tuple(r)]] - 2 * z) * p[i] * p[j]
            if candidate is None or score > candidate[0]:
                candidate = score, i, j
        if candidate is None:
            raise ValueError("negative vertex")
        _, i, j = candidate
        for a, b in ((i, j), (j, i)):
            child = [sum(B[t] * f for t, f in row) for row in transfers(a, b)]
            visit(child, depth + 1)

    visit(original, 0)
    print(
        f"iid {slots} slots, symmetric ranks {rank} and {degree - rank}, all populations: upper={bound}, integer Bernstein leaves={leaves}, maximum depth={depth_max}, coefficients per leaf={len(masks)}",
        flush=True,
    )


if __name__ == "__main__":
    import argparse

    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("bound", nargs="?", type=F, default=F(11, 8))
    parser.add_argument("--slots", type=int, default=15)
    parser.add_argument("--rank", type=int, default=7)
    a = parser.parse_args()
    verify(a.bound, a.slots, a.rank)
