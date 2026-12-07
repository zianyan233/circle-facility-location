"""Exact incentive comparisons for the distance-weighted pair on a geodesic circle."""

from fractions import Fraction as F
from itertools import combinations, combinations_with_replacement
from functools import cache
from cycle import Cycle


def search(m, n):
    def d(x, y):
        return min(abs(x - y), m - abs(x - y))

    @cache
    def expected(x, p):
        if len(set(p)) == 1:
            return F(d(x, p[0]))
        pairs = [(d(a, b), min(d(x, a), d(x, b))) for a, b in combinations(p, 2)]
        return F(sum(w * v for w, v in pairs), sum(w for w, v in pairs))

    # Rotation sends the potentially deviating agent to 0.
    checked = 0
    for others in combinations_with_replacement(range(m), n - 1):
        p = (0,) + others
        truth = expected(0, p)
        for z in range(1, m):
            checked += 1
            lie = expected(0, tuple(sorted((z,) + others)))
            if lie < truth:
                print(f"Global Pair C{m} n={n} profile={p}, 0 -> {z}: {truth} -> {lie}")
                return True
    print(f"Global Pair C{m} n={n}: all {checked} normalized deviations satisfy SP")
    return False


def grid_ratio(m, n):
    cycle = Cycle(m, n)
    best = F(1)
    witness = None
    for p in cycle.profiles:
        if len(set(p)) < 3:
            continue
        pairs = [
            (cycle.dist[a][b], sum(min(cycle.dist[x][a], cycle.dist[x][b]) for x in p))
            for a, b in combinations(p, 2)
            if a != b
        ]
        optimum = min(v for _, v in pairs)
        ratio = F(sum(w * v for w, v in pairs), optimum * sum(w for w, _ in pairs))
        if ratio > best:
            best = ratio
            witness = p
    print(f"Global Pair C{m} n={n}: exact grid sum ratio {best}, attained at {witness}")


if __name__ == "__main__":
    for n in (4, 5, 6):
        for m in (8, 12, 16, 24):
            if search(m, n):
                raise AssertionError("profitable grid deviation")
            grid_ratio(m, n)
