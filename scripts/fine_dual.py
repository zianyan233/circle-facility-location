"""Verify a sparse rational dual in the supplied profile coordinates."""

from fractions import Fraction as F


def canonical(p, m):
    return min(
        (tuple(sorted((s * (x - b)) % m for x in p)), s, (-s * b) % m)
        for b in set(p)
        for s in (1, -1)
    )


def distance(m, x, y):
    return min((x - y) % m, (y - x) % m)


def stabilizer(p, m):
    return {
        (s, (-s * b) % m)
        for b in set(p)
        for s in (1, -1)
        if tuple(sorted(s * (x - b) % m for x in p)) == p
    }


def verify(cert):
    m = cert["m"]
    profiles = [tuple(p) for p in cert["profiles"]]
    assert (
        type(m) is int and m >= 2 and m % 2 == 0 and len(set(profiles)) == len(profiles)
    )
    assert all(
        len(p) == len(profiles[0])
        and p == tuple(sorted(p))
        and p[0] == 0
        and all(type(x) is int and 0 <= x < m for x in p)
        for p in profiles
    )
    assert len({canonical(p, m)[0] for p in profiles}) == len(profiles)
    g = [[0] * m for p in profiles]
    A = 0
    for r, v in cert["approx"]:
        assert type(v) is int and v >= 0
        p = profiles[r]
        cost = [sum(distance(m, x, y) for x in p) for y in range(m)]
        A += v * min(cost)
        for y in range(m):
            g[r][y] += v * cost[y]
    for r, x, z, q, s, b, v in cert["ic"]:
        p = list(profiles[r])
        assert type(v) is int and v >= 0 and x in p and 0 <= z < m and s in (-1, 1)
        p.remove(x)
        p.append(z)
        assert tuple(sorted((s * t + b) % m for t in p)) == profiles[q]
        for y in range(m):
            g[r][y] += v * distance(m, x, y)
            g[q][y] -= v * distance(m, (s * x + b) % m, y)
    low = F(0)
    for p, v in zip(profiles, g):
        group = stabilizer(p, m)
        low += F(
            min(sum(v[(s * y + b) % m] for s, b in group) for y in range(m)), len(group)
        )
    assert A > 0
    answer = low / A
    print(
        f"C{m}, n={len(profiles[0])}, profiles={len(profiles)}, welfare={len(cert['approx'])}, deviations={len(cert['ic'])}, certified lower={answer}",
        flush=True,
    )
    return answer
