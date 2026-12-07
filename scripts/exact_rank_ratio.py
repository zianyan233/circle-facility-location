"""Tight algebraic worst-case ratios of the five- and six-agent rational-weight rules."""

from itertools import combinations
from rank_attribution import matrices


def determinant(a):
    a = [row.copy() for row in a]
    n = len(a)
    sign = 1
    previous = 1
    for i in range(n - 1):
        t = next((k for k in range(i, n) if a[k][i]), None)
        if t is None:
            return 0
        if t != i:
            a[i], a[t] = a[t], a[i]
            sign = -sign
        for k in range(i + 1, n):
            for j in range(i + 1, n):
                x = a[k][j] * a[i][i] - a[k][i] * a[i][j]
                assert x % previous == 0
                a[k][j] = x // previous
        previous = a[i][i]
    return sign * a[-1][-1] if n else 1


def verify(n, w, A, B, D, C, cell, S0):
    # Bound = (A-B sqrt(D))/C. The rank of the matrix slope is at most two,
    # also after replacing a column with a constant or deleting rows and columns.
    def sign(a, b):
        if a == 0:
            return (b > 0) - (b < 0)
        if b == 0 or a * b > 0:
            return (a > 0) - (a < 0)
        diff = a * a - b * b * D
        return ((diff > 0) - (diff < 0)) * ((a > 0) - (a < 0))

    def det_sign(X, Y):
        Z = [[x - y for x, y in zip(a, b)] for a, b in zip(X, Y)]
        P = [[x + y for x, y in zip(a, b)] for a, b in zip(X, Y)]
        z0 = determinant(X)
        zn = determinant(Z)
        zp = determinant(P)
        # Twice the determinant is u + v*r + w*r^2.
        u, v, w = 2 * z0, zp - zn, zp + zn - 2 * z0
        return sign(
            u * C * C + v * A * C + w * (A * A + B * B * D), -v * B * C - 2 * w * A * B
        )

    attained = False
    for c, (p, M) in enumerate(matrices(n, w)):
        Y = [[2 * sum(w) * (a + b) for b in p] for a in p]
        X = [[-v for v in row] for row in M]
        for size in range(1, n + 1):
            for S in combinations(range(n), size):
                x = [[X[i][j] for j in S] for i in S]
                y = [[Y[i][j] for j in S] for i in S]
                if c == cell and S == S0:
                    assert det_sign(x, y) == 0 and any(p[j] > 0 for j in S)
                    # Adjugate column gives a one-signed, nonzero null vector.
                    cofs = []
                    for j in range(size):
                        minor = lambda a: [row[:j] + row[j + 1 :] for row in a[1:]]
                        cofs.append((-1) ** j * det_sign(minor(x), minor(y)))
                    assert min(cofs) > 0 or max(cofs) < 0
                    attained = True
                if any(
                    all(sign(X[i][j] * C + Y[i][j] * A, -Y[i][j] * B) >= 0 for j in S)
                    for i in S
                ):
                    continue
                original = det_sign(x, y)
                if not original:
                    continue
                for j in range(size):
                    changed = lambda t, value: [
                        row[:j] + [value] + row[j + 1 :] for row in t
                    ]
                    if det_sign(changed(x, -1), changed(y, 0)) != original:
                        break
                else:
                    raise ValueError(f"negative quadratic in cell {c}, support {S}")
    assert attained
    print(
        f"continuous n={n} weights={w}: tight ratio=({A}-{B}*sqrt({D}))/{C}; equality cell={cell} support={S0}"
    )


def verify_six_rank_pairs():
    """Evaluate all three rank pairs at the same profile over Q(sqrt(2))."""
    # Each reported ratio has the form (constant + radical*sqrt(2))/2.
    for rank, (constant, radical) in enumerate(((-9, 9), (4, -1), (11, -6))):
        weights = [int(i in (rank, 5 - rank)) for i in range(6)]
        counts, matrix = list(matrices(6, weights))[1]
        assert counts[2] > 0 or counts[5] > 0

        def difference(t):
            gaps = [0, 0, t - 1, 0, 0, 2 - t]
            cost = sum(gaps[i] * gaps[j] * matrix[i][j] for i in (2, 5) for j in (2, 5))
            baseline = 4 * sum(weights) * sum(p * z for p, z in zip(counts, gaps))
            return 2 * cost - (constant + radical * t) * baseline

        # A quadratic vanishes at sqrt(2) if its linear coefficient is zero
        # and its constant plus twice its quadratic coefficient is zero.
        left, middle, right = (difference(t) for t in (-1, 0, 1))
        assert left == right and left + right == middle


if __name__ == "__main__":
    verify(5, [0, 5, 8, 5, 0], 532, 7, 781, 270, 1, (1, 2, 4))
    verify(6, [0, 0, 1, 1, 0, 0], 11, 6, 2, 2, 1, (2, 5))
    verify_six_rank_pairs()
