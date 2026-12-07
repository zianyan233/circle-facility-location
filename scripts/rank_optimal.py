"""Exact five-agent minimax certificate within the symmetric random-cut rank family."""

from fractions import Fraction as F
from itertools import combinations, product
from functools import lru_cache
from rank_attribution import matrices

# Polynomials in increasing powers. Only the sign at the designated real
# algebraic root is needed. Pseudodivision uses a positive leading coefficient.
P = (-129, 1613, -9050, 23786, -27189, 9945)
interval = (F(443877961713406, 10**15), F(443877961713409, 10**15))


def trim(a):
    v = list(a)
    while v and not v[-1]:
        v.pop()
    return tuple(v)


def add(a, b):
    return trim(
        (a[i] if i < len(a) else 0) + (b[i] if i < len(b) else 0)
        for i in range(max(len(a), len(b)))
    )


def scale(a, v):
    return trim(x * v for x in a)


def mul(a, b):
    r = [0] * (len(a) + len(b))
    for i, x in enumerate(a):
        for j, y in enumerate(b):
            r[i + j] += x * y
    return trim(r)


def at(a, x):
    v = F(0)
    for t in reversed(a):
        v = v * x + t
    return v


def enclosure(a, l, h):
    low = high = 0
    for t in reversed(a):
        v = [low * l, low * h, high * l, high * h]
        low = min(v) + t
        high = max(v) + t
    return low, high


assert at(P, interval[0]) * at(P, interval[1]) < 0
deriv = tuple(i * t for i, t in enumerate(P) if i)
v, w = enclosure(deriv, *interval)
assert v * w > 0


@lru_cache(None)
def sign(a):
    while len(a) >= len(P):
        k = len(a) - len(P)
        a = add(scale(a, P[-1]), (0,) * k + scale(P, -a[-1]))
    if not a:
        return 0
    l, h = interval
    for _ in range(120):
        v, w = enclosure(a, l, h)
        if v > 0:
            return 1
        if w < 0:
            return -1
        m = (l + h) / 2
        if at(P, l) * at(P, m) < 0:
            h = m
        else:
            l = m
    raise ArithmeticError("failed to separate signs")


def det(a):
    if not a:
        return (1,)
    if len(a) == 1:
        return a[0][0]
    r = ()
    for j, x in enumerate(a[0]):
        if x:
            sub = [row[:j] + row[j + 1 :] for row in a[1:]]
            r = add(r, scale(mul(x, det(sub)), (-1) ** j))
    return r


def verify_degree(numerator, denominator):
    """Check the minimal polynomial of the ratio at the isolated mixing weight."""
    coefficients = (439969, -1229139, 1269226, -576918, 102481, -3315)
    # Homogeneous Horner evaluation gives D^5 times the polynomial at N/D.
    value = (coefficients[-1],)
    denominator_power = (1,)
    for coefficient in reversed(coefficients[:-1]):
        denominator_power = mul(denominator_power, denominator)
        value = add(mul(value, numerator), scale(denominator_power, coefficient))
    assert sign(value) == 0
    for limit, side in ((124583431, 1), (124583433, -1)):
        assert sign(add(scale(numerator, 10**8), scale(denominator, -limit))) == side
    # A reducible quintic has a monic factor of degree one or two.
    prime = 19
    assert coefficients[-1] % prime != 0
    for degree in (1, 2):
        for prefix in product(range(prime), repeat=degree):
            divisor = (*prefix, 1)
            remainder = list(coefficients)
            for top in range(5, degree - 1, -1):
                leading = remainder[top]
                for j, coefficient in enumerate(divisor):
                    i = top - degree + j
                    remainder[i] = (remainder[i] - leading * coefficient) % prime
            assert any(remainder[:degree])


def verify():
    # r=N/D is the common binding ratio. D is positive at the isolated root.
    N = (63, -185, 133, -27)
    D = (48, -128, 64)
    assert sign(D) > 0
    verify_degree(N, D)
    weights = ([1, 0, 0, 0, 1], [0, 1, 0, 1, 0], [0, 0, 1, 0, 0])
    bases = [list(matrices(5, w)) for w in weights]
    attained = False
    for cell in range(16):
        p = bases[0][cell][0]

        def q(i, j, coeff):
            return add(scale(N, 4 * (p[i] + p[j])), scale(mul(D, coeff), -1))

        # Costs are four times M/(2W); middle pair has W=2, central atom W=1.
        costs = [
            [
                [bases[h][cell][1][i][j] * (2 if h == 2 else 1) for j in range(5)]
                for i in range(5)
            ]
            for h in range(3)
        ]
        M = [
            [
                q(i, j, (costs[1][i][j], costs[2][i][j] - costs[1][i][j]))
                for j in range(5)
            ]
            for i in range(5)
        ]
        for size in range(1, 6):
            for S in combinations(range(5), size):
                sub = [[M[i][j] for j in S] for i in S]
                if cell == 1 and S == (1, 2, 4):
                    assert sign(det(sub)) == 0
                    z = [
                        scale(
                            det([row[:j] + row[j + 1 :] for row in sub[1:]]), (-1) ** j
                        )
                        for j in range(size)
                    ]
                    assert (
                        len({sign(v) for v in z}) == 1
                        and sign(z[0]) != 0
                        and max(p[i] for i in S) > 0
                    )
                    # Every symmetric rank distribution is a mixture of these three.
                    for h in range(3):
                        value = ()
                        for a, i in enumerate(S):
                            for b, j in enumerate(S):
                                value = add(
                                    value,
                                    mul(mul(z[a], z[b]), q(i, j, (costs[h][i][j],))),
                                )
                        assert sign(value) == (-1 if h == 0 else 0)
                    attained = True
                if any(all(sign(v) >= 0 for v in row) for row in sub):
                    continue
                s = sign(det(sub))
                if not s:
                    continue
                for j in range(size):
                    if (
                        sign(det([row[:j] + [(-1,)] + row[j + 1 :] for row in sub]))
                        != s
                    ):
                        break
                else:
                    raise ValueError("negative quadratic on a support")
    assert attained
    print(
        "continuous n=5 symmetric random-cut rank optimum: t in (0.443877961713406,0.443877961713409); exact ratio=(-27*t^3+133*t^2-185*t+63)/(64*t^2-128*t+48); polynomial coefficients ascending",
        P,
    )


if __name__ == "__main__":
    verify()
