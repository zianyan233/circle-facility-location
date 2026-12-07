"""Verify matching primal lotteries and dual inequalities on an entire finite cycle."""

from collections import defaultdict
from fractions import Fraction
import gzip
import json


from cycle import Cycle


def deviations(cycle, index):
    profile = cycle.profiles[index]
    for true in set(profile):
        others = list(profile)
        others.remove(true)
        for lie in range(cycle.m):
            if lie != true:
                destination = tuple(sorted([*others, lie]))
                q, sign, offset = cycle.orbit[destination]
                yield true, q, (sign * true + offset) % cycle.m


def canonical_site(cycle, profile, site):
    return min((s * site + b) % cycle.m for s, b in cycle.stabs[profile])


def dual_value(cycle, certificate):
    m = cycle.m
    coefficients = [[0] * m for _ in cycle.profiles]
    baseline = 0
    for r, weight in certificate["approx"]:
        assert 0 <= r < len(cycle.profiles) and type(weight) is int and weight >= 0
        baseline += weight * min(cycle.costs[r])
        for j, cost in enumerate(cycle.costs[r]):
            coefficients[r][j] += weight * cost

    grouped = defaultdict(list)
    for r, x, q, y, weight in certificate["incentive"]:
        assert 0 <= r < len(cycle.profiles) and type(weight) is int and weight >= 0
        grouped[r].append((x, q, y, weight))
    for r, rows in grouped.items():
        legal = {
            (canonical_site(cycle, r, x), q, canonical_site(cycle, q, y))
            for x, q, y in deviations(cycle, r)
        }
        for x, q, y, weight in rows:
            assert (x, q, y) in legal
            for j in range(m):
                coefficients[r][j] += weight * cycle.dist[x][j]
                coefficients[q][j] -= weight * cycle.dist[y][j]

    assert baseline > 0
    support_minima = (
        min(Fraction(sum(row[j] for j in block), len(block)) for block in blocks)
        for row, blocks in zip(coefficients, cycle.blocks)
    )
    return sum(support_minima) / baseline


def primal_value(cycle, masses):
    assert len(masses) == len(cycle.profiles)
    # Each block entry is an integer weight PER VERTEX of the stabilizer orbit.
    # Store the distance numerators and their positive common denominator.
    expected = []
    for blocks, row in zip(cycle.blocks, masses):
        assert len(row) == len(blocks)
        assert all(type(v) is int and v >= 0 for v in row)
        weights = [0] * cycle.m
        for block, value in zip(blocks, row):
            for site in block:
                weights[site] = value
        denominator = sum(weights)
        assert denominator > 0
        costs = [
            sum(d * w for d, w in zip(distances, weights)) for distances in cycle.dist
        ]
        expected.append((costs, denominator))

    upper = Fraction(1)
    for r, profile in enumerate(cycle.profiles):
        costs, denominator = expected[r]
        numerator = sum(costs[x] for x in profile)
        optimum = min(cycle.costs[r])
        if optimum:
            upper = max(upper, Fraction(numerator, denominator * optimum))
        else:
            assert numerator == 0
        for x, q, y in deviations(cycle, r):
            other_costs, other_denominator = expected[q]
            assert costs[x] * other_denominator <= other_costs[y] * denominator
    return upper


def verify(path, expected_shape):
    with gzip.open(path, "rt") as handle:
        certificate = json.load(handle)
    m, n = certificate["m"], certificate["n"]
    assert (m, n) == expected_shape
    cycle = Cycle(m, n)
    lower = dual_value(cycle, certificate)
    upper = primal_value(cycle, certificate["mass"])
    assert 1 <= lower == upper
    print(
        f"C{m} n={n} lower={lower} upper={upper} exact_optimum=True RD_repair=0",
        flush=True,
    )
    return lower, upper
