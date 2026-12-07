"""Dihedral profile representatives, stabilizers, and distance costs on an even cycle."""

from itertools import combinations_with_replacement


class Cycle:
    def __init__(self, m, n):
        assert m % 2 == 0
        self.m, self.n = m, n
        self.dist = [
            [min(abs(i - j), m - abs(i - j)) for j in range(m)] for i in range(m)
        ]
        self.profiles, self.orbit, self.stabs = [], {}, []
        self.blocks, self.costs = [], []
        for p in combinations_with_replacement(range(m), n):
            if p in self.orbit:
                continue
            r = len(self.profiles)
            self.profiles.append(p)
            stab = []
            for sign in (1, -1):
                for b in range(m):
                    q = tuple(sorted((sign * x + b) % m for x in p))
                    self.orbit[q] = (r, sign, (-sign * b) % m)
                    if p == q:
                        stab.append((sign, b))
            self.stabs.append(stab)
            blocks = {
                tuple(sorted({(s * x + b) % m for s, b in stab})) for x in range(m)
            }
            self.blocks.append(sorted(blocks))
            self.costs.append([sum(self.dist[x][y] for x in p) for y in range(m)])
