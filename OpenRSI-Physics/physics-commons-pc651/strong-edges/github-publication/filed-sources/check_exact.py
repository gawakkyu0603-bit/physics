"""Verify harmonic projection and its first derivative using exact rational weights."""
from fractions import Fraction
from itertools import product
from math import prod


def weight(spins, bonds, fields):
    agreement = (q for u, v, q in bonds if spins[u] == spins[v])
    positive = (q for q, spin in zip(fields, spins) if spin == 1)
    return prod(agreement, start=Fraction(1)) * prod(positive, start=Fraction(1))


def flipped(spins, i):
    return spins[:i] + (-spins[i],) + spins[i + 1:]


def exact_projection(n, bonds, fields, pairs):
    states = list(product((-1, 1), repeat=n))
    sectors = list(product((-1, 1), repeat=len(pairs)))
    weights = {state: weight(state, bonds, fields) for state in states}
    broken = {state: sum(state[u] != state[v] for u, v in pairs) for state in states}

    def consistent(state, sector):
        return all(state[u] != state[v] or state[u] == sign
                   for (u, v), sign in zip(pairs, sector))

    harmonic = {(state, sector): Fraction(int(consistent(state, sector)), 2 ** broken[state])
                for state in states for sector in sectors}
    aligned = {sector: [s for s in states if broken[s] == 0 and consistent(s, sector)]
               for sector in sectors}
    sector_mass = {sector: sum(weights[s] for s in group) for sector, group in aligned.items()}
    projected = {(s, t): Fraction(0) for s in sectors for t in sectors}
    for state in states:
        flips = []
        for i in range(n):
            other = flipped(state, i)
            d = broken[other] - broken[state]
            if d == 1:
                rate, derivative = Fraction(0), weights[other] / weights[state]
            elif d == -1:
                rate, derivative = Fraction(1), -weights[state] / weights[other]
            else:
                rate = weights[other] / (weights[state] + weights[other])
                derivative = Fraction(0)
            flips.append((other, rate, derivative))
        assert sum(harmonic[state, sector] for sector in sectors) == 1
        for target in sectors:
            changes = [(rate, derivative, harmonic[other, target] - harmonic[state, target])
                       for other, rate, derivative in flips]
            assert sum(rate * dh for rate, _, dh in changes) == 0
            if broken[state] == 0:
                origin = tuple(state[u] for u, _ in pairs)
                projected[origin, target] += (
                    weights[state] / sector_mass[origin] * sum(drate * dh for _, drate, dh in changes)
                )
    for origin in sectors:
        expected = {target: Fraction(0) for target in sectors}
        for i, (u, v) in enumerate(pairs):
            mass = sum(
                weights[state] for state in states if state[u] != state[v]
                and all(j == i or state[a] == state[b] == origin[j]
                        for j, (a, b) in enumerate(pairs))
            )
            target = flipped(origin, i)
            expected[target] = mass / (2 * sector_mass[origin])
        expected[origin] = -sum(expected.values())
        for target in sectors:
            assert projected[origin, target] == expected[target]
            assert sector_mass[origin] * projected[origin, target] == sector_mass[target] * projected[target, origin]
    return weights, projected


if __name__ == "__main__":
    q = Fraction
    bonds = [(0, 1, q(3)), (1, 3, q(2)), (0, 2, q(4)), (2, 3, q(5)), (1, 2, q(7, 3))]
    weights, rates = exact_projection(4, bonds, [1] * 4, [(0, 3)])
    c0 = sum(w * s[0] * s[3] for s, w in weights.items()) / sum(weights.values())
    coefficient = rates[(-1,), (1,)] + rates[(1,), (-1,)]
    assert c0 == q(351, 574) and coefficient == 2 * (1 - c0) / (1 + c0) == q(446, 925)
    print("One strong bond: c0 =", c0, "gap coefficient =", coefficient)

    bonds = [(0, 1, q(3, 2)), (1, 2, q(6, 7)), (2, 4, q(3)), (3, 6, q(2, 3)),
             (2, 5, q(9, 4)), (1, 5, q(5, 2)), (4, 6, q(3, 5))]
    fields = [q(2), q(1), q(4, 7), q(3, 2), q(9, 8), q(1), q(7, 4)]
    _, rates = exact_projection(7, bonds, fields, [(1, 6), (3, 5), (0, 4)])
    entry = rates[(-1, -1, -1), (-1, -1, 1)]
    assert entry == q(5143, 4272)
    print("Three strong bonds: 128 harmonic rows and 64 projected entries verified; --- to --+ =", entry)
