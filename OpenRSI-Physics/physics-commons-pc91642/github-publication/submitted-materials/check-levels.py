# SPDX-License-Identifier: Apache-2.0
"""Exact finite diagnostics for the rational-level proof, using Python 3."""
from collections import deque
from fractions import Fraction
from itertools import product


def leading_terms():
    """Use z=s^-1, w=s^(k/l) and M=1 in the first mixed identity."""
    count = 0
    for k, ell, numerator in product(range(1, 20), range(1, 20), range(1, 10)):
        lam = Fraction(numerator, 10)
        beta = Fraction(k, ell)
        # lambda*z + ((lambda-1)*w + 1/z)*z'/w'
        terms = {Fraction(-1): lam + (1-lam)/beta}
        terms[-beta] = terms.get(-beta, 0) - 1/beta
        dominant = terms[min(terms)]
        assert (dominant > 0) == (beta < 1)
        assert (dominant < 0) == (beta > 1)
        assert (dominant == 0) == (ell == k)
        assert (1-lam) * lam > 0
        count += 1
    print("First mixed crossing, degree and rotation samples:", count)


def reflected_jets():
    """Check residues by Laurent multiplication. Small Gaussian integers are exact."""
    values = [complex(i, j) for i, j in product(range(-3, 4), repeat=2)]
    count = 0
    for b, e, root in product(values, values, (1, -1, 1j, -1j)):
        if not b:
            continue
        z = {-1: b, 0: 2-3j, 1: e}
        w = {h: v.conjugate() * (root if h == 1 else
                                root.conjugate() if h == -1 else 1)
             for h, v in z.items()}
        r = sum(h * z[h] * w[-h] for h in z)
        other = sum(h * w[h] * z[-h] for h in w)
        assert r == -other == -r.conjugate()
        count += 1
    print("Reflected Laurent jets:", count)


def crossings(shared):
    """Enumerate a finite relaxation with four labels on each side.

    Each label records (currently inside, residue in units of M). Allow
    arbitrary pairings of opposite statuses subject only to the necessary
    local residue tests and the update from Cauchy jumps.
    """
    infinite = (True, True, False, False, shared, shared, False, False)
    initial = set(product(*[[(False, 1)] if pole else [(False, 0), (True, 0)]
                            for pole in infinite]))
    todo, seen = deque(initial), set(initial)
    moves = blocked = 0
    while todo:
        state = todo.popleft()
        for pole, (inside, u) in zip(infinite, state):
            if inside:
                assert u == 0
            elif pole:
                assert u != 0
        for i, j in product(range(4), range(4, 8)):
            left, u = state[i]
            right, v = state[j]
            if left == right:
                continue
            eps = -1 if left else 1
            r = -eps * (u+v)
            poles = int(infinite[i]) + int(infinite[j])
            if poles == 2:
                assert r != 0 and r.imag == 0
                blocked += 1
                continue
            if (poles == 1) != (r != 0):
                continue
            new = list(state)
            new[i] = (not left, u+eps*r)
            new[j] = (not right, v+eps*r)
            assert (new[i][1], new[j][1]) == (-v, -u)
            nxt = tuple(new)
            if nxt not in seen:
                seen.add(nxt)
                todo.append(nxt)
            moves += 1
    assert moves > 0 and (blocked > 0) == shared
    print("Shared infinity" if shared else "Separate infinities",
          "- states, moves, forbidden double poles:", len(seen), moves, blocked)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    leading_terms()
    reflected_jets()
    crossings(False)
    crossings(True)
