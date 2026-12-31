"""Exact independent sample checks for PC-91583. Python 3.9+, standard library.

Build real and imaginary generator columns directly from sorted occupations.
A rank lower bound is certified by reducing the real entries of the matrix
in a cyclotomic ring at a primitive root of the same order in a prime field.
No rephasing, row-difference formula, or closed-form occupation index is used.
"""
from itertools import combinations, combinations_with_replacement, count
from math import comb, isqrt, lcm, prod


def require(ok):
    if not ok:
        raise ArithmeticError("verification failed")


def prime(n):
    return n >= 2 and all(n % a for a in range(2, isqrt(n) + 1))


def field(order):
    """Find p and a root t of exact order 'order' modulo p."""
    p = next(k * order + 1 for k in count(1) if prime(k * order + 1))
    divisors = [q for q in range(2, order + 1) if order % q == 0 and prime(q)]
    for a in range(2, p):
        t = pow(a, (p - 1) // order, p)
        if all(pow(t, order // q, p) != 1 for q in divisors):
            require(pow(t, order, p) == 1)
            return p, t
    raise ArithmeticError("no root")


def state(m, cutoff):
    # Enumerate by total number first, then explicitly sort the full list.
    occupations = sorted(
        tuple(word.count(i) for i in range(m))
        for k in range(cutoff + 1)
        for word in combinations_with_replacement(range(m), k)
    )
    size = comb(m + cutoff, cutoff)
    require(len(occupations) == size)
    order = lcm(size, 24)
    p, t = field(order)
    z = pow(t, order // size, p)
    imaginary = pow(t, order // 4, p)

    def twice_cosine(n):
        u = pow(t, order // n, p)
        return (u + pow(u, -1, p)) % p

    root2, root3 = twice_cosine(8), twice_cosine(12)
    require((root2 ** 2 - 2) % p == (root3 ** 2 - 3) % p == 0)
    require((imaginary ** 2 + 1) % p == 0)
    # sqrt(k!) for k = 0,...,4.
    scale = (1, 1, root2, root2 * root3, 2 * root2 * root3)
    require(0 <= cutoff < len(scale))
    terms = []
    for j, n in enumerate(occupations, 1):
        # Common 1/sqrt(size) dropped. Real and imaginary parts are
        # algebraic expressions before reduction, including z^{-j}.
        a, b = pow(z, j, p), pow(z, -j, p)
        s = pow(2 * prod(scale[k] for k in n), -1, p)
        re = (a + b) * s % p
        im = (a - b) * s * pow(imaginary, -1, p) % p
        terms.append((n, re, im))
    return p, t, terms


def generators(m):
    # A term (r, c, h) means i^r times creations c and derivatives h.
    for j in range(m):
        yield "A", [(0, (j,), (j,))]
    for j, k in combinations(range(m), 2):
        for r in (0, 1):
            yield "A", [(r, (j,), (k,)), (-r, (k,), (j,))]
    yield "c", [(0, (), ())]
    for length, name in ((1, "u"), (2, "B")):
        for word in combinations_with_replacement(range(m), length):
            for r in (0, 1):
                # For equal creators this basis has B_jj = 2 i^r.
                yield name, [(r, word, ()), (-r, (), word)]


def action(generator, terms, p):
    col = {}
    for r, creators, derivatives in generator:
        for n, re, im in terms:
            out, factor = list(n), 1
            for j in derivatives:
                factor *= out[j]
                out[j] -= 1
            if not factor:
                continue
            for k in creators:
                out[k] += 1
            if r:
                re, im = -r * im, r * re
            out = tuple(out)
            for part, value in enumerate((re, im)):
                key = (sum(out), out, part)
                col[key] = (col.get(key, 0) + factor * value) % p
    return {k: v for k, v in col.items() if v}


def rank(cols, p):
    pivots = {}
    for original in cols:
        col = original.copy()
        while col:
            row = max(col)
            a = col[row]
            if row not in pivots:
                inv = pow(a, -1, p)
                pivots[row] = {k: v * inv % p for k, v in col.items()}
                break
            for k, v in pivots[row].items():
                b = (col.get(k, 0) - a * v) % p
                if b:
                    col[k] = b
                else:
                    col.pop(k, None)
    return len(pivots)


def test(m, cutoff):
    p, t, terms = state(m, cutoff)
    columns = [(kind, action(gen, terms, p)) for kind, gen in generators(m)]
    sizes = [m*m, (m+1)**2, 2*m*m+m+1, 2*m*m+3*m+1]
    loss = m*m if cutoff == 0 else (m-1)**2 if cutoff == 1 else 0
    ranks = []
    for allowed, size in zip(("A", "Acu", "AcB", "AcuB"), sizes):
        chosen = [col for label, col in columns if label in allowed]
        require(len(chosen) == size)
        ranks.append(rank(chosen, p))
        require(ranks[-1] == size - loss)
    print(m, cutoff, len(terms), p, t, *ranks)


if __name__ == "__main__":
    print("m L terms p t PLO DPLO ALO GO")
    for cutoff, last in ((0, 6), (1, 6), (2, 12), (3, 6), (4, 5)):
        for m in range(1, last + 1):
            test(m, cutoff)
    print("All 35 cases passed.")

