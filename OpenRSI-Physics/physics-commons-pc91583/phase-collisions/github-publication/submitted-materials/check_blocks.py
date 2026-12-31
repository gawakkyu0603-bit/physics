"""Independent Bargmann coefficient checks. Python 3.9+, no dependencies."""
from math import gcd


def check(ok):
    if not ok:
        raise AssertionError


def rank(cols):
    """Integer column elimination, dividing by content at each step."""
    basis = {}
    for col in cols:
        while col:
            g = gcd(*col.values())
            col = {i: a // g for i, a in col.items() if a}
            if not col:
                break
            i = min(col)
            if i not in basis:
                basis[i] = col
                break
            ref = basis[i]
            a, b = col[i], ref[i]
            col = {j: b * col.get(j, 0) - a * ref.get(j, 0) for j in col.keys() | ref.keys()}
    return len(basis)


def generators(m):
    for r in range(m):
        yield [(r, r, 1)]
        for s in range(r):
            yield [(r, s, 1), (s, r, 1)]
            yield [(r, s, 1j), (s, r, -1j)]


def nullity(v, d, cube=False):
    # v encodes phases multiplied by 5. d = (p + q sqrt(2))/h.
    # The input polynomial, except for its irrelevant constant, is scaled by 10h.
    p, q, h = d
    m = len(v)
    terms = {}
    for j in range(m):
        terms[j,] = (2*h*v[j], 0)
        terms[j, j] = ((h+p)*v[j], q*v[j])
        for i in range(j):
            terms[i, j] = (2*h*v[j], 0)
        if cube:
            terms[j, j, j] = (10*h, 0)
    cols = []
    for gen in generators(m):
        col = {}
        for r, s, z in gen:
            for word, (a, b) in terms.items():
                f = word.count(s)
                if not f:
                    continue
                w = list(word)
                w.remove(s)
                w.append(r)
                key = tuple(sorted(w))
                # Complex operations here only rotate integer pairs by units.
                # Every component is integral and has magnitude below 1000.
                for axis, part in enumerate((lambda t: t.real, lambda t: t.imag)):
                    for degree, t in enumerate((a, b)):
                        pos = (key, axis, degree)
                        col[pos] = col.get(pos, 0) + f*int(part(z*t))
        # Restrict scalars Q(sqrt(2)) -> Q using this column and sqrt(2) times it.
        col = {i: a for i, a in col.items() if a}
        cols.extend([col, {(w, t, 1-e): (1+e)*a for (w, t, e), a in col.items()}])
    r = rank(cols)
    check(r % 2 == 0)
    return m*m - r//2


def verify_mixing():
    # Two contrast modes of opposite block phases. U = T/2 mixes them.
    v = [1, 1, -1, -1]
    T = [[1, 1, -1j, 1j], [1, 1, 1j, -1j],
         [-1j, 1j, 1, 1], [1j, -1j, 1, 1]]
    I = range(4)
    for i in I:
        check(sum(T[i][s]*v[s] for s in I) == 2*v[i])
        for j in I:
            check(sum(T[i][s]*T[j][s].conjugate() for s in I) == 4*(i == j))
            for C in (lambda a, b: v[max(a, b)], lambda a, b: v[a]*(a == b)):
                check(sum(T[i][s]*C(s, t)*T[j][t] for s in I for t in I) == 4*C(i, j))
    print("Cross-block unitary fixes the linear term and both quadratic summands.")


def main():
    for m in range(1, 8):
        count = 0
        for mask in range(1 << (m-1)):
            for cycle in ((5, -5), (3+4j, -4+3j, -5j, 5)):
                j = 0
                v = [cycle[0]]
                for i in range(m-1):
                    j += (mask >> i) & 1
                    v.append(cycle[j % len(cycle)])
                k = m-1-j
                for d in ((-1, 1, 1), (1, 0, 2)):
                    check(nullity(v, d) == k*(k-1)//2)
                check(nullity(v, (0, 0, 1)) == k*k)
                check(nullity(v, (-1, 1, 1), cube=True) == 0)
                count += 1
        print(f"m={m} phase words={count} exact ranks={4*count}")
    verify_mixing()


if __name__ == "__main__":
    main()

