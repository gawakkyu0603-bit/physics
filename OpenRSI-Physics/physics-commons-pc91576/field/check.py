# SPDX-License-Identifier: Apache-2.0
"""Finite checks for the six-subspace argument. Run python -I -B check.py."""
from itertools import combinations, product


def require(ok):
    if not ok:
        raise ArithmeticError("failed finite check")


def graph_cores():
    counts = {"complete": 0, "K33": 0, "prism": 0}
    total = 0
    for n in range(1, 7):
        edges = list(combinations(range(n), 2))
        for mask in range(1 << len(edges)):
            total += 1
            neighbors = [set() for _ in range(n)]
            for bit, (i, j) in enumerate(edges):
                if (mask >> bit) & 1:
                    neighbors[i].add(j)
                    neighbors[j].add(i)
            if min(map(len, neighbors)) < 3:
                continue
            # Every line meeting two members of a triangle meets all three.
            triangles = [set(t) for t in combinations(range(n), 3)
                         if all(b in neighbors[a] for a, b in combinations(t, 2))]
            if any(len(T & neighbors[v]) == 2 for T in triangles
                   for v in range(n) if v not in T):
                continue
            if all(len(N) == n-1 for N in neighbors):
                counts["complete"] += 1
            elif not triangles:
                A = neighbors[0]
                B = set(range(n)) - A
                require(len(A) == len(B) == 3)
                require(all(neighbors[i] == B for i in A))
                require(all(neighbors[i] == A for i in B))
                counts["K33"] += 1
            else:
                require(len(triangles) == 2 and n == 6)
                A, B = triangles
                require(not A & B and all(len(N) == 3 for N in neighbors))
                counts["prism"] += 1
    return total, counts


def plus(S, T):
    return frozenset(s ^ t for s in S for t in T)


def directions():
    # All exterior points and lines of PG(3,2) for H = {x_4=0}.
    U = {frozenset({0, a}) for a in range(8, 16)}
    U |= {plus(P, Q) for P, Q in combinations(U, 2)}
    require(len(U) == 36)
    H = frozenset(range(8))
    pairs = ((0, 1), (1, 2), (2, 0))
    count = no_binary_choice = 0
    for V in combinations(U, 3):
        A = [W & H for W in V]
        D = [plus(V[i], V[j]) & H for i, j in pairs]
        C = [plus(A[i], A[j]) for i, j in pairs]
        require(len({W for W in A+D if len(W) == 2}) <= 3)
        for i in range(3):
            require(C[i] <= D[i] and len(D[i]) <= 2*len(C[i]))
            require(D[i] <= plus(D[(i+1) % 3], D[(i+2) % 3]))
        T = plus(plus(V[0], V[1]), V[2])
        require(T & H == plus(plus(D[0], D[1]), D[2]))
        choices = [D[i] - C[i] if C[i] < D[i] else D[i] for i in range(3)]
        if not plus(choices[0], choices[1]) & choices[2]:
            no_binary_choice += 1
        count += 1
    require(no_binary_choice == 0)
    return count


# F4 uses the polynomial basis 1,z with z^2=z+1.
def add(a, b, q):
    return a ^ b if q == 4 else (a+b) % q


def mul(a, b, q):
    if q != 4:
        return a*b % q
    low = a if b & 1 else 0
    high = (a << 1) if b & 2 else 0
    return low ^ high ^ (7 if high & 4 else 0)


def rank(vectors, q):
    basis = {}
    for row in vectors:
        for i in range(len(row)):
            # The evolving row must be read anew after every elimination.
            v = row[i]
            if not v:
                continue
            if i not in basis:
                inv = next(a for a in range(1, q) if mul(a, v, q) == 1)
                basis[i] = tuple(mul(a, inv, q) for a in row)
                break
            neg = v if q == 4 else -v
            row = tuple(add(x, mul(neg, y, q), q) for x, y in zip(row, basis[i]))
    return len(basis)


def ranks(groups, q):
    return tuple(rank([v for i, group in enumerate(groups)
                       if m & (1 << i) for v in group], q) for m in range(64))


def projective(q):
    return [v for v in product(range(q), repeat=3)
            if next((x for x in v if x), 0) == 1]


def transfer_fano(source, target):
    # The seven nonzero binary columns over F2 give Fano, over F3 non-Fano.
    seven = projective(2)
    points = projective(target)
    units = [(1, 0, 0), (0, 1, 0), (0, 0, 1)]
    lines = {}
    for a, b in combinations(points, 2):
        L = frozenset(x for x in points if rank([a, b, x], target) == 2)
        lines[L] = (a, b)
    require(len(lines) == len(points) == target**2+target+1)
    count = 0
    for pair in combinations(seven, 2):
        single = [p for p in seven if p not in pair]
        basis = next(B for B in combinations(single, 3) if rank(B, source) == 3)
        original = list(basis) + [p for p in single if p not in basis]
        r = ranks([(p,) for p in original] + [pair], source)
        inside = [r[32 | (1 << i)] == 2 for i in range(5)]
        matched = False
        for extra in combinations([p for p in points if p not in units], 2):
            for order in (extra, extra[::-1]):
                cand = units + list(order)
                if any(rank([cand[i] for i in I], target)
                       != r[sum(1 << i for i in I)]
                       for I in combinations(range(5), 3)):
                    continue
                for L, spanning in lines.items():
                    if [p in L for p in cand] == inside:
                        require(ranks([(p,) for p in cand]+[spanning], target) == r)
                        matched = True
                        break
                if matched:
                    break
            if matched:
                break
        require(matched)
        count += 1
    return count


if __name__ == "__main__":
    print("labeled graphs and eligible cores:", graph_cores())
    print("exterior triples in PG(3,2):", directions())
    print("Fano mergers F2 to F5:", transfer_fano(2, 5))
    print("non-Fano mergers F3 to F4:", transfer_fano(3, 4))
