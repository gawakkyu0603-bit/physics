"""Finite regression tests for the two new cases, Python 3, standard library."""
from itertools import combinations, combinations_with_replacement, product

def rank(cols, p):
    basis = {}
    for v in cols:
        a = list(v)
        for i in range(len(a)):
            if not a[i] % p:
                continue
            if i not in basis:
                basis[i] = [x * pow(a[i], -1, p) % p for x in a]
                break
            a = [(x - a[i] * y) % p for x, y in zip(a, basis[i])]
    return len(basis)

def check(ok):
    if not ok:
        raise ArithmeticError("unexpected case")

count = 0
for p, height in product((5, 7, 11), (0, 1)):
    P = [(0, 0, 0, 0, 1)]
    L = [P]
    for i in range(5):
        L.append([(1, 0, i, 0, height * (i == 4)), (0, 1, 0, i, 0)] + (P if i < 2 else []))
    for bits in product(range(2), repeat=6):
        b, t, m = bits[0], sum(bits[1:3]), sum(bits[3:])
        expected = (b if t+m == 0 else
                    3 if t+m == 1 and t else
                    2+b if t+m == 1 else
                    5 if b or t else
                    4 if m == 2 else 4+height)
        check(rank([v for use, block in zip(bits, L) if use for v in block], p) == expected)
        count += 1
print("two containing three-spaces, ranks of all subsets:", count)

def matchings(vertices):
    if not vertices:
        yield ()
        return
    i, *rest = vertices
    for other in matchings(rest):
        yield ((i,),) + other
    for j in rest:
        for other in matchings([k for k in rest if k != j]):
            yield ((i,j),) + other

cases = tests = 0
for blocks in matchings(list(range(5))):
    for q in product(range(3), repeat=5):
        if any(a+b < 2 for a,b in combinations(q,2)):
            continue
        if any(len(g) == 2 and min(q[i] for i in g) == 0 for g in blocks):
            continue
        cases += 1
        for bits in product(range(2), repeat=5):
            D = Q = 0
            for block in blocks:
                use = [i for i in block if bits[i]]
                if use:
                    D += 3 if len(use) == 2 else 2
                    Q += 2 if len(use) == 2 else q[use[0]]
            if sum(bits) >= 2:
                check(Q >= 2)
                matched = sum(bits) == 2 and D == 3
                check(min(D, 3+min(Q, 2)) == (5 if sum(bits) >= 3 else 3 if matched else 4))
                tests += 1
print("matching and projection profiles:", cases, "subset checks:", tests)
patterns = 0
for n in range(5,7):
    for dims in combinations_with_replacement([1,2,3],n):
        if sum(dims) > 13:
            continue
        patterns += 1
        if n == 5:
            check(sum(dims[:2]) <= 4)
        elif dims.count(1) >= 2:
            check(sum(dims[:3]) <= 4)
        elif 1 in dims:
            check(dims.count(3) <= 2)
        else:
            check(dims.count(3) <= 1)
print("dimension patterns at n=5,6:", patterns)
print("All tests passed. Generic existence is proved in the text.")
