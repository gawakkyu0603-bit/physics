"""Independent exact small-wheel checks from graphic independence, plus symbolic trace checks."""
from collections import Counter
from fractions import Fraction
from itertools import combinations
import json
from math import prod
from pathlib import Path
import sympy as sp


def trace_checks():
    a, b, c, d, e, f, g, h, k = sp.symbols("a b c d e f g h k")
    A = sp.Matrix([[a, b], [c, d]])
    B = sp.Matrix([[e, f], [g, h]])
    E, C = sp.Matrix([[0, 1], [0, 0]]), sp.Matrix([[1, 0], [1, 0]])
    diagonal = sp.diag(1, 0)
    determinant_a, determinant_b = A.det(), B.det()
    Q = e * (c + d)
    H = determinant_a * e * (e - g)
    K = determinant_b * d * (c + d)
    R = determinant_a * d - (c + d)
    S = determinant_b * (e - g) - e
    for first, second, expected in [
        (E, E, c**2 * determinant_b + g**2 * determinant_a + k*c*g),
        (diagonal, diagonal, k*a*e - determinant_a*determinant_b - determinant_a*f*g - determinant_b*b*c),
        (E, C, k*Q-H-K),
    ]:
        actual = sp.trace(first*A*B)*sp.trace(A*second*B) - (sp.trace(A*B) - k)*sp.trace(first*A*second*B)
        assert sp.expand(actual-expected) == 0
    assert sp.expand(H*(H+K-2*Q) - (H-Q)**2 - Q*((c+d)*S + e*R + R*S)) == 0


def forest_support(n):
    # Masks index s0,t0,s1,t1,..., where an active t denotes a missing rim.
    rim = sum(1 << (2*j+1) for j in range(n))
    edges = [edge for j in range(n) for edge in ((n, j), (j, (j+1) % n))]
    terms = []
    for mask in range(1 << (2*n)):
        par = list(range(n+1))
        def find(v):
            while v != par[v]:
                v = par[v]
            return v
        for p, (v, w) in enumerate(edges):
            if mask & (1 << p):
                u, u2 = find(v), find(w)
                if u == u2:
                    break
                par[u] = u2
        else:
            terms.append(mask ^ rim)
    assert 0 not in terms
    return terms


def background_products(values):
    out = [1]
    for value in values:
        out += [p * value for p in out]
    return out


def direct_delta(terms, weights, i, j, lam):
    mark = (1 << i) | (1 << j)
    counts = [lam, 0, 0, 0]
    for mask in terms:
        cell = int(bool(mask & (1 << i))) + 2*int(bool(mask & (1 << j)))
        counts[cell] += weights[mask & ~mark]
    return counts[1]*counts[2] - counts[0]*counts[3]


def limits(values, i, j, lam):
    arc1 = range(i+1, j)
    arc2 = [*range(j+1, len(values)), *range(i)]
    a, b = (prod(1+values[t] for t in arc if t % 2) for arc in (arc1, arc2))
    if i % 2 != j % 2:
        return -1, lam*a*b
    if i % 2 == 1:
        return 1, (1-lam)*a*b
    return 1, (a-1)**2*b+(b-1)**2*a+(2-lam)*(a-1)*(b-1)


def mixed_coefficient_example(terms):
    # Opposite edges s0 and r1 in W3. Base three encodes the exponents 0,1,2.
    i,j = 0,3
    background = [1,2,4,5]
    by = [[],[],[],[]]
    for m in terms:
        e = sum(3**k for k,p in enumerate(background) if m & (1<<p))
        by[((m>>i)&1)+2*((m>>j)&1)].append(e)
    coefficients = Counter(p+q for p in by[0] for q in by[3])
    coefficients.subtract(p+q for p in by[1] for q in by[2])
    neg = {str(tuple((e//(3**p))%3 for p in range(4))):v for e,v in coefficients.items() if v < 0}
    assert neg
    return neg


def main():
    trace_checks()
    report = {"generic_trace_identities": 3, "generic_rational_mixed_identity": True, "cases": {}}
    for n in (3,4,5,6,8):
        terms = forest_support(n)
        values = [1+(7*i+11)%17 for i in range(2*n)]
        mixed = background_products(values)
        zero = background_products([0 if i%2 == 0 else v for i,v in enumerate(values)])
        pairs = list(combinations(range(2*n),2))
        tests = 0
        for i,j in pairs:
            for lam in (0, Fraction(2,3), 1):
                sign, lower = limits(values,i,j,lam)
                assert sign * direct_delta(terms,zero,i,j,lam) == lower
                positive = sign * direct_delta(terms,mixed,i,j,lam)
                assert positive >= lower and positive > 0
                tests += 2
        report["cases"][n] = {"forest_count":len(terms), "distinct_pairs":len(pairs), "exact_bound_checks":tests}
        if n == 3:
            report["mixed_negative_coefficients_for_-Delta_W3_in_t0_x1_x2_t2"] = mixed_coefficient_example(terms)
            eps = Fraction(1,100)
            ws = background_products([eps,1]*3)
            delta=direct_delta(terms,ws,1,3,2)
            assert delta<0
            report["lambda2_W3_adjacent_rims_all_spokes_1_over_100_rim_weights_one"] = str(delta)
    text=json.dumps(report,indent=2)+"\n"
    Path(__file__).with_name("output.json").write_text(text,encoding="utf8")
    print(text)


if __name__ == "__main__":
    main()
