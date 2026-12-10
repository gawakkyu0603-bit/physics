"""Check the K4,n claims by enumerating acyclic subsets of the labeled graph."""

from collections import Counter
from itertools import combinations
from math import prod


def is_forest(edges):
    adjacency = {}
    for row, col in edges:
        x, y = row, ~col
        seen, todo = {x}, [x]
        while todo:
            vertex = todo.pop()
            for other in adjacency.get(vertex, ()):
                if other == y:
                    return False
                if other not in seen:
                    seen.add(other)
                    todo.append(other)
        adjacency.setdefault(x, []).append(y)
        adjacency.setdefault(y, []).append(x)
    return True


def convolve(left, right):
    out = Counter()
    for k, a in left.items():
        for j, b in right.items():
            out[k+j] += a*b
    return out


def forests(n):
    edges = [(row, col) for row in range(4) for col in range(n)]
    for size in range(4+n):
        for chosen in combinations(edges, size):
            if is_forest(chosen):
                yield chosen


def rectangles(n, e, f):
    for rows in combinations(range(4), 2):
        for cols in combinations(range(n), 2):
            edges = {(i,j) for i in rows for j in cols}
            if e in edges and f in edges:
                yield edges-{e,f}, cols


def one_graph(n, chosen_forests, e, f, a, t, u, v):
    # Coefficients in one common multiplier for all unmarked edge weights.
    sums = {k: Counter() for k in range(4)}
    raw = [0,0,0,0]
    for forest in chosen_forests:
        mask = (e in forest) + 2*(f in forest)
        ordinary = [a[i]*t[j] for i,j in forest if (i,j) not in {e,f}]
        weight = prod(ordinary)
        sums[mask][len(ordinary)] += weight
        raw[mask] += weight * (u if mask & 1 else 1) * (v if mask & 2 else 1)
    difference = convolve(sums[1], sums[2])
    difference.subtract(convolve(sums[0], sums[3]))
    lower = Counter()
    for unmarked, cols in rectangles(n, e, f):
        term = {2: prod(a[i]*t[j] for i,j in unmarked)}
        for j in range(n):
            if j not in cols:
                z = t[j]*sum(a)
                term = convolve(term, {0: 1, 1: 2*z, 2: z*z})
        lower.update(term)
    assert difference[0] == difference[1] == 0
    assert difference[2] == lower[2] > 0
    assert all(difference[k] >= lower[k] for k in set(difference) | set(lower))
    assert raw[1]*raw[2] - raw[0]*raw[3] == u*v*sum(difference.values())
    return difference[2]


def fixed_slices(n, chosen_forests, e, f):
    """Enumerate both forest copies directly, treating every ordinary column as active."""
    marked = sorted({e[1], f[1]})
    ordinary = sorted(set(range(n))-set(marked))
    groups = {k: [] for k in range(4)}
    for forest in chosen_forests:
        mark_bits = (e in forest) + 2*(f in forest)
        row = [0]*4
        col = [0]*n
        for i,j in forest:
            if (i,j) != e and (i,j) != f:
                row[i] += 1
                col[j] += 1
        # One packed coordinate per exponent, including *all four* rows.
        code = sum(r << (8*i) for i,r in enumerate(row+[col[j] for j in marked]))
        groups[mark_bits].append((code,tuple(col[j] for j in ordinary)))
    coeff = Counter()
    for L,R,sign in [(1,2,1),(0,3,-1)]:
        for left, lc in groups[L]:
            for right, rc in groups[R]:
                if any(max(x,y)<2 for x,y in zip(lc,rc)):
                    continue
                degrees = tuple(x+y for x,y in zip(lc,rc))
                if tuple(sorted(degrees)) == degrees:
                    coeff[degrees,left+right] += sign
    return {k:v for k,v in coeff.items() if v}


def read_reference(path, kind):
    """Read signed slice coefficients of the submitted checker without editing its file."""
    import importlib.util
    import inspect
    import sys
    spec = importlib.util.spec_from_file_location("submitted_certificate", path)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    source, first = inspect.getsourcelines(module.exact_check)
    anchor = first + next(i for i,line in enumerate(source) if "output = result[kind]" in line.replace("output=result[kind]", "output = result[kind]"))
    saved = {}
    marked_count = 1 if kind == 0 else 2
    def trace(frame, event, arg):
        if frame.f_code.co_name != "traverse":
            return None
        if event == "line" and frame.f_lineno == anchor:
            local = frame.f_locals
            seq = local["seq"]
            if len(seq)+marked_count <= 3:
                for code, count in local["coeff"].items():
                    if not count:
                        continue
                    digits = []
                    for _ in range(3+marked_count):
                        code, v = divmod(code,17)
                        digits.append(v)
                    assert code == 0
                    degrees = digits[:3]+[sum(seq)+sum(digits[3:])-sum(digits[:3])]+digits[3:]
                    saved[seq,sum(r << (8*i) for i,r in enumerate(degrees))] = count
        return trace
    sys.settrace(trace)
    try:
        module.exact_check(4, (kind,))
    finally:
        sys.settrace(None)
    return saved


if __name__ == "__main__":
    import argparse
    cli = argparse.ArgumentParser()
    cli.add_argument("--compare", help="Optional path to the submitted rank_one.py implementation.")
    reference = cli.parse_args().compare
    marks = [((0,0),(1,0)),((0,0),(0,1)),((0,0),(1,1))]
    slices = [dict() for _ in marks]
    for n in range(1,5):
        choices = list(forests(n))
        for k,(e,f) in enumerate(marks):
            if f[1] >= n:
                continue
            if n>=2:
                for a,t in [([2,3,7,11],[5,2,13,3]),([1,6,2,4],[7,1,3,11])]:
                    one_graph(n, choices, e, f, a, t, 13, 31)
            if n<=3:
                slices[k].update(fixed_slices(n,choices,e,f))
        print(f"K4,{n} labeled forests: {len(choices)}")
    print("18 direct polynomial checks of the lower bound, quadratic term and marked weights.")
    if reference:
        for kind, data in enumerate(slices):
            expected = read_reference(reference, kind)
            assert data == expected, (kind,len(data),len(expected))
            print(f"Pair type {kind}: {len(data)} nonzero coefficients match; all other coefficients vanish for these slices.")
