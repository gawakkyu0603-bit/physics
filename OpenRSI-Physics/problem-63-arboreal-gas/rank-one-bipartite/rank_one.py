"""Integer coefficient check for a fixed-width, rank-one weighted bipartite forest.

The active-column decomposition is due to D. Titov, Physics Commons #377.
This implementation keeps all row degrees in both copies.
"""
import argparse
from collections import Counter, defaultdict
from functools import lru_cache
from itertools import product
import json


def partitions(size):
    if size == 0:
        yield ()
        return
    for prefix in partitions(size - 1):
        for label in range(max(prefix, default=-1) + 2):
            yield prefix + (label,)


def attach(partition, mask):
    touched = [v for i, v in enumerate(partition) if mask >> i & 1]
    if len(touched) != len(set(touched)):
        return None
    labels = {}
    merged = min(touched, default=-1)
    return tuple(labels.setdefault(merged if v in touched else v, len(labels)) for v in partition)


def exact_check(width, configurations=(0, 1, 2)):
    parts = list(partitions(width))
    lookup = {p: i for i, p in enumerate(parts)}
    masks = range(1 << width)
    digits = 2 * (2 * width - 2 + 2) + 1
    # The last row degree is determined by the fixed total degree at each slice.
    row_code = [sum(digits ** i for i in range(width - 1) if s >> i & 1) for s in masks]
    nxt = [[lookup.get(attach(p, s)) for s in masks] for p in parts]
    legal = [[s for s in masks if transitions[s] is not None] for transitions in nxt]
    separate = lookup[tuple(range(width))]
    first = {(separate, separate): {0: 1}}

    @lru_cache(maxsize=None)
    def moves(state):
        left, right = state
        groups = defaultdict(Counter)
        for s, t in product(legal[left], legal[right]):
            if max(s.bit_count(), t.bit_count()) < 2:
                continue
            degree = s.bit_count() + t.bit_count()
            dest = (nxt[left][s], nxt[right][t])
            groups[degree][dest, row_code[s] + row_code[t]] += 1
        return {d: tuple(entries.items()) for d, entries in groups.items()}

    patterns = [
        ((0, 0), (0, 1)),  # same column
        ((0, 0), (1, 0)),  # same row
        ((0, 0), (1, 1)),  # disjoint
    ]

    @lru_cache(maxsize=None)
    def finish_one(state, kind, required):
        e, f = patterns[kind]
        columns = 1 + max(e[0], f[0])
        current = {(state, 0): 1}
        for col in range(columns):
            excluded = (int(e[0] == col) << e[1]) | (int(f[0] == col) << f[1])
            forced = (int(e[0] == col and bool(required & 1)) << e[1]) | (int(f[0] == col and bool(required & 2)) << f[1])
            following = Counter()
            for (p, code), count in current.items():
                for s in legal[p]:
                    if s & excluded != forced:
                        continue
                    other = s & ~excluded
                    # Two additional digits store the marked columns' ordinary degrees.
                    delta = row_code[other] + other.bit_count() * digits ** (width - 1 + col)
                    following[nxt[p][s], code + delta] += count
            current = following
        total = Counter()
        for (_, code), count in current.items():
            total[code] += count
        return tuple(total.items())

    @lru_cache(maxsize=None)
    def finish_pair(state, kind):
        out = Counter()
        for a, b, sign in ((1, 2, 1), (0, 3, -1)):
            for i, x in finish_one(state[0], kind, a):
                for j, y in finish_one(state[1], kind, b):
                    out[i + j] += sign * x * y
        return tuple((k, v) for k, v in out.items() if v)

    result = {
        kind: {"positive": 0, "negative": 0, "minimum": None, "maximum": 0,
               "first_negative": None}
        for kind in configurations
    }
    num_slices = 0

    def traverse(seq, layers):
        nonlocal num_slices
        num_slices += 1
        for kind in configurations:
            coeff = defaultdict(int)
            for state, poly in layers.items():
                for delta, k in finish_pair(state, kind):
                    for code, count in poly.items():
                        coeff[code + delta] += k * count
            output = result[kind]
            for code, val in coeff.items():
                if val > 0:
                    output["positive"] += 1
                    if output["minimum"] is None or val < output["minimum"]:
                        output["minimum"] = val
                    output["maximum"] = max(val, output["maximum"])
                if val < 0:
                    output["negative"] += 1
                    if output["first_negative"] is None:
                        output["first_negative"] = [seq, code, val]
        possible = sorted({d for state in layers for d in moves(state) if not seq or d >= seq[-1]})
        for d in possible:
            follow = defaultdict(lambda: defaultdict(int))
            for state, poly in layers.items():
                for (dest, delta), k in moves(state).get(d, ()):
                    target = follow[dest]
                    for code, count in poly.items():
                        target[code + delta] += k * count
            traverse(seq + (d,), follow)

    traverse((), first)
    return {"width": width, "sorted_active_slices": num_slices, "coefficient_counts": result}


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("width", type=int)
    parser.add_argument("--cases", type=int, nargs="+", choices=(0, 1, 2), default=[0, 1, 2])
    args = parser.parse_args()
    if args.width < 2:
        parser.error("at least two rows are required")
    result = exact_check(args.width, args.cases)
    print(json.dumps(result, indent=2))
    if any(stats["negative"] for stats in result["coefficient_counts"].values()):
        raise SystemExit(1)
