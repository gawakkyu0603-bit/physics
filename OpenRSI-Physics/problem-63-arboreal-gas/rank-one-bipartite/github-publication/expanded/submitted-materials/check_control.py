"""Enumerate all edge subsets of the weighted K(4,4) negative control."""

from fractions import Fraction
import json
from pathlib import Path


def forest_sectors(graph):
    """Exact conditional sums, including both marked weights when selected."""
    edges = graph["edges"]
    e, f = graph["designated"]
    sectors = [0, 0, 0, 0]
    for subset in range(1 << len(edges)):
        parent = list(range(graph["n"]))
        weight = 1
        for index, (u, v, numerator, denominator) in enumerate(edges):
            if not subset & (1 << index):
                continue
            while parent[u] != u:
                u = parent[u]
            while parent[v] != v:
                v = parent[v]
            if u == v:
                break
            parent[u] = v
            weight *= numerator if denominator == 1 else Fraction(numerator, denominator)
        else:
            sector = (subset >> e & 1) + 2 * (subset >> f & 1)
            sectors[sector] += weight
    return sectors


def measure(graph):
    sectors = forest_sectors(graph)
    weights = [Fraction(*graph["edges"][i][2:]) for i in graph["designated"]]
    z0, ze, zf, zef = sectors
    z = sum(sectors)
    gap = z0 * zef - ze * zf
    return {
        "sectors_including_marks": list(map(str, sectors)),
        "partition_function": str(z),
        "gap_including_marks": str(gap),
        "rayleigh_difference_omitting_marks": str(-gap / (weights[0] * weights[1])),
        "covariance": str(Fraction(gap, z * z)),
    }


if __name__ == "__main__":
    root = Path(__file__).resolve().parent
    graph = json.loads((root / "submission" / "graph.json").read_text(encoding="utf-8"))
    result = measure(graph)
    print(json.dumps(result, indent=2))
