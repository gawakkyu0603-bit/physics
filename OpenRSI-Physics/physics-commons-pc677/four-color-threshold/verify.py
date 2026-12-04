"""Verify lifted walk pairs and four-color cycles by exact finite enumeration."""

from collections import Counter, deque
from itertools import product
import json
from pathlib import Path


def increment(left, right):
    return (0, 1, -1)[(right - left) % 3]


def folded_paths(colors, heights):
    """Find matching walks on the two arcs connecting extremal heights."""
    size = len(colors)
    start = heights.index(min(heights))
    end = heights.index(max(heights))
    if start == end:
        return list(range(size + 1)), [0] * (size + 1)

    clockwise = (end - start) % size
    first_arc = list(range(start, start + clockwise + 1))
    second_arc = list(range(start, start + clockwise - size - 1, -1))
    origin = (0, 0)
    target = (len(first_arc) - 1, len(second_arc) - 1)
    predecessors = {origin: None}
    queue = deque([origin])
    # Either walker may hold while the other one traverses a flat-height run.
    while target not in predecessors:
        left, right = queue.popleft()
        for first_step, second_step in product((-1, 0, 1), repeat=2):
            i, j = left + first_step, right + second_step
            if not (0 <= i < len(first_arc) and 0 <= j < len(second_arc)):
                continue
            if (i, j) in predecessors:
                continue
            if heights[first_arc[i] % size] == heights[second_arc[j] % size]:
                predecessors[i, j] = (left, right)
                queue.append((i, j))

    pairs = []
    position = target
    while position is not None:
        pairs.append(position)
        position = predecessors[position]
    pairs.reverse()
    first = [first_arc[i] for i, _ in pairs]
    second = [second_arc[j] for _, j in pairs]
    for _ in range(len(second_arc) - 1):
        first.append(first[-1] + 1)
        second.append(second[-1] + 1)
    return first, second


def verify_fold(colors, first, second):
    size = len(colors)
    assert len(first) == len(second) and first[0] == second[0]
    assert first[-1] - first[0] == size and second[-1] == second[0]
    for walk in (first, second):
        assert all(abs(y - x) <= 1 for x, y in zip(walk, walk[1:]))
    assert all(colors[i % size] == colors[j % size] for i, j in zip(first, second))


def euler_cycle(order):
    vertices = []
    for word in product(range(4), repeat=order - 1):
        if all(symbol not in word[max(0, i - 2):i] for i, symbol in enumerate(word)):
            vertices.append(word)
    edges = {w: [w[1:] + (a,) for a in range(4) if a not in w[-2:]] for w in vertices}
    stack = [vertices[0]]
    circuit = []
    while stack:
        outgoing = edges[stack[-1]]
        if outgoing:
            stack.append(outgoing.pop())
        else:
            circuit.append(stack.pop())
    return tuple(vertex[0] for vertex in reversed(circuit[1:]))


def factors(cycle, length):
    return Counter(tuple(cycle[(i + j) % len(cycle)] for j in range(length))
                   for i in range(len(cycle)))


def verify_four_colors(order):
    cycle = euler_cycle(order)
    sites = 12 * 2 ** (order - 2)
    assert len(cycle) == sites
    for length in range(1, order + 1):
        counts = factors(cycle, length)
        assert all(counts[word] == counts[word[::-1]] for word in counts)
    assert len(counts) == sites and max(counts.values()) == 1
    counts = factors(cycle, order + 1)
    witness = next(word for word in counts if word[::-1] not in counts)
    return dict(passages=order, sites=sites, witness="".join(map(str, witness)))


def verify():
    sizes = list(range(2, 10))
    zero_winding = nonzero_winding = longest = 0
    for size in sizes:
        for colors in product(range(3), repeat=size):
            heights = [0]
            for left, right in zip(colors, colors[1:] + colors[:1]):
                heights.append(heights[-1] + increment(left, right))
            assert heights[-1] % 3 == 0
            if heights[-1]:
                nonzero_winding += 1
                continue
            zero_winding += 1
            first, second = folded_paths(colors, heights)
            verify_fold(colors, first, second)
            longest = max(longest, len(first) - 1)
    return dict(ternary_ring_sizes=sizes, zero_winding_cases=zero_winding,
                nonzero_winding_cases=nonzero_winding, longest_checked_pair_steps=longest,
                four_color=[verify_four_colors(order) for order in range(3, 9)])


if __name__ == "__main__":
    data = json.dumps(verify(), indent=2) + "\n"
    Path(__file__).with_name("verification.json").write_bytes(data.encode("utf-8"))
    print(data, end="")
