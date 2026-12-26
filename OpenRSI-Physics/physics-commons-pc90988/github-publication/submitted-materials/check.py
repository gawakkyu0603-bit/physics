"""Exact integer replay and first-passage tests for Zhang-Cui's examples."""
from fractions import Fraction


def check(m):
    # Tables from Zhang and Cui, proof.pdf p. 6, in cyclic order.
    cells = [
        ([100, 12, 12, 36], [-173, -116, -20, -52], [-44, -40, -48, -52])
    ] * (m - 1) + [
        ([16, 53, 28, 37, 36], [-88, -76, -77, -73, -77], [-44, -65, -97, -101, -77])
    ]
    w, u, d = (sum(row, []) for row in zip(*cells))
    N = len(w)
    S = 4 * (N + 1)
    w = [v * S for v in w]
    lists = []
    for row in (u, d):
        a = [v * S + i + 1 for i, v in enumerate(row)]
        events = [(a[i] + w[i-1]*b + w[i]*c, i)
                  for i in range(N) for b in range(2) for c in range(2)]
        assert all(t for t, _ in events)
        assert len(dict(events)) == len(set(events))
        lists.append((a, sorted(set(e for e in events if e[0] < 0))))
    H = max(len(events) for _, events in lists)
    W = 2 * H
    s = [0] * N
    states, counts = [], []
    for r in range(2*m + 2):
        for side, (a, events) in enumerate(lists):
            x = [v ^ side for v in s]
            def cost(i):
                return a[i] + w[i-1]*x[i-1] + w[i]*x[(i+1) % N]
            for t, i in events:
                if not x[i] and cost(i) <= t:
                    assert t == cost(i) == min(cost(j) for j in range(N) if not x[j])
                    x[i] = 1
                    s[i] ^= 1
                states.append(bytes(s))
            assert all(x[j] or cost(j) > 0 for j in range(N))
            states.extend([bytes(s)] * (H-len(events)))
            if side == 0:
                counts.append(sum(s))
    assert counts[:2*m+1] == [N-min(j, 2*m-j) for j in range(2*m+1)]
    assert counts[:2*m].count(N) == 1
    assert states[W:2*W] == states[(2*m+1)*W:]
    states = states[W:(2*m+1)*W]
    T = len(states)
    def plus(t, i):
        return (states[t % T][i % N] ^ (i & 1)) == 1 and (
            states[(t+W) % T][i % N] ^ (i & 1)) == 0
    i = next(j for j in range(2*N) if plus(0, j))
    seen, backward = {}, []
    t = 0
    while (t % T, i % (2*N)) not in seen:
        seen[t % T, i % (2*N)] = len(backward)
        backward.append(i)
        if not plus(t-1, i):
            assert states[t % T][i % N] != states[(t+W) % T][i % N]
            i = next(j for j in (i-1, i+1) if plus(t-1, j))
        t -= 1
    start = seen[t % T, i % (2*N)]
    f = [i] + backward[start:][::-1]
    assert f[-1] > f[0]
    D = f[-1] - f[0]
    v = Fraction(D*W, (len(f)-1)*2*N)
    assert v == Fraction(1, 2*m)
    assert all(y > x for x, y in zip(f, f[W:]))
    records = []
    for rep in range(3):
        for j, pos in enumerate(f[:-1]):
            x = pos + rep*D
            if not records or x > records[-1][0]:
                r = t + rep*(len(f)-1) + j
                records.append((x, r, 1 ^ (x & 1) ^ ((r // H) & 1)))
    records = records[D+1:2*D+2]
    gaps = []
    for (x, a, e), (y, b, g) in zip(records, records[1:]):
        h = b // H - a // H
        assert y == x+1 and 0 < b-a <= W and 0 <= h <= 1+g-e
        gaps.append(h)
    assert len(gaps) == D
    print(f"N={N:3d}  p=count_period={2*m:2d}  turns/cycle={v}  "
          f"passages={D}  h=0,1,2 frequencies={tuple(gaps.count(j) for j in range(3))}")


if __name__ == "__main__":
    for m in (1, 2, 3, 4, 7, 8, 15, 24):
        check(m)
