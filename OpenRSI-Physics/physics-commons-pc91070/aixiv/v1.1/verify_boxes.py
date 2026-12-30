"""Replay the final boxes directly. Run with python-flint 0.9.0 and assertions on."""
import csv
import hashlib
import sys
from pathlib import Path

if not __debug__:
    raise RuntimeError("Assertions must be enabled")

HERE = Path(__file__).resolve().parent
SRC = HERE.parent.parent
assert hashlib.sha256((SRC / "check.py").read_bytes()).hexdigest() == (
    "f48929c949ec99c97d304fcd4659bb2be4af2a4de875dc4f9540286964f4de39"
)
sys.path.insert(0, str(SRC))
import check as core
from check import arb, ctx, C, P, S, N

J = N + 1
assert N == 12 and S == 10**11 and ctx.prec == 620


def down(x):
    """Lower integer bound in units of 1/S."""
    q = int((x*S).lower().floor().unique_fmpz())
    assert q > 0 and x*S >= q
    return q


def cell_image(cell, lo, hi, tail, j):
    # Sign-independent interval evaluation of all 13 affine terms.
    peaks = []
    for coeff, a, b, W, pad in cell:
        products = [(c*x, c*y) for c, x, y in zip(coeff, lo, hi)]
        L = a*S - W*tail + sum(min(pair) for pair in products)
        H = b*S + W*tail + sum(max(pair) for pair in products)
        peaks.append((L, H+pad*S, L-pad*S))
    best, worst, low = (max(p[0] for p in peaks), max(p[1] for p in peaks),
                        min(p[2] for p in peaks))
    if j:
        best, worst = -worst, -best
    left, right = best//S - 25, -((-worst)//S) + 25
    opposite = low//S - 25 + lo[0] + (lo[0]+lo[j] if j else 0)
    assert lo[j] <= left <= right <= hi[j] and opposite > 0
    return min(left-lo[j], hi[j]-right), opposite


def replay(row, grids, series):
    z0, l, h, *endpoints = row
    lo, hi = endpoints[:J], endpoints[J:]
    assert len(lo) == len(hi) == J and all(x <= y for x, y in zip(lo, hi))
    p = (1+arb(l)/S)**2 if l <= S else 4*arb(l)/S
    tail = core.up(arb("0.19")/p.sqrt())
    U, d = arb(tail)/S, arb(lo[0])/S
    b = [max(abs(x), abs(y)) for x, y in zip(lo[1:], hi[1:])]
    surplus = core.mass(h)-2-hi[0]-2*sum(b)-2*tail//N-3
    assert d > arb("0.15") and hi[0]+sum(b) < S and surplus > 0
    gaps = [cell_image(core.signbounds(z0, j, grid, series[j], l, h),
                       lo, hi, tail, j) for j, grid in enumerate(grids)]
    f = arb(J)-arb("0.5")
    Q = arb(core.mass(l)+2-lo[0])/S
    Q += sum(2*arb(bk)/S*f**2/(f**2-k*k) for k, bk in enumerate(b, 1))
    Q += 2*U*(arb(1)/N+arb("2.1")*(1+arb(2*J).log())/J)
    W = Q + C/p.sqrt()
    K = W/(P-P/(2*J)) + U/(2*P*J**2-P*J/2)
    R = arb("0.48")*d-U/(6*J**2)
    assert R > 0 and 2*C/(p*P**2) < U and W/(P*f)+2*U/J**2 < d
    outer = (4*d/P**2-U/(6*J**2))/2 - K/J
    inner = 4*R*(U+arb("0.02")/(1+arb(h)/S)**2) - K*K
    return [z0, l, h, lo[0], surplus, min(x for x,y in gaps),
            min(y for x,y in gaps), down(outer), down(inner)]


def broad():
    with (HERE / "boxes.csv").open() as stream:
        rows = [list(map(int, r)) for r in list(csv.reader(stream))[1:]]
    assert len(rows) == 31 and rows[0][1] == 0 and rows[-1][2] == 16*S
    assert all(r[1] < r[2] for r in rows)
    assert all(r[2] == s[1] for r,s in zip(rows,rows[1:]))
    grids, last, result = core.build(), None, []
    for row in rows:
        if row[0] != last:
            last = row[0]
            series = [core.series(last, j, g) for j,g in enumerate(grids)]
        result.append(replay(row, grids, series))
    expected = (SRC / "check-bins.txt").read_text().splitlines()[1:]
    assert [r[:5] for r in result] == [list(map(int,s.split())) for s in expected]
    return result


def narrow():
    ctx.prec = 120
    for n in range(16,80):
        e = arb(n+1)/4
        candidates = []
        for j in range(320):
            x, y = arb(j)/200, arb(j+1)/200
            candidates.append(((1-x.cos()+(-e*y).exp())/(1+y*y/3)).lower())
        assert all(x.is_exact() for x in candidates)
        m = min(candidates)
        assert 0 < m < arb("0.24")
        relative = n*m*(1-arb("0.51")*m)/(4*C)-1
        assert relative > arb("0.05527")
        yield [n, n+1, down(m), down(relative)]


def report(name, columns, rows):
    lines = [columns] + [",".join(map(str,r)) for r in rows]
    assert (HERE/name).read_text().splitlines() == lines
    print(name, len(rows), "intervals verified")


if __name__ == "__main__":
    report("broad.csv", "z0,l_S,h_S,d_lo_S,surplus_S,inclusion_S,opposite_S,outer_S,inner_S", broad())
    report("narrow.csv", "n,n_plus_1,m_S,relative_S", list(narrow()))
