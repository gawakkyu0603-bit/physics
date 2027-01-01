"""Write one CSV row per retained time interval of the compact calculation."""
from concurrent.futures import ProcessPoolExecutor
import csv
import gzip
import io
from math import ceil
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent))
from middle import A, P, prepare


def log_floor(x):
    mant, exp = map(int, x.man_exp())
    if mant <= 0:
        raise ArithmeticError("positive dyadic expected")
    return mant.bit_length() - 1 + exp


def floor_scaled(x, unit, sign=1):
    mant, exp = map(int, x.man_exp())
    return sign * mant * (1 << max(0, exp-unit)) >> max(0, unit-exp)


def times(p, left=0, right=256):
    x = lambda k: k / 4096 - 1/32
    y = p(A(x(left)).union(A(x(right))))
    if y > 0:
        unit = log_floor(y.lower()) - 2
        mid = floor_scaled(y.mid(), unit)
        rad = -floor_scaled(y.rad(), unit, -1)
        if mid <= rad:
            raise ArithmeticError("nonpositive rounded lower bound")
        return [(left, right, unit, mid, rad)]
    k = (left + right) // 2
    if right-left <= 1 or not p(A(x(k))) > 0:
        return []
    a = times(p, left, k)
    if a:
        b = times(p, k, right)
        if b:
            return a + b
    return []


def rates(data, errors, left=0, right=1024):
    b = A(left/1024 - .5).union(A(right/1024 - .5))
    a, d, f, g, h = [P([w(b) for w in v]) + e for v, e in zip(zip(*data), errors)]
    leaves = times(-f*d*d + 2*a*g*d - h*a*a)
    if leaves:
        return [(left, right, *x) for x in leaves]
    if right-left <= 1:
        raise ValueError("rate subdivision exhausted")
    k = (left + right) // 2
    return rates(data, errors, left, k) + rates(data, errors, k, right)


def strip(pair):
    j, i = pair
    t = (i + .5)*2.0**j/16
    end = max(ceil(4.3/t), 44, ceil(17*t))
    rows = []
    for cell in range(end):
        c = cell + .5
        z, v = .25/t, (c/t)**.5
        n = 22 if v < 35 else 28 if v < 75 else 34 if v < 120 else 44
        if t >= 2 and c > 35:
            n = 30
        target = A("1e-14")*A(-v if c >= z else -z-c).exp()
        for attempt in range(3):
            try:
                data, errors, m = prepare(A(t), A(c), n, 1/32, .5, .25, 4, target)
                leaves = rates(data, errors)
                break
            except (ArithmeticError, ValueError):
                if attempt == 2:
                    raise
                n += 6
        exponents = [log_floor(e.rad()) + 1 for e in errors]
        rows.extend((j, i, cell, n, m, *exponents, *leaf) for leaf in leaves)
    return rows


if __name__ == "__main__":
    pairs = [(j, i) for j in range(-7, 2) for i in range(16, 32)
             if (i+1)*2**j*100 >= 16]
    with ProcessPoolExecutor(max_workers=int(sys.argv[1]) if len(sys.argv)>1 else 2) as pool:
        with gzip.GzipFile(filename="", fileobj=sys.stdout.buffer, mode="wb", mtime=0) as stream:
            with io.TextIOWrapper(stream, encoding="ascii", newline="") as dest:
                writer = csv.writer(dest, lineterminator="\n")
                writer.writerow("j i cell n m e0 e1 e2 e3 e4 b0 b1 x0 x1 unit mid rad".split())
                for rows in pool.map(strip, pairs):
                    writer.writerows(rows)
                    print(*rows[0][:2], len(rows), file=sys.stderr, flush=True)
