"""Exact finite verification for PC-91585. Python 3.9+, standard library."""
from fractions import Fraction as F
from math import factorial


def check(value):
    if not value:
        raise ArithmeticError("certificate failed")


# Distribution counts are in units of 1/D. Each random variable in the
# finite recursion counts PAIRS of endpoints, i.e. half the physical count.
CAP = 70
D = 1 << 20
WIDTH = 61
MASK = (1 << WIDTH) - 1


def kernel():
    """Return packed lower tails for each pair of pooled half-counts."""
    odd = [1]
    for a in range(1, 4*CAP+1):
        odd.append(odd[-1]*(2*a-1))
    rows = []
    for a in range(2*CAP+1):
        row = []
        for b in range(a+1):
            total = odd[a+b]
            count = odd[a]*odd[b]
            tail = total
            packed = 0
            for k in range(1, b+1):
                tail -= count
                check(0 <= tail <= total)
                if k <= CAP:
                    packed += (D*tail//total) << ((k-1)*WIDTH)
                count, rem = divmod(count*4*(a-k+1)*(b-k+1), 2*k*(2*k-1))
                check(rem == 0)
            check(tail == count)
            row.append(packed)
        rows.append(row)
    return rows


def masses(tails):
    """Convert integer upper-tail probabilities starting at 1 to masses."""
    p = [a-b for a, b in zip([D]+tails, tails+[0])]
    check(min(p) >= 0 and sum(p) == D)
    return p


def pool(w):
    values = [(i, x) for i, x in enumerate(w) if x]
    raw = [0]*(2*CAP+1)
    for i, x in values:
        for j, y in values:
            raw[i+j] += x*y
    check(sum(raw) == D*D)
    tails = [0]*(2*CAP)
    total = 0
    for k in range(2*CAP, 0, -1):
        total += raw[k]
        tails[k-1] = total//D
    return masses(tails)


def advance(w, rows):
    p = pool(w)
    indices = [i for i, x in enumerate(p) if x]
    acc = 0
    for i in indices:
        for j in indices:
            if j > i:
                break
            acc += (1 if j == i else 2)*p[i]*p[j]*rows[i][j]
    # No carry since the mass-weighted sum in each slot is <= D^3.
    check(D**3 < 1 << WIDTH and acc < 1 << (WIDTH*CAP))
    tails = [((acc >> (WIDTH*k)) & MASK)//(D*D) for k in range(CAP)]
    return masses(tails)


def finite():
    rows = kernel()
    w = [0, D] + [0]*(CAP-1)
    for n in range(1, 1301):
        w = advance(w, rows)
        if n in (1, 10, 100, 500, 1000, 1200, 1300):
            value = 2*sum(i*x for i, x in enumerate(w))
            print("generation", n, "lower mean numerator", value, "denominator", D)
    check(value == 116282590 and value > 110*D)


def bootstrap():
    # The tail error is bounded using a lower partial sum for exp(16).
    exp16 = sum(F(16**j, factorial(j)) for j in range(41))
    check(exp16 > 8000000)
    check(F(3600, 8000000) + F("48.32")/F("92.16") < F("0.53"))
    check(36/F("92.16") < F("0.40"))
    check(F(1, 4*8000000) < F("0.00001"))
    check(1/(F("2.4")**2*100) < F("0.002"))
    check(F(1, 9) < F("0.12"))
    def h(r):
        return F("0.53")+F("0.40")*r*r
    for r, goal in [(F(2), F("-0.4")), (F("0.82"), F("0.002"))]:
        lhs = F("0.24999")-F("0.002")*r-r/4-goal
        check(lhs > 0 and (20*lhs)**2 > r*h(r))
        print("ratio <=", r, "implies drift >", goal)
    seq = list(map(F, ("2", "1.25", "1", "0.9", "0.84", "0.82", "0.82")))
    for r, goal in zip(seq, seq[1:]):
        s = h(r)+F("0.12")
        lhs = F("0.996")*goal-F("0.505")-r/4-s/100
        check(lhs > 0 and (10*lhs)**2 > r*s)
        print("ratio <=", r, "implies next ratio <", goal)


if __name__ == "__main__":
    finite()
    bootstrap()
    print("PASS")
