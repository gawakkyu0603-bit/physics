"""Exact scalar certificate for the Lyapunov inequality in PC-91007."""
from collections import Counter
from fractions import Fraction as Q


K0, K1 = Q(209, 100), Q(21, 10)  # 2*pi/3


def constants():
    """Check the coarse enclosure of pi using atan(1/2) + atan(1/3)."""
    def partial(n):
        return sum(Q((-1)**j, (2*j+1)*a**(2*j+1))
                   for a in [2, 3] for j in range(n))
    assert K0 < Q(8, 3)*partial(4) < Q(8, 3)*partial(5) < K1
    # An upper bound on D(0)^2. Here 5/3 exceeds sqrt(8/3).
    tail = Q(5, 3) - 1 - Q(1, 8) - Q(27, 128)
    bracket = 1 + Q(1, 32) + Q(27, 1024) + Q(5, 64)*tail
    assert Q(3, 16)*bracket**2 < Q(2, 9)
    assert Q(27, 64) / Q(8, 27) > Q(4, 3)
    # For r <= 1/10, split the s interval at 3/10.
    slope = 1 - 4*K1/10
    assert 3*K0*Q(3, 10) + slope > Q(49, 16)-Q(25, 4)*Q(21, 100)
    assert slope*Q(4, 10)**2/Q(7, 10) > Q(49, 16)/100


def certified(lo, hi, left, right):
    """Enclose both lines for a closed box [lo,hi] x [left,right]."""
    b, m = (1+2*lo)/3, 1-lo
    pos = max(Q(9, 2)*b**3*left, Q(4, 3)*b**4)
    cost = (Q(49, 16)-Q(25, 4)*left*(1-left))*hi**2
    y = max(lo**2, (1-2*right)**2/(1-right))
    a1, b1 = 3*K0*lo**2*left, 1-4*K1*hi
    a2 = K0*lo*pos-Q(16, 27)*K1*hi*m**3*right
    b2 = 1-Q(32, 27)*K1*hi*m**2
    # The second line can certify the entire ray by itself.
    if b2 <= 0:
        return False
    if a2+b2*y > cost:
        return True
    if a1+b1*y <= cost:
        return False
    # If the first line falls, check the intersection of the two lines.
    return b1 >= 0 or (a1-cost)*b2 > (a2-cost)*b1


def cover(lo, hi, left, right, depth, counts):
    if certified(lo, hi, left, right):
        counts[depth] += 1
        return
    if depth >= 20:
        raise ArithmeticError((lo, hi, left, right))
    mid, center = (lo+hi)/2, (left+right)/2
    for x0, x1 in [(lo, mid), (mid, hi)]:
        for y0, y1 in [(left, center), (center, right)]:
            cover(x0, x1, y0, y1, depth+1, counts)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Use Python with assertions enabled.")
    constants()
    leaves = Counter()
    cover(Q(1, 10), Q(1), Q(0), Q(1, 2), 0, leaves)
    assert sum(Q(n, 4**d) for d, n in leaves.items()) == 1
    print("PC-91007 exact scalar Lyapunov certificate passed")
    print("Closed boxes by depth:", sorted(leaves.items()))
    print("Total:", sum(leaves.values()))
