"""PC-91007. Box test adapted from Yohtaro Soga, issue #9877, check.py.
Modified to check 57/1000 off an inner rectangle. Apache-2.0.
"""
from collections import Counter
from fractions import Fraction as Q


K0, K1 = Q(20943951,10**7), Q(20943952,10**7)  # 2*pi/3


def certified(lo, hi, left, right):
    """Enclose both lines for a closed box [lo,hi] x [left,right]."""
    b, m = (1+2*lo)/3, 1-lo
    pos = max(Q(9, 2)*b**3*left, Q(4, 3)*b**4)
    cost = (Q(49, 16)-Q(25, 4)*left*(1-left)+Q(57,1000))*hi**2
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
    if Q(19,100)<=lo and hi<=Q(23,100) and Q(39,100)<=left and right<=Q(42,100):
        counts[-1]+=1
        return
    if certified(lo, hi, left, right):
        counts[depth] += 1
        return
    if depth >= 20:
        raise ArithmeticError((lo, hi, left, right))
    mid, center = (lo+hi)/2, (left+right)/2
    for x0, x1 in [(lo, mid), (mid, hi)]:
        for y0, y1 in [(left, center), (center, right)]:
            cover(x0, x1, y0, y1, depth+1, counts)


