"""Exact, self-contained comparison certificate for PC-91117.
Run Python 3.10+ with no packages required. All bound checks use integers.
"""

from math import isqrt


# The ith increment adds that many millionths over [i/100,(i+1)/100].
# Later increments are zero. j2 is twice the lower bound on q/Q.
CASES = (
    (340000, 0, 30000, (
        38410, 28778, 23943, 20811, 18574, 16888, 15573, 14524, 14233, 14186,
        14134, 14076, 14013, 13945, 13873, 13795, 13713, 13626, 13534, 13438,
        13338, 13233, 13125, 13012, 12896, 12776, 12652, 12525, 12394, 12260,
        12123, 11982, 11838, 11692, 11542, 11389, 11233, 11075, 10913, 10749,
        10582, 10412, 10240, 10064, 9886, 9705, 9520, 9333, 9143, 8949,
        8753, 8553, 8349, 8142, 7932, 7718, 7499, 7277, 7050, 6819,
        6584, 6344, 6099, 5849, 5594, 5334, 5068, 4798, 4527, 4254,
        3977, 3692, 3394, 3080, 2745, 2384, 1991, 1561, 1084, 552,
    )),
    (125000, 1, 30000, (
        102721, 45707, 31869, 24274, 19378, 15959, 13455, 13333, 13211, 13088,
        12964, 12838, 12712, 12585, 12457, 12329, 12200, 12070, 11940, 11810,
        11680, 11549, 11418, 11287, 11157, 11026, 10896, 10766, 10636, 10507,
        10378, 10250, 10122, 9994, 9867, 9741, 9615, 9489, 9364, 9239,
        9114, 8989, 8865, 8740, 8615, 8490, 8364, 8237, 8110, 7981,
        7851, 7719, 7584, 7448, 7308, 7165, 7018, 6867, 6711, 6549,
        6382, 6208, 6027, 5838, 5640, 5434, 5227, 5024, 4820, 4611,
        4387, 4142, 3878, 3596, 3296, 2980, 2649, 2297, 1903, 1455,
        941, 348,
    )),
    (0, 8, 501000, (
        6681, 6592, 6499, 6400, 6297, 6190, 6079, 5965, 5847, 5727,
        5604, 5479, 5352, 5224, 5094, 4964, 4832, 4700, 4567, 4435,
        4302, 4169, 4036, 3904, 3772, 3640, 3508, 3377, 3245, 3115,
        2984, 2849, 2708, 2562, 2409, 2250, 2086, 1915, 1738, 1553,
        1361, 1161, 952, 734, 505, 265, 13,
    )),
)

M = 10**6
D = M * 2**28


def on_panel(t0, t1, h0, h1, b0, b1, slope, j2):
    """Inputs t,h,b are numerators over D. The slope is over 10^4."""
    # Discard boxes outside t <= h <= sqrt(1+t^2).
    if h1 < t0 or h0*h0 > D*D + t1*t1:
        return True
    h0 = max(h0, t0)
    # Find a single k/D in [0,1] feasible at both endpoints of the b
    # enclosure. The constraint (k-b)^2 <= b(1-b) is convex in b.
    a = isqrt(b0*(D-b0))
    b = isqrt(b1*(D-b1))
    left = max(0, b0-a, b1-b)
    right = min(D, b0+a, b1+b)
    if left > right:
        return False
    # The following proposal for k has no role in the proof of the bound.
    t, h, y = (t0+t1)//2, (h0+h1)//2, (b0+b1)//2
    S = D**4 - t**4
    m = t*t + h*h
    proposal = D * (2*S + m*(2*t*t+j2*D*y)) // (2*S + m*(4+j2)*D*D)
    k = right if h0 == 0 else min(right, max(left, proposal))
    defect = max((k-z)**2-z*(D-z) for z in (b0,b1))
    if defect > 0:
        raise ArithmeticError("infeasible k")
    # Bound (slope - 2*h*(1-k)^2/(h^2+t^2))*(1-t^4) from below.
    # h/(h^2+t^2) decreases in h when h>=t. k=1 removes this term.
    if k == D:
        top, bot = slope, 10000
    else:
        den = h0*h0+t0*t0
        if den == 0:
            return False
        top = slope*D*den-20000*h0*(D-k)**2
        bot = 10000*D*den
    slow = D**4 - (t1 if top >= 0 else t0)**4
    # The upper bound on 2*h*(2*k*(k-v)+j*defect) uses j>=j2/2.
    outer = 4*k*(k*D-t0*t0) + j2*D*defect
    high = (h1 if outer >= 0 else h0)*outer
    return top*slow >= high*bot


def verify(low, j2, start, increments):
    if len(increments) > 100:
        raise ValueError("too many increments")
    leaves = depth = 0
    for i, step in enumerate(increments + (0,)*(100-len(increments))):
        if not (step >= 0 and 0 < start <= start + step < M):
            raise ValueError("bad barrier")
        a = i*D//100
        base = start*D//M
        stack = [(a, a+D//100, low*D//M, 3*D//2, 0)]
        while stack:
            t0,t1,h0,h1,level = stack.pop()
            b0 = base + step*(t0-a)//10000
            b1 = base + (step*(t1-a)+9999)//10000
            if on_panel(t0,t1,h0,h1,b0,b1,step,j2):
                leaves += 1
                depth = max(depth,level)
                continue
            if level >= 60 or min(t1-t0,h1-h0)<2:
                raise ArithmeticError("subdivision failed",i,t0,t1,h0,h1,b0,b1)
            if (t1-t0)*(2+step//10000) >= h1-h0:
                cut=(t0+t1)//2
                stack.extend(((t0,cut,h0,h1,level+1),(cut,t1,h0,h1,level+1)))
            else:
                cut=(h0+h1)//2
                stack.extend(((t0,t1,h0,cut,level+1),(t0,t1,cut,h1,level+1)))
        start += step
    print("h minimum in millionths",low,"j2",j2,"leaves",leaves,
          "max depth",depth,"final b in millionths",start)


if __name__ == "__main__":
    for data in CASES:
        verify(*data)
    print("PASS")
