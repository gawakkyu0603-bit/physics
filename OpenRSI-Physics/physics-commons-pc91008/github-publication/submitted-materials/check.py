"""PC-91008. Run with Python 3.10+ and no third-party packages."""
from fractions import Fraction as F
from math import factorial

# An even Taylor polynomial for exp(-x^2/8), integrated term by term.
def primitive(x):
    return sum((-1)**k * x**(2*k + 1) / (8**k * factorial(k) * (2*k + 1))
               for k in range(121))


def prove_cluster_bound():
    # pi > 3.14 and Euler's e > 2.7 suffice.
    density = F(1996, 10000)
    assert density**2 * 8 * F(314, 100) > 1
    center = F(107, 20)
    u = center + 9
    assert u*u/8 > 24 and F(27, 10)**24 > 10**10 and 4*density/u < 1
    values = {r: primitive(center-r) for r in range(-9, 13)}
    mass = {-9: F(1, 10**10)}
    for r in range(-8, 13):
        mass[r] = density * (values[r-1] - values[r])
        assert mass[r] > 0
    q, t = F(443, 1000), F(29, 20)
    print("Degree, maximizing x for one unit, upper ratio (ceiling in millionths)")
    for d in range(1, 7):
        one = [sum(mass[r] * t**(d-x-2*max(0, r))
                   for r in range(-9, d+x+1)) for x in range(d+1)]
        two = sum(mass[r] * t**(4*d-2*(max(0, r)+r+9))
                  for r in range(-9, 2*d-9+1))
        ratio = (max(one) + two) / (q * (1-q)**(6-d))
        if ratio >= F(999, 1000):
            raise ArithmeticError("cluster bound failed")
        print(d, one.index(max(one)), -((-ratio * 10**6)//1))


# Each row gives fields at the target hold, multiplied by 1000.
# The marked representative is the unique entry congruent to +/-1 mod 10.
WITNESSES = [
    (2201, 2225, [9999, -755, 995]),
    (2226, 2248, [825, -985, 9999]),
    (2249, 2260, [10001, -625, -325, 555, -835, 1155]),
    (2261, 2350, [10001, -745, 395]),
    (2351, 2374, [9999, -995, 655, 245]),
    (2375, 2499, [9999, -505, 175, 495, 8995, 10175]),
]


def field(j):
    if j <= 2200:
        return -20000 + 10*j
    if j <= 2350:
        return 2000 - 10*(j-2200)
    return 500 + 10*(j-2350)


def replay(target, row):
    random_fields = [w-field(target) for w in row]
    assert all(abs(h) < 32000 and h % 10 in (1, 5, 9) for h in random_fields)
    assert sum(h % 10 != 5 for h in random_fields) == 1
    # Fixed -1 at each end. Four transverse neighbors per site are also -1.
    a, b = ([-1]*(len(row)+2) for _ in range(2))
    for j in range(target+1):
        states = {}
        h = field(j)
        while True:
            pre = tuple(a+b)
            if pre in states:
                return j, len(states)-states[pre]
            states[pre] = len(states)
            for layer, other, coupling in ((a,b,502), (b,a,-502)):
                for i, disorder in enumerate(random_fields, 1):
                    f = (h + disorder + coupling*other[i]
                         + 1000*(layer[i-1]+layer[i+1]-4))
                    assert abs(f) != 4500
                    layer[i] = 1 if f > 4500 else -1 if f < -4500 else 0
            if pre == tuple(a+b):
                break
    raise ArithmeticError(f"no interruption through {target}")


def prove_witnesses():
    previous = 2200
    for lo, hi, row in WITNESSES:
        assert lo == previous+1
        for target in range(lo, hi+1):
            hit = replay(target, row)
            if hit != (target, 2):
                raise ArithmeticError((target, hit))
        print(f"First interruption at each step {lo} through {hi}, period 2")
        previous = hi
    print("Full-grid replays:", previous-2200)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Use Python without -O")
    prove_cluster_bound()
    prove_witnesses()
