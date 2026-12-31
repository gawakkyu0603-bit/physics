"""PC-91567. Exact finite checks, independent of the asymptotic argument."""
from fractions import Fraction as F
from itertools import product
from collections import defaultdict

if not __debug__:
    raise RuntimeError("Assertions must be enabled.")

steps = list(product((-1, 1), repeat=2))


def forward_moments(alpha, gamma, n, x, y):
    terms = [(i, j, (1+i*alpha*(y-j)/n)*(1+j*gamma*(x-i)/n)/4)
             for i, j in steps]
    assert sum(w for i, j, w in terms) == 1+alpha*gamma/n**2
    assert sum(i*w for i, j, w in terms) == alpha*y/n-alpha*gamma*x/n**2
    assert sum(j*w for i, j, w in terms) == gamma*x/n-alpha*gamma*y/n**2
    assert sum(i*j*w for i, j, w in terms) == -(alpha+gamma)/n+alpha*gamma*x*y/n**2


def check_modes(r, s, beta):
    alpha, gamma = beta*s/r, beta*r/s
    assert 0 < alpha < 1 and 0 < gamma < 1 and alpha != gamma
    assert r*r+s*s == 1 and alpha*gamma == beta*beta
    count = 0
    for n in range(3, 16):
        for x, y in product(range(1-n, n, 2), repeat=2):
            forward_moments(alpha, gamma, n, x, y)
            weights = [(1+i*alpha*y/n)*(1+j*gamma*x/n)/4 for i, j in steps]
            assert sum(weights) == 1
            for sign in (-1, 1):
                mean = sum(w*(r*i+sign*s*j) for w,(i,j) in zip(weights,steps))
                assert mean == sign*beta*(r*x+sign*s*y)/n
            count += 1
    variance = F(1)
    for n in range(1, 301):
        assert variance <= F(n)/(1+2*beta)+1
        variance = (1-beta/n)**2*variance+1
    a = beta+F(1,2)
    delta = min(beta-F(1,2), 1-beta)/100
    for i in range(-100, 101):
        perturbation = F(i, 100)
        b = a+perturbation
        coefficient = a+(1+delta)*perturbation+2*beta*b-2*b*b
        assert coefficient == (delta-2*a)*perturbation-2*perturbation**2
    return count


def survival(alpha, gamma, c, N):
    """Integer path weights with common denominator at each step."""
    a, b = alpha.numerator, alpha.denominator
    g, d = gamma.numerator, gamma.denominator
    state = {z:1 for z in steps if abs(z[0]-z[1]) < 2*c}
    denominator = 4
    result = [F(1), F(len(state), denominator)]
    for n in range(1, N):
        next_state = defaultdict(int)
        lost = 0
        for (x, y), h in state.items():
            for i, j in steps:
                mass = h*(b*n+i*a*y)*(d*n+j*g*x)
                if abs(x+i-y-j) < 2*c:
                    next_state[x+i, y+j] += mass
                else:
                    lost += mass
        factor = 4*b*d*n*n
        assert sum(state.values())*factor == sum(next_state.values())+lost
        state = next_state
        denominator *= factor
        result.append(F(sum(state.values()), denominator))
    return result


if __name__ == "__main__":
    count = sum(check_modes(*p) for p in (
        (F(3,5), F(4,5), F(3,5)),
        (F(21,29), F(20,29), F(4,5)),
        (F(20,29), F(21,29), F(9,10))))
    print("Forward moments and conditional drifts:", count, "tests")
    print("Stable variance: 900 checks, quadratic coefficient: 603 checks")
    alpha, gamma = F(9,10), F(1,2)
    test = survival(alpha, gamma, 2, 4)
    assert test[2:] == [F(159,160), F(1557,1600), F(1411987,1536000)]
    print("c = 2, survival at 2, 3, 4:", *(str(t) for t in test[2:]))
    for c in (2, 4, 8):
        p = survival(alpha, gamma, c, 2*c*c)
        assert p == survival(gamma, alpha, c, 2*c*c)
        assert all(x >= y > 0 for x, y in zip(p,p[1:]))
        print("c =", c, "survival at c^2 and 2 c^2 (rounded):",
              *(format(float(p[i*c*c]), ".9f") for i in (1,2)))
    print("PASS")
