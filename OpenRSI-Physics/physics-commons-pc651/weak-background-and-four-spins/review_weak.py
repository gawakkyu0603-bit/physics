"""Independent K4 minus one edge check via a nine-state lumped birth-death chain."""
import mpmath as mp

mp.mp.dps = 55
states = [(a, b) for a in range(3) for b in range(3)]
half = [s for s in states if s < (2 - s[0], 2 - s[1])]


def odd_matrix(t, j):
    matrix = mp.matrix(len(half))
    for row, (a, b) in enumerate(half):
        changes = []
        for group, count in enumerate((a, b)):
            for sign, multiplicity in ((-1, 2 - count), (1, count)):
                if not multiplicity:
                    continue
                if group == 0:
                    field = t * (2*b-2) + j * (2*a-2-sign)
                    target = (a-sign, b)
                else:
                    field = t * (2*a-2 + 2*b-2-sign)
                    target = (a, b-sign)
                rate = multiplicity * (1 - sign * mp.tanh(field)) / 2
                changes.append((target, rate))
        for target, rate in changes:
            matrix[row, row] += rate
            reverse = (2-target[0], 2-target[1])
            if target == reverse:
                continue
            column = half.index(min(target, reverse))
            matrix[row, column] -= rate if target < reverse else -rate
    return matrix


def gap(t, j):
    eigenvalues = mp.eig(odd_matrix(t, j), left=False, right=False)
    return min(value.real for value in eigenvalues)


def cubic(b):
    rho = (b + 1 + mp.sqrt((b-1)**2+16)) / 2
    alpha, beta = 2, rho - b
    norm = mp.sqrt(alpha**2 + beta**2)
    alpha, beta = alpha/norm, beta/norm
    return (rho * ((b**2 + 2)*alpha**2 + 3*beta**2)
            - mp.mpf(2)/3*(b**3*alpha**2 + beta**2 + 4*alpha*beta))


rho = (1+mp.sqrt(17)) / 2
leading = -4/(4+rho**2)
next_term = mp.diff(cubic, 0)
print("K4-e limiting slope and quadratic correction:", mp.nstr(leading, 20), mp.nstr(next_term, 20))
for s in ("0.001", "0.0001", "0.00001"):
    t = mp.mpf(s)
    step = mp.mpf("1e-17")
    derivative = (gap(t,step)-gap(t,-step))/(2*step)
    coefficient = (derivative-leading)/t**2
    print("t", s, "derivative", mp.nstr(derivative, 19), "quadratic coefficient", mp.nstr(coefficient, 16))
    assert abs(coefficient - next_term) < 4.1*t
t = mp.mpf("0.01")
eta = 5*t
sep = 2-2*eta
d = mp.mpf(13)/2 + 25/sep
lhs = 2*mp.sqrt((t*d/(rho-t*mp.mpf(13)/2))**2+(eta/sep)**2)+2*t
assert lhs < mp.mpf(1)/3 < -leading
print("Sufficient upper bound at t=1/100:", mp.nstr(lhs, 18))
