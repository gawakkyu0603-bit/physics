"""Exact auxiliary checks for the two-injection theorem. Python standard library."""

from fractions import Fraction as F
from platform import python_version


class Poly(dict):
    """Sparse integral polynomial. A monomial is a sorted tuple of symbols."""

    @classmethod
    def lift(cls, a):
        return a if isinstance(a, cls) else cls({(): a} if a else {})

    def __add__(self, other):
        result = Poly(self)
        for key, value in self.lift(other).items():
            result[key] = result.get(key, 0) + value
            if result[key] == 0:
                del result[key]
        return result

    __radd__ = __add__

    def __neg__(self):
        return Poly({key: -value for key, value in self.items()})

    def __sub__(self, other):
        return self + (-other)

    def __rsub__(self, other):
        return -self + other

    def __mul__(self, other):
        result = Poly()
        for k, a in self.items():
            for l, b in self.lift(other).items():
                mon = tuple(sorted(k + l))
                result[mon] = result.get(mon, 0) + a * b
                if result[mon] == 0:
                    del result[mon]
        return result

    __rmul__ = __mul__


def symbols(names):
    return tuple(Poly({(name,): 1}) for name in names.split())


def algebra():
    M, V, A, B, d, f = symbols("M V A B d f")
    R = V + (M - A) * (M - B)
    U = A + B - M
    Fd, Ff = M * R + (V - R) * d, M * R + (V - R) * f
    assert M * (R + d * U) - A * B * d == Fd
    assert (R + f * U) * Fd - (R + d * U) * Ff == (f - d) * R * A * B
    s, t, J, C = symbols("s t J C")
    disc = (s + t + 2 * C * J * V) * (s + t + 2 * C * J * V)
    disc -= 4 * (1 - C * V * V) * (s * t - C * J * J)
    assert disc == (t - s) * (t - s) + 4 * C * (J + V * s) * (J + V * t)
    print("Moment difference and discriminant polynomials: PASS")

    # h and k denote c-tilde and b-tilde. The suffix 1 denotes a derivative.
    x, l, delta, j, c, h, b, k, g = symbols("x l delta j c h b k g")
    j1, c1, h1, k1, g1 = symbols("j1 c1 h1 k1 g1")
    S, T, H = symbols("S T H")
    P = c * c - h * h - delta * j * j
    Z = h * h + k * j
    W = c1 * h - c * h1
    E = b - k + delta * j
    w = delta * (j1 * h - j * h1 - h * Z)
    NS, NT, NH = P * h, l * P * h + w, W + c * h * E
    inj = S + l * T
    T1 = -j * inj + c * H
    H1 = c * inj + b * H
    hHt = c * H + delta * j * T
    # Differentiate c H + delta j t - h H-tilde and clear h.
    residual = h * (c1 * H + c * H1 + delta * (j1 * T + j * T1))
    residual -= (h1 + h * k) * hHt + h * h * h * (inj + delta * T)
    assert residual == NS * S + NT * T + NH * H
    adjS = (M * x + g) * NS + j * NT - c * NH
    adjT = x * NS + (l * j + g) * NT - l * c * NH
    assert adjT - l * adjS == -(l * M - 1) * x * NS + g * w
    # At h=0 the first residual in (4) factors without dividing by j.
    at_root = c * h1 * E + c * (-delta * j * h1) - (g - b) * (-c * h1)
    assert at_root == c * h1 * (g - k)
    print("Normal row (3), adjoint difference and root identity (4): PASS")

    Z1 = 2 * h * h1 + k1 * j + k * j1
    w1 = -delta * (h1 * Z + h * Z1)
    eq4 = w1 + (l * M - 1) * x * NS - g * w
    twice_rhs = 3 * Z1 + (k1 - 2 * g1) * j + (2 * g - k) * j1
    eq5_twice = 2 * delta * g * Z + 2 * (l * M - 1) * x * P - delta * twice_rhs
    affine = (k - g) * h1 - (k1 - g1) * h
    assert 2 * eq4 == h * eq5_twice - 2 * delta * j * affine
    print("Cleared polynomial identity from (4) to (5): PASS")


def physical(scale, rates, s):
    # Uniform r. The chosen y-coordinate unit vector e has rational entries.
    d = tuple(F(scale * scale * i) for i in (1, 2, 3))
    r = 1 / sum(d)
    e = tuple(F(scale * i) for i in (1, -2, 1))
    a, b, c = rates
    K = ((-a - b, a, b), (a, -a - c, c), (b, c, -b - c))
    one = (F(1),) * 3

    def dot(y, z):
        return r * sum(i * j for i, j in zip(y, z))

    def mult(y):
        return tuple(sum(i * j for i, j in zip(row, y)) for row in K)

    def dy(y):
        return tuple(i * j for i, j in zip(d, y))

    assert dot(e, e) == 1 and dot(e, one) == dot(e, d) == 0
    M, M2 = dot(d, d), dot(d, dy(d))
    lam = 1 / (M - 1 / dot(one, one))
    V, J = M2 - M * M, -dot(d, mult(d))
    u, v = dot(e, mult(d)), dot(e, dy(d))
    p, q = -dot(e, mult(e)), dot(e, dy(e))
    assert v > 0 and dot(dy(d), dy(d)) - 2 * M * M2 + M**3 == lam * V**2 + v**2
    coeff = (p * J - u**2, p * V + q * J + 2 * u * v, q * V - v**2)
    assert min(coeff) > 0
    j, h, k = J + s * V, u - s * v, -p - s * q
    # Differentiate the original and transformed affine systems independently.
    Y0, Y = (F(0),) * 3, d
    S0 = T0 = H0 = T = H = F(0)
    S = F(1)
    for n in range(21):
        assert (S, T, H) == (dot(one, Y), dot(d, Y) - M * S, dot(e, Y))
        if n == 2:
            assert T == -V + j * M * s + lam * j**2 + h**2
        Y0, Y = Y, tuple(z - s * i - n * l for z, i, l in zip(mult(Y), dy(Y), dy(Y0)))
        I, I0 = S + lam * T, S0 + lam * T0
        S1 = -s * (M * S + T) - n * (M * S0 + T0)
        T1 = -j * I + h * H - n * (V * I0 + v * H0)
        H1 = h * I + k * H - n * (v * I0 + q * H0)
        S0, T0, H0, S, T, H = S, T, H, S1, T1, H1
    print(f"Exact jets 0..20: scale={scale}, K12,K13,K23={rates}, s={s}: PASS")
    print("  det coefficients:", ", ".join(map(str, coeff)))


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Use Python with assertions enabled.")
    print("Python", python_version(), "standard library")
    algebra()
    for scale, rates in ((1, (2, 3, 5)), (2, (7, 4, 2))):
        for injection in (1, 2, F(5, 3)):
            physical(scale, rates, injection)
