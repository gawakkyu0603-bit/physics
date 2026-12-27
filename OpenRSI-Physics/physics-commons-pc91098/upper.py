"""Strict upper certificate for PC-91098. Python 3 and python-flint 0.9.0."""
from flint import acb, acb_poly, arb, arb_poly, ctx

N = 31
B = [
    -57584538040, -91858245674, -88582227098, -48451111574, 12520137478,
    68646058571, 94733346439, 77302740698, 22295192910, -44971872843,
    -89577387899, -84369696030, -27814913657, 48492630632, 92511598869,
    65524109549, -19425873855, -88842954049, -62618406101, 45477235931,
    91400083731, -25317267077, -96058958971, 97600591528, -43747586141,
    11021315607, -1632066269, 137718164, -5926469, 101272,
]


def bound():
    pi = arb.pi()
    u = arb(1631) / 2000
    c = (2 * u).cos()
    den = 2 * sum(b * (u * j / N).sin() for j, b in enumerate(B, 1))
    if len(B) != N - 1 or 0 in den:
        raise ArithmeticError("invalid curve")
    r = arb_poly([0, 1])
    X, Y = arb_poly(), arb_poly()
    for j, b in enumerate(B, 1):
        arg = j * pi / (2 * N)
        p, q = r ** (N - 1 - j), r ** (N - 1 + j)
        X += b * arg.cos() / den * (p - q)
        Y += b * arg.sin() / den * (p + q)

    total = acb(0)
    for i in range(16):
        center = arb(2 * i + 1) / 32
        # Expand in a local coordinate before interval evaluation.
        xp = acb_poly(X(r + center))
        yp = acb_poly(Y(r + center))

        def integrand(t, analytic):
            x = xp(t - center)
            y = yp(t - center)
            d = t ** (2 * N - 2)
            m2 = (d + x * x - y * y) ** 2 + 4 * x * x * y * y
            m = m2.sqrt(analytic=analytic)
            h2 = y * y * (4 * x * x + 2 * m * d / (d + x * x + y * y + m))
            h = h2.sqrt(analytic=analytic)
            t2n = t ** (2 * N)
            return t * h / (1 + 2 * c * t2n + t2n * t2n)

        total += acb.integral(integrand, arb(i) / 16, arb(i + 1) / 16,
                              abs_tol=arb("1e-16"), rel_tol=arb("1e-16"))
    return 4 * N * (2 * u).sin() / (pi - 2 * u) * total


if __name__ == "__main__":
    ctx.prec = 144
    result = bound()
    print("Poisson upper certificate", result)
    if not (0 in result.imag and 0 < result.real < arb(3249981) / 10**6):
        raise ArithmeticError("upper bound not certified")
