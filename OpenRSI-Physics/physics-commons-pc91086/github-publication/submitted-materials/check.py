"""Run python -B check.py with python-flint 0.9.0. No network access.

Arb interval checks for PC-91086. The finite prefix checks neither establish
asymptotic digit frequencies nor certify the analytic remainder estimates.
"""
import flint
from flint import arb, ctx


ctx.prec = 2048
phi = (1 + arb(5).sqrt()) / 2
psi = 1 - phi


def gibbs(t):
    x = (-t).exp()
    y = (-phi*t).exp()
    z = 1+x+y
    e = (x+phi*y)/z
    var = (x+phi**2*y)/z - e**2
    return z.log() + t*e - arb(2).log(), e, var, x*y/z**3/var


def parameters():
    t = arb("1.49")
    for _ in range(12):
        entropy_gap, _, var, _ = gibbs(t)
        t = (t + entropy_gap / (t*var)).mid()
    rad = arb(2)**(-1600)
    assert gibbs(t-rad)[0] > 0 and gibbs(t+rad)[0] < 0
    beta = t + arb(0, rad)
    assert beta > arb("1.49")
    _, e, _, tau = gibbs(beta)
    assert 0 < e < 1
    print("beta", beta.str(26), "mean energy", e.str(26))
    # Recheck the supplied four-mode certificate independently.
    pi2 = arb.pi()**2
    for a, b, lower in [(1, 0, 211), (0, 1, 166), (1, 1, 83), (-1, 1, 83)]:
        q2 = (a+phi*b)**2/9
        r2 = 9*(a-b/phi)**2/5
        c = beta*(-2*pi2*tau*r2).exp()/(2*pi2*q2)
        assert 1000*c > lower
        print("mode", (a, b), c.str(15))
    A, B = arb(16)*377/1000, arb(9)*149/200
    assert A*B/(A+B)/9 > arb("0.35") > 1/(2*beta)
    print("quadratic minimum", (A*B/(A+B)/9).str(15))
    return beta, e


def prefix(beta, e):
    # Coefficient pairs represent u + v*phi exactly.
    limit = 1152
    F = [0, 1]
    for _ in range(limit+2):
        F.append(F[-1]+F[-2])
    b = []
    for f in F:
        near = (f*e + arb(1)/2).floor().unique_fmpz()
        assert near is not None
        b.append(int(near))
    eps = [f*e-k for f, k in zip(F, b)]
    assert all(abs(t) < arb(1)/2 for t in eps)
    delta = [w-v-u for u, v, w in zip(b, b[1:], b[2:])]
    changes = []
    prev = None
    u, v = 1, 0
    x = (-beta).exp()
    for j in range(limit+2):
        # phi^(-j) = u + v*phi, phi^(-j-1) = (v-u) + u*phi.
        r = b[j+1]*u + b[j]*(v-u)
        s = b[j+1]*v + b[j]*u
        if prev is not None:
            assert (r-prev[0], s-prev[1]) == (delta[j-1]*u, delta[j-1]*v)
        prev = (r, s)
        alpha = r + s*phi
        assert abs(e-alpha) < phi**(-j)
        assert abs(r+s*psi) < 2*phi**j
        assert (phi**j*(e-alpha) - eps[j+1] + psi*eps[j]).contains(0)
        if j in (24, 64, 128, 256, 512, 1024):
            # Check existence of a nearby zero of the algebraic comparison
            # equation by endpoint signs for these specific approximants.
            def residual(t):
                y = (alpha-(1-alpha)*t)/(phi-alpha)
                assert 0 < y < 1
                return ((1+t+y)/2).log() - r*t.log() - s*y.log()
            rad = 4*abs(e-alpha)
            assert residual(x-rad)*residual(x+rad) < 0
        if 2 <= j <= limit:
            assert delta[j] in (-1, 0, 1)
            if delta[j]:
                assert any(3*abs(t) > 1 for t in eps[j:j+3])
                changes.append(j)
            if j in (64, 128, 256, 512, 1024, limit):
                gap = max(w-u for u, w in zip(changes, changes[1:]))
                print(f"2 <= j <= {j}: {len(changes)} nonzero defects, "
                      f"largest successive spacing {gap}")
        u, v = v-u, u
    print("six algebraic comparison brackets passed")


if __name__ == "__main__":
    print("python-flint", flint.__version__, "precision", ctx.prec, "bits")
    prefix(*parameters())
    print("All interval and integer checks passed.")
