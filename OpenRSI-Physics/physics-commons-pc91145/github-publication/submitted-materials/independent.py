"""Independent finite diagnostics. Needs numpy, scipy >= 1.15 and python-flint.

The model and continuum checks are numerical. The series truncation is tested
by repetition at higher degree, with no claim of certified finite M(d).
"""
from math import fsum, sin, cos
import numpy as np
from scipy.special import legendre_p_all
from flint import acb, arb, arb_poly, ctx


ctx.prec = 512
PI = arb.pi()


def balance(d):
    y = ((4/(3*arb(1).exp()*d*d)).lambertw()+1)/2
    return y, 1/(3*PI*d**3*y*y)


def maximum(d, terms=400):
    # Latitude variable w = x/d. R(0)=1. Obtain R'(0) by the Ferrers
    # value and derivative at zero. The ODE gives the Taylor coefficients.
    d2 = d*d
    t = (1/d2-arb(1)/4).sqrt()/2
    omega = 2*d*abs(acb(.75, t).gamma()/acb(.25, t).gamma())**2
    a = [arb(1), -omega]
    for j in range(terms-2):
        a.append(a[j]*(1+d2*j*(j+1))/((j+1)*(j+2)))
    R = arb_poly(a)
    E = arb_poly([v if j % 2 == 0 else 0 for j, v in enumerate(a)])
    S = arb_poly([1, 0, -d2/2])
    U = (S+5*d2)*(1/(1+6*d2))
    # J is the integral contribution of the northern polar cap.
    J = U(arb(0))/2 - (R*S).integral()*(1/(2*omega))
    Fw = (U-E*J).derivative()
    Fww = Fw.derivative()
    y, _ = balance(d)
    w = (d*y).sin()/d
    for _ in range(9):
        w = (w-Fw(w)/Fww(w)).mid()
    assert abs(float(Fw(w))) < 1e-65
    x = d*w
    K = x*Fw(w)/d-(1-x*x)*Fww(w)/d2
    return x.asin(), K


def truncated(u, d, N):
    # Project S(t)P_j(t) using its three Legendre coefficients, then
    # integrate each P_j via P_{j+1}-P_{j-1}. All derivatives use x.
    x = sin(u)
    P, P1, P2 = legendre_p_all(2*N+3, x, diff_n=2)
    j = np.arange(0, 2*N+1, 2)
    J = np.empty(N+2)
    J[0] = x
    J[1:] = (P[3::2]-P[1:-1:2])/(4*np.arange(1,N+2)+1)
    A = (j+1)*(j+2)/((2*j+1)*(2*j+3))
    C = j*(j-1)/((2*j+1)*(2*j-1))
    I = ((1+A+C)*J[:-1]-A*J[1:]-C*np.r_[0., J[:-2]])/2
    g = (j+.5)/(1+d*d*j*(j+1))
    S = 1-x*x/2
    T1 = -x/(2+12*d*d)+fsum(g*(P1[j]*I+S*P[j]**2))
    T2 = -1/(2+12*d*d)+fsum(g*(P2[j]*I+3*S*P[j]*P1[j]-x*P[j]**2))
    return cos(u)*T1, (1-x*x)*T2-x*T1


def check_center():
    for ds in (".02", ".01", ".005", ".0025", "1e-6", "1e-12", "1e-18"):
        d = arb(ds)
        y, B = balance(d)
        u, K = maximum(d)
        uu, KK = maximum(d, 560)
        assert abs(float(u-uu))+abs(float(K-KK)) < 1e-35
        x = u/d
        C = (1-u.sin()**2/2)/(PI*d*d*K*(2*u).sin())
        e = [float(abs(x-y)/u**2), float(abs(K-1.5*x)/(x*u**2)),
             float(abs(C/B-1)/u**2)]
        L = -d.log()
        z = (4/(3*d*d)).lambertw()/2
        diff = L**3*(1/y**2-1/(z*(z+.5)))
        assert max(e) < 2
        print(ds, "center, K, balance errors in u^2 units", *(f"{v:.8g}" for v in e),
              "L times normalized balance gap", f"{float(diff):.8g}")
        if d < .002:
            continue
        N = round(float(B))
        u, d, K, B = map(float, (u, d, K, B))
        er = []
        for t in (-.4, 0., .7):
            f, g = truncated(u+t/(4*N), d, N)
            angle = (4*N+3)*u+t
            er.append([abs(4*N*f/K+t-B/N*sin(angle))/u, abs(g/K+1-B/N*cos(angle))/u])
        print("N, angular latitude, K, normalized errors", N, f"{u:.10f}", f"{K:.7f}",
              *np.max(er, axis=0))
        assert np.max(er) < .21


def check_rational_period():
    # Target true continuum periods. Smaller p are intentionally too small
    # to see exact agreement with a limiting cluster value.
    C = 8/(3*PI**4)
    c = 2*arb(2).sqrt()/3
    for D in (0, 1, 2):
        beta = arb(3-D)/4
        s = (D/c)**(arb(2)/3)
        errors = []
        for p in (10**4, 10**7, 10**12):
            target = PI/(2*(p+beta/(C*p*p*arb(p).log())))
            d0 = target/(-target.log())
            d = 1.1*d0
            a = maximum(d0)[0]-target
            for _ in range(12):
                b = maximum(d)[0]-target
                if abs(float(b)) < 1e-70:
                    break
                d0, d = d, (d-b*(d-d0)/(b-a)).mid()
                a = b
            u, _ = maximum(d)
            assert abs(float(u-target)) < 1e-60
            r = PI/(2*u)
            _, B = balance(d)
            q = u**(arb(2)/3)
            n0 = B/(1+(s+.5)*q)
            j = int((n0/p+.5).floor().unique_fmpz())
            A = (B/(j*p)-1)/q
            T = 4*(arb(.75)-j*(r-p))
            assert abs(T) < c*A**1.5
            errors.append(abs(float(T-D)))
        print("target D, actual continuum phase errors", D, *errors)
        assert errors[-1] < errors[1] < errors[0]


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Assertions required.")
    check_center()
    check_rational_period()
