"""Python 3.10+, standard library. Run python -I check.py.

Exact algebra and finite pulse diagnostics for lower.md and upper.md.
For the certified numerical upper bound use certify.py separately.
"""
from cmath import cosh, sinh, sqrt as csqrt
from fractions import Fraction as F
from math import atan, exp, log, pi, sqrt


def identities():
    # In lower (6) put z = r/sqrt(2). Check the determinant
    # in Q(sqrt(2)) by rational polynomial interpolation.
    # In upper (9) put z = sqrt(2) r.
    for r in map(F, range(-3, 5)):
        # D = 1-r/2 + (1-r)/sqrt(2)
        d0, d1 = 1-r/2, 1-r
        det = (2*r-1)/2*(1-r*r/2)
        p, q = det-d0*(1-d0)+d1*d1/2, -d1*(1-2*d0)
        assert p == -r*(r-1)**2/2 and q == (r-1)**2
        z2, w2 = 2*r*r, 2*(r+1)**2
        D1 = 2*z2*(1-z2)+4*r*(1+2*r)
        numer = (5-3*z2)*w2-D1
        assert numer == -w2*w2-4*(r+1)*w2+17*w2-12*(r+1)
        # The first variation of the Laurent coefficient
        assert -5*(1-r*r)/2-(5*r*r-1)/2+2 == 0
    print("Exact determinant, endpoint derivative and Laurent identities passed")


def mul(x, y):
    a,b,c,d = x
    e,f,g,h = y
    return (a*e+b*g,a*f+b*h,c*e+d*g,c*f+d*h)


def prop(v, gamma, t):
    if not v:
        return (1,0,0,exp(-gamma*t/2))
    q = gamma/4
    k = csqrt(q*q-abs(v)**2)
    E = exp(-q*t)
    c, s = E*cosh(k*t), E*sinh(k*t)/k if k else E*t
    return (c+q*s,-v.conjugate()*s,v*s,c-q*s)


def pulse(gamma, dark):
    """Direct midpoint sampling of the forward column and backward row.

    The dark interval is split on the decay time scale. The same intervals
    are propagated independently with the imaginary detuning of lower.md.
    """
    eta = sqrt(2)
    m = 5000
    sections = [(0.4+0.3j,2.3),(-.2j,1.1),(0.,dark),
                (.33-.1j,2.9),(-.05+.39j,2.1)]
    blocks = [(v,t/m) for v,t in sections for _ in range(m)]
    I = (1.,0.,0.,1.)
    K = [prop(v,gamma,t) for v,t in blocks]
    R = [I]
    for y in reversed(K):
        R.append(mul(R[-1],y))
    R.reverse()
    # Choose a splice with forward survival about 0.8 when available.
    U = I
    cut = len(blocks)
    for j, y in enumerate(K):
        if abs(U[0])**2+abs(U[2])**2 < .8:
            cut = j
            break
        U = mul(y,U)
    U = V = I
    eps2 = pieces = surplus = W2 = atten = 0.
    for j, (v,t) in enumerate(blocks):
        if j == cut:
            P = 1-abs(U[0])**2-abs(U[2])**2
            Q = 1-abs(R[j][0])**2-abs(R[j][1])**2
            surplus = P*Q
        M = prop(v,gamma,t/2)
        pred = mul(M,U)
        succ = mul(R[j+1],M)
        ug,ue = abs(pred[0])**2,abs(pred[2])**2
        rg,re = abs(succ[0])**2,abs(succ[1])**2
        eps2 += gamma*t*ue*(1-rg)
        if j < cut:
            W2 += t*ug*ue/(ug+ue)**2
            pieces += gamma*t*ue*(1-rg)
        else:
            W2 += t*rg*re/(rg+re)**2
            pieces += gamma*t*re*(1-ug)
        U = mul(K[j],U)
        N = prop(v,2*eta,t/2)
        M = mul(N,V)
        z = 1-2*abs(M[2])**2/(abs(M[0])**2+abs(M[2])**2)
        assert z > 1/sqrt(2)-1e-12
        atten += eta*t*(1-z)
        V = mul(N,M)
    Tlog = -log(abs(V[0])**2)
    end = log(1+abs(V[2]/V[0])**2)
    assert abs(pieces-eps2-surplus) < 1e-6
    assert abs(atten+end-Tlog) < 2e-5
    # A direct bound, without absorbing the gamma terms
    a = 1/sqrt(2)
    assert (1+a-a*gamma/eta)*atten/eta < (1+1.5*a*gamma/eta)*4*W2+2*a/eta
    print(f"gamma {gamma}, dark duration {dark}, splice error "
          f"{pieces-eps2-surplus:.3g}, attenuation error {atten+end-Tlog:.3g}")


if __name__ == "__main__":
    identities()
    B = sqrt(2)
    print("Lower bound", (1+1/B)*atan(1/B)/(2*pi*B))
    print("Right derivative in upper (10)",
          ((2-B*log(1+B))*(B-1)-B/2)/(pi*(B-1)**2))
    for gamma, wait in ((.1,0),(.03,30),(.01,300)):
        pulse(gamma,wait)
