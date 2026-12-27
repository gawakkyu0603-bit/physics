"""Certified sweep bounds for PC-91146 using python-flint 0.9.0."""
from flint import arb, acb, ctx

ctx.prec = 100
R = arb(33)/25
a = arb(4)/25
b = arb(32)/25
beta = arb(173)/100
sigma_lo = arb(1017)/1000
sigma_hi = arb(10225)/10000
cost_hi = arb(7198)/10000
N = 1024
M = 384
unit = arb(0, 1)


def box(j, n):
    return (2*j+1+unit)/(2*n)


def circle(r, t):
    z = r*acb(t.cos_pi(), t.sin_pi())
    z2 = z*z
    q = 1-1/z2
    h = 1+b*(1-z2)
    return 1/z, q*(1+a*z2)**2, h/q


def rad(data, d):
    y, c, _ = data
    return (beta+d*y)**2-c


def H(data, d):
    return data[2]*rad(data, d).sqrt()


def geometry():
    assert b*(R*R-1) < 1
    for j in range(64):
        x = 1+(R-1)*box(j, 64)
        assert (beta*x-1)**2-(x*x-1)*(1+a*x*x)**2 > 0
    for i in range(256):
        data = circle((132+2*unit)/100, box(i, 256))
        for j in range(64):
            y = rad(data, box(j, 64))
            assert y.real > arb(1)/8, (i, j, y)
    print("Real diameter and annulus checked")


def average():
    # Symmetric trapezoidal rule on the full circle
    grid = [circle(R, arb(j)*2/N) for j in range(N//2+1)]
    rho = arb(203)/200
    assert R*rho < arb(134)/100 and R/rho > arb(130)/100
    err = 200/(rho**N-1)+arb(120)/(8*M*M)
    for i in range(M+1):
        d = arb(i)/M
        vals = [H(t, d).real for t in grid]
        av = (2*sum(vals)-vals[0]-vals[-1])/N
        assert av-err > sigma_lo and av+err < sigma_hi, (i, av, err)
    print("Mean bounds", sigma_lo, sigma_hi, "total error", err)


def crossing():
    # Integral from t=0, extension of the second end by symmetry
    n = 1600
    g = [circle(R, box(i, n)) for i in range(n//2)]
    for j in range(128):
        d = 2*box(j, 128)-1
        vals = [H(p,d).real for p in g]
        u = n//2
        while u and vals[u-1] > 0:
            u -= 1
        assert u < n//2
        y = arb(0)
        for i in range(u):
            top = vals[i].upper()
            y += top/n
            assert 2*y < sigma_lo+d, (i, j, y, sigma_lo+d)
    print("Single transverse crossing checked")


def cost():
    # Numerator includes 1/4. Bound second derivatives in x and delta.
    for k in range(64):
        x = 2*box(k,64)-1
        u = 1-x*x
        h = 1+b*u
        v = 1+a*x*x
        V = v*v
        V1 = 4*a*x*v
        V2 = 4*a*v+8*a*a*x*x
        p = h*V/4
        p1 = (h*V1-2*b*x*V)/4
        p2 = (h*V2-4*b*x*V1-2*b*V)/4
        for j in range(32):
            w = box(j,32)+beta*x
            D = u*V+w*w
            D1 = u*V1-2*x*V+2*beta*w
            D2 = u*V2-4*x*V1-2*V+2*beta**2
            assert D > 0
            fxx = p2/D-(2*p1*D1+p*D2)/(D**2)+2*p*D1**2/D**3
            fdd = p*(8*w*w-2*D)/D**3
            assert abs(fxx)<500 and abs(fdd)<40, (k,j,fxx,fdd)
    n = 2048
    err = arb(500)/(3*n*n)+arb(80)/(8*M*M)
    rows = []
    for k in range(n):
        x = arb(2*k+1)/n-1
        v2 = (1+a*x*x)**2
        u = 1-x*x
        rows.append(((1+b*u)*v2/4, u*v2, beta*x))
    for i in range(M+1):
        d = arb(i)/M
        val = sum(p/(w+(d+j)**2) for p,w,j in rows)*(arb(2)/n)
        assert val+err < cost_hi, (i, val, err)
    print("Cost below", cost_hi, "total error", err)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    geometry()
    average()
    crossing()
    cost()
    upper = cost_hi/(arb.pi()*(beta-sigma_hi))
    assert upper < arb(323844)/1000000
    print("Certified upper coefficient", upper)
