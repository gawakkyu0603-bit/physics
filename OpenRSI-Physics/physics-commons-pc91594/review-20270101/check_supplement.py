"""Refined slack-penalty certificate for PC-91594.

Modified from Yohtaro Soga's check.py in #16019 (Apache-2.0).
The proof uses corner concavity and a latitude trapezoid for the shortfall.

Python >=3.10 with python-flint 0.9.0. No floating point inputs.
"""
from bisect import bisect_left
from itertools import accumulate
from flint import arb, ctx

ctx.prec = 112
pi = arb.pi()
c = arb(1)/arb(3).sqrt()
s = (arb(2)/3).sqrt()
Q, T = 10**8, 10**6
eta = 205*Q//10000
N, M = 4096, 16384
D = 200
weights = list(range(-200, 140, 20)) + list(range(140, 201))


def require(ok, what):
    if not ok:
        raise ArithmeticError(what)


def lower(x):
    """Integer k with k/Q <= x and error <2/Q."""
    y = x*Q
    k = int(y.lower().floor().unique_fmpz())
    require(k <= y and y < k+2, "rounding")
    return k


def cap(z):
    # Integrate 4/pi times r and zr, with negative sign to the left of z.
    def prim(x):
        r = (1-x*x).sqrt()
        return (x*r+x.asin())/2, -r**3/3
    a, b = prim(s)
    u, v = prim(z)
    return 4/pi*(pi/4+a-2*u), 4/pi*(b-2*v)


def trial_and_rows():
    # Latitude z denotes the possible slack location. The test is at -z.
    a, b = -arb(4675)/10000, arb(22355)/100000
    A, B = -s*a, c-s*s*b
    require(s < A/B and A/B < 1, "cap split")
    k, l = cap(A/B)
    value = -A*k+B*l
    rows = []
    n = 4*N
    h = 2*s/n
    for i in range(n+1):
        v = arb(2*i-n)/n
        z = s*v
        r = (1-z*z).sqrt()
        theta = pi if i == 0 else arb(0) if i == n else (c*v/r).acos()
        sn = [theta/pi]+[(m*theta).sin()/(m*pi) for m in range(1,6)]
        def mode(m, x, p, w):
            u = sn[m]
            v1 = sn[m-1]+sn[m+1]
            v2 = 2*u+sn[abs(m-2)]+sn[m+2]
            P = -2*c*z*u+s*r*v1
            K = ((c*z)**2*u-c*z*s*r*v1+(s*r)**2*v2/4)/s
            return (x+c*w)*K+(p+w*z/s)*P
        p = mode(1, 1, a, b)
        q = mode(3, arb(12898)/100000, -arb(6958)/100000,
                 -arb(128)/1000)
        # Integral of |p+q(1-4t^2)| on [0,1].
        y = p-q/3
        if (p+q)*(p-3*q) < 0:
            y -= 4*(p+q)*((p+q)/(4*q)).sqrt()/3
        elif not (p+q)*(p-3*q) > 0:
            y = abs(p)+3*abs(q)
        value += 4/pi*h*abs(y)/(2 if i == 0 or i == n else 1)

        if i%4 == 2:
            W = 2*(1-v*v).sqrt()**3/(3*pi*s*r)
            U = r*(theta-(2*theta).sin()/2)/pi
            V = c*W+z*U
            zl, zh = z-2*h, z+2*h
            rl = (1-(zl if i < n//2 else zh)**2).sqrt()
            rows.append((lower(W), lower(U), lower(V), lower(zl),
                         lower(zh)+2, lower(rl)))
    # Crude bounds 80 on the L1 norms of the two second derivatives.
    value += 4/pi*h*h/8*320
    print("Amplitude upper sum", value)
    require(1000000*value < 19436, "upper amplitude")
    return rows


def prepare():
    ys = [arb(1)]+[(j*pi/(2*M)).cos() for j in range(1,M)]+[arb(0)]
    table = []
    for a in weights:
        cells = [lower(y*(1-y*a/D)) for y in ys]
        v = sorted(max(0,min(u,w)) for u,w in zip(cells,cells[1:]))
        table.append((v, list(accumulate(v, initial=0))))
    cap_choices = [(lower(x), lower(y))
                   for x,y in (cap(s+(1-s)*i/256) for i in range(256))]
    cap_choices.append((-cap_choices[0][0]-1,-cap_choices[0][1]-1))
    return table, cap_choices

def loss(table, i, p):
    """Upper shortfall in units of 1/Q for lower magnitude p/Q."""
    if p == 0:
        return 2*eta
    y, sy = table[i]
    k = bisect_left(y, (Q*eta+p-1)//p)
    return (2*(Q*eta*k-p*sy[k])+M*Q-1)//(M*Q)


def choose(table, mass, p):
    # Only selects a feasible test. Optimality is never assumed.
    if mass <= 0:
        return 0
    def score(i):
        return weights[i]*mass - 2*D*T*loss(table, i, p)
    lo, hi = 0, len(weights)-1
    while hi-lo > 4:
        j = (hi+lo)//2
        if score(j) < score(j+1):
            lo = j+1
        else:
            hi = j
    return max(range(lo,hi+1), key=score)


def boxbound(rows, table, caps, a0, a1, b0, b1):
    am, bm = a0+a1, b0+b1
    xcap, ycap = max(caps, key=lambda xy: bm*xy[1]-am*xy[0])
    corners = [(a0,b0), (a0,b1), (a1,b0), (a1,b1)]
    twice_loss = [0]*4
    W = U = V = 0
    for w, u, v, zl, zh, rl in rows:
        # Enclose (A+Bz) in [low,high]/(T*Q).
        low = a0*Q+min(b0*zl, b1*zl)
        high = a1*Q+max(b0*zh, b1*zh)
        if low > 0:
            sign = 1
        elif high < 0:
            sign = -1
        else:
            sign = 0
        p = (rl*abs(4*am*Q+2*bm*(zl+zh)))//(8*T*Q)
        # The antipodal longitude is shifted by pi.
        mid = 2*T*w-am*u-bm*v
        if sign:
            i = choose(table, -sign*mid, p)
            chosen = -sign*weights[i]
            # Lower endpoints for sign*(A+Bz) at both latitude endpoints.
            left, right = (zl,zh-2) if sign > 0 else (-zl-2,-zh)
            for j, (A,B) in enumerate(corners):
                base = sign*A*Q
                p1 = max(0,rl*(base+B*left)//(T*Q))
                p2 = max(0,rl*(base+B*right)//(T*Q))
                twice_loss[j] += loss(table, i, p1) + loss(table, i, p2)
        else:
            chosen = D if mid >= 0 else -D
            for j in range(4):
                twice_loss[j] += 4*eta
        W += chosen*w
        U += chosen*u
        V += chosen*v
    # Conservative rounding allowance including the cap.
    bottom = []
    for j, (A,B) in enumerate(corners):
        x = arb(B*ycap-A*xcap)/(Q*T)
        y = 2*s*(2*(T*W-A*U-B*V)-D*T*twice_loss[j])/(2*D*N*T*Q)
        bottom.append(x+y)
    result = min(v.lower() for v in bottom)
    return result-arb(20)/Q-(2*s/N)**2*10


def cover(rows, table, caps):
    queue = [(340000,410000,280000,540000,0)]
    seen, passed, deepest = 0, 0, 0
    worst = arb(1)
    while queue:
        a0,a1,b0,b1,d = queue.pop()
        lo = boxbound(rows,table,caps,a0,a1,b0,b1)
        seen += 1
        if lo > arb(11771)/1000000:
            passed += 1
            deepest = max(deepest,d)
            worst = min(worst,lo.lower())
        else:
            require(d < 25, ("box depth",a0,a1,b0,b1,d,lo))
            if 2*(a1-a0) >= b1-b0:
                m = (a0+a1)//2
                queue.extend(((a0,m,b0,b1,d+1),(m,a1,b0,b1,d+1)))
            else:
                m = (b0+b1)//2
                queue.extend(((a0,a1,b0,m,d+1),(a0,a1,m,b1,d+1)))
    print("Boxes, leaves, depth",seen,passed,deepest)
    print("Least certified lower endpoint",worst)
    fraction = arb(19436-11771)/1000000/(4*s*(arb(205)/10000))
    print("Exceptional area fraction below",fraction)
    require(1000000*fraction < 114484,"fraction")
    print("All checks passed.")


if __name__ == "__main__":
    cover(trial_and_rows(),*prepare())

