"""Upper amplitude and lower slack-penalty certificate for PC-91594.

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
eta = 22*Q//1000
N, M = 1024, 4096
weights = [-100, 0, 20, 40, 50, 60, 70, 75, 80, 85, 90, 95, 99, 100]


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
    require(100000*value < 1945, "upper amplitude")
    return rows


def prepare():
    ys = [arb(1)]+[(j*pi/(2*M)).cos() for j in range(1,M)]+[arb(0)]
    table = []
    for a in weights:
        cells = [lower(y*(1-y*a/100)) for y in ys]
        v = sorted(max(0,min(u,w)) for u,w in zip(cells,cells[1:]))
        table.append((v, list(accumulate(v, initial=0))))
    cap_choices = [(lower(x), lower(y))
                   for x,y in (cap(s+(1-s)*i/256) for i in range(256))]
    cap_choices.append((-cap_choices[0][0]-1,-cap_choices[0][1]-1))
    return table, cap_choices

def boxbound(rows, table, caps, a0, a1, b0, b1):
    am, bm = a0+a1, b0+b1
    xcap, ycap = max(caps, key=lambda xy: bm*xy[1]-am*xy[0])
    W = U = V = 0
    for w, u, v, zl, zh, rl in rows:
        # Enclose (A+Bz) in [low,high]/(T*Q).
        low = a0*Q+min(b0*zl, b1*zl)
        high = a1*Q+max(b0*zh, b1*zh)
        if low > 0:
            sign, b = 1, low
        elif high < 0:
            sign, b = -1, -high
        else:
            sign, b = 1, 0
        p = (rl*b)//(T*Q)
        # The antipodal longitude is shifted by pi.
        mass = -sign*(2*T*w-am*u-bm*v)
        threshold = (Q*eta+p-1)//p if p else 3*Q
        best = None
        for i, alpha in enumerate(weights):
            y, sy = table[i]
            k = bisect_left(y,threshold)
            loss = (2*(Q*eta*k-p*sy[k])+M*Q-1)//(M*Q)
            score = alpha*mass - 200*T*loss
            if best is None or score > best:
                best = score
                chosen = -sign*alpha
                penalty = loss
        W += chosen*w-100*penalty
        U += chosen*u
        V += chosen*v
    # Conservative rounding allowance including the cap.
    bottom = []
    for A in (a0,a1):
        for B in (b0,b1):
            x = arb(B*ycap-A*xcap)/(Q*T)
            y = 2*s*(T*W-A*U-B*V)/(100*N*T*Q)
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
        if lo > arb(1060)/100000:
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
    fraction = arb(1945-1060)/100000/(4*s*(arb(22)/1000))
    print("Exceptional area fraction below",fraction)
    require(8*fraction < 1,"fraction")
    print("All checks passed.")


if __name__ == "__main__":
    cover(trial_and_rows(),*prepare())

