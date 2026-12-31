"""Exact check for the five stiff layers. Python standard library only."""
from math import comb, factorial, isqrt
from fractions import Fraction as F

bits = 768
Q = 1 << bits
M = 128
lengths = [173149333,172425450,265949729,93637579,19562937,188328207,1405829,283368850]


def check(x):
    if not x:
        raise ArithmeticError("verification failed")


# Integer pairs enclose quantities after multiplication by Q.
def rat(a, b):
    return (a * Q // b, -((-a * Q) // b))


def mul(x, y):
    p = x[0]*y[0], x[0]*y[1], x[1]*y[0], x[1]*y[1]
    return min(p) // Q, -((-max(p)) // Q)


def add(x, y):
    return (x[0]+y[0], x[1]+y[1])


def neg(x):
    return (-x[1], -x[0])


def scale(x, k):
    return (x[0]*k, x[1]*k)


def div(x, k):
    return (x[0]//k, -((-x[1])//k))


zero = (0, 0)
one = (Q, Q)


def series(d, a, order):
    # C=cos(d sqrt(a+r)), S=sin(d sqrt(a+r))/sqrt(a+r)
    check(0 <= d[0] <= d[1] <= 3*Q)
    A, B = [zero]*(order+1), [zero]*(order+1)
    c, s = one, d
    q = neg(mul(d, d))
    for j in range(M+1):
        for k in range(min(j, order)+1) if a else ([j] if j <= order else []):
            n = comb(j, k)
            A[k] = add(A[k], scale(c, n))
            B[k] = add(B[k], scale(s, n))
        c = div(mul(c, q), (2*j+1)*(2*j+2))
        s = div(mul(s, q), (2*j+2)*(2*j+3))
    pad = (-1, 1)
    return [add(x, pad) for x in A], [add(x, pad) for x in B]


def conv(x, y, deg=M):
    z = [zero]*(deg+1)
    for i, u in enumerate(x):
        for j, v in enumerate(y[:deg+1-i]):
            z[i+j] = add(z[i+j], mul(u,v))
    return z


def step(u, v, a, d):
    c, s = series(d, a, M)
    p, b = conv(c,u), conv(s,v)
    l, t = conv(c,v), conv(s,u)
    return ([add(x,y) for x,y in zip(p,b)],
            [add(x,neg(add(scale(y,a),z))) for x,y,z in zip(l,t,[zero]+t)])


def find_last(u,v):
    def slope(num):
        t = (num,num)
        c,s = series(t,1,0)
        return add(mul(c[0],v[0]),neg(mul(s[0],u[0])))
    l,h = 0,Q//1024
    check(slope(l)[1] < 0 and slope(h)[0] > 0)
    for _ in range(180):
        mid = (l+h)//2
        t = slope(mid)
        if t[0]>0:
            h = mid
        else:
            check(t[1]<0)
            l = mid
    print("Last layer bracket numerators, denominator 2^190",l>>(bits-190),h>>(bits-190))
    return (l,h)


def bernstein(upper):
    n = len(upper)-1
    return [-sum((-upper[j]*4**j*comb(i,j))//comb(n,j) for j in range(i+1))
            for i in range(n+1)]


def verify(b):
    count = depth = 0
    stack = [(b,0)]
    while stack:
        p,m = stack.pop()
        depth = max(depth,m)
        count += 1
        if max(p) < 0:
            continue
        check(m<23)
        l,r = [],[]
        while p:
            l.append(p[0])
            r.append(p[-1])
            p = [(u+v+1)//2 for u,v in zip(p,p[1:])]
        stack.extend([(l,m+1),(r[::-1],m+1)])
    print("Bernstein nodes",count,"depth",depth)


def verify_upper():
    # Bounds on exp(x) by the first 24 terms plus a geometric tail.
    def exp(x):
        check(0 < x < 2)
        lo = sum(x**j/factorial(j) for j in range(24))
        return lo, lo + 2*x**24/factorial(24)
    def sqrt(x):
        k = isqrt((x.numerator << 160)//x.denominator)
        return F(k, 1 << 80), F(k+1, 1 << 80)
    t,s,a = F(27,25), F(9,5), F(3,20)
    er,eu = exp(t)
    br,bu = exp(s-t)
    dr,du = sqrt(t/s)
    check(a*bu*s < t)
    c = (1-1/er)/t
    b,B = a*br*dr**3, a*bu*du**3
    check(0 < b <= B < c)
    # (s-t) c (a K/c)^(5/2) decreases in c.
    loss = (s-t)*c*(B/c)**2*sqrt(B/c)[1]
    U = eu*(1-b+loss)/(2*t*(1-a*du))
    check(U < F(1339611,1000000))
    print("C_plus < 1339611/1000000")


def main():
    check(sum(lengths)+10**8<13*10**8 and min(lengths)>0)
    check(6*Q*5**(2*M+2) < factorial(2*M+2))
    check(3**65<2**104)
    u,v = [zero],[one]
    for j,d in enumerate(lengths):
        u,v = step(u,v,1-j%2,rat(d,10**8))
    z = find_last(u,v)
    u,v = step(u,v,1,z)
    check(v[0][0]<=0<=v[0][1])
    p = conv(u,u,2*M)
    t = [zero]+conv(v[1:],v[1:],2*M-1)
    upper = [x[1]+y[1] for x,y in zip(p,t)]
    upper[0] += (Q>>40) - (Q*50000//58319)
    verify(bernstein(upper))
    check(F(5,4)**4/4 < F(50000,58319))
    print("C_minus >= 58319/50000")
    verify_upper()


if __name__ == "__main__":
    main()
