"""Exact arithmetic for the interior sign in contacts.md. Python 3, stdlib."""
from fractions import Fraction as F

N, M, U = 256, 1024, 1 << 80
Y = 1 / F("0.345718")
h = F("1.192733")
p = (Y - F(3, 2)) / (Y - h)
a = F("1.935")
k = F("0.1122")
assert 1 < h < F(3, 2) < Y < 3 and 0 < p < 1
# Tail inequalities in section 1.
m = Y**3 * (3*Y/4 - p*Y/h - (1-p))
assert 0 < m < F(1,20)
assert F(1, 64) * 1/(1-F(3,8)**2) < F(1, 54)
assert a - 9*k < 1
assert a - 9*k + (1 - 3*a/4 + 9*m/4)/8 + 9*Y**6 / (2*54*8**3) < 1
assert 9*k + a/2 - 9*Y**3 * (p*(Y/h)**3 + 1-p)/(54*8**3) > 1

def floor_scaled(x):
    return (x.numerator * U) // x.denominator

c = [F(1)]
for i in range(1, M+1):
    c.append(c[-1] * F(2*i-3, 2*i)**2)

def poly(fn):
    return [floor_scaled(fn(i) * y) for i,y in enumerate(c)]

cf = poly(lambda i: 1)
cb = poly(lambda i: F(1, 3-2*i))
ce = poly(lambda i: F(1, 2*i+2))
cd = poly(lambda i: 2*i)
ct = poly(lambda i: 2*i-1)
# All evaluated coefficients have magnitude at most 2.
roundoff = F(10*(M+1)**2, U)
err = roundoff + F(1,4*M*M)

def horner(coeff, z):
    assert 0 <= z <= 1
    t = floor_scaled(z*z)
    v = 0
    for a_i in reversed(coeff):
        v = (v*t)//U + a_i
    return F(v,U)

def dist(x):
    if x <= 1:
        return horner(cf,x)
    return x*horner(cf,1/x)

def disk(x):
    if x <= 1:
        return horner(cb,x)
    return x*horner(ce,1/x)

def t_lower(x):
    if x <= 1:
        return 1 + horner(ct,x) - roundoff
    return 1 - x*(horner(cd,1/x) + roundoff + F(1,4*M-2))

def tf_upper(x):
    return 1 + x - dist(x) + max(1,x)*err

def parts(x):
    v = abs(x)
    plus = 27*Y**3*disk(v/Y) + a*dist(v)
    minus = 9*Y**3*(p*dist(h*v/Y)+(1-p)*dist(v)) + 2*a*dist(v/2) - a
    eplus = (27*Y**3*max(1,v/Y)+a*max(1,v))*err
    eminus = (9*Y**3*(p*max(1,h*v/Y)+(1-p)*max(1,v))+a*max(2,v))*err
    return plus,minus,eplus,eminus

def verify():
    data = [parts(F(i,N)) for i in range(-1,8*N+1)]
    margins = []
    for i in range(8*N):
        b,c,d = data[i:i+3]
        lower = min(v[0]-v[1]-v[2]-v[3] for v in [c,d])
        upper = max(v[0]-v[1]+v[2]+v[3] for v in [c,d])
        def curvature(j):
            return (b[j]+b[j+2]) - 2*(c[j]-c[j+2]) + (d[j]+d[j+2])
        lower -= curvature(0)
        upper += curvature(1)
        m1 = 9*k + t_lower(F(i,N)) - upper
        m2 = 9*k + lower - tf_upper(F(i+1,N))
        assert m1 > F(1,50) and m2 > F(1,50), (i,float(m1),float(m2))
        margins.append((m1,m2))
    print("cells", len(margins), "terms", M+1, "fixed-point bits", U.bit_length()-1)
    print("minimum margins (display only)", *(float(min(c)) for c in zip(*margins)))
    print("both margins > 1/50 on [0,8], exterior inequalities passed")

if __name__ == "__main__":
    verify()

