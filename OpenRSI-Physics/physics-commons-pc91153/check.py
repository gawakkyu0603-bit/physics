"""Verify the spline and band test with python-flint. No floating-point search is used."""
from pathlib import Path
from flint import arb as A, ctx

if not __debug__:
    raise RuntimeError("Enable assertions")
ctx.prec = 144
pi = A.pi()
lines = Path(__file__).with_name('proposal.txt').read_text(encoding='ascii').splitlines()
n = len(lines)
assert n == 1024
c = A(lines[0])
assert c > 0
L = pi*n
t, w = [list(v) for v in zip(*(map(A,s.split()) for s in lines[1:]))]
assert len(t) == len(w) == n-1
t = [A(0)] + t + [L]
w = [A(0)] + w + [A(0)]
e = A('1e-7')
# f starts negative and alternates at the nodes t[k].
for i in range(n):
    assert 2*e < t[i+1]-t[i] < 4
# Piecewise linear primitive starting at zero.
v = [A(0)]
area = A(0)
for i in range(n):
    length = t[i+1]-t[i]
    v.append(v[-1] + (-1)**(i+1)*length)
    area += (v[-2]+v[-1])*length/2
v0 = -area/L
v = [x+v0 for x in v]
u = [A(0)]
for i in range(n):
    u.append(u[-1] + (v[i+1]+v[i])*(t[i+1]-t[i])/2)
assert all(abs(x)<2 for x in v)
assert all(abs(x)<2 for x in u)
# Lagrange interpolation error on each interval is at most 4^2/8.
# The periodic primitive and its derivative are thus bounded by 4 and 2.
J = range(1,n)
P = [A(-1-(-1)**(j+n)) for j in range(n)]
sd = [(e*j/n).sin() for j in range(n)]
cd = [(e*j/n).cos() for j in range(n)]
assert 1/L + sum(j*abs(w[j]) for j in J)/n < 1
for k in J:
    y = t[k]/n
    S, C = [A(0), y.sin()], [A(1), y.cos()]
    # Balanced recurrences keep interval dependency logarithmic in n.
    for j in range(2,n):
        a, b = j//2, (j+1)//2
        S.append(S[a]*C[b]+C[a]*S[b])
        C.append(C[a]*C[b]-S[a]*S[b])
    sign = (-1)**(k+1)
    pc, ps = t[k]/L-1, e/L
    for j in J:
        P[j] += 2*sign*C[j]
        pc += w[j]*S[j]*cd[j]
        ps += w[j]*C[j]*sd[j]
    assert sign*(pc+ps)>0 and sign*(pc-ps)<0
print("All 1023 sign brackets passed")
# Sine coefficients on the original period.
a = [A(0)]+[2*P[j]/(pi*j) for j in J]
r = [c*j*j/n**3-a[j] for j in J]
d = c/(6*n*n)-v0+sum(vr*n/j for j,vr in zip(J,r))
E = abs(d)+sum(abs(vr)*(A(n)/j)**2 for j,vr in zip(J,r))
assert E < A('1e-7')
# Correct the sawtooth test outside the band.
p_integral = v0+L*sum(w[j]*a[j] for j in J)/2
norm = p_integral + 4*n*e**2 + A('.4')/n/A(n).sqrt()
m = A('0.5')
for j in range(1,n+1):
    b = w[j]-2/(pi*j)
    z = A(j*j)+A(1)/6 if j<n else A(n*n)/2-A(n)/3+A(1)/12
    m += pi*b*z/(2*n*n)
assert p_integral>0 and m>0
B = 1+E+((2+E)**2/3+(4+E)/6)/(n*n)+c/(12*n**3)
A0 = 8*(A(3)*pi/10).sin()/5
lower,upper = (A(n-1)/n)**3*c/B,norm/m
print("correction", E)
print("dual numerator bound, denominator", norm,m)
print("scaled constants", lower, upper)
for x in (lower,upper):
    print((A('.042')*x/A0)**(A(1)/3)/6)
assert A0*(6*A('.086973699'))**3 < A('.042')*lower
assert A('.042')*upper < A0*(6*A('.087058923'))**3
print("Certified interval (0.086973699, 0.087058923)")
