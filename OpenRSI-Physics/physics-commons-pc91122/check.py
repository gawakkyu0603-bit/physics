"""Exact coefficient checks for PC-91122. Requires SymPy 1.14.
The estimates of regularity, compactness and endpoint inversion are analytic.
"""
from sympy import Rational as Q, cancel, diff, symbols

k, x, f = symbols('k x f')
count = 0

def equal(left, right):
    global count
    if cancel(left - right) != 0:
        raise ArithmeticError((left, right))
    count += 1

def prime(expr):
    return diff(expr, k)

lam, rho = k/(1+k), k/(1-k)
y = x*(2+2*k-x)/(4*k)
speed = x*(2-x)/(2*k*(1+k-x))
timing = x*(2+2*k-x)/(2*(1+k-x))
equal(diff(y, x)*speed, -prime(y))
equal(diff(y, x)*timing, y)
equal((-prime(y)).subs(x, 2*k), 1/rho)
u1 = -(1-2*k)/(k*(1-k))
equal(diff(prime(y),x).subs(x,2*k)*2*rho, u1)

# The common factor 16/3 in Co and Ci cancels.
Co, Ci = lam**2, rho**2
p = prime(Co)/Co
delta = prime(Ci)/Ci - p
b = delta/rho
c = -(prime(p)+3*b/2)/p
equal(b,4/(k*(1+k)))
equal(c,(1+2*k)/(k*(1+k))-3)
equal(diff(prime(speed)+c*speed+b*timing,x).subs(x,0),b/4)

def jet(sign):
    # sign=+1 at the outer edge, -1 at the inner edge
    scale = k/(1+sign*k)
    M = Q(3,5)*(-sign*Q(1,2)+4*k/(1+sign*k)**2)
    N = Q(4,5)*scale
    return M,N

Mo,No = jet(1)
M,N = jet(-1)
h1 = prime(Mo)/No + (p+prime(No)/No)*f
j1 = Mo/No + Q(5,2)*f
outer = prime(h1)+c*h1+b*j1
F = 3*(1+5*k-5*k**2-5*k**3)/(2*k*(1+k)**2)
equal(diff(outer,f),b/4)
equal(outer.subs(f,F),0)
rr = 1/(2*k)-1/(2*(1-k))
Y = prime(Ci*M) - p*Ci*M + prime(Ci*N)*f - Ci*N*h1
Z = (-prime(prime(Ci))/Ci + (p+rr-c)*prime(Ci)/Ci - rr*p
     -Q(3,2)*delta*u1 + 5*Y/(2*rho*Ci)
     +b*(-Q(3,2)-Q(5,2)*(M+N*f)))
equal(Z, 4*(-1+7*k-4*k*k)/(k*(1-k)**2*(1+k)**2)+4*f/(1-k*k))
target = 2*(15*k**4-8*k**3-24*k**2+24*k+1)/(k*(1-k)**2*(1+k)**3)
equal(Z.subs(f,F),target)
equal(15*k**4-8*k**3-24*k**2+24*k+1,15*k**4+24*k*(1-k)+(1-8*k**3))
if 1-8*Q(1,5)**3 <= 0:
    raise ArithmeticError("endpoint sign")
print(count, "rational identities passed")
print("inner coefficient positive on the full radius interval")
