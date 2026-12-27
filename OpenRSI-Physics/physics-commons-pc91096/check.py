"""Exact algebra checks for PC-91096. Python 3 and SymPy. No network or inputs."""

import sympy as sp


def zero(name, expr):
    value = sp.cancel(sp.together(expr))
    if value != 0:
        raise AssertionError((name, sp.factor(value)))
    print("PASS", name)


r, x, a, E, L, y = sp.symbols("r x a E L y", positive=True)
g = 2 / r - 1
delta = r**2 - 2*r + a**2
D = sp.sqrt(delta)
b = sp.sqrt(E**2 + g)
X = (r**2 + a**2)*E - a*L
P = X**2 - delta*(r**2 + (L-a*E)**2)
Q = (E**2-1)*r**3 + 2*r**2 + (a**2*(E**2-1)-L**2)*r + 2*(L-a*E)**2
ell = a*E + (a*E-D*b)/g
zero("radial cubic", P-r*Q)
zero("turning angular momentum", P.subs(L, ell))
zero("simple root in L", sp.diff(P, L).subs(L, ell)+2*r**2*D*b)
p = x**3 - 3*x + 2*a
ec = (x**3-2*x+a)/sp.sqrt(x**3*p)
lc = (x**4-2*a*x+a**2)/sp.sqrt(x**3*p)
num = x**4-6*x**2+8*a*x-3*a**2
zero("circular energy derivative",
     sp.diff(ec, x)*x**sp.Rational(5, 2)*p**sp.Rational(3, 2)-num)
zero("derivative numerator monotonicity", sp.diff(num, x)-4*p)
zero("critical factorization", P.subs({E: ec, L: lc})
     -r*(r-x**2)**2*((ec**2-1)*(r+2*x**2)+2))
spin, lo, hi = sp.Rational(15, 16), sp.Rational(6, 5), sp.Rational(5, 4)
if p.subs({a: spin, x: lo}) <= 0 or num.subs({a: spin, x: hi}) >= 0:
    raise AssertionError("circular interval")
for at, en, ang in [(lo, sp.Rational(59, 16), sp.Rational(12489, 1280)),
                    (hi, 1, sp.Rational(5, 2))]:
    zero("endpoint energy at x="+str(at), ec.subs({a: spin, x: at})-en)
    zero("endpoint angular momentum at x="+str(at), lc.subs({a: spin, x: at})-ang)

A = r*sp.sqrt(r)-a
Ap = A.diff(r)
alpha = a+r*sp.sqrt(r)*g
W2 = 3*r**2-r**3+2*a*r*sp.sqrt(r)
Y = A*E+L
zero("norm from metric", W2-(g*A**2+4*a*A/r+r**2+a**2+2*a**2/r))
zero("norm from alpha", alpha**2-delta-g*W2)
zero("radial derivative of norm", W2.diff(r)-2*Ap*alpha)
# Use the inverse velocity metric on dE,dL independently of the projection proof.
gram = sp.Matrix([[E**2+g, E*L+2*a/r],
                  [E*L+2*a/r, L**2+r**2+a**2+2*a**2/r]])
vec = sp.Matrix([A, 1])
zero("unit velocity gradient after normalization", vec.dot(gram*vec)-Y**2-W2)
zero("radial derivative numerator",
     Y.diff(r)*W2-Y*W2.diff(r)/2-Ap*(E*W2-alpha*Y))
Ystar = (alpha*E-D*b)/g
denom = (alpha*b-D*E)/g
zero("turning value of Y", Y.subs(L, ell)-Ystar)
zero("positive turning denominator squared", W2+Ystar**2-denom**2)
zero("B_r vanishes at turning", E*W2-alpha*Ystar-D*denom)
zero("H_E times b is one", Ystar.diff(E)*b-denom)
# Clear the positive denominator (W²+y²)^(3/2) before simplification.
zero("mixed radial-angular derivative numerator",
     (Ap/W2)*(-alpha*(W2+y**2)-y*(E*W2-alpha*y))+W2.diff(r)/2+Ap*E*y)
disc = L**4 - 16*(L-spin)**2
zero("initial discriminant at criticality", disc.subs(L, sp.Rational(5, 2)))
if disc.diff(L).subs(L, sp.Rational(5, 2)) <= 0:
    raise AssertionError("initial discriminant slope")
print("PASS initial discriminant slope positive")
print("Exact identities only. Branch signs and global inequalities are proved in the text.")
