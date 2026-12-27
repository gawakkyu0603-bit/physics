"""Exact supplementary checks for PC-91060. Python standard library only."""
from fractions import Fraction as F
from math import factorial

assert __debug__
for n in range(2, 81):
    # Partial fractions of w_n (residue at each pole).
    residues = []
    for j in range(1, n+1):
        b = F(2*(-1)**(j-1)*factorial(n)**2, factorial(n-j)*factorial(n+j))
        residues.append((j, b))
    # Sum of coefficients at infinity and both spectral moments.
    assert sum(j*j*b for j, b in residues) == 0
    A = F(n, 2*n-1)
    B = F(n*n, (2*n-1)*(2*n-3))
    assert sum(j*b for j, b in residues) == A
    assert -sum(j**3*b for j, b in residues) == B
    assert n*n*(F(n-1, 2*n-3)-A) == B
print("Spectral moments passed for orders 2 through 80.")

for i in range(1, 48):
    for j in range(1, 36):
        s = F(i, 4)
        y = F(j, 3)
        h = y*y/(s+y*y)
        assert h/(1-h) == y*y/s
        assert h*h/(1-h*h) <= y**4/s**2
        assert h/y**2*s == s/(s+y*y)
        assert h*h/y**2 == y*y/(s+y*y)**2
print("Both Poisson tests passed for 1645 rational pairs.")

# With K_40 bounded above by the proposal's witness, the left side
# of (1) multiplied by 3*K^2 must reach at least one.
A, B = F(40, 79), F(40**2, 79*77)
K = F("7.075")
x = 4
D = F("0.00458")
ratio = 3*K*K*(A+2*x*x*D)*(2*D+B/x**4)
assert ratio < 1
print("N=40: comparison ratio", ratio, "< 1")
print("Consequently the excess is strictly greater than", D)

def G(r):
    return sum(b*j*r/(r+j) for j,b in coefficients)

coefficients=[]
for j in range(1,41):
    b=F(1)
    for k in range(1,41):
        if k!=j:
            b*=F(k*k,k*k-j*j)
    assert b==F(2*(-1)**(j-1)*factorial(40)**2,factorial(40-j)*factorial(40+j))
    coefficients.append((j,b))
x=F(7,2)
D=F("0.00474")
t=F(707,1000)
assert 2*t*t < 1
test=3*K*K*(2*x*x*D+(A+G(x))/2)*(2*D+(A-G(t*x))/(2*x*x))
assert F("0.9991")<test<F("0.9992")
print("Refined ratio between 0.9991 and 0.9992. Excess greater than 0.00474.")
