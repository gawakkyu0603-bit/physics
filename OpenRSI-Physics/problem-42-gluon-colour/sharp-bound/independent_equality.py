"""Direct factor/area audit using the independent orbit-list enumerator."""
from pathlib import Path
from math import prod
import json
import sympy as s
from independent_expansion import basis


root=Path(__file__).resolve().parent
row=json.loads((root/'sos-candidate.json').read_text())[0]
d=tuple(row['pattern'])
h=basis(tuple(3-i for i in d));v=basis(d)
a,b,c,e=s.symbols('a b c d');aa,bb,cc,ee=s.symbols('a0 b0 c0 d0')

def pol(web,z):
    spin=((1,0),(0,1),*((1,q) for q in z))
    return prod(spin[i][0]*spin[j][1]-spin[j][0]*spin[i][1] for i,j in web)

f=0
for pos,n in row['coefficients'].items():
    i,j=divmod(int(pos),len(v));f+=n*pol(h[i],(a,b,c,e))*pol(v[j],(aa,bb,cc,ee))
A,B,C=a*b+c*e,a*c+b*e,a*e+b*c
P,Q,R=aa*bb+cc*ee,aa*cc+bb*ee,aa*ee+bb*cc
E=5*(A-B)*(Q-R)+(4*A-B-C)*(P-Q)
assert s.expand(f+(a*e-b*c)*E)==0

# With no matching-product equality the expression E and its two cyclic
# relabelings vanish. Their sum is -20i times the ordinary signed triangle area.
A,B,C,P,Q,R=s.symbols('A B C P Q R')
def g(A,B,C,P,Q,R):
    return 5*(A-B)*(Q-R)+(4*A-B-C)*(P-Q)
twice_area=A*Q+B*R+C*P-A*R-B*P-C*Q
assert s.expand(g(A,B,C,P,Q,R)+g(B,C,A,Q,R,P)+g(C,A,B,R,P,Q)-5*twice_area)==0
print('First orbit = -(ad-bc) times E; cyclic sum = -20i times oriented triangle area. Both identities are exact.')
