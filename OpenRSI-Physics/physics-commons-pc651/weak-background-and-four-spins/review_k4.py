"""Independent symbolic audit on K4 with four cross couplings t and opposite bond K."""
from math import comb
from itertools import product
import sympy as s

x,y,lam = s.symbols("x y L")
# For a pair of equal cross fields ±2t, write the other end's response in Walsh characters.
k = (1-x**2)/(2*(1+x**2))
high = (1-x**2*y)/(1+x**2*y)
low = (y-x**2)/(y+x**2)
z = (1-y)/(1+y)
m = s.factor((high+low)/4)
b = s.factor((high-low)/4+z/2)
c = s.factor((high-low)/4-z/2)
responses = [{4:k,8:k},{4:k,8:k},{1:m,2:m,8:b,11:c},{1:m,2:m,4:b,7:c}]
d1 = s.factor(1-2*k**2)
d2 = s.factor(-2*k**2)
derivatives = [{2:d1,14:d2},{1:d1,13:d2},{},{}]
orbits = [(1,2),(4,8),(13,14),(7,11)]
def to_matrix(update, derivative):
    M=s.zeros(4)
    for j,orbit in enumerate(orbits):
        row=[0]*16
        for subset in orbit:
            if not derivative:
                row[subset]+=subset.bit_count()
            for i in range(4):
                if subset&(1<<i):
                    for term, coefficient in update[i].items():
                        row[(subset^(1<<i))^term]-=coefficient
        for partner in orbits:
            u,v=partner
            assert s.cancel(row[u]-row[v])==0
        for i,(u,v) in enumerate(orbits):
            M[i,j]=s.factor(row[u])
    return M

H,G = to_matrix(responses,False), to_matrix(derivatives,True)
spins = list(product((-1,1),repeat=4))
def character(state, subset):
    value = 1
    for i, sign in enumerate(state):
        if subset & (1 << i):
            value *= sign
    return value
F = s.Matrix([[sum(character(state,sub) for sub in orbit) for orbit in orbits] for state in spins])
full, full_j = s.zeros(16), s.zeros(16)
for row, state in enumerate(spins):
    for i, sign in enumerate(state):
        cross = sum(state[j] for j in ((2,3) if i<2 else (0,1)))
        r = x**(sign*cross)
        if i>=2:
            r *= y**(state[2]*state[3])
        rate = r/(1+r)
        change = -2*state[0]*state[1]*r/(1+r)**2 if i<2 else 0
        column = spins.index(tuple(-v if i==j else v for j,v in enumerate(state)))
        for matrix, value in ((full,rate),(full_j,change)):
            matrix[row,row] += value
            matrix[row,column] -= value
assert (full*F-F*H).applyfunc(s.cancel)==s.zeros(16,4)
assert (full_j*F-F*G).applyfunc(s.cancel)==s.zeros(16,4)
print("All 128 entries in the two 16-state intertwining identities vanish over Q(x,y).",flush=True)
M=lam*s.eye(4)-H
P=s.factor(M.det(method="domain-ge"))
Q=0
for i in range(4):
    N=M.copy()
    N[i,:]=-G[i,:]
    Q+=N.det(method="domain-ge")
Q=s.factor(Q)
def coefficients(f):
    F=s.Poly(f,x,y)
    a,b=F.degree(x),F.degree(y)
    out=[[0]*(b+1) for _ in range(a+1)]
    for (i,j),c in F.terms():
        for h in range(i,a+1):
            for k in range(j,b+1):
                out[h][k]+=int(c)*comb(a-i,h-i)*comb(b-j,k-j)
    return [v for row in out for v in row]

def fixed_sign(f):
    vals=coefficients(f)
    assert (min(vals)>=0 and max(vals)>0) or (max(vals)<=0 and min(vals)<0), (str(f)[:100],min(vals),max(vals))
    return len([v for v in vals if v]),min(vals),max(vals)

components=[]
for expr in (P,Q):
    numerator,denominator=s.fraction(expr)
    for fac,exp in s.factor_list(denominator)[1]:
        fixed_sign(fac)
    content, prim=s.Poly(numerator,lam).primitive()
    for fac,exp in s.factor_list(content)[1]:
        fixed_sign(fac)
    components.append(prim.as_expr())
p,q=components
result=s.factor_list(s.resultant(p,q,lam))
print('Characteristic and physical-derivative degrees:',s.degree(p,lam),s.degree(q,lam))
for fac,exp in result[1]:
    nonzero,lo,hi=fixed_sign(fac)
    print("resultant factor",s.degree(fac,x),s.degree(fac,y),"multiplicity",exp,"nonzero lifted coeffs",nonzero,"coefficient range",lo,hi)
t={x:s.Rational(1,2),y:s.Rational(1,2)}
p0=s.Poly(P.subs(t),lam)
q0=s.Poly(Q.subs(t),lam)
left,right=s.Rational(0),s.Rational(3,10)
assert p0.count_roots(left,right)==1 and p0.diff().count_roots(left,right)==0 and q0.count_roots(left,right)==0
assert p0.diff()(left)<0 and q0(left)<0
print("Negative physical deletion slope certified at x=y=1/2; no resultant zero throughout open square.")
