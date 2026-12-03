"""Exact odd-sector certificate for two independently chosen diagonal couplings."""
import sympy as S
x,z,lam=S.symbols("x z L")
states = [(1,1),(1,0),(0,1),(1,-1)]
def coordinates(state):
    if state in states: return states.index(state), 1
    opposite = tuple(-c for c in state)
    if opposite in states: return states.index(opposite), -1
    assert state == (0,0)
    return 0, 0
from bernstein_two import check_factor, certify
y=S.symbols("y")
def matrices():
    H=S.zeros(4); B=S.zeros(4)
    for row,(a,b) in enumerate(states):
        for pair in (0,1):
            own,other=(a,b) if pair==0 else (b,a)
            for spin in (1,-1):
                count=1+own*spin
                if not count: continue
                e=spin*(2*own-spin)
                base=x**(2*spin*other)
                ratio=base if pair==0 else base*y**e
                rate=count*ratio/(1+ratio)
                slope=count*e*ratio/(1+ratio)**2 if pair==0 else 0
                col,sgn=coordinates((a-spin,b) if pair==0 else (a,b-spin))
                H[row,row]+=rate; H[row,col]-=sgn*rate
                B[row,row]+=slope; B[row,col]-=sgn*slope
    A=H-lam*S.eye(4)
    for i in range(4):
        row=list(A.row(i))+list(B.row(i))
        common=S.lcm([S.denom(S.cancel(f)) for f in row])
        for factor, exponent in S.factor_list(common)[1]:
            check_factor(factor)
        A[i,:]=A.row(i).applyfunc(lambda f:S.cancel(common*f))
        B[i,:]=B.row(i).applyfunc(lambda f:S.cancel(common*f))
    return A,B
def calc():
    A,B=matrices()
    p=A.det(method="domain-ge")
    q=0
    for i in range(4):
        M=A.copy();M[i,:]=B[i,:];q+=M.det(method="domain-ge")
    for value in (p,q):
        content=S.Poly(value,lam).content()
        for factor, exponent in S.factor_list(content)[1]:
            check_factor(factor)
    p=S.Poly(p,lam).primitive()[1].as_expr()
    q=S.Poly(q,lam).primitive()[1].as_expr()
    print("degrees",[(S.degree(v,lam),S.degree(v,x),S.degree(v,y)) for v in (p,q)],flush=True)
    return p,q


if __name__ == "__main__":
    p,q=calc()
    certify(p,q)
