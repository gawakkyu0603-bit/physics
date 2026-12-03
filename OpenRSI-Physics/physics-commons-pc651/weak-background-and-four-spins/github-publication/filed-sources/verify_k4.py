"""Symmetry reduction of the rate-one heat bath on K4 with a distinguished edge."""
import sympy as sy

x, z, lam = sy.symbols("x z L")
states = [(1,1),(1,0),(0,1),(1,-1)]
def coordinates(state):
    if state in states: return states.index(state), 1
    opposite = tuple(-c for c in state)
    if opposite in states: return states.index(opposite), -1
    assert state == (0,0)
    return 0, 0

def compute():
    H = sy.zeros(4)
    for row, (a,b) in enumerate(states):
        for pair in (0,1):
            own, other = (a,b) if pair == 0 else (b,a)
            for spin in (1,-1):
                count = 1 + own*spin
                if count == 0: continue
                edge = z if pair == 0 else x
                exp = edge**(spin*(2*own-spin)) * x**(2*spin*other)
                rate = count*exp/(1+exp)
                H[row,row] += rate
                newstate = (a-spin,b) if pair == 0 else (a,b-spin)
                col, sign = coordinates(newstate)
                H[row,col] -= sign*rate
    return H.applyfunc(sy.factor)

def main():
    H = compute()
    A = H.subs(z,1).applyfunc(sy.factor) - lam*sy.eye(4)
    B = H.diff(z).subs(z,1).applyfunc(sy.factor)
    core = sy.factor(A.det(method="domain-ge"))
    der = 0
    for row in range(4):
        replace = A.copy()
        replace[row,:] = B[row,:]
        der += replace.det(method="domain-ge")
    der = sy.factor(der)
    p, q = sy.fraction(core)[0], sy.fraction(der)[0]
    pt = sy.Rational(1,2)
    assert sy.expand(675*core.subs(x,pt)) == 675*lam**4-5025*lam**3+12200*lam**2-10652*lam+2160
    assert sy.expand(-1350*der.subs(x,pt)) == 1107*lam**3-5925*lam**2+8896*lam-3248
    for expression in (p,q,sy.denom(core),sy.denom(der)):
        for factor,_ in sy.factor_list(expression)[1]:
            if sy.degree(factor,lam)==0:
                while factor.subs(x,0)==0: factor=sy.cancel(factor/x)
                while factor.subs(x,1)==0: factor=sy.cancel(factor/(x-1))
                assert sy.Poly(factor,x).count_roots(0,1)==0
    print("H0", H.subs(z,1).applyfunc(sy.factor), flush=True)
    print("p",sy.factor_list(p)[0],[(sy.degree(f,lam),sy.degree(f,x),m) for f,m in sy.factor_list(p)[1]],flush=True)
    print("q",[(sy.degree(f,lam),sy.degree(f,x),m) for f,m in sy.factor_list(q)[1]],flush=True)
    p = next(f for f,m in sy.factor_list(p)[1] if sy.degree(f,lam)>0)
    q = next(f for f,m in sy.factor_list(q)[1] if sy.degree(f,lam)>0)
    res = sy.factor_list(sy.resultant(p,q,lam))
    short = {f:m for f,m in res[1] if sy.degree(f,x)<34}
    assert short == {x:6,x-1:4,x+1:4,x**2-x+1:1}
    high, = [(f,m) for f,m in res[1] if sy.degree(f,x)>=34]
    assert high[1]==1 and sy.degree(high[0],x)==34
    assert all(c>0 for c in sy.Poly(high[0],x).all_coeffs())
    for f,m in res[1]:
        poly = sy.Poly(f,x)
        print("factor",poly.degree(),m,"roots in [0,1]",poly.count_roots(0,1),"coeff",f,flush=True)
    for f,m in sy.factor_list(sy.discriminant(p,lam))[1]:
        poly=sy.Poly(f,x)
        print("disc",poly.degree(),m,"roots",poly.count_roots(0,1),"coeff",f if poly.degree()<5 else "-",flush=True)
    print("rational check x=1/2",p.subs(x,sy.Rational(1,2)).as_poly(lam).intervals(eps=sy.Rational(1,1000)),flush=True)
if __name__=="__main__": main()

