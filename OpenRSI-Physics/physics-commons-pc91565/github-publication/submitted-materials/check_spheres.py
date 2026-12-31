"""Exact small-t Schur test for the PC-91565 argument. Python >= 3.9."""
from fractions import Fraction as F
from math import comb

# power basis in y on [0,3/4], followed by Bernstein conversion
def multiply(a,b):
    p=[0]*(len(a)+len(b)-1)
    for i,x in enumerate(a):
        for j,z in enumerate(b):
            p[i+j]+=x*z
    return p

def schur(n):
    p=[F(0)]*(n+7)
    def add(j,coef,h=(1,)):
        for i,x in enumerate(h):
            p[j+i]+=coef*x
    x=[1,-1]
    add(n+1,-F(2*n+3,n+1))
    add(n,2*n-1,x)
    for k in range(1,5):
        # t^k integral_0^{1-y} u^k (1-u)^n du
        # substitute u=(1-y)v and expand (1-v+yv)^n
        for j in range(n+1):
            b=F(comb(n,j),(n+k+1)*comb(n+k,j+k))
            add(k+j,(2*n+3)*b,x)
    c=F(3,20)
    if n==1:
        add(2,7*c)
    add(n+1,-(6*n+1)*c,multiply(x,[n,-2*n,n+1]))
    assert p[0]==0
    return p[1:]

def bernstein(p):
    r=len(p)-1
    co=[a*F(3,4)**i/comb(r,i) for i,a in enumerate(p)]
    return [sum(comb(j,i)*co[i] for i in range(j+1)) for j in range(r+1)]

def run():
    if not __debug__:
        raise SystemExit("Run without -O or -OO so all certificate checks are enabled.")
    v=[(b,n,i) for n in range(1,45) for i,b in enumerate(bernstein(schur(n)))]
    print('Bernstein tests:',len(v),'least coefficient, n, j:',min(v))
    assert min(v)[0]>0
    assert 44*(12+2*44**2)*F(3,4)**44<1
    assert F(3,4)*F(45,44)**3<1
    assert F(1,9) + (F(10,8)-1) + F(10,72)==F(1,2)
    print('tail at 44 and contraction ratio: OK')
if __name__=='__main__':
    run()
