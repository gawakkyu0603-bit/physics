"""Independent inequalities for PC-91099. Python 3, standard library only."""
from fractions import Fraction as Q
from math import isqrt
if not __debug__:
    raise RuntimeError("Run with assertions enabled")

def atan_pair(n):
    # Lower partial sum, upper partial sum
    lo=sum(Q((-1)**i,(2*i+1)*n**(2*i+1)) for i in range(32))
    return lo,lo+Q(1,65*n**65)

a,b=atan_pair(5)
c,d=atan_pair(239)
pl,ph=16*a-4*d,16*b-4*c
D=10**26
root=isqrt(3*D*D)
Al=3*Q(root,D)/(2*ph)
Ah=3*Q(root+1,D)/(2*pl)
C=(4-2*Al)/9
U=(Q(5,3)-29/(54*Ah))*C+Q(29,324)
assert 0<Q(5,3)-29/(54*Al) and U<Q(354680,1000000)
print("Universal upper bound <", (U*10**9).__ceil__(),"/ 10^9")

def floor(x):
    return (x*D).__floor__()

def test(N):
    p={0:D//3,1:D//3}
    for k in range(-N+1,N+1):
        j=3*k-1
        p[j]=floor(Al/(3*j*(j-1)))
    # Enclose b_k = |binom(2/3,k)| in units 1/D.
    lo=hi=D
    lower=[]
    upper_mass=D
    retained=0
    for k in range(1,N+1):
        num=abs(3*k-5)
        lo=lo*num//(3*k)
        hi=-((-hi*num)//(3*k))
        retained+=lo
        lower.append(lo//(3*k-1))
        upper_mass+=-((-hi)//(3*k-1))
    assert retained<D
    upper_mass+=-((retained-D)//(3*N+2))
    q1=D*D//(3*upper_mass)
    q={0:D//3,1:q1,-1:q1}
    for k,t in enumerate(lower,1):
        q[3*k-1]=q[1-3*k]=t*q1//D
    alt=lambda j: -1 if j%2 else 1
    full=sum(alt(j)*x for j,x in p.items())
    total=prefix=0
    # On j<=k the signed kernel equals (-1)^(k-j).
    for k in range(-3*N,3*N+1):
        prefix+=alt(k)*p.get(k,0)
        total+=q.get(k,0)*alt(k)*(2*prefix-full)
    missing=D*D-sum(p.values())*sum(q.values())
    assert missing>=0
    lo=Q(total-missing,D*D)
    hi=Q(total+missing,D*D)
    print("N =",N,"trial in", (lo*10**9).__floor__(), (hi*10**9).__ceil__(), "in units 1/10^9")
    if N<=8:
        assert total==sum(x*y*alt(k-j)*(1 if j<=k else -1)
                          for j,x in p.items() for k,y in q.items())
    return lo,hi

test(7)
test(1000)
lo,hi=test(50000)
assert lo>Q(264847,10**6) and hi<Q(264851,10**6)
print("PASS. These checks concern the explicit bounds, not a run to arbitrary accuracy.")
