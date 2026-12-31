"""Integer Burnside counts, exact character extraction, and matching constants."""
from fractions import Fraction as F
from math import gcd, comb, factorial
from collections import Counter
from itertools import permutations

if not __debug__:
    raise RuntimeError("Do not disable assertions")
perms=list(permutations(range(3)))
def words(n,d):
    c=n//d
    for i in range(c+1):
        for j in range(c-i+1):
            yield (i*d,j*d,(c-i-j)*d),comb(c,i)*comb(c-i,j)
def cycle(n):
    u=Counter()
    for d,qty in Counter(n//gcd(n,i) for i in range(n)).items():
        for h,s in words(n,d):
            u[h]+=qty*s
    assert all(v%n==0 for v in u.values())
    return {h:v//n for h,v in u.items()}
def extract(table,L):
    return sum((-1)**sum(i<j and p[i]>p[j] for i in range(3) for j in range(3))*
               table.get(tuple(L[i]-i+p[i] for i in range(3)),0) for p in perms)
def product(a,b):
    T=Counter()
    for h,w in a.items():
        for k,v in b.items():
            T[(h[0]+k[0],h[1]+k[1],h[2]+k[2])]+=w*v
    return T
def pair(N,m):
    return product(cycle(m),cycle(N-m))
def audit(N):
    m=N//2
    if N%2:
        blocks=[(pair(N,m),F(N-1,N))]
    else:
        odd=m if m%2 else m-1
        even=m if m%2==0 else m-1
        blocks=[(pair(N,odd),F(1,2)),(pair(N,even),F(N-2,2*N))]
    assert sum(w for _,w in blocks)+F(1,N)==1
    full=cycle(N)
    identity=dict(words(N,1))
    out=[]
    for L in identity:
        if not L[0]>=L[1]>=L[2] or L[0]==N:
            continue
        f=extract(identity,L)
        Q=F(extract(full,L),f)
        value=Q/N+sum(w*F(extract(T,L),f) for T,w in blocks)
        if N-L[0]<=2:
            assert value==F(1,N)
        out.append((value,L))
    tail=max((v for v,L in out if N-L[0]>=3),default=0)
    print("N",N,"sectors",len(out),"worst mixed",max(out)[0],"tail mixed",tail)
    assert max(out)[0]==(F(7,30) if N==6 else F(1,N))
    if all(N%d for d in range(2,N)):
        assert pow(factorial(N-2),N,N)*(N-1)*(-1)**(N-1)%N!=0
    return max(out)[0]

def six():
    # The regular V4 has three nonidentity permutations of type 2+2.
    I=dict(words(4,1))
    T=dict(words(4,2))
    v4={h:(s+3*T.get(h,0))//4 for h,s in I.items()}
    assert all(4*v4[h]==s+3*T.get(h,0) for h,s in I.items())
    groups=[cycle(6),pair(6,5),pair(6,3),pair(6,4),product(v4,cycle(2))]
    unit=dict(words(6,1))
    for name,G in zip(["C6","C5 x C1","C3 x C3","C4 x C2","V4 x C2"],groups):
        values={L:F(extract(G,L),extract(unit,L)) for L in unit if L[0]>=L[1]>=L[2] and L[0]<6}
        assert values[(5,1,0)]+values[(2,2,2)]>=F(2,5)
        if name=="C3 x C3":
            assert max(values.values())==F(1,5)
        print(name, " ".join("".join(map(str,L))+"="+str(v) for L,v in values.items()))

for N in range(4,84):
    audit(N)
six()

def explicit_bounds():
    M=41
    assert 10*F(7*M,3)/comb(M,3)<F(1,4)
    assert 10*(F(M*M,2)+4*M)/comb(M,4)<F(1,4)
    for size,scale,u,w in [
            (comb(M,6),F(8,3)*(F(M,6)+1),22,21),
            (comb(M,14),F((M+2)**2,2),35,925),
            (256*comb(M,14),(F(3*M,5)+2)**3/2,43,10000)]:
        assert size>2**u and scale<w
        assert 6*w*(F(1,2**(u//2))+F(2,2**(2*u//3))+F(M,2**(3*u//4)))<F(1,4)
    N=84
    L=41
    A=F(5,4)
    q=F(43,84)
    assert max(F(79,73)*q**3,2*q**7,(N+2)**2*q**28)<F(3,20)
    assert ((N+3)**2)**3*q<((N+2)**2)**3
    bound=F(N*(N+1),comb(N,3))+3*A*N/(10*L)+N*A*A/(L*L)+A/N
    assert bound==F(43888147,46879728)<1
    print("N >= 84, scaled tail bound",bound)

explicit_bounds()

