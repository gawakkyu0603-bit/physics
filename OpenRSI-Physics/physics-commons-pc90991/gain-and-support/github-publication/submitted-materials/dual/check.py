"""Certified dual upper bound for equation (2) of PC-90991.

Python 3 and python-flint 0.9.0. See upper.md for the proof of the
analytic quadrature bound, finite sums and two tail estimates.
"""
from pathlib import Path
from flint import acb, acb_mat, arb, arb_mat, ctx

N = 48
K = 40
LO, HI = -80, 30
DEG = 7


def check(value):
    if not value:
        raise ArithmeticError("upper certificate failed")


def trial():
    a = [[int(x) for x in line.split()] for line in
         Path(__file__).with_name("coeffs.txt").read_text("ascii").splitlines()]
    n = 2*K+1
    check(len(a) == n and all(len(row) == n for row in a))
    B = arb_mat(a) / (2**68)
    s = [arb(2)**(j+arb(j**3)/3200) for j in range(-K,K+1)]
    t = [x.sqrt() for x in s]
    check(sum(max(y,1/y) * sum(abs(B[i,j]) for j in range(n))
              for i,y in enumerate(t)) < 512)
    G = arb_mat([[2*ti*tj/(si+sj) for tj,sj in zip(t,s)]
                 for ti,si in zip(t,s)])
    R = B.transpose() * G * B
    cost = sum(R[i,j]/(s[i]+s[j]).sqrt() for i in range(n) for j in range(n))
    check(cost>0)
    print("cost",cost,flush=True)
    return s,t,acb_mat(B),cost


def evaluate(r,trial_data):
    s,t,B,_,pairs,W = trial_data
    x = r.exp()
    T = acb(0,x)
    row = acb_mat(1,len(s),[ti/(si+T) for ti,si in zip(t,s)])
    b = (row * B * (1-T)).entries()
    value = -2*sum(bj*(T+sj).rsqrt() for sj,bj in zip(s,b))
    value += sum((2 if i!=j else 1)*b[i]*b[j]*(T+v).rsqrt() for i,j,v in pairs)
    return abs(W+x.sqrt()*value), x.sqrt()/(1+x*x)


def quadrature_data():
    out=[]
    for j in range(N):
        x,w=arb.legendre_p_root(N,j,weight=True)
        poly=[arb(1),x]
        for k in range(1,DEG):
            poly.append(((2*k+1)*x*poly[-1]-k*poly[-2])/(k+1))
        out.append((x/2,w/2,poly))
    return out


def panel(mid,data,nodes):
    vals=[evaluate(mid+x,data) for x,w,p in nodes]
    # Construct a real Legendre fit to the modulus. Truncate to ensure
    # a zero-free disk and a uniform bound for the reciprocal.
    coeff=[]
    lower=upper=arb(0)
    for k in range(DEG+1):
        y=(2*k+1)*sum(w*p[k]*v for (_,w,p),(v,_) in zip(nodes,vals))
        if k==0:
            lower=upper=y
        else:
            delta=5**k*abs(y)
            if not (lower-delta>arb(1)/10 and upper+delta<10**6):
                break
            lower-=delta
            upper+=delta
        coeff.append(y)
    check(lower>arb(1)/10 and upper<10**6)
    acc=arb(0)
    for (_,w,p),(v,weight) in zip(nodes,vals):
        h=sum(a*y for a,y in zip(coeff,p))
        check(h>0)
        acc += w*weight*(h+v*v/h)/2
    return acc,len(coeff)-1


def main():
    ctx.prec=112
    s,t,B,cost = trial()
    pairs=[(i,j,s[i]+s[j]) for i in range(len(s)) for j in range(i+1)]
    # Double off-diagonal products by doubling b_i*b_j in evaluate.
    W=acb(1,-1)/arb(2).sqrt()
    nodes=quadrature_data()
    integral=arb(0)
    histogram=[0]*(DEG+1)
    for j in range(LO,HI):
        value,degree=panel(arb(2*j+1)/2,(s,t,B,cost,pairs,W),nodes)
        integral+=value
        histogram[degree]+=1
    tail=513**2*(2*arb(LO).exp().sqrt()+2*arb(-3*HI).exp().sqrt()/3)
    error=arb(4*10**15)*(HI-LO)/(2**(2*N))
    print("degrees",histogram)
    print("quadrature, error, tail",integral,error,tail)
    J=2*(integral+error+tail)/arb.pi()
    result=3*(cost+J)**2/arb.pi()
    print("bound on normalized amplitude",cost+J)
    print("upper bound on scaled gain",result)
    check(0<result<arb(1535433104)/10**9)


if __name__=="__main__":
    main()
