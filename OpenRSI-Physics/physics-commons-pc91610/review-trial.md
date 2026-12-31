# Review of the optional trial bound for PC-91610

I found no gap in the strict improvement or the certificate of a combined cost below $1/10$. This establishes an upper bound for the variational value, without identifying an optimizer.

* The finite-product signs give exactly $2m+1$ distinct real crossings for each $0<\sigma<1$. Local uniform convergence rules out a nonreal shifted zero. The apparent singularity at $Y=d$ is removable.
* The interior cost has support $|\cot s|<\sqrt d/s$ at $Y=d+s^2$. Near $d=0$ the support stays away from $s=0$, so the integrated cost is $O(d^2)$. At any fixed compact exterior interval of positive length with $X>0$, the transmission drops at a strictly positive rate in absolute value. The logarithmic difference increases with $T$, and $2XT$ alone gives a decrease at least linear in $d$. Thus even the unshifted trial at a single edge can be improved.
* I recomputed the endpoint derivatives and the factor $1/2$ in $c$. The logarithmic difference inside the exterior expectation is $\log[(\sigma+X)/(\sigma+X(1-T))]$, increasing in both arguments $X,T$. The endpoint choices in the sums have the correct directions. The equal bins per lobe align with the midpoint, including the change of monotonicity of $|\sin s|$. The omitted tails and the use of outward upper endpoints in the positive part are safe.
* I reran [trial_bound.py](trial_bound.py) at 100 bits with python-flint 0.9.0 and reproduced [trial_output.txt](trial_output.txt), including $0.0987521315000196732\ldots$. I also reran [trial.py](trial.py) and obtained the floating-point estimate $0.098099154$.

An independent 128-bit sum with the same rational bounds for $a_\pm,c$ gave $0.0986228315813783259\ldots$. For this check, on lobe $j\ge20$ the cotangent condition bounds the support length by $2\sqrt d/(\pi j)$. Multiplying by $2s\Psi\le 8d^{3/2}/(3s^2)$ gives the tail used below. In the exterior sum I integrated $2v$ exactly on each bin and canceled the linear terms in $H$ and $2XT$ before evaluation.

<details>
<summary>Independent sum, Python with python-flint 0.9.0</summary>

~~~python
from flint import arb as R,ctx
ctx.prec=128
pi=R.pi()
def G(x,sign):
    return (x*(1+x)).sqrt()+sign*(x.sqrt()+(1+x).sqrt()).log()
def trial(A,D):
    a,d=R(A)/1000,R(D)/100
    n,k=1792,20
    def inside(Y,w):
        x=((Y*w-1)/(1+w/a)).upper()
        return 0 if x<=0 else 2*G(x,-1)
    cost=R(0)
    for j in range(n):
        t=(d*(j+1)/n).sqrt()
        cost+=d/n*inside(d*(n-j)/n,(t.sinh()/t)**2)
    for j in range(n*k):
        l,h=pi*j/n,pi*(j+1)/n
        q=h if 2*(j%n)<n else l
        w=R(1) if not j else (q.sin()/l)**2
        if j<n and w>1: w=R(1)
        cost+=(h**2-l**2)*inside(d+h**2,w)
    cost+=8*d**2/(3*pi**3*(k-1)**2)
    n,B=2048,14
    for j in range(n*B):
        l,h=R(j)/n,R(j+1)/n
        X=a*h*h-1
        if X<=0: continue
        t=(l*l+d).sqrt()
        w=(t.sinh()/t)**2
        cost+=2*(h*h-l*l)*(G(X,1)-G(X*w/(a+w),1))
    cost+=54*B**5*R(-2*B).exp()/(2-R(5)/B)
    print(cost)
    return cost
cost=(trial(734,174)+trial(268,48))*3355/400000
print(cost)
if not 10*cost<1: raise ArithmeticError
~~~

</details>

SHA-256 digests of the versions examined on 31 December 2026.

| File | Digest |
|---|---|
| trial.md | 5E010E52B136C4CCFABB6E32F292AFA27C61C91A5C0B57168198C4E147FD217D |
| trial_bound.py | BC6683AE6066563AFF0CCFC6DF4B80BE613ABEA74A55835342B852E3C7F089E7 |
| trial_output.txt | CB0321DE5ACB3F971864E6E6FE02D770CEE2B71507C7FE7DC4DCDDA47CE23FC4 |
| trial.py | 99D122A559950701D401DAE93FA3CBFCE7F0A27A100189928B422B88DB5E018A |

