# Independent audit of the spring-chain upper bounds

## Two-time estimate

I reviewed §4 and its dependencies in the manuscript with SHA-256 `41E0013EAB7D2EDD0188DD17B130568956558424E1F0335307332D69BBE04115` against the [revised proposal](https://github.com/OpenRSI-Foundation/physics-commons/issues/14382) and the [fixed Zhang–Cui proof, §§1–3](https://github.com/DelicateNorman/boundary-damped-spring-chain/blob/3e3208e2ef58363f97198bbdd08b8becc0787932/proof.md). I found no gap in the upper estimate for arbitrary arrangements. The question of sharpness and equality of the limits remains open.

1. **Comparison and normalization.** The path at $N=2n$ has $N-1$ edges. In particular the final wall spring occurs just once. The scaled counting measures and endpoint weights in (4) agree with ZC (6) and (10), using $\epsilon=h^2$. The test has exponential decay and $f'(y)=e^{ty}(t-as e^{(s-t)y})>0$ on $y\le1$. It is nonnegative by its limit at $-\infty$. This permits direct use of the comparison. Positivity of the limiting trace lower bound permits division by $\mu_0(f)+o(1)$ without assuming a bound on the optimized rate in advance. The lower comparison matrix has eigenvalues $2L\cos\theta_j-2(L-1)$, giving precisely the scaled exponents in (5). After $\theta=hu$, the mesh tends to zero since $Nh\to\infty$. The Gaussian majorant is uniform. This argument works on every admissible sequence, including the maximizing sequence of arrangements.

2. **Extension and losses.** For each positive time the extra half-line walks are a nonnegative sum bounded by the corresponding extra all-$L$ walks. The two all-$L$ endpoint limits agree, so extension costs $o(1)$ at either fixed time. The conditioning probability for the Poisson walk equals $h^3H_t^*\exp(-2(L-1)t/h^2)$, including the scalar shift in the heat operator. Since $2L\log L/h^2\to1$, the fixed-error Poisson tails are exponentially small even after division by this order-$h^3$ probability. This justifies convergence in mean of the scaled length. For $X\ge t$, monotonicity gives $1-e^{-X}\ge c_t t$, accounting for the stated overshoot correction. All these estimates are uniform in the edge profile.

3. **Edge coefficients.** The first resolvent row $\rho^j/L$ satisfies both the unit source equation at 1 and the homogeneous recurrence for $j\ge2$. Differentiating with respect to the log edge uses both orientations and gives $2L(\rho^l/L)(\rho^{l+1}/L)=2\rho^{2l+1}/L$. Equating coefficients before taking the exponential is legitimate for a bounded operator outside its norm disk. The resulting identity counts every crossing. The independent finite check below uses path decomposition at a marked crossing. A path count from 1 to $l$ in $j$ steps times a count from 1 to $l+1$ in $m-1-j$ steps counts upward marked crossings by reversing the suffix. Every closed walk has the same number of downward crossings. The check matches all 3,240 coefficients for even lengths through 160.

4. **Uniform scaling.** After $\theta=hu$ the sine transform has exponent $t-tu^2+o(1)$ on bounded $u$. The second sine is $\sin((2lh+h)u)$, giving the factor $2lh$ in $K_{2l+1}/h^2$ uniformly on compact $lh$ ranges. The Gaussian bound gives uniform integrability. The total mass identity follows by setting every $W_l=1$ in the expectation defining $D_t$, and its limit equals the integral of $2x e^{-x^2/t}$. By nonnegativity this controls the omitted tails even for an arrangement that changes at every length.

5. **Combining times.** To bound the signed endpoint test from above, subtract a lower bound on the loss at $t$ and add an upper bound on the loss at $s$. Both times use the same sequence $W_l$. Optimizing a linear bound over $[0,1]$ at each edge gives the positive part, which is an upper bound even with repeated spring constraints. With $z=x^2$, the crossing is $z_0=st\log(c/B)/(s-t)$. The integral on $[z_0,\infty)$ equals $(s-t)c(B/c)^{s/(s-t)}$. The ratio with the trace in (5), including the comparison factor $1/2$, gives the stated expression. I reran `python -I -B check.py` successfully.

### Independent rational calculation

For the two-time expression my independent interval is $(1.3396100548301,1.3396100548302)$. I used $(1+x/n)^n\le e^x\le (1-x/n)^{-n}$ with $n=2^{45}$, rounding each successive square in the appropriate direction. This differs from the Taylor remainder used by the supplied verifier. The following code includes the crossing checks.

```python
from fractions import Fraction as F

def root(x):
    l,h=F(0),F(1)
    assert 0<x<1
    for _ in range(80):
        m=(l+h)/2
        if m*m<x:
            l=m
        else:
            h=m
    return l,h

def exp_bounds(x):
    n=2**45
    scale=2**120
    lo=(1+x/n)*scale
    hi=scale/(1-x/n)
    a,b=lo//1,-((-hi)//1)
    for _ in range(45):
        a=a*a//scale
        b=-((-b*b)//scale)
    return F(a,scale),F(b,scale)

t,s,a=F(27,25),F(9,5),F(3,20)
q,r=root(t/s)
u,v=exp_bounds(t)
z,w=exp_bounds(s-t)
b,B=a*z*q**3,a*w*r**3
c,C=(1-1/u)/t,(1-1/v)/t
assert a*s*w<t and 0<b<B<c<C and s/(s-t)==F(5,2)
h=root(b/C)[0]
g=root(B/c)[1]
low=u*(1-B+(s-t)*c*h**5)/(2*t*(1-a*q))
high=v*(1-b+(s-t)*C*g**5)/(2*t*(1-a*r))
assert F("1.3396100548301")<low<high<F("1.3396100548302")
print("1.3396100548301 < bound < 1.3396100548302")

M=160
d=[[0]*(M+3) for j in range(M+1)]
d[0][1]=1
for j in range(1,M+1):
    for k in range(1,M+2):
        d[j][k]=d[j-1][k-1]+d[j-1][k+1]
count=0
for m in range(2,M+1,2):
    for l in range(1,m//2+1):
        visits=sum(d[j][l]*d[m-1-j][l+1] for j in range(m))
        assert visits==d[m][2*l+1]
        count+=1
print("Walk coefficient checks",count)

```

## Four-time improvement

I additionally reviewed the four-time manuscript with SHA-256 `BA8C6611E5DF902C705AEC37A970015F5CD4973BE3450657C090A48BECC99887` and reran `four.py`. It passed. The factors in the signed combination follow from the trace term $t^{-1/2}$ and endpoint term $e^t t^{-3/2}$. For each negative coefficient the tangent to $e^{-X}$ is a lower bound, giving an upper bound after multiplying by that coefficient. For positive coefficients the earlier chord estimate has the required direction. The same $W_l$ enters all four means. The uniform compact convergence and tight tails in the two-time proof apply separately to these four fixed times. The positive part is Lipschitz, so they also justify the integrated positive-part estimate. The error bound for linear interpolation, upward rounding of the signed geometric terms and the exponential tail in the supplied code are conservative.

I checked the four-time expression by a different method. The derivative polynomial $Q(z)=1517-17443z+50170z^2-20647z^6$ has $Q''$ strictly decreasing on the positive axis. The sign tests for $Q'$ below locate the only interior minimum in $(0.173,0.175)$. On that short interval use the unrestricted quadratic minimum and subtract $20647(0.175)^6$. The endpoint values are positive.

For the integral, $P(u)$ is a sum of four distinct real exponentials. It has at most three distinct real zeros by successive use of Rolle's theorem after division by the first exponential. The signs at $-2,-1,0$ force two negative zeros. Opposite signs at $3.6249821596$ and $3.6249821597$ force the unique positive zero $\xi$. It follows that
$$
 \int_0^\infty [P(u)]_+\,du=\sum_t t p_t e^{-\xi/t}.
$$
The code below brackets the expression for $C_+$ between $1.3158295093$ and $1.3158295094$. These are bounds on the particular upper-bound expression. They give no lower bound on the true $C_+$. All exponentials use the same elementary two-sided inequality as above, valid also for the negative arguments used here when $|x|<n$.

```python
from fractions import Fraction as Q

def mul(X,Y):
    z=[x*y for x in X for y in Y]
    return min(z),max(z)

def scal(a,X):
    return mul((a,a),X)

def add(*args):
    return sum(x[0] for x in args),sum(x[1] for x in args)

def exp(x):
    n=2**60
    grid=2**165
    assert abs(x)<10
    a=((1+x/n)*grid)//1
    b=-((-grid/(1-x/n))//1)
    for _ in range(60):
        a=a*a//grid
        b=-((-b*b)//grid)
    return Q(a,grid),Q(b,grid)

def sqrt(t):
    a,b=Q(0),Q(2)
    for _ in range(90):
        z=(a+b)/2
        if z*z<t:a=z
        else:b=z
    return a,b

def poly(z): return 1517-17443*z+50170*z*z-20647*z**6
def deriv(z): return -17443+100340*z-123882*z**5
l,r=Q(173,1000),Q(175,1000)
assert deriv(l)<0<deriv(r) and deriv(1)<0 and poly(1)>0
assert 1517-Q(17443**2,4*50170)-20647*r**6>0

p={}
A=S=(Q(0),Q(0))
for j,b in [(5,1517),(7,-17443),(9,50170),(17,-20647)]:
    t=Q(j,10)
    w=scal(b/t**2,sqrt(1/t))
    S=add(S,scal(t,mul(w,exp(-t))))
    if b>0:
        A=add(A,w)
        p[t]=mul(scal(-1/t,w),add((1,1),scal(-1,exp(-t))))
    else:
        d=Q(j==17,5)
        p[t]=scal(-1,mul(w,exp(-d)))
        A=add(A,scal(-(1+d),p[t]))

def P(x):
    return add(*(mul(v,exp(-x/t)) for t,v in p.items()))
x,y=Q('3.6249821596'),Q('3.6249821597')
assert P(-2)[1]<0<P(-1)[0] and P(0)[1]<0
assert P(x)[1]<0<P(y)[0]
I=add(*(mul(scal(t,v),(exp(-y/t)[0],exp(-x/t)[1])) for t,v in p.items()))
assert S[0]>0
lo=(A[0]+I[0])/(2*S[1])
hi=(A[1]+I[1])/(2*S[0])
assert Q("1.3158295093")<lo<hi<Q("1.3158295094")
print("1.3158295093 < four-time expression < 1.3158295094")
```
