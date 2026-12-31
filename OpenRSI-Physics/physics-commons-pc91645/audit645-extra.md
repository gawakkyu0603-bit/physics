# Independent review of the lower regularity bound and the affine example

For [PC-91645](https://github.com/OpenRSI-Foundation/physics-commons/issues/15976) I reviewed the following versions together with the primary $C^{3,1/2}$ argument and the two deterministic rough-error hypotheses of [the earlier submission](https://github.com/gitchw/physics-commons-contributions/blob/794b5ead567bbb8de063417474c24adc87ad6d8a/pc91645/proof.md).

| File | SHA-256 |
|---|---|
| lower.md | 64F9B43AE3E7E689CF5C04AAC9E7F11831F203CAFC6B421A137CF41C6952702A |
| example.md | 041E8BB697D79564228C912587BEE30F4E85D7B75BB9C66E5B99E5C4154A93AA |
| grid.py | 34FFCDA13A6896A74A3C921A4F2B8DFBCEB98E8D114B99ECAD9A303725ED93F8 |

**Verdict.** Both claims hold in the stated scopes. The example excludes the earlier two quantitative sufficient conditions for the specified cap on their constants. This makes no assertion about the largest possible choice of constants, or about the separate generic result.

## Reduction and two-component test

For fixed $0<\beta<1$, the estimate for $f''$ follows by splitting the sum of the difference quotients at the inverse displacement. The $C^1$ shift remainder and the antiperiodic cancellation each give $q^{-1-\beta}$ in the first transverse estimate. The mixed term in the second derivative costs at most the product of $Mq^{-\beta}$ and $\delta/q$. The product estimate on the uncorrected grid uses only one top-order factor. The zero-mean derivative estimate on its short period then gives $q^{-1-\beta}$ for the second derivative. This verifies the regularity substitutions at $\beta=9/20$.

The centered functional has diagonal action on the cosine and sine coefficients. The fundamental gives $(\cos\ell,\sin\ell)$, and the $k=2$ responses vanish since $\mu=2\tan(2d)$ and $\nu=\tan(2d)/2$. The Euclidean operator norm is the larger absolute response, so there is no additional factor of $\sqrt2$. The original second denominator is $\cos^3d/\cos(2d)\ge1$ before multiplication by two. The first is at least as large. The perturbation norm is bounded by $\sqrt{3^2+1.5^2}\,10^{-4}$.

## Integer certificate

I differentiated both signed numerators and obtained $(k-4/k)CT$ and $(k/2-2/k)DS$. Their magnitudes before differentiation are at most one and one half. The first denominator has derivative $3uC$, and the second has derivative $-3v^2u$. These give the asserted Lipschitz bound $k+2$. For the tail, the signs of consecutive sines choose either the sum or difference identity. Replacing one by $1/2$ gives a sum bounded by $3/2$ whenever the replacement increases that term. Weighting each pair with its first weight and integrating on disjoint intervals of length two gives the stated factor.

The integer weight inequality encloses $k^{-29/20}$ from above. The recursion uses the correct rotation and simultaneous update. The second harmonic starts at the negative of rounded $D,C$. Thus its initial components are ceilings if expressed directly as signed harmonics, and subsequent updates use floors. Both have the stated component error below $1/L$. The error recursion gives $6k/L$ through $k=256$, including the first squaring. The first numerator error in scaled units is at most $(2000+12+24000/L)(1+2/3)<3400$. The second is smaller. The denominator errors are below 20 units, and the approximate denominators are above $0.77$. This leaves ample room for the final 10,001-unit allowance. The mesh includes both endpoints and the enlarged tail argument is conservative.

Running **python -I -B grid.py** reproduced the maximum at node 748 and the exact final fraction in lower.md.

## Affine example

For either orientation, the half-width bounds both singular values of $L$, uniformly in the selected $q$. At frequencies $0,\pm2$ the translation is invisible. Using only these three coefficients of $E^2-1$ gives $(2-4D)D\le6(\epsilon+\|R\|_\infty)$, sufficient for the factor four since $D\le0.06$. The derivative estimates for $E$ follow by differentiating the square with lower bound $E\ge0.94$. At high frequencies $2\widehat E(k)=-\widehat{(E-1)^2}(k)$, yielding $k^2|\widehat E(k)|\le14D^2$. The bound $D\le(56/9)D^2+O(n^{-5/2})$ absorbs its quadratic part uniformly. After polar decomposition the distortion of the two high modes in $C^2$ is $O(n^{-9/2} n^3D)=O(n^{-4})$. The resulting estimates are uniform over the affine map and the prior choice of period. At least one leading mode is too large for the error budget in either prior range.

## Independent grid

I used a different mesh with 3,040 midpoint cells and cutoff 513. The following standard-library calculation uses nearest rotation at $d$, with quarter turns applied by exact coordinate permutations. Each sine or cosine approximation has error less than $2/L$ by the alternating remainder. The same recurrence gives angular vector error at most $6k/L$ through $k=512$, and the double-angle components have errors below $12/L$. Hence the numerator allowance $10000/L$ and denominator subtraction $30/L$ cover all products. The largest bound occurred in cell 598 and was
$$
 \frac{4563644314736174150542168607543}{4617000000000000000000000000000}<0.989.
$$

~~~python
from fractions import Fraction as Q
from math import factorial
L=10**12
N=513
R=8000
def high(k,p):
    i,j=0,L
    while i+1<j:
        z=(i+j)//2
        if z**20*k**p>=L**20:j=z
        else:i=z
    return j
W={k:high(k,29) for k in range(3,N)}
pad=Q(sum((k+2)*W[k] for k in W),2*R*L)
tp=Q(10*high(N-1,9),9*L)
best=0
for i in range(38*R//100):
    d=Q(2*i+1,2*R)
    u,v=[round(L*sum((-1)**(j//2)*d**j/factorial(j) for j in range(k,21,2))) for k in [1,0]]
    C,D=round(Q(v*v-u*u,L)),round(Q(2*u*v,L))
    A=v*(L*L+2*u*u)-30*L*L
    B=v**3-30*L*L
    # independent d harmonics by integer nearest rotation, not pi/2+d
    x,y=L,0
    total=0
    for k in range(1,N):
        x,y=(v*x-u*y+L//2)//L,(v*y+u*x+L//2)//L
        if k<3:continue
        S,T=((y,x),(x,-y),(-y,-x),(-x,y))[k%4]
        a=(abs(k*C*S-2*D*T)+k*10000*L)*L*L//(k*A)+1
        b=(abs(2*C*S-k*D*T)+2*k*10000*L)*L*L//(2*k*B)+1
        total+=W[k]*max(a,b)
    pair=max(Q('1.5'),Q('1.415')+Q('.71')*Q(i+1,R))+Q(4,N)
    test=Q('1.001')*(Q(total,L*L)+pad+tp*pair)+Q('.0004')
    if test>best:
        best=test;where=i
print(where,best,float(best))
~~~
