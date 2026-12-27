The reviewed file proof.md is distributed here as [solution.md](solution.md), with unchanged contents.

# Independent review of the twelve-channel theorem

2026-12-27 UTC. Reviewed against [PC-91024](https://github.com/OpenRSI-Foundation/physics-commons/issues/9148) and [Zhang and Cui's fixed paper](https://github.com/DelicateNorman/eleven-blackbody-crossings/blob/a2332effd9056710b03bd24d720746c904ad4ef2/proof.tex), retrieved as Git blob 3ea09f2dcb49ae843d3ca127452f2a25879aea33.

| File | Reviewed SHA-256 |
|---|---|
| proof.md | ED6BABB31E3B63577FB01F1F91D698E3A636686AB1FB8E23B49DD47936B3073B |
| check.py | 0BC8DB2CE9E858D586183A6F1B05291E02BBD18A2219C73950EE0856303F8996 |
| direct.py | 357F9295912316B24CCFB0E780FF4B791F2FBE55B2A3BF1C1A1EC4740325F643 |

**Finding.** No required correction found. The proof gives the full uniqueness statement for any twelve distinct positive frequencies under the stated ideal additive model. It allows arbitrary distinct positive inverse temperatures and arbitrary real coefficients in a difference with at most ten terms. It does not require a separation estimate uniform over all possible ten-tuples. I also reviewed the preceding draft 76F7A3A0 and checked the clarification in §4 about dependent common rows.

## Scope and analytic checks

The proposal establishes the local Wronskian signs through order nine, the two changes at order ten, and the close-temperature conclusion. Those facts alone cannot bound how many extra real zeros appear along a deformation. The proof supplies a second local determinant and uses it together with an interpolation sign test at every possible fold. I checked the following points.

1. Multiplication by a nonvanishing analytic function multiplies a Wronskian of size $j$ by its $j$th power. Removing the normalized constant function after differentiation therefore divides the next Wronskian by the required power. Rolle's theorem with multiplicity applies on any finite interval containing the proposed excess zeros. Thus the zero count remains valid globally. The determinant sign for distinct arguments follows by the connected ordered chamber and positive divided-difference normalization.
2. At $W=W_t=0$ the first nine rows have rank nine, because each ordered nine-column minor has sign $(-1)^{36}=+1$. Both $R_9$ and $R_{10}$ lie in their span. Differentiating a second time leaves one mixed term, which vanishes since all its rows are in that span. Adding $26 R_{10}+840 R_9$ to the last row preserves the determinant here. The outside minus agrees with $(-1)^{45}$, giving $W_{tt}>0$.
3. In differentiating the interpolation residual the coefficients are frozen at the tested parameter. The row is then zero at that point, so every differentiated minor term vanishes except the derivative of this row. Cofactors after the outside minus have signs $(-1)^{j+1}$ for $1\le j\le10$. The asymptotic leading term $-e^{9s}\exp(-e^s)$ gives negative right-tail sign independently of those fixed coefficients. At a simple displayed zero with no extra zero to its right the derivative sign is $-(-1)^{10-j}$. The cofactor product is positive. Without any extra zero this contradicts $W_t=0$. The order-ten local zero count allows exactly one extra zero counted with multiplicity. At nodes to its left the product changes sign, and at a double node the product vanishes. This covers a hidden zero between nodes as well as coincidence with a node. Multiplication by $s_j-s_*$ and summation gives strict positivity since at least nine nodes are simple. The factor $1/\lambda$ is positive. Thus the fold is a local maximum of $\lambda$ as a function of $t$.
4. For the fixed tuple let $B=\max_j |v_j|$. Taking a compact interval slightly larger than $[a-B,b+B]$ guarantees all possible translated zeros lie in its interior for $0<\lambda\le1$, by the half-line local signs. The proof only needs this tuple-dependent interval. Divided differences in the columns commute with differentiation in the common shift $t$ because differences of node positions are independent of $t$. Their uniform convergence through two derivatives controls both simple and double limiting zeros. For each positive parameter the finitely many zeros have neighborhoods in which either the simple implicit function theorem applies or the strict fold description applies. The compact complement stays zero-free locally in the parameter. This excludes entry from infinity, creation of extra zeros at tangencies, and simultaneous folds increasing the count.
5. The frequency Wronskian differs from $W(t,1)$ only by transpose and an overall sign. Shorter lists use the lower-order nonvanishing result. The map $t\mapsto e^t$ preserves multiplicities. Merging equal inverse temperatures and subtracting intensities leaves at most ten distinct terms, so the all-tuples count applies even with common temperatures or cancellations.

## Algebra and reproducibility

The complementary-minor identity has the minus required by the ratio $\epsilon_{n+1}\epsilon_{n-1}/\epsilon_n^2=-1$. For the second recurrence, differentiating the once-advanced last row of the determinant leaves the desired twice-advanced term and the term with the last two row indices $n-1,n$. In the quotient by the common $n-2$ rows, the alternating two-form and the linear functional satisfy
$$
 [b,c]l(a)-[a,c]l(b)+[a,b]l(c)=0.
$$
The factors $\epsilon_n\epsilon_{n-1}$ occur in all three terms. The dependent case is immediate by rank, and the $n=1$ case is ordinary differentiation. In the second identity of (5) the cleared denominator exponent is $n^2+2+(n-1)^2$ on every term. In the first identity the correction is $n^2D^2\log Z$ with the positive sign. The modified numerator combines the terms at common exponent 102.

I ran both scripts using Python with python-flint 0.9.0. The finite blocks matched the table and both the infinite-tail checks and all 8649 modified determinant comparisons passed. I separately ran the code below, which takes only the candidate polynomials from the checker. It reconstructs each derivative numerator term by term and evaluates every determinant directly on a determining integer grid. The degree in each indeterminate of the cleared determinant is at most $n(n-1)$ for order $n$ and 92 for the modified last row, by summing the entry degree bounds over any permutation. The stored candidate degrees also obey these bounds. Hence equality at the chosen Cartesian grid proves a polynomial identity.

For each finite Taylor coefficient I used integer Horner summation over the falling-factorial terms. The checks gave the same positive-block starts $2,6,13,23,36,52,71,93$ for orders 2 through 9, the three starts $118,469,541$ for order ten, and the sole start $120$ for the modified polynomial. At each cutoff the leading-column contribution exceeded the sum of absolute lower contributions. The smallest relative margin was greater than $0.323348$ for the modified test. The ratio and leading-column monotonicity conditions were checked again. These inequalities certify the remaining infinite tail. The one-block tests give strict positivity on $X>0$. For the two sign changes, differentiating after division by the last exponent of the initial sign block removes one variation. Rolle's theorem on positive arguments then gives at most two zeros with multiplicity. Finally I rechecked the twelve rational sign samples of the proposal's sharp example, obtaining the eleven strict alternations.

Run the following from this directory with assertions enabled.

```python
from check import determinants
from flint import fmpz_mat
from fractions import Fraction

P = {n:{(int(i),int(j)):int(c) for (i,j),c in p.to_dict().items()}
     for n,p in determinants()}
M = [0,0,10,30,60,160,280,480,780,1150,1600,1800]
def index(n):
    return 11 if n=="modified" else n
def degree(n):
    return 92 if n=="modified" else n*(n-1)
def polynomial(d, y):
    out = [0]*(max(i for i,j in d)+1)
    for (i,j),c in d.items():
        out[i]+=c*y**j
    return out[::-1]
def horner(lst, x):
    t=0
    for c in lst:
        t=t*x+c
    return t

# Expand B_{i+1}=(Y-1)D B_i - (i+1)XY B_i term by term.
B=[{(0,0):1}]
for n in range(1,21):
    v={}
    for (i,j),c in B[-1].items():
        for k,l,w in [(i,j+1,i),(i,j,-i),(i+1,j+1,j-n),(i+1,j,-j)]:
            v[k,l]=v.get((k,l),0)+w*c
    B.append({a:b for a,b in v.items() if b})
for y in range(2,95):
    polys=[polynomial(d,y) for d in B]
    values={n:polynomial(d,y) for n,d in P.items()}
    for x in range(1,94):
        b=[horner(t,x) for t in polys]
        for n,coeff in values.items():
            if x>degree(n)+1 or y>degree(n)+2:continue
            k=10 if n=="modified" else n
            a=[b[i:i+k] for i in range(k)]
            if n=="modified":
                a[-1]=[b[i+11]+26*(y-1)*b[i+10]+840*(y-1)**2*b[i+9] for i in range(k)]
            u=k*(k-1)//2
            assert int(fmpz_mat(a).det()) == (-x)**u*y**(k-1)*horner(coeff,x)
print("All direct grid checks passed.")
for n,d in P.items():
    if n==1:continue
    m=M[index(n)]
    D=max(i for i,j in d)
    p=max(j for i,j in d)
    v=[[d.get((i,j),0) for i in range(D+1)] for j in range(p+1)]
    signs=[]
    for k in range(m+1):
        h=min(D,k)
        falling=[1]
        for i in range(h):
            falling.append(falling[-1]*(k-i))
        t=0
        for j in range(p+1):
            u=0
            for i,F in enumerate(falling):
                u=u*j+F*v[j][i]
            t+=u*j**(k-h)
        if t and (not signs or t*signs[-1][1]<0):
            signs.append((k,1 if t>0 else -1))
    assert [s for k,s in signs] == ([1,-1,1] if n==10 else [1])
    top=sum(v[p][i]*F*p**(m-i) for i,F in enumerate(falling))
    lower=sum(abs(v[j][i])*F*j**(m-i) for i,F in enumerate(falling) for j in range(p))
    assert m>D and top>lower
    assert all((m+1)*(p-j)>=p*i for i,j in d if j<p)
    assert all(x==0 for x in v[p][3:])
    assert D<2 or v[p][2]>=0
    assert v[p][1]*p + (v[p][2] if D>=2 else 0)*2*m>=0
    print(n,signs,'tail margin in ppm',10**6*(top-lower)//top)
weights=[-25340584109954,455390774432537,-3617756614745509,16662323790430722,
         -48990571914111669,95301841661847267,-122616793504265045,
         100602552278689838,-47763991064002803,10000000000000000]
for i,m in enumerate((1154,1617,1660,1703,1748,1794,1841,1890,1939,1990,2043,3665)):
    t=sum(Fraction(c*1000**j,m**j-1000**j) for j,c in enumerate(weights,6))
    assert (-1)**i*t>0
print('All eleven sign changes passed.')
```
