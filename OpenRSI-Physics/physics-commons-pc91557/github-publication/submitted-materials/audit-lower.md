# PC-91557 review of the all-mode lower bound and the fixed-stack formula

Reviewed [proof.md](proof.md), §§1–3, SHA-256 `41E0013EAB7D2EDD0188DD17B130568956558424E1F0335307332D69BBE04115`, and the lower-bound calculations of [check.py](check.py), SHA-256 `4A9F796FF15DBBDAA4013790B7C7B54C10B83FAE91C30AD21B669019829D94B8`. I found no gap in the fixed-stack limit or the bound $C_-\ge58319/50000$. My initial review of the lower inequality was independent. I suggested the moving-index Rouché argument for the reverse inequality and checked its inclusion in the revised text. This report excludes §4.

## Scope and comparison

[The revised question](https://github.com/OpenRSI-Foundation/physics-commons/issues/14382) asks for two sharp limits without restrictions on the arrangement. [Zhang and Cui's fixed note](https://github.com/DelicateNorman/boundary-damped-spring-chain/blob/3e3208e2ef58363f97198bbdd08b8becc0787932/proof.md), §§1 and 6, supplies the path matrix, the single-layer threshold analysis and a wall-zero argument at the soft edge. The [reviewer's three-layer example](https://github.com/OpenRSI-Foundation/physics-commons/issues/14382#issuecomment-8212351693) concerns a finite chain and modes near the edge. The present formula covers all modes of any fixed finite stack under the two scale hypotheses, and the certified five-layer rate exceeds one along every admissible sequence. Optimization among arbitrary arrangements remains open.

## Spectral checks

- The fixed right wall makes the spring coordinates invertible. Every spring except the last contributes two equal consecutive path couplings. The stack fits strictly before that exception since $p=O(1/h)=o(N)$. The boundary data $b_0v_0=-i$ and $v_{N+1}=0$ reproduce the loss term and the wall. The signed generator gives decay $\delta$ in amplitude, with $v_1=1$ possible for every eigenvector. Algebraic multiplicity does not affect the minimum.
- With second coordinate $v_j-b_{j-1}v_{j-1}$ the interface step uses only the new coupling, so products need no extra matching factors. Direct substitution gives (3), including the $(\cos k-1)U_h$ term. The $D$ tail sites start at $p+1$ and the extra site $l=D$ is the wall. The norm multiplier $2/N$ comes from $|1+i|^2/N$.
- A possible violating sequence for the lower inequality has $N\delta/h^2$ bounded. Reflect to $E\ge0$. For $q>0$, $\operatorname{Im}k\asymp h$ and the wall eliminates the growing component. The exact sine ratio is bounded by a constant times $e^{-ch l}$ since $Dh\to\infty$. Its normalized mass is $O(1/(Nh))$, so even a localized eigenmode cannot violate the bound. For $q<0$, $N|\operatorname{Im}k|=O(h)$ and $D|\sin(\operatorname{Re}k)|\to\infty$, giving the claimed mean square. When $(2-E)/h^2\to\infty$ the determinant-one powers are uniformly bounded because the numerator matrix is $O(\sqrt{2-E})$ and the sine denominator has comparable size, also at $E=0$.
- At $q=0$ with $V(0)=0$, uniqueness gives $U(0)\ne0$. If $D|k|$ is bounded, the sine contribution is $O(Dh^2+1/(Dh))=o(1)$. In the divergent case $h^2/|k|=Dh^2/(D|k|)\to0$, so the wall forces $\tanh|\operatorname{Im}(Dk)|=o(1)$. The real-angle mean squares in the two cases are both $1/2$. These subsequences cover arbitrary approach rates.
- For the reverse inequality, at every fixed $r>0$ the chosen $m$ tends to infinity and $k/h\to\sqrt r$ locally uniformly for bounded complex $w$. The propagated wall value is analytic by the recurrence and its limiting sinusoid has simple real zeros because $(U(r),V(r))\ne(0,0)$. A nearby zero therefore gives an actual eigenmode. Its imaginary angle times $D$ tends to zero directly from convergence of the zero, without presuming slow decay. Taking the infimum in $r$ after the limsup covers $V(0)\ne0$ as well.

## Check of the submitted certificate

Running `python -I -B check.py` reproduced [the saved output](check_output.txt) including the adjacent dyadics at denominator $2^{190}$ and eleven Bernstein nodes through depth four. In the Taylor calculation the padding applies before products. The shift by one of the coefficients of $S U$ accounts for $-rSU$ in the second row. Removing the constant coefficient of $V$ is legitimate because the terminal width is the exact root enclosed by the bisection. With $|r|=16$, the scaled generator bound is $\max(5,17/5)=5$. The stated series-tail estimate gives $2^{104}4^{-129}(4/3)<2^{-153}$. Squaring both series with the factor $r\le4$ leaves error below $2^{-40}$. I checked the scaling by $4^j$, all signs of the upper roundings, and the reversed right-hand Bernstein subdivision. For $r\ge4$ the four possible positive energy jumps after the first give $(5/4)^4/4<50000/58319$.

## Separate rational check on the compact interval

I also used degree-nine interpolation on 128 panels, independently of the global power series in the submitted code. For $r\in[0,4]$ use the Euclidean norm in coordinates $(\sqrt{r+1}\,u,u')$. The squared norm is constant on stiff layers and increases at relative rate at most one on soft layers. Thus any transfer has norm at most $e^{\sigma/2}$ where $\sigma$ is the soft length traversed. Total soft length is below eight and total length is below twelve. Taking $j$ parameter derivatives inserts $j$ copies of the generator derivative, of norm at most one in the coordinates fixed at the evaluation point. The ordered integration simplex cancels the $j!$ permutations. The transfer bounds multiply to at most $e^4$ over the disjoint pieces. Hence each of $|U^{(j)}|, |V^{(j)}|$ is bounded by $3^4 12^j$. Use $V^2/r=\int_0^1(V^2)'(tr)\,dt$ at the resonant width. Leibniz's rule gives
$$
 |W^{(10)}|\le3^8\,24^{10}(1+24/11).
$$

The sample spacing is $1/288$. On $x\in[i,i+1]\subset[0,9]$ the ten distances from nodes $0,\ldots,9$ are bounded individually by the integers $i+1,\ldots,1$ and $1,\ldots,9-i$. Their product, also with any one distance omitted, is at most $9!$. The interpolation remainder is therefore bounded by $3^8(1+24/11)/(10\cdot12^{10})$. The nine-degree cardinal basis functions in absolute value sum to at most $\sum_j\binom9j=512$. The code converts the interpolant of the approximate samples to the Bernstein basis on each whole panel.

For the samples the trigonometric sums through index 48 have tails bounded by $8\cdot7^{98}/98!$, since $d\sqrt{r+a}\le3\sqrt5<7$, with geometric ratio at most $49/(99\cdot100)$. Each of 49 terms is rounded down by less than $10^{-40}$. In the scaled coordinates the local matrix error is below $10^{-36}$ since the off-diagonal multipliers are bounded by $\sqrt5$. The cumulative state error is below $10^{-30}$ by telescoping, using $9\cdot81\cdot82\cdot10^{-36}<10^{-30}$ and hence computed intermediate norm below 82 by induction. This validates the endpoint signs. Varying the final stiff width within the bracket changes the sampled quantity at rate at most $2\cdot3^8\cdot288$, since $\partial_d W=-2UV/r$ for $r>0$ and the zero sample uses $U^2$. Including both errors gives sample uncertainty below $10^{-11}$. The resulting upper bound is strictly below $0.85734836$.

Run the following with Python 3 and assertions enabled. The final comparison uses exact rationals. The three displayed decimals summarize the largest panel coefficient, the error allowance and their sum.

```python
from fractions import Fraction as F
from math import comb, factorial

A = [173149333,172425450,265949729,93637579,
     19562937,188328207,1405829,283368850]
a = F(279740885945239,10**18)
b = a + F(1,10**18)
d = [F(x,10**8) for x in A]
assert sum(d)+b < 12 and sum(d[1::2]) < 8
assert 8*7**98*10**60 < factorial(98)

def sample(s, last=a):
    r = F(s,288)
    Q = 10**40
    u,v = 0,1
    for i,t in enumerate(d+[last]):
        x = r+1-i%2
        z = -x*t*t
        p,q,c,h = Q,1,0,0
        for j in range(49):
            c += p//q
            h += (p*t.numerator)//(q*t.denominator*(2*j+1))
            p *= z.numerator
            q *= z.denominator*(2*j+1)*(2*j+2)
        C,S = F(c,Q),F(h,Q)
        u,v = C*u+S*v, C*v-x*S*u
    return v, u*u+(v*v/r if s else 0)

assert sample(0,a)[0] < -F(1,10**22)
assert sample(0,b)[0] > F(1,10**22)
w = [sample(s)[1] for s in range(1153)]
B = []
for j in range(10):
    p = [F(1)]
    for i in range(10):
        if i == j:
            continue
        p = [(9*x-i*y)/(j-i) for x,y in zip([0]+p,p+[0])]
    B.append([sum(p[k]*F(comb(l,k),comb(9,k))
                  for k in range(l+1)) for l in range(10)])
top = max(sum(w[s+j]*c for j,c in enumerate(v))
          for v in zip(*B) for s in range(0,1152,9))
err = F(3**8,10*12**10)*(1+F(24,11)) + F(2**9,10**11)
print(float(top),float(err),float(top+err))
assert top+err < F(85734836,10**8) < F(50000,58319)
```

```text
0.8573483202128818 3.883575866082702e-08 0.8573483590486404
```
