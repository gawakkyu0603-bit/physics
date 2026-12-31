# Independent audit of ordered correlations for PC-91552

I reviewed the manuscript with SHA-256 `5A3755E427EA68F08125B3313794A3BD10ECF4927B792185BB1BFAC2358D9D5B` against the [proposal](https://github.com/OpenRSI-Foundation/physics-commons/issues/15692) and the [fixed note of Zhang and Cui](https://github.com/DelicateNorman/broadband-relief-grating-floor/blob/ecdc6fcdf96745c3bd45617cf062783f4609d1a9/proof.md). I found no mathematical gap. The upper bound on ordered pairs proves the assertion for arbitrary output phase. The lower construction in the fixed note then gives the matching order of the excess.

## Reduction and scope

For $i>j$ the product in the inner product is $e^{i(i-j)h(x)-ix}$ with exactly the required sign. With $N=\lfloor R\rfloor+1$ the positive differences are legitimate even when $R$ is not an integer. A minimum over the whole band is bounded above by the minimum on this finite subset. Neither the negative frequencies nor an affine choice of output phase is needed. The static rearrangement bound is valid also for $P=0,1$. The identity $1-\sin^2(\pi P)=\sin^2(\pi(P-1/2))$ gives the quadratic deficit used in (2).

## Order and the mean gain

If a scalar bin has $2r$ or $2r+1$ elements, the two size-$r$ halves contribute mass $2r/n$ in total to the pair law. Each endpoint of such a pair has conditional marginal weight $2/n$ on its permitted half after multiplying by this bin's mass. A leftover singleton has weight $1/n$ in each marginal. Consequently their half-sum is exactly uniform even for many odd bins. Every nontie is ordered correctly, and a tied pair contributes exactly zero since $|v_i|=1$ and the first Fourier coefficient of 1 vanishes. The number of leftover elements is at most the scalar bin count. This is why the stated lower bound on $n$ suffices.

The terms involving $B_i,C_j$ in the first moment reduce to the difference of the two scalar values plus an expression of mean zero. The covariance bound on $Z_{ij}$ uses independence only after conditioning on the ordered pair of cells. A singleton is a product of two point masses under this conditioning. For the second moment one can hold $j$ fixed and test $u_i$ against $T^*u_j$. The two contributions are the cell variance and the squared displacement of the cell mean. The factor 8 allows for $\|u_j\|^2\le4$ and the doubled first marginal. Capturing a maximizing direction separately inside each cell gives $V\le G+d/512$, since the coordinate grid has squared diameter $d/512$. These estimates do not require reverse-ordered correlations. They imply (4).

## Repeated entropy and selection

The child $S$ lies inside a single bin for $g_{S_0}$ even after the second partition. In the formula for this scalar function the terms subtracted on replacing $v_i$ by $v_i-\alpha$ cancel. Thus $g_S-g_{S_0}$ is a real linear functional of $v_i$ with norm bounded by $6\sqrt e$. For the inner product linear in the first argument, conjugate-linear terms inside a real part can be conjugated and absorbed into the representing vector. Centering $v_i$ at $\alpha$ then bounds the variance by $36e\nu(S)$. The old bin contributes at most $2(d/8)^2$ after the sum-of-variances estimate. This proves the stated $d^2/32+72eV$ bound, only at successive steps with identical $d$.

For the entropy comparison, $\lfloor Y/h\rfloor$ differs from $\lfloor\mathbb EY/h\rfloor$ by at most $1+|Y-\mathbb EY|/h$. The inverse-quadratic reference distribution therefore gives the stated bound with 15 by Jensen. With $V/d\le G/d+1/512$, the two numerical simplifications reduce to
$$
 3+4608(e/d)(V/d)\le4608(1+e/d)(1+G/d),
 \qquad 1+1024V/d\le1024(1+G/d).
$$
The second inequality applies after averaging the logarithms of the cell bounds. The entropy chain rule requires no independence between the two coordinates of a grid cell. The resulting bound $40+e/d+3G/d$ covers the full child distribution. The adjustment $Q=P-e/4$ supplies a positive $e/4$ in its mean increment, covering the previous-step contribution. Discarding the small children loses at most $G/16$ in the penalized average. The first step uses the unpenalized rule, so no assertion about an old bin at a changed scale is needed.

## Bands and termination

A chosen child need not increase $P$ relative to its immediate parent. The proof only needs $P\ge Q$ and nondecrease of $Q$ after resetting to $P$ at the beginning of a band. A jump across several upper endpoints allows skipping each crossed band. The last jump may overshoot the current upper endpoint, and it is charged separately by (7). If there is a single step, charging it twice is an upper bound. A band with a size failure and no step uses only the terminal charge. At $P=1$ the mean variance is zero and two identical unimodular functions have ordered correlation zero. Thus a completed traversal leaves exactly one index.

On a side interval the width is $s$ and $d=s^2/4$, giving $32768/s$ before the logarithmic costs. In the center the width is $2s$ and $d=s^2$. Bounding $\log 2<1$, $\log272<9$, and $\log(1/s)\le1/s$ gives the claimed $33000/s$ in both cases. The sum before multiplying by 33000 is exactly $5\cdot2^L-8$. When $L=1$ the central interval is the whole range and $2^{-L}\ge\sqrt\delta/2$ still holds because $\delta<1$.

## Numerical constants

I ran the following independent standard-library checks. The entropy comparison uses $\mathrm e>5/2$.

```python
from fractions import Fraction as Q
assert 3*34*66**2 == 444312 < 2**19
assert Q(34,272) == Q(1,8)
assert 1-Q(1,4)-Q(36,512) > Q(38,64)
assert 15*4608*3*(15*1024)**2 < Q(5,2)**40
assert 41*64+3 == 2627
assert Q(3,4)-Q(2627,8192) > Q(1,3)
assert Q(1,4)-Q(1,8192) > 0
assert 2*Q(2**19,2**30)*64 == Q(1,16)
assert 4*8192+60+9+16+16 < 33000
assert 2*8192+60+9+16 < 33000
assert 33000*5*2 == 330000
print("Constant checks passed.")
```

The checks printed `Constant checks passed.`
