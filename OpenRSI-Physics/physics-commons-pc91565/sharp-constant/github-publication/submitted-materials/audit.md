# Independent audit of the sharp force coefficient

**Verdict.** I found no gap in the mathematical proof or the finite estimates. I checked the [original physical model](https://github.com/OpenRSI-Foundation/physics-commons/issues/15720), [the proposers' response identity](https://github.com/DelicateNorman/like-charge-orbit-stability/blob/162b2435ae70218814ec9331c5e3ba5ceb6a11ea/proof.md), and the previous $11/12$ argument. The [acceptance notice](https://github.com/OpenRSI-Foundation/physics-commons/issues/15806#issuecomment-8250161979) explicitly left the best constant open. The strict inequality at every finite separation and the limit at infinity together give the sharp infimum $1$ at fixed positive radii and charges.

## 1. Signs and physical domain

With $W=dU$ and dots denoting differentiation in $\log d$, $d^3F=d(W-\dot W)$ gives $(d^3F)'=W-\ddot W$. The stationarity equations yield $\dot p=Dp/2-H^{-1}Dp$ and $\dot W=\langle p,Dp\rangle/2$. Thus the sign of $E-P$ and the factor 2 in the response formula agree with the fixed note. At a finite positive gap, the exponential decay of the matrix rows places $p$ in the domain of $D$. In particular $Dp=-Dg-DLp$ is valid without treating $D$ as bounded. Both terms tend to zero as $d$ tends to infinity, by the geometric bounds on $r,s$ and the binomial series.

Testing $H^{-1}$ against $g$ gives $P\ge \|g\|^4/\langle g,Hg\rangle\ge\|b\|^2/(1+\kappa)$. Since $\langle Dp,Ub\rangle=-P$ and $HT^{-1}=2T^{-1}-I$, Cauchy–Schwarz gives $P^2\le E b^*Sb$. Consequently $b^*Sb<2\|b\|^2/3\le P$ suffices. The contact comparison uses the positivity of the physical coefficients $b$ in its entrywise estimates.

## 2. Contact and recurrence

At $r+s=1$ summing the binomial series for $V^*LV$ uses the sum
$$
 \frac1{1-r^2-s^2}-\frac1{1-r^2}-\frac1{1-s^2}+1
$$
times $\sqrt{(1-r^2)(1-s^2)/(rs)}$. This gives the stated $\kappa$, with maximum $1/2$ at equal radii. Moving inward, each positive-degree traversal supplies at least $x^{3/2}$ in the shrinking variable. The one-step normalized factor after dividing out $x$ is increasing on $x\le1/2$. Two or more traversals allow two normalizations. For the zero-step diagonal the first-term correction divided by $1-\theta$ is exactly $(1+\theta x^2)/9$, and the remaining terms scale at most by $\theta$. These comparisons bound the new quadratic form by $\theta$ times the old one plus at most $(1-\theta)\|b\|^2/6$. The two reductions cover the whole open parameter triangle.

For the completed block matrix the row sums of $K$ and $K^*$ are $\sqrt{s/r}$ and $\sqrt{r/s}$. Conjugating by $c$ therefore gives a stochastic chain. On returning to the same block the conjugating factors cancel. The full two-step kernel is the Laguerre multiplier $e^{-u/s}$ on the first block and $e^{-u/r}$ on the second. Completeness can also be seen from the uniqueness of the Laplace transform of a function orthogonal to all polynomials in $L^2(e^{-u}du)$. The zero-index return probabilities sum to infinity even though the chain has period two. If the probability of eventual return were less than one, the expected number of visits would be finite by the geometric renewal formula. Irreducibility then gives almost sure hitting from every starting point. The series for $Rq=c$ is exactly the first-hit decomposition. In particular $c$ need not be in $\ell^2$.

For $0<\rho<1$, $(I-\rho L)^{-1}$ is positive definite with lower bound $(1+\rho)^{-1}I$. Its first diagonal block is $(I-\rho^2KK^*)^{-1}$. Reinserting the intermediate zero adds a positive rank-one term to $KK^*$ and increases the discounted inverse in quadratic order. The variational test against positive-degree vectors has zero constant Laguerre coefficient, so the subtracted constant in $Z$ is legitimate. The two squared norms in the integral bound give $\sum h_n^2+(\sum h_n)^2$ and $\sum_{j\ge1}(\sum_{n\ge j}h_n)^2/j$. Finite truncation extends to exponential data by these very bounds. Applying the estimates to absolute values and using nonnegative matrix entries permits passage to $\rho\uparrow1$ and all needed pairings. This argument proves (2) and avoids using a bounded inverse at contact. In the telescoping identity $RTe_i=e_i$ the terminal entries of $L^N e_i$ vanish by almost sure killing. The independent columns in $Y$ give a positive definite $Y^*RY$ by the same discounted lower bound.

## 3. Small-ratio endpoint

The improved reciprocal inequality follows from $2\sinh(v/2)\ge v$. The generating function estimate after subtracting the constant gives $|Z(u)|\le u/(3s^2)$, and integration of the exponential remainder contributes at most $8/(81s^4)$ to $S_{11}$. At $s=63/64$ the resulting upper bound on $S_{11}$ is below $0.44564$, and $(1-r^2)/9>0.11108$. For the other block the upper bound on $l$ is increasing. Indeed $s^{-1}$ increases, and with $L=\log(4/r)$ the derivative of $\sqrt r(L/(2\sqrt s)-1)$ has the sign of
$$
 L/(2\sqrt s)-1-1/\sqrt s+rL/(2s^{3/2}),
$$
which is positive here. Replacing $\log2$ by $0.694$ gives $l<0.323$ at the right endpoint. The stated $0.324$ gives $S_{22}<0.232$ from the tail formula. Finally $2R_{12}=2KR_{22}$ and $KR_{22}K^*=R_{11}-I$ imply exactly the off-diagonal bound in the supplement. The comparison products using the looser displayed constants are $0.081405$ and more than $0.09525$. No evaluation at $r=0$ is required.

## 4. Two finite checks

I ran the supplied `contact.py` at 94 bits. It passed with 7,061 boxes, maximum depth 18 and 2,106,930 summation terms. For $n=N+p$, $p\ge1$, the residual is bounded by $x^{N+p-1}(a_0+(p-1)|h|)$. Summation gives the exact two majorants $T,W$ used there. In the backwards accumulation, each omitted weighted product is bounded after summing by $T_iW_j$ because every tail beyond $N$ in column $i$ is bounded by $T_i$. The test uses just the upper off-diagonal enclosure of a symmetric true matrix. Reducing the subtracted diagonal to eight terms is conservative. The shared dyadic endpoints leave no gap.

For a separate verification I implemented `audit_contact.py` with 119-bit Arb balls. It uses a constant dyadic trial matrix $B$ on each box, without an interval solve. Any such matrix works. Writing $e=U-YB$ and using $RY=C$ gives the identity
$$
 U^*RU=J^*B+B^*J-B^*AB+e^*Re .
$$
Floating-point arithmetic only chooses the trial dyadics and the truncation length. The method evaluates the residual form forward using
$$
 B_y(h,k)=\sum_n h_n k_n+
 \sum_{n,m}(1+yH_{\min(n,m)})h_n k_m,
 \qquad H_n=\sum_{j=1}^n 1/j.
$$
Store the prefix $f_i=\sum_{n\le N}(1+yH_n)e_{i,n}$ in each residual column. With $g=1+yH_N$, the absolute error on columns $i,j$ is bounded by
$$
 T_i|f_j|+T_j|f_i|+(1+g)T_iT_j+yW_iT_j .
$$
The first terms cover pairs with one omitted index. The last two follow from $H_{N+p}\le H_N+p$ and include the ordinary diagonal product. This time nine terms are retained for the subtracted diagonal. For the resulting symmetric upper matrix $D$, positivity of $4/3-D_{00}-D_{11}$ and comparison of its square with $(D_{00}-D_{11})^2+4D_{01}^2$ bound the larger eigenvalue by $2/3$. The checker starts from the 31 equal subintervals with endpoints $j/64$ for $1\le j\le32$. It passed with 2,811 boxes, maximum dyadic denominator exponent 16 and 940,041 summation terms. Both programs use CPython with `python-flint==0.9.0`.

```text
python -I -B contact.py
python -I -B audit_contact.py
```
