# A $C^{3,9/20}$ neighborhood using both zero tests

**Corollary.** The theorem in [proof.md](proof.md) holds with the Hölder exponent $1/2$ replaced by $9/20$.

The analytic reduction in Sections 1–4 works with any fixed $0<\beta<1$. Set $\delta=\|f\|_{C^{3,\beta}}$ and $M=\sup_{j\ge3}j^{3+\beta}|\widehat f(j)|$. In (1) the modulus estimate now uses $\sum_{j\ge3}j^{-1-\beta}\min(2,j|u|)\le C_\beta |u|^\beta$, by splitting at $1/|u|$. The $C^1$ shift remainder in (3) is $O(Mq^{-1-\beta})$, and the $C^2$ bound is $C\min(Mq^{-\beta},\delta/q)$. Half-turn cancellation uses the $\beta$-Hölder bound on $(o'/w)'$. Thus in (4) the bounds become $CMq^{-1-\beta}$ and $C\min(Mq^{-\beta},\delta/q)$, respectively. Their use in (5) gives $C\delta M q^{-1-\beta}$. The product estimate (6) in $C^{3,\beta}$ gives the same bound for the uncorrected second derivative by periodicity. In (7) replace $j-7/2$ by $j-3-\beta$.

Take $\beta=9/20$, $s=1+\beta=29/20$ and choose $q$ with $M/(q^{3+\beta}|\widehat f(q)|)\le1.001$. The normalized derivative $V_0$ from Section 5 now has a first term $-\sin\theta$, higher sinusoids of amplitudes at most $1.001k^{-1-s}$, and an error of $C^1$ norm at most $10^{-4}$ for a sufficiently small neighborhood. Since $\sum_{k\ge2}k^{-1-s}<.365$, the two zeros can be chosen in the arcs of radius $.38$ about $0,\pi$. Keep $a=\pi/2+d$, $b=\ell+\pi/2$ so the zeros are $b\pm a$ and $|d|\le.38$.

## Two linear functionals

For any $V$ write $V_\pm=V(b\pm a)$ and use the same convention for derivatives. Let $\mu=2\tan(2d)$ and $\nu=\mu/4$. Form the vector
$$
 \mathcal D V=\left(
 \frac{V'_+-V'_-+\mu(V_++V_-)}{2(\cos d+\mu\sin d)},
 \frac{V_+-V_--\nu(V'_++V'_-)}{2(\cos d+\nu\sin d)}
 \right).
$$
Both parenthesized denominators are at least one. Indeed $\nu\sin d=\cos d\,\sin^2d/\cos(2d)$ and $\cos^3 d\ge\cos(2d)>0$. Also $|\mu|\le2$ since $.38<\pi/8$. Thus the error contributes less than $.0004$ in Euclidean norm. The fundamental gives $(\cos\ell,\sin\ell)$, of norm one. The two components respectively see only the cosine and sine coefficients about $b$. Both kill harmonic two. For $k\ge3$ the contribution has norm at most $1.001k^{-s}L_k(d)$ with
$$
 L_k(d)=\max\left(
 \frac{|\sin(ka)-(\mu/k)\cos(ka)|}{\cos d+\mu\sin d},
 \frac{|\sin(ka)/k-\nu\cos(ka)|}{\cos d+\nu\sin d}
 \right).
$$
This uses the Euclidean norm of the pair of coefficients of a single harmonic. It suffices to prove
$$
 1.001\sum_{k\ge3} k^{-s} L_k(d)+.0004 < 1                 \tag{10}
$$
on $0\le d\le.38$, since $L_k$ is even. Indeed if both zeros were degenerate, $\mathcal D V_0$ would vanish.

## Certificate for (10)

The following bounds specify the calculation in [grid.py](grid.py). All powers and trigonometric approximations there are enclosed by integer and rational operations.

**Tail.** Put $N=257$. For $k\ge N$ we have
$L_k\le\max(|\sin(ka)|,1/2)+2/N$.
Two consecutive absolute sines have sum at most $\sqrt{2+2|\cos a|}$ by taking either the sum or the difference of the sines. If either is replaced by $1/2$ the new sum is at most $1.5$. Thus
$$
 \sum_{k\ge N} k^{-s}L_k(d)
 \le\left(\max(1.5,1.415+.71d)+4/N\right)
        \frac{(N-1)^{1-s}}{2(s-1)}.
$$
Here $\sqrt{2+2\sin d}\le1.415+.71d$ by squaring. We used the larger of the two weights for each pair and the convex midpoint integral estimate with spacing two.

**Mesh.** Write $S=\sin(ka)$, $T=\cos(ka)$, $C=\cos(2d)$, $D=\sin(2d)$, $u=\sin d$, $v=\cos d$. The two entries of the maximum defining $L_k$ are
$$
 \frac{|CS-2DT/k|}{v(1+2u^2)},\qquad
 \frac{|CS/k-DT/2|}{v^3}.
$$
The derivatives of the signed numerators are $(k-4/k)CT$ and $(k/2-2/k)DS$ respectively. The numerators have magnitudes at most $1$ and $1/2$ by Cauchy–Schwarz. The denominators are at least one and $.78$ respectively, since the first starts at one with derivative $3uC\ge0$ and $v\ge1-.38^2/2$. Both denominator derivatives have magnitude at most $3\cdot .38$. The quotient rule therefore bounds both Lipschitz constants by $k+2$, also valid for their maximum. At each node $i/10000$ for $0\le i\le3800$ the script adds
$$
 \frac1{20000}\sum_{k=3}^{N-1}(k+2)k^{-s}
$$
to the finite sum bound and uses the tail estimate with $d$ increased by $1/20000$. These closed neighborhoods cover the interval.

**Rounding.** Use scale $L=10^{13}$. The upper weight for $n^{-p/20}$ is the smallest $j/L$ with $j^{20}n^p\ge L^{20}$. The initial sum $\sum_{k\ge2}k^{-1-s}$ uses these upper weights through $N-1$ and the integral from $N-1$ onward. For sine and cosine at the node the alternating Taylor sums through degrees $17,16$ have errors below $1/L$, verified by the term of degree $17$. Truncating to the grid of scale $L$ gives component errors at most $2/L$. The initial angle $a$ therefore has a sine-cosine vector with Euclidean error at most $3/L$. The recursion for the harmonics uses multiplication by this approximate unit complex number with component floors, starting with its square. If the vector error at $k$ is $e_k$, then
$$
 e_{k+1}\le(1+3/L)e_k+5/L,\qquad e_k\le 6k/L\quad(k\le256).
$$
In particular $C,D$ obtained by negating the second harmonic have errors at most $12/L$, and $S,T$ have errors at most $2000/L$. The formulas above give signed numerator errors below $3400/L$ and denominator errors below $20/L$ by the product rule for differences. Since the approximate denominators exceed $.77$ and the true numerators are bounded by one, each quotient error is below $10000/L$. The script adds $10001$ units to include the final floor. All these error bounds apply before multiplication by upper weights.

Run `python -I -B grid.py`. The largest certified bound for the left side of (10) is
$$
 \frac{229857775682793453312404420743037}{231300000000000000000000000000000}<1.
$$
Thus at least one zero is simple and Section 6 of the main proof applies. The numerical exponent $9/20$ is sufficient. No optimality of this exponent is claimed.
