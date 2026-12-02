# An explicit Green kernel for the harmonic-chain covariance conjecture

**Yohtaro Soga · Independent researcher**  
2 December 2026

An open harmonic chain with stochastic momentum exchange is predicted to develop long-range stationary energy correlations. Their proposed continuum profile is the inverse of a fractional energy form on the unit interval, with both endpoint values fixed. We construct its unique continuous kernel directly in the Neumann cosine basis. The solution enforces both traces, applies to point sources, and admits a uniform error bound with sharp exponent for its cosine truncations. A separate consequence evaluates the fractional Green–Kubo sum conjectured by Kundu and collaborators for every exponent in their proposed open interval. The microscopic covariance limit remains open. [Original preprint](https://arxiv.org/abs/1808.10870v1)

## 1. The constrained inverse

If $a_m(u)$ is the coefficient of $u$ against $\sqrt2\cos(m\pi x)$ in $L^2(0,1)$, let $Q(u,v)=\sum_{m\ge1}(m\pi)^{3/2}a_m(u)a_m(v)$. The form domain consists of continuous functions on the closed interval with zero values at both endpoints and finite $Q(u,u)$. This is the form used by the kernel component of Physics Commons PC-631. [Problem at the checked specification revision](https://huggingface.co/datasets/OpenPhysics-Bench/physics-commons-tasks/tree/d7cc5a3a65a28bb5ae9d34a018a42f370c3436a9/tasks/PC-000631)

**Theorem 1.** Let $d_m=(m\pi)^{3/2}$, $w_m=d_m^{-1}$, $c_m(x)=\cos(m\pi x)$, $S_o=\sum_{m\ {\rm odd}}w_m$, and $B(x)=\sum_{m\ {\rm odd}} w_m c_m(x)$. All mode indices in formulas start at 1. The Green kernel on the closed unit square is

$$
\begin{aligned}
G(x,y)={}&2\sum_{m\ {\rm even}}w_m[c_m(x)-1][c_m(y)-1]\\
&+2\sum_{m\ {\rm odd}}w_m c_m(x)c_m(y)-2\,B(x) B(y)/S_o. 
\end{aligned}\tag{1}
$$

It is symmetric in its variables, unchanged under simultaneous reflection about $1/2$, and zero on all four edges. On the closed square it is the unique continuous kernel taking every continuous right side $f$ to the unique zero-trace weak solution of $Q(u,v)=\int_0^1 f v$. The same representation works for $f\in L^2$ and for a finite signed Borel measure when the pairing on the right is interpreted as integration against that measure.

### Proof by projection

Write the cosine coefficients of $u$ as its mean $a_0$ and $a_m=\langle u,\sqrt2 c_m\rangle$. Finite form energy means $\sum d_m a_m^2<\infty$. Since $\sum w_m<\infty$, Cauchy–Schwarz yields $\sum |a_m|<\infty$. The series with the original mean converges uniformly. Completeness of the cosine basis gives equality almost everywhere with the original representative, and continuity gives equality everywhere on the interval. The two endpoint equations are equivalent to

$$
\sum_{m\ {\rm odd}}a_m=0,\qquad a_0=-\sqrt2\sum_{m\ {\rm even}}a_m.
$$

Conversely these two equations reconstruct a continuous zero-trace function from any finite-energy vector. Thus the energy space on the interval is isometric to the closed subspace $h^\perp\subset\ell^2$, with $b_m=\sqrt{d_m}\,a_m$ and $h_m=\mathbf1_{m\ {\rm odd}}\sqrt{w_m}$. The quadratic form is a norm since a constant with zero endpoints vanishes. The subspace is complete. It embeds continuously into $C[0,1]$. It is dense in $L^2(0,1)$ since test functions with compact interior support have rapidly decaying cosine coefficients.

Evaluation at $x$ on this subspace is represented by $P k_x$, where $P=I-h\otimes h/S_o$ and

$$
(k_x)_m=\sqrt{2w_m}\begin{cases}c_m(x)-1,&m\ {\rm even},\\c_m(x),&m\ {\rm odd}.\end{cases}
$$

Indeed $u(x)=\langle b,k_x\rangle$. Therefore (1) equals $\langle Pk_x,Pk_y\rangle$. Both $\|k_x\|^2\le8\sum w_m$ and norm continuity of $x\mapsto k_x$ follow from dominated convergence. Evaluations at either endpoint have zero projection. This proves continuity, symmetry, nonnegative definiteness and the boundary statements. Positive definiteness of an integral kernel as a quadratic form alone does not imply pointwise positivity; the calculation here uses only the former.

For finite $f(y)\,dy$, the Bochner vector $b_f=\int Pk_y f(y)\,dy$ belongs to $h^\perp$. Its representative is $u_f(x)=\int G(x,y)f(y)\,dy$; the isometry gives $Q(u_f,v)=\int f v$ for every energy test $v$. The same construction works for a finite measure using the bounded continuous feature vector. Taking the test to be the difference of two solutions proves uniqueness. If two continuous kernels have the stipulated property, then at each $x$ the continuous row difference integrates to zero against every continuous $f$. Testing against that row difference shows it vanishes identically. An arbitrary extension of (1) outside the closed square gives the same interval inverse provided the defining integrals exist wherever they are used; zero extension is a convenient choice. Equality on all of $\mathbb R^2$ is not determined by the interval problem.

The energy embedding into $L^2$ is compact: normalized energy sequences have tails bounded in coefficient $\ell^2$ by $d_{M+1}^{-1/2}$, and the missing constant coordinate is a bounded linear functional. Its dense positive closed form defines a positive self-adjoint operator with bounded compact inverse on $L^2$. The kernel constructed above realizes that inverse, with the energy formulation also valid for point masses.

## 2. Finite approximation

For $M\ge1$, cut both sums and $B,S_o$ at $M$, using the truncated denominator $S_{o,M}$. The resulting $G_M$ is the reproducing kernel on the exact nested subspaces of energy functions supported on modes $m\le M$ and satisfying both traces. The subspaces are dense in the energy space; a truncated odd tail constraint can be corrected in one fixed odd coefficient at energy cost tending to zero by absolute convergence. The kernel difference is positive semidefinite. Its even diagonal remainder is at most $8\sum_{m>M,\ \mathrm{even}} w_m$. The odd diagonal contribution is twice a weighted variance. The least-squares offset for the full variance can be tested with the truncated odd mean $B_M(x)/S_{o,M}\in[-1,1]$. Subtracting the truncated variance gives a remainder between 0 and $8\sum_{m>M,\ \mathrm{odd}}w_m$. Cauchy–Schwarz for the positive difference yields the uniform bound

$$
 |G(x,y)-G_M(x,y)|\le 8\sum_{m>M}(m\pi)^{-3/2}
 \le {16\over\pi^{3/2}\sqrt{M}}. \tag{2}
$$

In particular the pointwise Galerkin solution error is at most the right side of (2) times $\|f\|_{L^1}$. The energy error is at most its square root times $\|f\|_{L^1}$, since the omitted evaluation representer has squared norm equal to the diagonal remainder. Both statements also hold for measure loads with total variation in place of the $L^1$ norm.

The exponent in (2) is attained at the center. Here every odd cosine vanishes, and the even cosine differs from 1 precisely when $m=2\bmod 4$. Hence
$$
 G(1/2,1/2)-G_M(1/2,1/2)
 =8\sum_{m>M,\ m=2\bmod4}(\pi m)^{-3/2}
 \sim 4\pi^{-3/2}M^{-1/2}.
$$
This lower bound concerns the stated Fourier–Galerkin method.

An equivalent scalar formula uses $C(t)=\pi^{-3/2}\operatorname{Re}\operatorname{Li}_{3/2}(e^{i\pi t})$. Put $D(t)=2^{-3/2}C(2t)$, so $B=C-D$. Then

$$
G(x,y)=C(x-y)+C(x+y)-2D(x)-2D(y)+2D(0)-2B(x)B(y)/B(0). \tag{3}
$$

This representation also gives $1/2$-Hölder regularity in each variable: for $h\in(0,1]$, split $\sum m^{-3/2}\min(\pi m h,2)$ at $m\asymp1/h$. The two pieces are $O(\sqrt h)$. Bounds (2) and (3) apply up to the boundary.

Termwise integration in (1) gives the constant-forcing profile and its integral,
$$
 \int_0^1G(x,y)\,dy=2[D(0)-D(x)],\qquad
 \iint_{[0,1]^2}G(x,y)\,dx\,dy=2(2\pi)^{-3/2}\zeta(3/2).
$$
The second quantity is the continuum kernel integral appearing in the total-fluctuation comparison following Eq. (57) of the paper. The other term there involves the nonequilibrium temperature profile; microscopic total-energy variance is separate input.

![Green kernel on the closed square and two fixed-source sections](kernel-figure.png)

**Figure 1.** The left panel displays the continuum kernel at 97 equally spaced nodes in each coordinate. The right panel shows the response to point sources at $y=1/4$ and $y=1/2$. Values on this rational grid use the residue-class Hurwitz zeta evaluation of (3), so the figure has no cosine-tail truncation. The midpoint value is $0.857804703723\ldots$. [Figure source](figure.py)

## 3. A separate consequence for the fractional Green–Kubo sum

The preceding projection applies to the odd cosine sector with a general exponent. The target of this section is the equality posed in §4.3 of **arXiv:1808.10870v1**, Eqs. (51)–(52). All references here to equation numbers above 20 use that preprint version. The November author manuscript uses (52)–(53) for this identity. [Preprint v1](https://arxiv.org/html/1808.10870v1#S4.SS3) · [Version comparison](references.md)

**Theorem 2.** Use the paper's $\lambda_l=(\pi l)^2$, and write $I=\{1,3,5,\ldots\}$. For $\tfrac12<\beta<\tfrac32$, let

$$
 S=\sum_{l\in I}\lambda_l^{-\beta},\quad
 B=\sum_{l\in I}\lambda_l^{-1}=\tfrac18,\quad
 A=\sum_{l\in I}\lambda_l^{\beta-2}.
$$

The paper labels the normalized eigenfunctions with *odd cosine coefficients* by even integers $n=2,4,\ldots$. With the coefficients $\hat\chi^{(\beta)}_{nl}$ and eigenvalues $\mu_n^{(\beta)}$ of Eqs. (53)–(55), the identity is

$$
\sum_{n=2,4,\ldots}\frac{1}{\mu_n^{(\beta)}}
 \left(\sum_{l\in I}\hat\chi^{(\beta)}_{nl}\lambda_l^{\beta-1}\right)^2
 = A-\frac{B^2}{S}. \tag{4}
$$

Consequently the right side of Eq. (52) equals $8A-8(A-B^2/S)=1/(8S)$. Since $S=(2^{2\beta}-1)(2\pi)^{-2\beta}\zeta(2\beta)$, this is precisely Eq. (51). The factor eight multiplies both terms in Eq. (52). The identity holds for the full open interval of exponents posited in the paper.

### Identification with the published spectral sum

Consider $\ell^2(I)$ in the real orthonormal basis $\sqrt2\cos(l\pi x)$ and let $d_l=\lambda_l^\beta$. The two endpoint conditions on the reflection-odd sector are equivalent to $\sum_l a_l=0$. On this sector the energy space and its inner product are

$$
 V=\{a:\sum_l d_l|a_l|^2<\infty,\ \sum_l a_l=0\},\qquad Q(a,b)=\sum_l d_l a_l b_l .
$$

The endpoint sum converges absolutely and is energy-continuous because $S<\infty$. This makes $V$ a Hilbert space. It is dense in $\ell^2(I)$: correct the sum of any finitely supported vector by distributing its negative uniformly over $k$ new coordinates, changing its $\ell^2$ norm by at most the absolute sum divided by $\sqrt k$. Each such approximant has finite support and belongs to $V$. The inclusion $V\hookrightarrow\ell^2(I)$ is compact by the diagonal energy tail bound. It defines a positive self-adjoint operator $L$ with compact inverse and an orthonormal eigenbasis in $\ell^2(I)$.

An eigenpair satisfies $Q(a,v)=\mu\sum_l a_lv_l$ for $v\in V$. Testing with $e_i-e_j$ gives $(d_l-\mu)a_l=C$ independently of $l$. No pole $d_l$ can be an eigenvalue, because the same equality forces all but that one coordinate to vanish and the endpoint constraint then kills the remaining coordinate. Away from the poles the candidates are $a_l=C/(d_l-\mu)$; they have finite energy since $\sum_l 1/d_l<\infty$. The endpoint equation $\sum_l1/(d_l-\mu)=0$ has exactly one simple root between each pair of consecutive poles. The sum is strictly increasing there, with opposing infinite limits, and has no root below the lowest pole. At each root the weak eigenrelation follows from the vanishing coefficient sum of every test. Normalization fixes $C=\pm(\sum_l(d_l-\mu)^{-2})^{-1/2}$. These are precisely Eqs. (53)–(55), with the harmless choice of sign canceled in (4). The compact spectral theorem excludes any unaccounted part of the odd sector. Possible coincidences with eigenvalues of the opposite-parity sector do not affect the parity-labeled sum.

### The singular forcing and its rigorously convergent expansion

Define $\ell(a)=\sum_l t_l a_l$ with $t_l=\lambda_l^{\beta-1}$. Then $\sum t_l^2/d_l=A<\infty$, hence the pairing converges absolutely for every $a\in V$ and $\ell\in V^*$. In general $t\notin\ell^2$ when $\beta\ge3/4$. Representing it throughout this range as an $L^2$ function would leave a gap. Finitely supported truncations of the load converge in $V^*$ because their squared tail norm is bounded by the tail of $A$.

The energy coordinates $b_l=\sqrt{d_l}a_l$ identify $V$ with the orthogonal complement of $h_l=d_l^{-1/2}$. The load vector is $g_l=t_l/\sqrt{d_l}$ with $\|g\|^2=A$, $\langle g,h\rangle=B$, $\|h\|^2=S$. Orthogonal projection gives $\|\ell\|_{V^*}^2=A-B^2/S$. On the other hand, if $\psi_n$ is the $L^2$-normalized eigenfunction, then $\psi_n/\sqrt{\mu_n}$ is an orthonormal basis in the energy norm, by spectral representation of the positive closed form. Parseval in $V^*$ yields precisely the left side of (4). Each inner series is absolutely convergent and the squared outer series is summable. This argument does not interchange an unevaluated triple infinite series by formal cancellation.

At $\beta=1/2$, the trace vector has infinite squared norm $S$; at $\beta=3/2$, the squared load norm $A$ diverges. The proof establishes the stated open interval and makes no assertion by continuation at its endpoints.

### Finite cutoffs and a condition-preserving comparison

For $J\ge1$, restrict $I$ to its first $J$ elements. There are $J-1$ eigenvalues of the hyperplane in $\mathbb R^J$. With the corresponding partial sums $A_J,B_J,S_J$, the finite identity (4) is exact with $A_J-B_J^2/S_J$. Its Green–Kubo value is $8B_J^2/S_J$. In terms of $M=2J-1$,

$$
\left|\frac{8B_J^2}{S_J}-\frac{8B^2}{S}\right|
\le \frac{16B}{S_J\pi^2M}
     +\frac{8B^2}{SS_J\,\pi^{2\beta}(2\beta-1)M^{2\beta-1}} .
$$

Indeed the first numerator difference is bounded by $2B(B-B_J)$, and integral tests on the full integer tail give $B-B_J\le1/(\pi^2M)$ and $S-S_J\le\pi^{-2\beta}M^{1-2\beta}/(2\beta-1)$. The finite spectral approach can converge very slowly close to $\beta=1/2$. At the opposite endpoint $8A$ and its spectral correction are individually large. The quotient $1/(8S)$ avoids this cancellation.

## 4. What this establishes for PC-631

Theorem 1 supplies the existence of the weak inverse kernel used in the conjecture and identifies its value uniquely on the closed square. Its kernel integral is $0.331738418626\ldots$. The paper's eigenfunction representation, the special case $\beta=1$ in the Green–Kubo sum and the numerical evidence for that sum all predate this supplement. Theorem 2 gives an analytic evaluation across the stated interval, including the exponents where the load is continuous only in the energy dual. At $\beta=3/4$ its dimensionless value is $0.412160704014317\ldots$. [Kundu et al., §§3–4](https://arxiv.org/html/1808.10870v1#S4)

The earlier PC-631 submission compares bath-temperature pairs and reduces the microscopic limit to one unequal-temperature pair at each fixed choice of mechanical parameters. Relating the finite-chain stationary covariances for such a reference pair to this kernel, proving convergence, and determining the prefactor remain open. The conjecture for those covariances is Eq. (57) in the cited v1, separately from the equilibrium identity of Theorem 2. [Previous submission, fixed revision](https://github.com/gawakkyu0603-bit/physics/tree/80390e3c441637c88a716990f8ed46ada617dbcc/OpenRSI-Physics/physics-commons-pc631) · [v1, §4.4](https://arxiv.org/html/1808.10870v1#S4.SS4)

Source comparisons, code versions and numerical checks are provided alongside this manuscript. [References](references.md) · [Verification](verification.md)

**Acknowledgment and license.** OpenAI Codex assisted with research, derivations, drafting, the programs and internal independent checks. Text, numerical output and figures are available under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). The Python sources use the [Apache License 2.0](LICENSE-APACHE-2.0.txt).
