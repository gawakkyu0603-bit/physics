# Two-flavor neutrino tomography for BV profiles at all but countably many slopes

**Yohtaro Soga** (Independent researcher)

**Partial result for [Physics Commons PC-90964](https://openrsi.foundation/openrsi-physics/commons/p/PC-090964/).** Fix **any** real profile $V_0$ of bounded variation. For all but at most countably many admissible $s$, the flavor-transition spectrum of $V_0(x)+sx$ determines that profile up to reversal against every admissible BV competitor. Both profiles may have infinitely many jumps and singular continuous variation. At a specified slope we give a separate arithmetic sufficient condition. In particular, unequal endpoints suffice if there are finitely many jumps and all are at irrational positions, regardless of their sizes or rational relations within the problem class.

The proof builds on survival-amplitude recovery [2] and endpoint recovery [3]. Local agreement at the endpoints forces an interval of missing frequencies in the difference of two sequences describing complex transition zeros. For variable slope we use this gap to exclude accumulating sign ambiguities through a strictly monotone derivative. At a fixed slope we instead use continuous Fourier multipliers to reduce the ambiguity to periodic signs.

## 1. Statements

For the Pauli matrices $X,Z$, set $c=-3/5$, $d=4/5$, $M=cZ+dX$. For real $Y$ write

$$
 i\partial_x U_Y=(tM+Y(x)Z)U_Y,\quad U_Y(0,t)=I,\quad
 a_Y(t)=(U_Y(1,t))_{11},\quad b_Y(t)=(U_Y(1,t))_{21}.
$$

Use the class $\mathcal V$ of real BV functions on $(0,1)$ with $1\le Y\le2$ a.e. and $|DY|(0,1)\le1$, identifying functions equal a.e. Write $Y^R(x)=Y(1-x)$ and $P_Y=|b_Y|^2$ on the real axis. Endpoint values are inward limits. For the profile $V$ under test let

$$
 D=V(0)-V(1),\quad A_V(x)=\int_0^x V(u)\,du,\quad
 C=A_V(1),\quad \phi_V(x)=2c(A_V(x)-xC).
$$

At any interior jump $x$ write $j_V(x)=V(x+)-V(x-)$. Denote the jump set by $J_V$. Define a real sequence using only the **rational** jump positions,

$$
 R(n)=D+\sum_{x\in J_V\cap\mathbb Q} j_V(x)
              \cos(2\pi nx+\phi_V(x)),\qquad n\in\mathbb Z.             \tag{1}
$$

**Theorem 1.** Suppose $V\in\mathcal V$ and $J_V$ is finite. Let $q$ be any common positive denominator of the rational jump positions, taking $q=1$ if there are none. Assume

$$
 \sum_{r=0}^{q-1} k_r R(r)\ne0
 \quad\text{for every } (k_0,\ldots,k_{q-1})\in
      \mathbb Z_{\ge0}^{\,q}\setminus\{0\}.                              \tag{2}
$$

Then for $W\in\mathcal V$, $P_W=P_V$ on $[1,2]$ implies $W=V$ or $W=V^R$ a.e. There is no restriction on $J_W$.

Taking all $k_r=1$ shows $D\ne0$. A simple sufficient condition is

$$
               \sum_{x\in J_V\cap\mathbb Q}|j_V(x)|<|D|.               \tag{3}
$$

Indeed all $R(r)$ then have the same strict sign. Condition (2) also allows signs of both kinds, as in Section 8.

**Theorem 2 (generic linear perturbation).** Fix any real BV function $V_0$. Put $V_s(x)=V_0(x)+sx$ and let $A=\{s\in\mathbb R:V_s\in\mathcal V\}$. There exists an at most countable set $B\subseteq A$ such that for every $s\in A\setminus B$, every $W\in\mathcal V$ with $P_W=P_{V_s}$ on $[1,2]$ equals $V_s$ or $V_s^R$ a.e.

This is a statement on each line of profiles obtained by varying the slope. It is informative whenever the admissible slopes contain an interval of positive length. It does not by itself decide uniqueness at a prescribed slope. Its proof in Section 6 uses neither (2) nor the extra hypotheses of Theorem 3.

We also extend the fixed-profile criterion of Theorem 1. Write $E_V$ for the rational vector space spanned by $1$ and the members of $J_V$ inside $\mathbb R$. We use the following two hypotheses.

* There is a $\mathbb Q$-linear map $L:E_V\to\mathbb R$ with kernel $\mathbb Q$ and some $\rho>0$ such that
  $$
                 \sum_{x\in J_V}|j_V(x)|e^{\rho|L(x)|}<\infty.         \tag{4}
  $$
* The sequence (1) satisfies $\inf_n|R(n)|>0$. For every nonempty periodic subset $B\subseteq\mathbb Z$,
  $$
       \lim_{N\to\infty}\frac1N\sum_{n=1}^N {\bf1}_B(n) R(n)\ne0.      \tag{5}
  $$
  A periodic set is a union of residue classes for some positive integer. These means exist by absolute summability and the geometric sum.

**Theorem 3.** For $V\in\mathcal V$ satisfying (4) and the two requirements on $R$ just stated, the conclusion of Theorem 1 holds.

For finite $J_V$, project along the basis vector $1$ in a rational basis containing $1$. This gives (4). For a $q$-periodic $R$, (2) implies the lower bound and (5) by counting members of $B$ in each residue class over a common period. Thus Theorem 3 implies Theorem 1. Condition (3) implies the requirements on $R$ even for infinitely many rational jumps. If $1$ and all the irrational jump positions are rationally independent, one can take $L(1)=0$ and $L(x)=x$ at those positions. Then (4) follows from BV even for infinitely many such jumps. For general infinite jump sets the exponential moment in (4) is an additional hypothesis.

## 2. Inputs from the inverse problem

The finite-stack theorem [1] treats two profiles each built from finitely many constant layers. Qian [2] treats symmetric matter and the case of at most one nonreal transition zero. Zhang and Cui [3] give uniqueness for unequal endpoints under either a bound on the sum over **all** jumps or nonvanishing of the cumulative asymmetry $\int_0^u(V-V^R)$ throughout $0<u<1$. They also give uniqueness among analytic profiles. Section 8 separates our hypotheses from these sufficient conditions.

We use two prior results in exactly the class of this problem.

1. By [2, Sections 1–3], the means coincide and $a_V=a_W$ as entire functions.
2. By [3, Theorem 1, first assertion], if $D\ne0$, after possibly reversing $W$ there is $0<\ell<1/2$ such that $V=W$ a.e. on $(0,\ell)\cup(1-\ell,1)$. This local assertion uses neither additional global criterion of that theorem.

These are explicit dependencies on the cited proofs. We recall the other spectral steps of [2, 3] below to specify precisely what must be proved about the zeros. The new sign argument is in Sections 3–6.

For the common reduction assume equality of the spectra and $D\ne0$. For Theorem 3 this follows by (5) with $B=\mathbb Z$, since the mean of $R$ is $D$. In Theorem 2 the contrast is $D_0-s$, so only one slope needs exclusion for this step. Orient $W$ by input 2. Transposition of the ordered propagator gives $U_{Y^R}(1,t)=U_Y(1,t)^T$. On the real line the propagator is in $SU(2)$, hence reversal preserves $P$ and $a$. With $h^\#(t)=\overline{h(\bar t)}$, the ordered series and analytic continuation give

$$
 U_Y(1,t)=\begin{pmatrix}a_Y&-b_Y^\#\\ b_Y&a_Y^\#\end{pmatrix},
 \qquad b_Vb_V^\#=b_Wb_W^\#.                                        \tag{6}
$$

For $Y=V,W$ define $A_Y,\phi_Y,j_Y,J_Y$ as for $V$, with the common mean $C$. At large positive and negative integers put $t_n=n\pi-cC$. In the disk of radius $1/4$ about $t_n$, $b_Y$ has one simple zero $z_n(Y)$ and [3, formula (9)] gives

$$
 \begin{aligned}
 z_n(Y)&=t_n+O(1/|n|),\\
 S_n(Y):=-2t_n\operatorname{Im}z_n(Y)
   &=D+\operatorname{Re}\int_{(0,1)}
        e^{2\pi i n x+i\phi_Y(x)}\,dY(x)+O(1/|n|).                     \tag{7}
 \end{aligned}
$$

Here $dY$ is the interior derivative measure. To check the normalization, use

$$
 O=\frac{1}{\sqrt5}\begin{pmatrix}1&2\\2&-1\end{pmatrix},\qquad
 O U_Y(x,t) O=e^{-i\theta Z}J(x,t),\qquad \theta=tx+cA_Y(x).
$$

The matrix $O$ interchanges $Z$ and $M$ under conjugation. The equation for $J$ has zero diagonal coefficient and off-diagonal coefficients $-idY e^{\pm2i\theta}$ (upper sign in entry 12). On $|\operatorname{Im}t|\le2$ their primitives are uniformly $O(1/|t|)$ by BV integration by parts. Since $J,J'$ are bounded there, integration against $J$ gives $J-I=O(1/|t|)$. Now $J'_{22}=O(1/|t|)$, and integrating against $J_{22}-1$ gives

$$
 J_{12}(1,t)=-id\int_0^1 Y(x)e^{2i\theta(x,t)}\,dx+O(|t|^{-2}).
$$

Rotating back yields $b_Y(t)=-id\sin(t+cC)+O(1/|t|)$, also with first derivative error $O(1/|t|)$ on a smaller strip by Cauchy's formula. Rouché's theorem and the simple sine zeros give the count and location above. For real $t_n$, the real part of the rotated 12 entry equals $\operatorname{Re}b_Y(t_n)$ by (6) and $O$. Hence

$$
 \operatorname{Re} b_Y(t_n)=(-1)^n d\operatorname{Im}
        \int_0^1Y(x)e^{2i\theta(x,t_n)}\,dx+O(|n|^{-2}).
$$

Multiplying this last integral by $2it_n$ gives $-D-\int e^{2i\theta}\,dY-2ic\int_0^1Y^2e^{2i\theta}\,dx$, with the last integral $O(1/|n|)$ by BV. Comparison with $b_Y(t_n)=id(-1)^n(z_n(Y)-t_n)+O(|n|^{-2})$ proves (7).

By (6), $z_n(W)$ equals $z_n(V)$ or its conjugate. In particular $S_n(W)^2=S_n(V)^2$. Call $n$ a flip only if the two zeros actually differ.

## 3. Exact identities for the jump terms

Write $M_\pm u=\lim_{N\to\infty}N^{-1}\sum_{n=1}^N u_{\pm n}$ when it exists, and use upper limits for upper densities. Finitely many unspecified indices do not affect these means. Put

$$
 F_n=D+\sum_{x\in J_V} j_V(x)\cos(2\pi nx+\phi_V(x)),\qquad
 G_n=D+\sum_{x\in J_W} j_W(x)\cos(2\pi nx+\phi_W(x)).
$$

These are absolutely convergent Fourier series on $\mathbb Z$, with frequencies in $\mathbb R/\mathbb Z$. From (7),

$$
        M_\pm |S(V)-F|=M_\pm |S(W)-G|=0.                              \tag{8}
$$

Indeed, multiply the nonatomic part of $dY$ by $e^{i\phi_Y}$ to obtain a nonatomic finite complex measure $\mu$. Average the squared modulus of $\int e^{2\pi i n x}\,d\mu(x)$. The resulting geometric average in $x-y$ tends to zero off the diagonal and has modulus at most one. The diagonal has zero product variation measure. Dominated convergence followed by Cauchy–Schwarz proves (8), including singular continuous derivatives.

All sequences involved are bounded. Thus $M_+|F^2-G^2|=0$. In any absolutely summable Fourier series $\sum_a h_a e^{2\pi i na}$ with equal frequencies collected modulo one, the coefficient $h_b$ is extracted by $M_+$ after multiplication by $e^{-2\pi i nb}$. Every coefficient of $F^2-G^2$ therefore vanishes. Also, every coefficient of $F-G$ at distance less than $\ell$ from zero on the circle vanishes. Indeed the jumps coincide near both ends, the left primitives agree there by local equality and the common mean, and the constant terms coincide. Both $x$ and $-x$ in each cosine are included in this observation.

For now let $L$ be any rational-linear map on the rational span of $E_V$ and $J_W$ with $L(1)=0$. It is well defined on the frequencies modulo one. For real $u$ multiply each Fourier coefficient with frequency $a$ by $e^{iuL(a)}$. Denote the resulting sequences by $F_n(u),G_n(u)$, so $F_n(0)=F_n$ and similarly for $G$. For example,

$$
 F_n(u)=D+\sum_{x\in J_V}j_V(x)
               \cos(2\pi nx+\phi_V(x)+uL(x)).
$$

They are real and continuous for real $u$. The multipliers respect products because $L$ is additive, and all double sums converge absolutely there. Consequently

$$
 F_n(u)^2=G_n(u)^2,\qquad
 \sum_{n\in\mathbb Z}\widehat\psi(n)(F_n(u)-G_n(u))=0                   \tag{9}
$$

for every real $u$ and smooth periodic $\psi$ supported in the open arc $I=\{a:\operatorname{dist}(a,\mathbb Z)<\ell\}$. We use $\widehat\psi(n)=\int_0^1\psi(a)e^{-2\pi i na}\,da$. The second identity follows by summing the Fourier series of $\psi$ at the frequencies of $F-G$. We say that a bounded sequence $h$ has a gap on $I$ when $\sum_n\widehat\psi(n)h_n=0$ for every such test function. In particular $F-G$ has this gap.

Up to this point the only profile assumption beyond the problem class was $D\ne0$. The proof of Theorem 2 resumes in Section 6 using the lemma of Section 4. For the fixed-profile theorem, we now impose the hypotheses of Theorem 3 through the end of Section 5.

Extend the map $L$ from (4) to the rational span of $E_V$ and $J_W$ with kernel still $\mathbb Q$. To do so, extend a basis and assign to each new vector a real value outside the rational span of the image chosen so far. Each such span is countable. The exponential moment (4) makes the $F_n(u)$ holomorphic on $|\operatorname{Im}u|<\rho$ with uniform bounds on narrower strips. No such assumption is made on $G_n(u)$.

### Small values have vanishing limiting density

For any fixed real $u$, on each tail,

$$
     \lim_{\delta\downarrow0}\ \limsup_{N\to\infty}
       \frac1N\#\{1\le n\le N: |F_{\pm n}(u)|\le\delta\}=0.             \tag{10}
$$

First, the mean in $u$ over $[0,T]$ tends as $T\to\infty$ to $R(n)$, by absolute convergence and $\ker L=\mathbb Q$. Thus no $F_n(\cdot)$ vanishes identically. The same nonvanishing holds for every subsequential limit of the functions in the following sense. From any integer sequence extract a subsequence along which each phase $e^{2\pi i nx}$ for $x\in J_V$ converges, by diagonal extraction. The resulting series converges locally uniformly in the strip by (4). On the real line convergence of the functions to this limit is uniform, by summability and convergence of each phase. The limiting series has mean in $u$ equal to the limit of $R(n)$ on that subsequence, whose modulus is bounded below. Its zeros on $[0,1]$ have Lebesgue measure zero by analyticity.

Take a continuous $p_\delta:\mathbb R\to[0,1]$ equal to one on $[-\delta,\delta]$ and zero outside $[-2\delta,2\delta]$. It follows that

$$
                 \sup_n \int_0^1 p_\delta(F_n(v))\,dv\longrightarrow0.
$$

Otherwise a sequence $\delta\downarrow0$ and offending indices admit the preceding extraction, contradicting dominated convergence away from the zeros of the limit. For each fixed $\delta$, $M_\pm p_\delta(F(u))$ exists and is independent of $u$. For polynomials in place of $p_\delta$ this follows by extraction of the constant coefficient, unchanged by the multipliers. Approximate uniformly on the common bounded real range to get the assertion for $p_\delta$. Average this constant mean over $0\le u\le1$ and interchange the bounded Cesàro limits and integration by dominated convergence. The result is bounded by the displayed supremum. This proves (10).

## 4. A frequency gap prevents changes of sign along the parameter

We first give the elementary sampling argument needed here.

**Lemma.** Suppose $(h_n)_{n\in\mathbb Z}$ is bounded and nonzero only on a set of density zero on both tails. If $\sum_n\widehat\psi(n)h_n=0$ for every smooth periodic $\psi$ supported in $I$, then every $h_n=0$.

*Proof.* Choose a smooth cutoff $\chi$ supported in $[\eta,1-\eta]\subset(0,1)$, equal to one outside a smaller arc around zero whose closure is contained in $I$. Use its periodic extension when testing. Put

$$
 H(z)=e^{-\pi i z}\sum_{n\in\mathbb Z}h_n
                \int_0^1\chi(a)e^{2\pi i(z-n)a}\,da .
$$

The integral with the prefactor is bounded by $C_1 e^{\pi(1-2\eta)|\operatorname{Im}z|}/(1+|z-n|^2)$ by the direct bound and two integrations by parts. Thus $H$ is entire with $|H(z)|\le C_2 e^{\pi(1-2\eta)|\operatorname{Im}z|}$. Testing with $(1-\chi)e^{2\pi i ma}$ shows $H(m)=(-1)^m h_m$ for every integer $m$.

If $H$ is nonzero it has at least $2r-o(r)$ zeros in $|z|\le r$. Divide out any zero at the origin. Jensen's formula bounds the integrated counting function $\int_0^r N_H(v)\,dv/v$ of the remaining zeros by $2(1-2\eta)r+O(1)$, since the circular mean of $|\sin|$ is $2/\pi$. The lower bound gives at least $2r-o(r)$ after integration, a contradiction. $\square$

Fix an index $n$. By (9), away from the isolated real zeros of $F_n(u)$ the quotient $G_n(u)/F_n(u)$ is locally constant with values $\pm1$. A switch means different values on the two sides of a zero. If any switch occurs, choose one of **least order** $r\ge1$ of vanishing of $F_n$ among all switches over all indices. Denote its parameter by $u_0$.

For each $n$, $G_n$ is $C^{r-1}$ on the real line. Indeed at a switch the two analytic pieces $\pm F_n$ match through order $r-1$, and at other zeros they use the same sign. On each piece the $r$-th derivative is bounded by the common Cauchy estimate on $F_n$. There are only finitely many zeros on each compact interval for each fixed $n$, so summing the estimates across the pieces shows that the derivative of order $r-1$ is Lipschitz in $u$ with a constant independent of $n$. Lower derivatives have uniform bounds as well. In particular, at every point the one-sided derivatives of order $r$ exist and are uniformly bounded.

Differentiate the second identity of (9) through order $r-1$, then take the difference between the right and left derivatives at $u_0$. These operations pass through the sum by the bounds just proved and $\sum_n|\widehat\psi(n)|<\infty$. The smooth terms from $F_n$ cancel. Thus

$$
 h_n=G_n^{(r)}(u_0+)-G_n^{(r)}(u_0-)
 \quad\text{satisfies}\quad \sum_n \widehat\psi(n)h_n=0 .
$$

The sequence can be nonzero only where $F_n(u_0)=0$, a set of density zero by (10). The lemma forces every $h_n$ to vanish, whereas the chosen switch gives a nonzero jump equal up to sign to $2F_n^{(r)}(u_0)$. This contradiction proves the existence of signs $\epsilon_n$ independent of $u$ such that

$$
                       G_n(u)=\epsilon_n F_n(u)\quad (u\in\mathbb R).   \tag{11}
$$

## 5. The rational terms determine the remaining signs

Mean integration of (11) in $u$ over $[0,T]$, followed by $T\to\infty$, gives $R_W(n)=\epsilon_n R(n)$, where $R_W$ is (1) for the oriented competitor. Absolute summability suffices on both sides. Both of these rational-frequency series are uniform limits of periodic sequences, by truncation and common denominators.

Put $\gamma=\inf_n|R(n)|>0$. Approximate each of $R$ and $R_W$ uniformly within $\gamma/2$ by a real periodic sequence. Since $|R_W(n)|=|R(n)|$, the approximants preserve the respective signs everywhere. Their sign product equals $\epsilon_n$, proving that $(\epsilon_n)$ is periodic, even if $W$ has infinitely many jumps. Both $R$ and $R_W$ have mean $D$. Thus for the periodic set $B=\{n:\epsilon_n=-1\}$,

$$
                    2M_+({\bf1}_B R)=M_+(R-R_W)=0 .
$$

Condition (5) forces $B$ to be empty. At $u=0$ this gives $F_n=G_n$ for all integers.

By (8), $M_\pm |S(V)-S(W)|=0$. On a genuine flip this absolute difference is $2|S_n(V)|$. For fixed $\delta>0$, the flips with $|F_n|>\delta$ have density zero, since either $|S_n(V)-F_n|\ge\delta/2$ or $|S_n(V)-S_n(W)|>\delta$. The remaining upper density goes to zero by (10) at $u=0$. Hence flips have density zero in both directions. This last deduction only needs (8), $F=G$ and the small-value bound at $u=0$. Section 7 finishes the proof from the flip density.

## 6. Generic slopes for arbitrary BV profiles

We prove Theorem 2 independently of conditions (2)–(5). Assume at least one slope is admissible, so $\sum_x|j_{V_0}(x)|\le1$ since the jump sizes are independent of the slope. Write $F_s(n)$ for the untwisted sequence of Section 3 for $V_s$. With $D_0=V_0(0)-V_0(1)$, $j_x=j_{V_0}(x)$ and $\phi_0=\phi_{V_0}$,

$$
 F_s(n)=D_0-s+\sum_x j_x
     \cos\big(2\pi nx+\phi_0(x)+cs(x^2-x)\big).
$$

The sum runs over all jumps. This formula makes sense for any real slope. Since $x(1-x)\le1/4$, termwise differentiation justified by absolute summability gives

$$
       -23/20\ \le\ \partial_s F_s(n)\ \le\ -17/20                      \tag{12}
$$

uniformly in $n$ and $s$.

### Countably many possible large zero sets

Take $p_\delta(v)=\max(0,\min(1,2-|v|/\delta))$. The averages

$$
           \frac1N\sum_{n=1}^N p_\delta(F_s(m+n))
$$

converge as $N\to\infty$ uniformly in the integer starting point $m$, to a common value $a_\delta(s)$. Indeed, approximate the outer function by polynomials on the bounded range for fixed $s$, then approximate each polynomial of the sequence uniformly by a finite Fourier series. For each of its nonconstant frequencies the geometric average tends to zero uniformly in $m$.

Let $a(s)=\lim_{\delta\downarrow0}a_\delta(s)$, which exists by monotonicity. For any finite list of at least two distinct slopes $s_i$ choose $\delta$ so small that $4\delta$ is less than $17/20$ times the minimum pairwise distance. By (12), at each $n$ at most one of the quantities $p_\delta(F_{s_i}(n))$ is positive. Taking means gives $\sum_i a(s_i)\le1$. Hence $a(s)>0$ for at most countably many slopes, by considering the sets where $a(s)\ge1/k$ for positive integers $k$.

Discard those slopes and $s=D_0$. For every remaining admissible slope we have the conclusion of (10) at $u=0$ for $F_s$, even uniformly over starting indices. By Sections 3, 5 and 7 it suffices to show that, outside a further countable set of slopes, every oriented competitor has $G=F_s$.

### A uniform estimate from the gap

Fix such a remaining slope $s$ and any open arc $I$ about zero of the form in (9). There are $\delta>0$ and $K<\infty$ such that every bounded sequence $h$ with a gap on $I$ satisfies

$$
       \|h\|_\infty\ \le\ K\sup_{\{n:\,|F_s(n)|>\delta\}} |h_n| .       \tag{13}
$$

Otherwise choose $h^{(k)}$ with norm one, gap on $I$, and $|h^{(k)}_n|\le1/k$ wherever $|F_s(n)|>1/k$. Choose integers $m_k$ with $|h^{(k)}_{m_k}|>1/2$. Pass to a subsequence for which $h^{(k)}_{m_k+n}$ converges at every integer $n$, obtaining a bounded sequence $h^*$ with $|h^*_0|\ge1/2$. Translation preserves the gap by modulation of the test, and bounded pointwise limits preserve it by absolute summability of the test coefficients.

For each $n$ where $h^*_n\ne0$, necessarily $|F_s(m_k+n)|\le1/k$ eventually. For each $\eta>0$ and each finite integer interval, the fraction of the support of $h^*$ in that interval is thus at most the lower limit of the corresponding averages of $p_\eta(F_s(m_k+n))$ over $n$ there. By uniformity in the starting point, the upper densities on either tail are bounded by $a_\eta(s)$. Letting $\eta$ tend to zero gives density zero. This contradicts the lemma of Section 4, proving (13).

### Excluding accumulation of competing signs

The sequences $G$ for **all** slopes and oriented competitors lie in a common separable space in the supremum norm. Indeed let $E$ be the rational span of $1$ and the jump positions of $V_0$, a countable set independent of slope. For any given competitor choose in (9) a rational-linear $L$ with kernel $E$ on the enlarged span including $J_W$. Such a map exists by assigning rationally independent real values to a complementary basis. Now $F_s$ is unchanged by the multipliers. For every $n$, $G_n(u)$ is continuous and its square is constant, so it too is constant in $u$. Fourier coefficient extraction in $n$ shows that every nonzero coefficient of $G$ must have frequency in $E$ modulo one, since $e^{iuL(x)}$ must equal one for all $u$. Finite sums with these frequencies and rational real and imaginary coefficients give a countable approximating set.

Suppose uncountably many remaining slopes admit an oriented competitor with $G\ne F_s$. Choose one such sequence per slope. By restricting to an uncountable subset we can use a common gap $I$ for $H_s=F_s-G$, since each gap contains one with radius $1/k$ for some integer $k\ge3$. The pairs $(s,G)$ lie in a separable metric space. An uncountable subset has a nonisolated point in that subset, since a countable base can isolate only countably many of its points. Hence for one selected pair $(s,G)$ there are other selected pairs $(s_j,G_j)$ with $s_j\to s$, $s_j\ne s$ and $\|G_j-G\|_\infty\to0$.

Apply (13) at $s$ to the sequences

$$
 h^{(j)}=\frac{(F_{s_j}-G_j)-(F_s-G)}{s_j-s}.
$$

On $|F_s(n)|>\delta$, the signs of $F_{s_j}(n)$ and $G_j(n)$ agree with those of $F_s(n)$ and $G(n)$ respectively for all sufficiently large $j$, uniformly by (12) and norm convergence. Because $G^2=F_s^2$ and $G_j^2=F_{s_j}^2$, the quotient $G_j(n)/F_{s_j}(n)$ there equals $G(n)/F_s(n)\in\{-1,1\}$. Thus the restricted difference quotients have modulus at most $2(23/20)$. The full difference quotients $h^{(j)}$ have the common gap on $I$ by linearity, so (13) bounds their full norms. Take a pointwise convergent subsequence with limit $h$, still having the gap.

At every fixed $n$ with $F_s(n)\ne0$ the same sign agreement holds eventually, giving

$$
             h_n=(1-G(n)/F_s(n))\,\partial_s F_s(n)\le0.
$$

At indices with $F_s(n)=0$ we also have $G(n)=0$. There $h^{(j)}_n$ is either zero or $2(F_{s_j}(n)-F_s(n))/(s_j-s)$, hence again nonpositive by (12). Moreover $h_m<0$ at some $m$ because $F_s\ne G$.

Such a sequence cannot have a gap about zero. Choose a smooth periodic bump $\beta$ of nonzero integral with support sufficiently near zero, set $\widetilde\beta(x)=\overline{\beta(-x)}$, and use the test $\psi(x)=e^{2\pi i mx}(\beta*\widetilde\beta)(x)$ with circle convolution. Its support lies in $I$ and $\widehat\psi(n)=|\widehat\beta(n-m)|^2\ge0$, strictly positive at $m$. The sum in the gap identity is strictly negative, a contradiction. This proves that the additional exceptional slopes are at most countable. For the other slopes, $F_s=G$ and the small-value bound give zero flip density as at the end of Section 5.

## 7. Returning from the zeros to the profile

We give the completion using the type bound of [3, equation (8)] and the transfer argument of [2, Section 5]. Set $f=b_V-b_W$. Endpoint agreement implies

$$
                   |f(t)|\le K e^{(1-2\ell)|\operatorname{Im}t|}.       \tag{14}
$$

For details, at $t=iy$, $y>0$, follow a solution ending in the second coordinate direction in the original basis. The ratio $r$ of its first to second entry in the $O$ basis satisfies

$$
 r'=2yr-2icYr-idY(1-r^2),\qquad r(1)=-2.
$$

For large $y$ the backward integral equation is a contraction on $\|r\|_\infty\le3$. Its terminal term has modulus at most $2$, and the integral has kernel of modulus $e^{-2y(v-x)}$ for $v\ge x$, multiplying $idY(v)(1-r(v)^2)$. The second component reconstructed by its scalar linear equation never vanishes. In particular $r(0)=O(1/y)$. Rotating back gives the initial ratio

$$
              m_Y=-\frac{(U_Y)_{12}(1,iy)}{a_Y(iy)}
                        =\frac{r(0)+2}{2r(0)-1}.
$$

On $[0,\ell]$ the difference of the two Riccati solutions obeys a scalar homogeneous equation with coefficient $2y+O(1)$, so $|m_V-m_W|=O(e^{-2\ell y})$. The same holds after reversing both profiles. The propagator norm is bounded by $e^{x|\operatorname{Im}t|}$ since the Hermitian part of the evolution generator is $(\operatorname{Im}t)M$. The common denominator, (6), and transposition therefore bound $|f(iy)|+|f(-iy)|$ by $O(e^{(1-2\ell)y})$. On the real line $f$ is bounded. Phragmén–Lindelöf in each upper quadrant for $f(t)e^{i(1-2\ell)t}$, and in the lower quadrants with the opposite sign, proves (14). The order is at most one, below the quadrant threshold two.

Every unflipped large index gives a common zero of the two transition amplitudes. Their disjoint disks and the density result give at least $2r/\pi-o(r)$ zeros of $f$ in $|t|\le r$. If $f$ were nonzero, Jensen's formula as in Section 4 would bound its integrated counting function after removal of a possible zero at zero by $2(1-2\ell)r/\pi+O(1)$. This contradicts the integrated lower bound, so $f=0$.

For completeness, equality of $a,b$ determines the profile as follows. Write $H_Y=O U_Y O$ and $T=cZ+dX=OZO$. Variation of $H_W^* H_V$ for real $t$, using its equality to $I$ at both endpoints, gives

$$
 0=\int_0^1 (V-W)(x)[H_W(x,t)^* T H_V(x,t)]_{12}\,dx .
$$

The diagonal propagator $e^{-i(tx+cA_Y(x))Z}$ differs from $H_Y(x,t)$ by a Fourier integral with a uniformly bounded density on $[-x,x]$. Indeed expand in the off-diagonal term $dYX$. For $k\ge1$ transitions the signed travel length is in $[-x,x]$ and has derivative $\pm2$ in the last ordered position. Changing that variable to the length bounds each entry's density by $(2d)^k x^{k-1}/(2(k-1)!)$, summable uniformly. Multiplication of the two representations therefore writes the bracket as

$$
 d\,e^{2itx+ic(A_W(x)+A_V(x))}
       +\int_{-2x}^{2x} Q(x,v)e^{itv}\,dv
$$

with bounded $Q$ by translation and convolution. Fourier uniqueness on $0<v<2$ yields

$$
       \tfrac d2 |V-W|(v/2)
             \le \|Q\|_\infty\int_{v/2}^1 |V-W|(x)\,dx
$$

a.e. Backward Grönwall gives equality a.e. This proves Theorems 2 and 3 for the oriented pair and hence all the stated conclusions up to reversal.

## 8. Examples and limitations

**A large irrationally positioned jump.** Let

$$
       V(x)=\tfrac32-\tfrac3{10}x+\tfrac14{\bf1}_{\{x>\sqrt2/4\}}.
$$

This profile lies in $[1,2]$, has variation $11/20$ and contrast $D=1/20$. Its only jump has size $1/4>D$, and for $0<u<\sqrt2/4$ the cumulative asymmetry is $Du-3u^2/10$, zero at $u=1/6$. Nevertheless (1) is identically $1/20$. The full jump series $F_n$ has both signs on positive-density sets by irrational rotation, so a uniform leading sign cannot explain this case.

**A large rationally positioned jump with alternating signs.** Take $D=\sqrt2/40$, $J=1/4$, and put

$$
 g(v)=D(1-v)^2+2(J-D)v(1-v)-Jv^2,\qquad
 V(x)=\begin{cases}
  3/2+g(2x)/2,&0<x<1/2,\\
  3/2-g(2-2x)/2,&1/2<x<1 .
 \end{cases}
$$

The three Bernstein coefficients of $g$ are $D,J-D,-J$, so $|g|\le J$. Its variation is at most $|J-2D|+|2J-D|$ by integrating the absolute value of its linear derivative, bounded using the triangle inequality. The jump at the midpoint is $J$, the endpoint contrast is $D$, and total variation is at most $4J-3D<1$. Since $\int_0^1 g=0$, the cumulative asymmetry vanishes at the midpoint and $\phi_V(1/2)=0$. Thus

$$
                R(n)=D+(-1)^n J.
$$

The two values have opposite signs. Any nonempty nonnegative integer combination has strictly positive coefficient of $\sqrt2$ and rational remaining part, proving (2).

Both profiles have a continuous nonconstant part, are discontinuous and asymmetric, and fail both global criteria in [3, Theorem 1]. They have infinitely many nonreal transition zeros, since (7) and (8) give $M_+S(V)=D\ne0$. This also excludes the few-zero criterion in [2]. The companion script checks exact arithmetic for these examples. The proof of uniqueness does not use numerical data.

**Infinitely many dependent sites.** To the first example add

$$
        sx+\sum_{k=2}^\infty\frac{{\bf1}_{\{x>\{k\alpha\}\}}}{1000k^2},
        \qquad \alpha=\sqrt2/4,\qquad |s|\le1/100,
$$

where $\{v\}$ denotes the fractional part. The extra jumps have total mass less than $1/1000$ by comparison with $\int_1^\infty v^{-2}\,dv$. The series converges uniformly and its derivative measure is the sum of the indicated atoms, all at distinct sites. For every slope shown, the range stays inside $[1,2]$, the variation is less than $561/1000$, and the contrast lies between $39/1000$ and $61/1000$. The cumulative asymmetry begins positive and at $u=1/4$ it is at most

$$
          -1/160+(1/100)(1/4)(3/4)+(1/1000)(1/4)<0 .
$$

Thus neither global criterion of [3, Theorem 1] holds. Since $L(\{k\alpha\})=kL(\alpha)$ and $L(\alpha)\ne0$ for every map in (4), the exponential moment fails at every slope. Theorem 2 nevertheless gives uniqueness against arbitrary BV competitors throughout the interval except for at most countably many slopes.

**Scope.** This argument leaves open the general BV question. A vanishing endpoint contrast prevents using the orientation step. At a specified slope, rational cancellations can defeat (5) and the exponential moment in (4) can fail. Theorem 2 does not identify its entire exceptional set. Failure of a sufficient condition gives no counterexample. All results concern exact spectra, with no stability conclusion.

## References

1. X. Zhang and Z. Cui, [Physics Commons proposal 8628](https://github.com/OpenRSI-Foundation/physics-commons/issues/8628), [finite-layer proof, Sections 2–6](https://github.com/DelicateNorman/two-flavor-profiles/blob/7712f072ae1785c58886f95e32b0c264b1db5487/proof.pdf).
2. Q. Qian, [Physics Commons submission 9188](https://github.com/OpenRSI-Foundation/physics-commons/issues/9188), [Recovering the complex survival amplitude from flavor probabilities](https://github.com/QingyunQian/OpenProblemHunter/blob/35324578713932fb813b30403dfc6182c717df06/problems/PC-090964/proof.md), Sections 1–3 and 5.
3. X. Zhang and Z. Cui, [Physics Commons submission 9361](https://github.com/OpenRSI-Foundation/physics-commons/issues/9361), [Endpoint recovery and uniqueness for two-flavor matter tomography](https://github.com/DelicateNorman/pc-90964/blob/a58e54aff3023995df0a1606c35fbd6026fae51a/submission/proof.md), Theorem 1 and equations (8)–(9).
