# Rigidity at the half-unit Ising threshold

**Yohtaro Soga** (Independent researcher)

## Partial result for Physics Commons PC-91006 (PC-091006)

Xinglang Zhang and Zhiqing Cui [asked](https://github.com/OpenRSI-Foundation/physics-commons/issues/9005) whether sweeping the transverse field through the critical point of the Ising chain can achieve a scaled kink density of one half. Their [pinned note, Sections 2–4](https://github.com/DelicateNorman/ising-kink-threshold/blob/b1a4f508ad58e64f311582eabd690ffbaeb8c188/proof.tex) gives a Fourier lower bound of $1/2$. Saturation forces a sinc return amplitude and, for monotone sweeps, divergent phase integrals at both ends. Their explicit monotone family gives an upper benchmark below $0.51235$. We do not use the numerical benchmark in the proof.

Here the monotonicity of the detuning selects the zeros of the complementary amplitude in one half of the spectral plane. A growth argument then determines the interior evolution uniquely. We use it to infer reflection symmetry, a specific logarithmic enhancement of the endpoint singularities, and a universal central slope. The existence of a saturating sweep remains open in this note.

Take $X,Y,Z$ to be the Pauli matrices with $Z=\operatorname{diag}(1,-1)$ and $XY=iZ$. In time $0\le t\le T$ let the absolutely continuous field $g$ decrease nonstrictly from 2 to 0. For each $0<k<\pi$ evolve the normalized lower eigenstate of the initial matrix by

$$
i\dot\psi_k=[(g(t)-\cos k)Z+\sin k\,X]\psi_k.
$$

Denote the final upper-eigenstate probability by $p_T(k)$, and put $d_T=\pi^{-1}\int_0^\pi p_T(k)\,dk$. This is the thermodynamic-limit observable in the problem. The infimum of $d_T$ over admissible fields is $D(T)$.

**Theorem.** Suppose a sequence of admissible monotone sweeps with durations tending to infinity satisfies $T d_T\to 1/2$. Then the scaled detunings $T(g(Ts)-1)$ converge in $L^1_{\rm loc}(0,1)$ to a single universal function $v$. With monotone representatives and equality almost everywhere,

$$
v(1-s)=-v(s),\qquad
v(s)\sim \frac{\log(1/s)}{\pi s}\quad(s\downarrow0),\qquad
v(1/2-r)\sim K r\quad(r\downarrow0).
$$

Section 7 gives a convergent integral for $K$. The optional ball-arithmetic certificate in Section 8 gives $8.39765103464595<K<8.39765103464599$. The full interaction propagator and its left half are fixed by the target sinc function up to one constant diagonal conjugation. Their off-diagonal spectral factors are specified below. These statements also hold for any locally integrable nonincreasing $v$ giving the exact sinc amplitude, independently of the lattice limit.

## 1. Reduction and conventions

We recall the reduction of Zhang and Cui to specify precisely what is assumed in the subsequent proof. Set $s=t/T$, $v_T(s)=T(g(Ts)-1)$, $\chi_T(s)=\exp(2i\int_{1/2}^s v_T)$, and $M_\chi=\left(\begin{smallmatrix}0&\chi\\\bar\chi&0\end{smallmatrix}\right)$. Multiplying the state by $\exp(iZ\int_{1/2}^s v_T)$ gives the generator $T(1-\cos k)Z+T\sin k\,M_{\chi_T}$. Pass to a subsequential weak-star limit $\chi$ in the unit ball of $L^\infty(0,1)$, using separability of $L^1$. Define

$$
U'(s,x)=-ix M_\chi(s)U(s,x),\qquad U(0,x)=I,\qquad A(x)=U_{22}(1,x).
$$

At $k=x/T$ for each fixed real $x>0$, the coefficients $T\sin k$ and $T(1-\cos k)$ tend to $x$ and zero. The propagators are uniformly bounded and equicontinuous in $s$. Uniform convergence on any further convergent subsequence allows the weak-star limit to be taken in their integral equation. Uniqueness gives the above $U$ on the entire selected subsequence. Both endpoint projectors tend to that of $e_2$, unaffected in the limit by diagonal rotations. Thus $p_T(x/T)\to |A(x)|^2$.

The ordered integral series converges locally uniformly in $x$, so $U$ is entire in $x$. Tracelessness gives determinant one, Hermiticity gives unitarity for real $x$, and $U(s,-x)=ZU(s,x)Z$ gives evenness of $A$. Differentiating the squared norm of each propagated vector gives $\|U(1,x)\|\le\exp(L|\operatorname{Im}x|)$ for $L=\int_0^1|\chi|$. Fatou applied on $0<x<\pi T$ gives the first inequality below. In particular $A$ belongs to $L^2(\mathbb R)$. By the $L^2$ Paley–Wiener theorem it equals $\int_{-L}^L F(u)e^{iux}\,du$ with $F\in L^2$. Since $A(0)=1$, we have $L>0$. Plancherel and Cauchy–Schwarz give

$$
\frac12\ge\frac1\pi\int_0^\infty |A(x)|^2\,dx
=\int_{-L}^L |F(u)|^2\,du\ge\frac{1}{2L}\ge\frac12.
$$

Equality forces $|\chi|=1$ almost everywhere and $F=1/2$ on $[-1,1]$. Consequently

$$
A(x)=S(x^2),\qquad S(\lambda)=\frac{\sin\sqrt\lambda}{\sqrt\lambda}.
$$

Monotonicity gives compact interior bounds on the detunings. Indeed escape at an interior point along a subsequence would give uniform escape on a nonempty interval on one side. On every subinterval there with $|v_T|\ge m>0$, integration by parts using $1/(2iv_T)$ bounds the phase integral in absolute value by $2/m$ because the reciprocal is monotone. Step-function approximation would give weak-star limit zero there, contradicting $|\chi|=1$. Helly selection and local boundedness now give a further local $L^1$ subsequence with nonincreasing limit $v$ and $\chi(s)=\exp(2i\int_{1/2}^s v)$. No integrability assumption on $v$ at either endpoint is required. The rest of the proof works directly with this phase representation and the sinc identity.

## 2. Selecting the off-diagonal factor

For an entire function use $f^\#(z)=\overline{f(\bar z)}$. Unitarity on the real axis, determinant one and parity give

$$
U(1,x)=
\begin{pmatrix}
 S(x^2)&xB(x^2)\\
 -xB^\#(x^2)&S(x^2)
\end{pmatrix},\qquad
 B(\lambda)B^\#(\lambda)=\frac{1-S(\lambda)^2}{\lambda}.
$$

The right hand side has removable value $1/3$ at zero, is strictly positive on the whole real $\lambda$ axis, and all its zeros are nonreal.

**Zero selection.** Every zero of $B$ lies in the upper half of the $\lambda$ plane. To prove this, first take a smooth bounded decreasing detuning. Rotating by $\exp(i Z\int_{1/2}^s v)$ relates the equation to $i\psi'=(vZ+xX)\psi$, through endpoint factors diagonal and independent of $x$. For a zero with $x\ne0$, the top component $u$ of the solution starting at $e_2$ vanishes at both ends. It is nonzero as a function and obeys

$$
-u''-v^2u-i v'u=\lambda u,\qquad
\operatorname{Im}\lambda\int_0^1|u|^2=-\int_0^1 v'|u|^2\ge0.
$$

For a general $v$, clip at $\pm n$, extend constantly at both ends, then mollify by nonnegative approximate identities with radii tending to zero. The smooth detunings remain nonincreasing and converge in local $L^1$. Their interaction phases converge in $L^1(0,1)$ by domination. The Volterra series gives locally uniform convergence in $x$ and hence in $\lambda$ after division by $x$ at the removable point. Hurwitz excludes lower-half-plane zeros. The product excludes real zeros.

The bound $\|U(1,x)\|\le e^{|x|}$ gives order at most $1/2$ for $B$ in $\lambda=x^2$. Hadamard factorization then gives a genus-zero product $B(\lambda)=B(0)\prod_z(1-\lambda/z)$ whose zeros $z$ are exactly the upper-half-plane zeros of $(1-S^2)/\lambda$ with their multiplicities. The product identity also fixes $|B(0)|$. Thus $B$ is unique up to a constant unit factor. Changing this factor amounts exactly to multiplying $\chi$ by a constant phase, or equivalently conjugating $U$ by a constant diagonal unitary.

## 3. Uniqueness inside the interval

The following argument avoids an inverse spectral theorem. Suppose two phases of modulus one yield the same full matrix $F(x)$. Assume $\log\|F(iy)\|\ge y-o(y)$ for $y\to+\infty$, as follows here from $S(-y^2)=\sinh(y)/y$. At a fixed $s$ put $V(x)=U_1(s,x)U_2(s,x)^{-1}$. Its entries are entire of exponential type and bounded on the real line.

Choose a common orthonormal right singular basis $p_+,p_-$ for $F(iy)$ in decreasing singular order. For $j=1,2$,

$$
\|U_j(s,iy)p_+\|\le e^{ys},\qquad
\|U_j(s,iy)p_-\|\le e^{y(1-s)}\|F(iy)\|^{-1}
\le e^{-ys+o(y)} .
$$

The second estimate propagates backwards from the endpoint and uses $\det F=1$. Write $V$ using these two column pairs. The inverse of the second pair has first row of norm equal to the length of the second column and conversely, because the absolute determinant is one. Therefore $\|V(iy)\|\le 2e^{o(y)}$. Conjugation by $Z$ gives the same estimate at $-iy$.

For each $\epsilon>0$ and each entry $f$ of $V$, $e^{i\epsilon x} f(x)$ is bounded on both upper quadrants by Phragmén–Lindelöf, using their opening $\pi/2$ and exponential type. This bounded analytic function on the upper half plane has boundary modulus at most one, hence modulus at most one throughout. Let $\epsilon\downarrow0$ and argue likewise in the lower half plane. Liouville and $V(0)=I$ give $V\equiv I$. Differentiating in $s$ proves that the phases agree almost everywhere.

Apply this result after the constant conjugation in Section 2. It shows that the two original phases are proportional almost everywhere. They are continuous inside the interval and normalized to one at the midpoint. Thus the proportionality constant is one and they coincide throughout the interior. Their logarithmic derivatives give the same $v$ almost everywhere. Relative compactness in Section 1 now proves convergence of every saturating sequence.

Reversal $\chi(s)\mapsto\chi(1-s)$ changes $F$ into $XF^{\mathsf T}X$ by reversing the ordered product and using $XM_\chi^{\mathsf T}X=M_\chi$. This leaves $F$ unchanged because the two diagonal entries coincide. The same uniqueness proves reflection symmetry of $\chi$ and antisymmetry of $v$.

## 4. Half-interval data

Zhang and Cui, Section 7, use the reversed product for their explicit symmetric sweep. Here the symmetry follows from saturation.

Let the first column of $U_L=U(1/2,x)$ be $(a(x^2),x b(x^2))^{\mathsf T}$. The second column is $(-xb^\#(x^2),a^\#(x^2))^{\mathsf T}$. By symmetry $U(1,x)=XU_L^{\mathsf T}XU_L$, so $S=aa^\#-\lambda bb^\#$, while the determinant gives $1=aa^\#+\lambda bb^\#$. Hence

$$
 aa^\#=\frac{1+S}{2},\qquad bb^\#=\frac{1-S}{2\lambda}.
$$

Both factors on the right are positive on the real $\lambda$ axis, with the removable point understood. Zeros of **both** $a$ and $b$ lie in the lower half plane. Indeed $v\ge0$ on the left half by antisymmetry. Approximate there by nonnegative nonincreasing smooth detunings as in Section 2. In the rotating frame use the lower component $w$ of a solution starting at $e_1$. Then $w(0)=0$ and

$$
-w''-v^2w+i v'w=\lambda w.
$$

For $b=0$ the right boundary is Dirichlet. For $a=0$ it is $w'=ivw$ there. In both cases $\operatorname{Im}\lambda\int|w|^2\le0$, with the Robin case contributing the extra term $-v(1/2)|w(1/2)|^2$. Hurwitz again applies. Thus the two lower-half-plane products, $a(0)=1$ and $|b(0)|=1/\sqrt{12}$ specify the half propagator up to the phase stated in the theorem.

## 5. Amplification at imaginary momentum

For $y>0$ define

$$
L(y)=\log\|U(1,iy)\|,\quad
J(y)=\int_0^1\sqrt{(y^2-v(s)^2)_+}\,ds,\quad
M(r)=|\{s:|v(s)|\ge r\}|.
$$

All norms here are Euclidean operator norms. The full matrix in Section 2 at $x=iy$ has diagonal $S(-y^2)$ and conjugate off-diagonal entries of modulus $\sqrt{S(-y^2)^2-1}$. Therefore

$$
L(y)=\operatorname{arcosh}(\sinh(y)/y)=y-\log y+o(1).
$$

We show $L(y)=J(y)+O(\log\log y)$ as $y\to\infty$. On any closed interior interval the rotating-frame generator is $H=yX-i vZ$. Both endpoint rotations are unitary. All bounds below involving singular endpoints pass to the limit from closed interior intervals by continuity of the interaction propagator. Each transfer has determinant one, hence inverse norm equal to its norm.

For $D(a)=\exp(aY/2)$ the transformed constant generator is

$$
D(a)^{-1} H D(a)
=(y\cosh a-v\sinh a)X+i(y\sinh a-v\cosh a)Z .
$$

For stepwise $v$ use this formula on each step. Between steps the multipliers are $D(a_j-a_{j+1})$. Their log norms sum to half the variation of $a$, and the two end multipliers cost at most $(|a_{\rm start}|+|a_{\rm end}|)/2$. Piecewise constant approximations to a bounded monotone $v$ on an interior interval may be chosen monotone and within the same value range. The transfer and the integral defining $J$ there converge by $L^1$ approximation and dominated convergence. These observations justify the estimates also at jumps and on plateaus.

* On either outer interval $|v|\ge(1+\delta)y$, with $0<\delta\le1/2$, choose $a=\operatorname{artanh}(y/v)$. The transformed generator is skew-Hermitian, and $a$ is monotone with absolute value at most $C\log(2/\delta)$. Thus each log norm is at most $C'\log(2/\delta)$. The same bound holds with cutoff $2y$ and an absolute constant. Since everywhere else the original interaction norm for a segment of length $\ell$ is bounded by $e^{y\ell}$,

$$
L(y)\le y(1-M(2y))+O(1).
$$

It follows that $M(r)=O(\log r/r)$.
* On the central interval $|v|\le(1-\delta)y$ take $a=\operatorname{artanh}(v/y)$. The transformed generator is $hX$ with $h=\sqrt{y^2-v^2}$. Here $a$ is nonincreasing and $|a|\le C\log(2/\delta)$. The log norm differs from $\int h$ by at most $C'\log(2/\delta)$. For the upper bound multiply norms. For the lower bound choose a fixed unitary basis in which $X$ becomes $\operatorname{diag}(1,-1)$ and $Y$ becomes the real off-diagonal Pauli matrix. All interior bridge matrices in this basis are entrywise nonnegative with diagonal at least one since $a_j-a_{j+1}\ge0$. The top-left entry of the interior product is at least $\exp(\int h)$ by following the first component alone. Removing the two end matrices costs at most their inverse log norms.
* In either remaining strip $(1-\delta)y<|v|<(1+\delta)y$, use constant $a=\operatorname{sgn}(v)\operatorname{artanh}(1-\delta)$. The magnitude of the Hermitian coefficient is at most $C y\sqrt{\delta}$, since $\left|1-(1-\delta)|v|/y\right|\le 2\delta$ and $\cosh a\le1/\sqrt\delta$. The same bound holds for the integrand of $J$. The total strip length is at most $M(y/2)=O(\log y/y)$. Thus the log norms of these transfers sum to at most $C(\sqrt\delta\log y+\log(2/\delta))$, including the basis changes.

The whole transfer is the product of these at most five pieces. Its log norm differs from the central log norm by at most the sum of the other log norms, using inverse norms for the lower estimate. Taking $\delta=(\log y)^{-2}$ proves the claimed estimate.

## 6. Inverting the deficit

Put $E(y)=y-J(y)=\log y+O(\log\log y)$. Layer integration followed by a second Abel integral gives

$$
E(y)=\int_0^y\frac{uM(u)}{\sqrt{y^2-u^2}}\,du,\qquad
\int_0^r\frac{yE(y)}{\sqrt{r^2-y^2}}\,dy
=\frac{\pi}{2}\int_0^r uM(u)\,du .
$$

Indeed the inner kernel integral from $u$ to $r$ becomes $\frac12\int_0^1 [z(1-z)]^{-1/2}dz$ with $z=(y^2-u^2)/(r^2-u^2)$. The left side is asymptotic to $r\log r$ by scaling $y=rt$ and dominated convergence, using $0\le E(y)\le C\log(2+y)$.

It follows that $G(r)=\int_0^r u M(u)\,du\sim(2/\pi)r\log r$. For any fixed $c>1$, monotonicity gives

$$
\frac{2(G(cr)-G(r))}{(c^2-1)r^2}\le M(r)
\le \frac{2(G(r)-G(r/c))}{(1-c^{-2})r^2}.
$$

First let $r\to\infty$ and then $c\downarrow1$ to obtain $M(r)\sim(2/\pi)\log r/r$. Symmetry gives half this measure at the left endpoint. Inverting the decreasing distribution yields the claimed asymptotic for $v$, as is seen by testing $r=(1\pm\eta)\log(1/s)/(\pi s)$ for any fixed $0<\eta<1$.

## 7. The central slope

The same hypotheses determine a second local quantity at the opposite end of the half interval. In the original scaled time convention,

$$
v(1/2-r)\sim K r,\qquad
K=\frac4\pi\left[
1+\int_0^\infty u\left(\operatorname{artanh}\frac{\sin u}{u}-\frac{\sin u}{u}\right)\,du
+\int_0^\infty u\operatorname{artanh}\frac{u}{\sinh u}\,du
\right] .
$$

Both integrals converge absolutely. In the first integral the integrand is $O(u^{-2})$ at infinity. The constant is positive. In fact on $u\ge\pi$ the absolute value of the first integrand is at most $1/[3u^2(1-\pi^{-2})]$, and on $(0,\pi)$ it is positive.

**Argument from the spectral factors.** In the upper half $\lambda$ plane, take the square root in the first quadrant, and set

$$
W(\lambda)=\sqrt{\lambda}\, b(\lambda)/a(\lambda),\qquad
f(t)=
\begin{cases}
-\operatorname{artanh} S(t),& t>0,\\
-\operatorname{artanh}(1/S(t)),& t<0 .
\end{cases}
$$

Then $\log W$ is analytic there by Section 4, with boundary real part $f=\log|W|$. Up to an imaginary constant it equals

$$
\frac1{\pi i}\int_{\mathbb R}\frac{f(t)}{t-\lambda}\,dt .
$$

Here are details excluding a hidden singular factor. In the genus-zero products for $a,b$, the real part of the logarithm of each factor $1-\lambda/z$ with $\operatorname{Im}z<0$ is the Poisson integral of its boundary values, as is $\log|\lambda|$ by the same elementary Poisson formula. The formula follows, for example, by integrating $\log|t-z|$ against the Cauchy density, first differentiating in $|\operatorname{Im}z|$ and using convolution of two Cauchy densities, then fixing the constant at large $|\operatorname{Im}z|$. For $R=|z|\ge2$ the weighted integral of $|\log|1-t/z||$ against $dt/(1+t^2)$ is $O((1+\log R)/R)$ uniformly in the angle. On $|t|\le R/2$ use $2|t|/R$, on $|t|\ge 2R$ use $\log(1+|t|/R)$, and in between scale by $R$ and use local integrability of $|\log|u||$ uniformly under bounded translations. These bounds are summable by order at most $1/2$. Thus Poisson integration commutes with the log moduli of the products. The indicated Cauchy integral converges absolutely off the real line, because $f$ has only a logarithmic singularity at zero and is $O(t^{-1/2})$ at positive infinity with exponential decay in $\sqrt{|t|}$ at negative infinity.

At $\lambda=-y^2$ the argument therefore equals, modulo a constant,

$$
-\frac1\pi\operatorname{PV}\int_{\mathbb R}\frac{f(t)}{t+y^2}\,dt
=\frac{K}{2 y^2}+o(y^{-2}).
$$

Indeed on $t>0$ separate the term $-S(t)$ from the integrable remainder. Its contribution before the factor $1/\pi$ is $2\int_0^\infty\sin u/(y^2+u^2)\,du\sim2/y^2$, by two integrations by parts. On $t<0$, discard the strip $|t+y^2|<y^2/2$ after subtracting the constant $f(-y^2)$ there. The derivative bound from the explicit $f$ makes the strip contribution exponentially small. Dominated convergence applies to the rest after multiplication by $y^2$.

**Argument from the local dynamics.** At $x=iy$ rotate the first column into the frame with generator $yX-i vZ$ and write its components as $P,Q$. Their squared modulus difference is one. At $s=1/2$ their ratio $Q/P$ equals $W(-y^2)$ since the rotation is normalized to be the identity there. Also $|P(1/2)|^2=(1+\sinh(y)/y)/2$. On $[1/4,1/2]$, propagating backwards shows $|P(s)|\ge c e^{ys}/\sqrt y$ for large $y$. Hence $Q/P=e^{-\alpha+i\beta}$ with $\alpha=O(y e^{-y/2})$ uniformly there. The equations give

$$
(\log |P|)'=y e^{-\alpha}\cos\beta,\qquad
\beta'=2v-2y\cosh\alpha\sin\beta.
$$

For each sufficiently large $y$ there is a point of $[1/4,1/3]$ with $\cos\beta\ge1/2$. Otherwise the first identity, $|P(1/4)|\le e^{y/4}$ and the growth lower bound at $1/3$ contradict one another. Choose the lift with $|\beta|\le\pi/3$ at this point. As $v$ is bounded here, the interval $[-\pi/3,\pi/3]$ is forward invariant for large $y$, and $|\beta|'\le C-c y|\beta|$ almost everywhere. Thus $\beta=O(1/y)$ on $[5/12,1/2]$. This fixes the constant in the spectral argument modulo $2\pi$ by the limit zero. Linearizing the sine now gives

$$
\frac{K}{2y^2}+o(y^{-2})=\beta(1/2)=
2\int_0^{1/12}e^{-2yr}v(1/2-r)\,dr+O(y^{-3}).
$$

The error follows by integrating the $O(y^{-2})$ error in $\beta'+2y\beta-2v$ against the exponential kernel.

For completeness let $h(r)=v(1/2-r)$ on this small interval, extended constantly beyond it. Its Laplace transform is asymptotic to $K/p^2$ as $p\to+\infty$. The positive measures $p h(u/p)e^{-u}\,du$ therefore converge on bounded intervals to $K u e^{-u}\,du$. Indeed their pushforwards under $u\mapsto e^{-u}$ have all moments converging to $K/(n+1)^2$ for integers $n\ge0$, so polynomial approximation on $[0,1]$ gives weak convergence. Integrate on $[1-\epsilon,1]$ and $[1,1+\epsilon]$ and use monotonicity of $h$ to squeeze $p h(1/p)$ to $K$ as $\epsilon\downarrow0$. This proves the central slope, including continuity through the midpoint.

## 8. Optional numerical certificate

The analytic theorem uses the integral representation of $K$ alone. The first part of [check.py](check.py) encloses its value using 112-bit Arb arithmetic. The [recorded output](check-output.txt) separates this enclosure from the floating-point diagnostics that follow.

Write $R=64$. For the two integrals in Section 7 over $[0,1]$ define

$$
H_\pm(u)=\tfrac16\,{}_1F_2(1;2,5/2;\pm u^2/4),\qquad D_\pm=1\pm u^2 H_\pm .
$$

The power series give $D_-=\sin(u)/u$ and $D_+=\sinh(u)/u$. Thus their combined integrand is

$$
u\left[\frac12\sum_{\pm}\left(\log(1+D_\pm)-\log H_\pm\right)-D_- -2\log u\right].
$$

The last term integrates to $1/2$. The checker integrates the regular part by complex ball quadrature on $[0,1]$ and uses the original two integrands combined on each unit interval from $1$ to $R$. It passes the analyticity flag to every logarithm, expressing $\operatorname{artanh} q$ by the difference of the two logarithms divided by two.

For $u\ge R$ the hyperbolic contribution is bounded by $6u^2 e^{-u}$ since $u/\sinh u\le3u e^{-u}\le1/2$. In the oscillatory part keep the cubic, fifth and seventh powers in the arctanh series. The total absolute error from discarding both the hyperbolic tail and the higher powers is bounded by

$$
6(R^2+2R+2)e^{-R}+\frac1{9\cdot 7\,R^7(1-R^{-2})}.
$$

For each retained odd degree $n=2m+1$ expand $\sin^n u$ into the sines of $(n-2j)u$ for $0\le j\le m$ with coefficients $(-1)^{m-j}\binom nj/4^m$. The integrals of these terms use $I_p(w)=\int_R^\infty e^{iwu}u^{-p}\,du$. Integration by parts gives

$$
I_p(w)=\frac{p I_{p+1}(w)-e^{iwR}/R^p}{iw},\qquad
|I_p(w)|\le\frac{1}{(p-1)R^{p-1}}.
$$

The checker starts with the absolute bound at $p=2m+18$ and recurses down to $p=2m$. The resulting real ball for the full coefficient lies strictly between $8.39765103464595$ and $8.39765103464599$.

## 9. Scope

The uniqueness argument fixes the entire matrix of a possible extremizer. The endpoint result also rules out every fixed pure power law, including a simple pole. The central mathematical question is whether the spectral factors in Section 4 are generated by a nonnegative nonincreasing half-interval detuning. Even a realization of these limiting factors would require an additional lattice tail estimate to settle PC-91006.
