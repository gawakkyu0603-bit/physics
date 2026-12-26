# Independent mathematical review of PC-91002

26 December 2026 UTC · AI-assisted review and separate exact calculations

**Assessment.** I found no gap in the proof that $P(k)=k$ for $0<k<1/4$, or in the classification of the minimizing drives up to phase, sense of rotation and equality almost everywhere. This conclusion concerns the existence of one nonzero motion bounded on the entire real line. The reviewed manuscript, *Uniform rotation is the unique optimal waveform for a repulsive quadratic trap*, has SHA-256 `0aede1e6ecdf4591ebf46c999521c1073bdcea9d543f24209348f90f9fef61df`.

## Scope and prior results

The archived problem body agreed with [proposal #8977](https://github.com/OpenRSI-Foundation/physics-commons/issues/8977) after normalizing line endings and outer whitespace. The period is $2\pi$, averages are normalized, and the drive is complex, square integrable and mean zero. The problem allows variable strength and orientation. The candidate uses no peak bound or finite harmonic cutoff.

I checked Zhang and Cui's [fixed source](https://github.com/DelicateNorman/rotating-saddle-threshold/blob/054f0e18976f579bed6bcca615f38a10c3eade46/proof.tex). Sections 1–3 give the spectral reduction, the quotient formula, the Fourier modulus reduction, the rotating example and the fixed-axis bound. Section 4 treats the peak threshold and a general mean-square lower bound. Sections 5–10 address first harmonics, local optimality and sufficiently small $k$. Section 11 identifies the remaining global question. The additional argument under review is the uniform product estimate and its implication for equality among general waveforms. The proof uses only the necessary direction of the spectral reduction and a direct orbit for attainment. It does not depend on the earlier perturbation or computational results.

## Fourth-order expansion and coefficients

In the candidate's notation, each signed nonzero difference $\ell$ contributes the squared sum of $z_i=x_i y_{i-\ell}$ after taking Fourier moduli. The diagonal contributes $D_\ell^*$ once. For $i<j$ the two orderings contribute twice to $C_{j-i,\ell}$. Removing the zero difference before applying the triangle inequality is essential. The shift $\nu$ cancels in the difference of two independent frequencies, so $\sum_\ell\ell^2 D_\ell^*=\sigma_x^2+\sigma_y^2+(\mu_x-\mu_y)^2$. For two copies of the same law the sum over positive separations gives exactly one variance.

* Fix $r=|\ell|\ge1$. Bounding the $r-1$ correlations with $h<r$ by $D_\ell^*$ leaves $r^2-1-2(r-1)=(r-1)^2$ of its coefficient in (3). At $r=1$ this leaves zero. At $r=2$ it leaves one for each sign.
* For $\ell=\pm2$, let $Z_j$ sum the $z_i$ on residue $j$ modulo four. Each step-two edge occurs once among products from class pairs $(0,2)$ and $(1,3)$. Thus $2C_{2,\ell}\le2(Z_0Z_2+Z_1Z_3)\le\sum_j Z_j^2=D_\ell^*+2\sum_{n\ge1}C_{4n,\ell}$. The terms at $4n$ also occur in the original sum. Their second use adds **two** to the coefficient at each $4n$ after factoring out the common two, one per sign.
* For $h=1$, both signs together occur once among ordered even-odd and odd-even products of the two adjacent-pair sequences. Writing $w_i=x_i x_{i+2n}$ gives $\sum_i a_i a_{i+2n}=\sum_i w_i w_{i+1}\le X_{2n}$. Hence the squared norm of the two parity sums uses $X_1+2\sum_{n\ge1}X_{2n}$, with the same coefficients for $y$.

The ordinary signed shifts with $0<|\ell|\le h$ after the two exceptions number $0,2,2h$ for $h=1,2,\ge3$ respectively. Combining the three contributions by Cauchy–Schwarz gives the following coefficients for either sequence.

| Separation $h$ | Ordinary shifts | Parity sums | Extra from step two | Total |
|---|---:|---:|---:|---:|
| 1 | 0 | 1 | 0 | 1 |
| 2 | 2 | 2 | 0 | 4 |
| Odd, at least 3 | $2h$ | 0 | 0 | $2h$ |
| $2\bmod 4$, at least 6 | $2h$ | 2 | 0 | $2h+2$ |
| Multiple of 4 | $2h$ | 2 | 2 | $2h+4$ |

All totals are at most $h^2$. In particular the first multiple of four needs 12 of 16. The resulting bound is $2\sigma_x\sigma_y$ as in (3).

**Infinite sums.** Periodic $H^1$ gives summable Fourier moduli by Cauchy–Schwarz with $\sum_i(1+i^2)^{-1}<\infty$. The $z_i$ and adjacent-pair sequences are summable even by the unweighted $\ell^2$ bounds. All correlation rearrangements after taking moduli have nonnegative terms. The second moments are finite, so the weighted sums and the final sequence Cauchy–Schwarz bound are finite. A strict loss at a single fixed pair of indices persists in the infinite sum.

## Equality and the equation of motion

The last scalar product has sign $-\mu_x\mu_y$. With both function norms one, expanding $(A+k)(B+k)-k(\sqrt A+\sqrt B)^2$ gives $(\sqrt{AB}-k)^2$. Vanishing of the energy deficit therefore forces $AB=k^2>0$ and positive proportionality of $(\sigma_x,\mu_x)$ and $(\sigma_y,-\mu_y)$. This excludes exactly one zero deviation.

For $|\ell|\ge2$ the proof actually uses $C_{1,\ell}\le D_\ell^*$, with loss $\tfrac12\sum_i(z_i-z_{i+1})^2$ before the factor two. The loss is positive whenever $D_\ell^*>0$, since a constant summable sequence vanishes. Hence the supports have all cross-distances at most one. Two distinct points of one support at distance at least two would leave at most one possible point for the other. If both supports have at least two points they must therefore be the identical adjacent pair. The adjacent-pair sequences would be concentrated at the same index, giving zero for both shifted correlations at separation one despite positive $A_x A_y$. This rules out the two positive deviations. The surviving single modes have distinct adjacent indices with opposite shifted signs and product $-k$. On $[0,1/2]$ the pair is $\{0,-1\}$ with $\nu(1-\nu)=k$. Neither endpoint gives equality in the open problem range.

For bounded position, the identity
$$
 z'(t)=z(t+1)-z(t)-\int_t^{t+1}(t+1-r)z''(r)\,dr
$$
gives a uniform velocity bound by periodic integrability of $|q|$. The period map is invertible by uniqueness for the integrable linear system. Bounded iterates in both directions exclude all components off the unit circle. A complex eigenvector on the circle supplies a Floquet solution even if other vectors in its Jordan block grow. The two combinations of the complexified real coordinates have the same Floquet factor. Removing it gives the stated pair of equations, with $q$ in the first and $\overline q$ in the second. Boundedness on a period and $q\in L^2$ give $L^2$ second derivatives, sufficient for integration by parts.

The two original energies equal the conjugate pairings $\langle q\bar u v\rangle$ and $\langle\bar q u\bar v\rangle$, which are real and strictly positive. Centering is valid by the zero mean of $q$. Dividing both functions by their own norms scales the energy product and variance by the same factor. Equality forces single modes, and division by the nowhere vanishing second mode gives one exponential for $q$ with amplitude $\sqrt k$. In the explicit orbit the two coefficients of $q\bar z$ are $\nu$ and $\sqrt k e^{i\theta}$. These agree with those of $kz-z''$ because $k+\nu^2=\nu$ and $k+(1-\nu)^2=1-\nu$ for either sense of rotation.

## Independent finite checks and limits

* On indices $-6,\ldots,6$, enumerating ordered quadruples with $i-j=s-t\ne0$ and collecting monomials reproduced exactly the expansion by positive separation. There were 156 diagonal monomials with coefficient one and 572 mixed monomials with coefficient two.
* Exact integer calculations covered all 58,564 ordered pairs of nonzero ternary vectors on $[-2,2]$ with entries in $\{0,1,2\}$ and all 65,025 nonzero binary pairs on $[-3,4]$. A further 2,000 pairs used random supports of size 1 to 25 in $[-23,23]$ and positive amplitudes up to $2^{16}$ with Python seed 91002. For unnormalized vectors the check of (3) compared $R=\sum_{\ell\ne0}[(\sum_i z_i)^2-\ell^2\sum_i z_i^2]$ with twice the geometric mean of the two unnormalized sums $\sum_{i<j}(j-i)^2 x_i^2 x_j^2$ and its $y$ analogue, squaring only for $R>0$. All passed. The step-two extra sum was positive in 17,814 signed instances. Checks of (1) and the energy inequality at $(\nu,k)=(1/5,4/25),(0,1/8),(1/2,1/5),(-2/3,2/9)$ agreed with the equality classification for the energy inequality.
* For all 389,376 ordered pairs of nonzero vectors on $[-2,1]$ with entries in $\{0,1,-1,i,-i\}$, direct complex correlation at $(1/5,4/25)$ gave 308,544 strict losses upon comparison with Fourier moduli. The energy inequality held throughout. The 32 equalities were exactly the two orders of the adjacent single modes with four phases for each.

These finite checks test coefficients, signs and degeneracies. The analytic argument supplies the unrestricted conclusion. This review does not establish literature priority, formal proof-assistant verification or boundedness of every orbit at the threshold.

# Review of the sharp product estimate for PC-91002

**Verdict.** I found no gap in (1)–(6) of *Uniform rotation is the unique optimal waveform for a repulsive quadratic trap*. The two exceptional separations use the available coefficients correctly, including the repeated terms at multiples of four. The argument gives $P(k)=k$ for $0<k<1/4$ and identifies all minimizing drives up to almost-everywhere equality. A degeneracy of (1) disappears when the energy inequality is saturated at positive $k$.

This AI-assisted mathematical review includes an independent derivation of the coefficient bounds and exact finite tests. It does not certify formal verification, research priority or acceptance of a solution.

## Reconstructing the sum

Use the normalized measure $dt/(2\pi)$ and take both functions to have unit $L^2$ norm. The case of a zero function follows by homogeneity. Put $x_i=|\widehat u_i|$, $y_i=|\widehat v_i|$, $z_i^{(l)}=x_i y_{i-l}$, and let $T_h z$ have entries $z_{i+h}$. Write $D_l^*=\|z^{(l)}\|_2^2$ and $C_{h,l}=\langle z^{(l)},T_h z^{(l)}\rangle$ in sequence space. For $h>0$ put $X_h=\sum_i x_i^2 x_{i+h}^2$ and define $Y_h$ similarly. Then (3) is equivalent to
$$
 \sum_{l\ne0}\left[\left(\sum_i z_i^{(l)}\right)^2-l^2D_l^*\right]
 \le 2\sqrt{\sum_{h>0}h^2X_h}\sqrt{\sum_{h>0}h^2Y_h}.
$$
Indeed the off-diagonal terms in each square occur twice, once for each order. The two sums under the radicals are frequency variances, since each positive separation counts one unordered pair. The Fourier coefficients belong to $\ell^1$ by weighted Cauchy–Schwarz with weights $1+i^2$. Thus Parseval, taking absolute values at each nonzero product frequency, and all nonnegative rearrangements are justified. The shift $l=0$ drops out before taking absolute values.

For fixed $l\ne0$ the square bracket is exactly
$$
 2\sum_{h\ge |l|}C_{h,l}-(|l|-1)^2D_l^*
 -\sum_{1\le h<|l|}\|z^{(l)}-T_h z^{(l)}\|_2^2 .
$$
This identity keeps track of every term used in the first pairing. In the other pairing, the sequences $x_i x_{i+h}$ and $y_{i-l}y_{i+h-l}$ have squared norms $X_h,Y_h$. For $0<|l|\le h$, excluding the two exceptional pairs of signs, this gives $m_h$ copies of $\sqrt{X_hY_h}$ inside the outer factor two.

* **Separation two.** Fix one sign of $l=\pm2$. Set $Z_r=\sum_{i\equiv r\bmod 4}z_i^{(l)}$. Each forward edge of length two occurs once in either $Z_0Z_2$ or $Z_1Z_3$. Completing the two bipartite graphs can only increase the sum. Hence
$$
 2C_{2,l}\le 2(Z_0 Z_2+Z_1 Z_3)
 \le \sum_r Z_r^2=D_l^*+2\sum_{j\ge1}C_{4j,l}.
$$
The negative diagonal term in the identity cancels the $D_l^*$ for this sign. Both signs together contribute **two additional copies** of $\sqrt{X_{4j}Y_{4j}}$ inside the outer factor two. This is in addition to the original terms for $h=4j$.

* **Separation one.** Put $a_i=x_ix_{i+1}$ and $b_i=y_iy_{i+1}$. The ordered pairs $(i,i-1),(i,i+1)$ are distinct and have opposite parity. The sum of $a_i b_j$ over these pairs is bounded by the dot product of the even and odd totals of $a$ with the odd and even totals of $b$. The squared norm of the first vector is at most $A_x=X_1+2\sum_{j\ge1}X_{2j}$. Indeed, for each $j$, the cross sum $\sum_i a_i a_{i+2j}$ equals $\sum_i w_iw_{i+1}$ for $w_i=x_i x_{i+2j}$, bounded by $\sum_i w_i^2=X_{2j}$. The second vector gives $A_y$ in the same way.

Applying Cauchy–Schwarz to the components $\sqrt{A_x}$ and $\sqrt{b_h^* X_h}$ and their $y$ counterparts gives the following coefficients for each squared norm.

| Separation $h$ | Ordinary shifts $m_h$ | From separation one | From separation two | Total | Available $h^2$ |
|---|---:|---:|---:|---:|---:|
| 1 | 0 | 1 | 0 | 1 | 1 |
| 2 | 2 | 2 | 0 | 4 | 4 |
| 3 | 6 | 0 | 0 | 6 | 9 |
| 4 | 8 | 2 | 2 | 12 | 16 |

For $h\ge5$ the total is at most $2h+4<h^2$. This proves (3), including convergence of the last Cauchy–Schwarz bound.

## Equality and the physical conclusion

If $|l|\ge2$ and $D_l^*>0$, the squared difference at $h=1$ in the exact identity is positive. A nonzero constant sequence cannot be in $\ell^2(\mathbb Z)$. Hence every cross-distance between the two supports must be at most one for equality in (3). If both supports have at least two points, two points of the first support at distance $d$ leave at most $3-d$ possible integers for the second when $d\le2$, and none for $d>2$. Thus the supports must be identical consecutive pairs. Both signed separation-one correlations then vanish, even though $A_xA_y>0$. This rules out equality. Conversely, with a singleton support and all cross-distances at most one, both sides of (3) vanish.

Let $A=\|D_\nu u\|_2^2$, $B=\|D_\nu v\|_2^2$. The scalar product of $(\sigma_x,\mu_x)$ and $(\sigma_y,-\mu_y)$ gives the required upper bound $\sqrt{AB}$. If $A=0$, the first function has its only mode at $-\nu\in\mathbb Z$. Equality in (1) allows the second function to occupy that index and its two neighbors, as follows directly from Parseval. The reverse case is symmetric. In particular, taking $\nu=0$, $u=1$, $v=\sqrt2\cos t$ gives equality in (1). The exact energy difference is
$$
 E_\nu(u)E_\nu(v)-k\operatorname{Var}(u\bar v)
 =(\sqrt{AB}-k)^2+k\big[(\sqrt A+\sqrt B)^2-\operatorname{Var}(u\bar v)\big].
$$
At zero difference and positive $k$, both vectors are nonzero positive multiples of one another. The singleton condition on one support forces the other to be a singleton too. Equal indices have zero product variance and are impossible. The shifted indices are one apart and have product $-k$. On $[0,1/2]$ this selects $0,-1$ in either order, with $\nu(1-\nu)=k$.

The hypotheses of [proposal #8977](https://github.com/OpenRSI-Foundation/physics-commons/issues/8977) suffice for the Floquet step. For bounded position the unit-interval integrals of $|z''|$ are uniformly bounded. Integrating the velocity over one unit interval bounds $|z'(t)|$ by $|z(t+1)-z(t)|+\int_t^{t+1}|z''|$. The invertible period map therefore has a nonzero bounded two-sided orbit and a unit-modulus eigenvalue. The resulting complexified mode has locally square-integrable second derivatives. Its two energy pairings are conjugates and positive real, so centering with $\langle q\rangle=0$ gives the stated cost bound before normalizing the two functions separately. At equality the quotient of the two single modes in the first equation fixes the drive to one harmonic of modulus $\sqrt k$.

For the proposed explicit trajectory, the coefficients of $q\bar z$ on $e^{is\nu t}$ and $e^{i\theta+is(1-\nu)t}$ are $\nu$ and $\sqrt k$, respectively. These agree with those of $kz-z''$ for either sense $s=\pm1$. Only one bounded motion is needed.

## Exact finite cross-check

I enumerated the ordered pairs of nonzero vectors in each of the following sets, with consecutive indices starting at zero and zero extension on the integer line.

| Coefficients | Pairs tested | Equalities in (3) | Violations |
|---|---:|---:|---:|
| $\{0,1\}^8$ | 65,025 | 74 | 0 |
| $\{0,1,2\}^5$ | 58,564 | 324 | 0 |

For reproduction, let $L$ be the left side of the first display with the raw integer vectors. Compute $M_x=(\sum x_i^2)(\sum i^2x_i^2)-(\sum ix_i^2)^2$ and likewise $M_y$. Homogeneity allows the exact test $L\le0$ or $L^2\le4M_xM_y$. Equality requires $L\ge0$ and $L^2=4M_xM_y$. I also tested the four-residue bound separately for both signs. All equality cases matched the support criterion above. These finite tests check the arithmetic on the stated grids only.

## Related results and limits of the search

The [pinned note by Zhang and Cui, §§1–3](https://github.com/DelicateNorman/rotating-saddle-threshold/blob/054f0e18976f579bed6bcca615f38a10c3eade46/proof.tex) already gives the variational reduction, the rotating upper bound and a scalar argument for fixed axes. Its scalar estimate covers the diagonal case of (1) at zero shift for real functions. The general two-function estimate with a common shift is the point that requires a separate proof here.

I checked related results on centered products, bilinear Sobolev inequalities and magnetic interpolation on the circle.

* [Rieffel's standard-deviation inequality](https://arxiv.org/abs/1208.4072) uses supremum norms for the undifferentiated factors. [Léka, Theorem 1](https://arxiv.org/pdf/1611.00963#page=2), treats real random variables with Hölder-compatible exponents. For output and uncentered factors in $L^2$, the centered factors there have exponent $\infty$. A direct bound of that norm by the derivative with constant one already fails for $\cos t$, whose supremum is one and normalized derivative norm is $1/\sqrt2$.
* [Bernicot, Maldonado, Moen and Naibo, §1, (1.6)–(1.9)](https://arxiv.org/pdf/1104.3942#page=2), discuss oscillation relative to a product of local averages and bilinear Sobolev scaling. These estimates leave the sharp constant for the centered periodic product undetermined.
* [Dolbeault, Esteban, Laptev and Loss, *Magnetic rings*, (2) and Theorem II.1](https://arxiv.org/pdf/1801.03810#page=2), give a sharp single-function interpolation inequality for the same shifted derivative on the normalized circle. Even at $p=4$, its displayed functional involves one $L^4$ norm and lacks the mixed mean subtraction in (1).

I found no earlier proof of the full estimate (1) in the public sources examined. Equivalent formulations under different terminology or unindexed submissions could have been missed.

## Revisions

The shift count is now denoted by $m_h$, the unnormalized quadratic energy is defined in Section 1, and the last paragraph includes an explicit attaining solution for both signs of rotation. No estimate depends on the auxiliary geometric route described in the trace.
