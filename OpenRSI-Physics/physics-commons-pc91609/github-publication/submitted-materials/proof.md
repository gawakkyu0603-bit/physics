# A single phase mask attains the full asymptotic receiver optimum

**Answer to [PC-91609](https://github.com/OpenRSI-Foundation/physics-commons/issues/15812).** The two numbers satisfy
$$
                              P=A.
$$
The equality concerns the stated limsups. The construction can enlarge the array substantially.

## 1. Reduction and outline

I use [Zhang and Cui's fixed proof](https://github.com/DelicateNorman/single-mask-resolution/blob/9cd4e41a24df22b436d5e3ced9897aadac59fc22/proof.md), abbreviated ZC. Write $D=2N+1$, $B=D/2$ and
$$
 S(f)=\sum_{f(v)=0}|f'(v)|^2
$$
over distinct zeros on one circle, with $S(0)=0$. By ZC §§2–4, $P_N$ is the supremum of $S(f)/4$ for $|c_n|=D^{-1/2}$ in $f(v)=\sum_{|n|\le N}c_n e^{inv}$. Also $A$ is the supremum, over finite sizes and finite families, of
$$
 \frac1{4B^3}\sum_{j=0}^{J-1}S(f_j),\qquad
 f_j(v)=\sum_{|n|\le N}c_{j,n}e^{inv},\qquad
 \sum_j|c_{j,n}|^2=1/D.                                           \tag{1}
$$
These results already account for adjustment by the unknown centroid and the order of the information limits. They give $P\le A$. For the reverse inequality, fix a family in (1). We can assume all rows are real-valued. Indeed replacing a row by its real and imaginary parts changes its power at $n$ to $(|c_{j,n}|^2+|c_{j,-n}|^2)/2$ in total, preserving the summed budgets. Each original real-angle zero contributes its full slope square to the two parts together, and there may be more zeros. Omit identically zero rows.

We construct a real mask response on $DML$ channels, for large odd integers $M,L$, with
$$
 \liminf \frac{S(\text{response})}{(ML)^3}\ \ge\ \sum_j S(f_j)       \tag{2}
$$
along a sequence. The first enlargement groups the frequencies of the real products $2\cos(rv) f_j(Mv)$. Almost all groups have a large prime divisor unique to each positive frequency within its group. This arithmetic property allows an array of labeled copies whose Fourier coefficients have nearly constant modulus for every frequency in the group. The second enlargement places the copies at separated angles. We round the coefficients to the required modulus and control the effect on simple real zeros. None of the output labels of (1) are needed in the resulting measurement.

## 2. A simultaneous Fourier construction

Write $e(t)=e^{2\pi i t}$, $e_m(t)=e(t/m)$. All finite Fourier transforms here use the negative sign and the unitary normalization $m^{-1/2}$ on $m$ points. For errors we use **mean** squared modulus on each finite group. Write $\mathbb T=\mathbb R/\mathbb Z$ with probability measure.

**Lemma.** Fix the numbers of rows $J$ and columns $d$, and complex entries $a_{ji}$ with $\sum_{j=0}^{J-1}|a_{ji}|^2=1$ for $1\le i\le d$. Let $k_1,\ldots,k_d$ be positive integers. Suppose each $k_i$ has an odd prime divisor $p_i$ dividing none of the other $k$'s. As $\min_i p_i\to\infty$, there exist odd sizes $m$, labels $j_l$ and real angles $\theta_l$ for $0\le l<m$ such that the label proportions are $1/J+o(1)$ and for each $i$
$$
 Z_i(b)=\frac1{\sqrt m}\sum_{l=0}^{m-1}
      \sqrt J\, a_{j_l i}\exp(i k_i\theta_l)e_m(-bl),
 \qquad
 \frac1m\sum_{b=0}^{m-1}(|Z_i(b)|-1)^2=o(1).                  \tag{3}
$$
The errors can be taken uniform in the $k_i$ subject to the indicated lower bound on the primes. The auxiliary size $m$ is unrestricted.

### 2.1. Selective evolution by quadratic phases

First fix all the $k_i,p_i$. We explain how to apply a different Fourier multiplier to each column. On $\mathbb T^d$ let $V_i$ be the unitary operator with Fourier multiplier
$$
                             e(-b_i^2/p_i),\qquad b\in\mathbb Z^d .
$$
Let $j(t),\omega(t)$ be any label and real angle, piecewise constant on a finite rectangular grid, and set
$$
                  A_i(t)=\sqrt J\,a_{j(t)i}\exp(i k_i\omega(t)).
$$
We will realize, to arbitrary accuracy, the error $\int_{\mathbb T^d}(|V_i A_i|-1)^2$ in (3), simultaneously with the label proportions of $j(t)$.

For every coordinate $s$ choose an integer $\lambda_s$ with
$$
 \lambda_s\equiv0\pmod{k_i}\ (i\ne s),\qquad
 \lambda_s\equiv k_s/p_s\pmod{k_s}.
$$
This is possible by the two-modulus congruence criterion applied to $k_s$ and the least common multiple of the other integers. Their gcd divides $k_s/p_s$ by the prime assumption. Use one for an empty least common multiple. Let $H$ be the least common multiple of all $k_i$. Choose distinct arbitrarily large odd primes $P_s>H$. Take $1\le c_s\le H$ congruent to $-\lambda_s P_s$ modulo $H$ and $q_s$ with $4q_sc_s\equiv1\bmod P_s$. In particular
$$
 b_{is}=\frac{c_s+\lambda_s P_s}{k_i}\in\mathbb Z,\qquad
 4k_i q_s b_{is}\equiv1\bmod P_s,\qquad
 \frac{b_{is}}{P_s}\to\frac{\lambda_s}{k_i}.                     \tag{4}
$$

Use $m=\prod_s P_s$, identifying the cyclic group with the product by $l\mapsto(l_s=l\bmod P_s)_s$. This permutes the Fourier indices on the dual group. At $t_l=(l_s/P_s)_s$ choose
$$
 j_l=j(t_l),\qquad \theta_l=\omega(t_l)+2\pi\sum_s q_s l_s^2/P_s .
$$
For the factor $e_{P_s}(k_i q_s l_s^2)$ the unitary Fourier transform at $\nu_s$ is a constant of modulus one times $e_{P_s}(-b_{is}\nu_s^2)$. This follows by completing the square, with constant modulus one by Parseval. Multiplying the input by a character $e_{P_s}(a_s l_s)$ therefore multiplies the transformed chirp by
$$
               e_{P_s}(2 b_{is}\nu_s a_s-b_{is}a_s^2).
$$
As $\nu_s$ runs through the grid, $2b_{is}\nu_s$ permutes it. Thus for any fixed trigonometric polynomial in place of $A_i$, the output, after removal of the unit-modulus factor and permutation, is the sampled polynomial with each coefficient multiplied by $\prod_s e_{P_s}(-b_{is}a_s^2)$. By (4) this multiplier converges to $e(-a_i^2/p_i)$. This proves the asserted convergence of errors for trigonometric polynomials. For the given piecewise constant $A_i$ use $L^2$ approximation by such polynomials. The mean square of the input approximation error on the grids tends to the corresponding integral by Riemann integrability. Unitarity and the Lipschitz property of absolute value give convergence of the root-mean-square errors. Label proportions converge by the same grid sampling. This step takes $\min_s P_s\to\infty$ with the smaller primes and frequencies fixed.

### 2.2. Filling the output intervals

For each coordinate write $r_i=\lfloor p_i t_i\rfloor$ using representatives in $[0,1)$. Split $0,\ldots,p_i-1$ into $J$ consecutive blocks of as nearly equal sizes as possible and let $b_i(r_i)\in\{0,\ldots,J-1\}$ index the block. We take the primes larger than $J$. Put
$$
 j(t)=\sum_i b_i(r_i)\pmod J,\qquad
 \omega(t)=\sum_i\omega_i(r_i,j(t)).
$$
On any slice varying $r_i$ alone the labels run once through all $J$ values by blocks, and their proportions are $1/J+O(1/p_i)$. All the angle terms other than the $i$th are constant within each such block.

The operator $V_i$ acts on that coordinate by a cyclic convolution, since its multiplier is periodic modulo $p=p_i$. On the $p$ cells its matrix has entries
$$
                 p^{-1/2}\zeta\,e_p(d_p(r-s)^2),
                 \qquad 4d_p\equiv1\bmod p,\quad |\zeta|=1 .
$$
Indeed this is the inverse discrete Fourier sum of $e_p(-b^2)$ divided by $p$, by completing the square as before. Consequently the output moduli are those of the unitary $p$-point Fourier transform of the input multiplied at $s$ by $e_p(d_p s^2)$, up to a permutation.

Fix this column and let $w_j=|a_{ji}|^2$, $\alpha_j=\sum_{j'<j}w_{j'}$. At $s=s_0+r$ in a block starting at $s_0$ of size $m_0$, choose the real angle $\omega_i(s,j)$ so that
$$
 \exp(i k_i\omega_i(s,j))=
 e_p(-d_p s^2)\, e\left(\alpha_j r+\frac{w_j r^2}{2m_0}\right),
 \qquad 0\le r<m_0.                                               \tag{5}
$$
This prescription works for every assignment of the other coordinates. Their angle terms merely supply constant phases on the blocks. After multiplication by the compensating chirp, the block labeled $j$ therefore contributes at Fourier index $\nu$ a number of modulus
$$
 \sqrt{\frac{Jw_j}{p}}\,
 \left|\sum_{r=0}^{m_0-1}
       e\left((\alpha_j-\nu/p)r+\frac{w_j r^2}{2m_0}\right)\right|. \tag{6}
$$

Discard zero weights. At frequencies $\nu/p$ separated from the interval endpoints on the circle by a fixed positive distance, the unique block with $\nu/p\in(\alpha_j,\alpha_j+w_j)$ contributes modulus $1+o(1)$ and every other block contributes $o(1)$. In fact the latter sums before normalization are bounded by summation by parts because the consecutive phase increments in cycles are monotone and bounded away from integers. For the selected block complete the square at $r_*=(\nu/p-\alpha_j)m_0/w_j$. On $|r-r_*|\le C\sqrt{m_0/w_j}$ the sum divided by $\sqrt{m_0/w_j}$ is, up to an overall phase, a Riemann sum for $\int_{-C}^C e(v^2/2)\,dv$. On either tail the normalized error is $O(1/C)$ uniformly for large $p$. Indeed the increments $w_j(r+1/2-r_*)/m_0$ stay away from $\pm1$ and have modulus at least a constant times $C\sqrt{w_j/m_0}$ on that tail. The reciprocal of $1-e(\text{increment})$ has constant real part and monotone imaginary part there. This gives the estimate by telescoping as in ZC §5. The limiting Fresnel integral has modulus one. The prefactor then gives $\sqrt{Jm_0/p}\to1$.

The intervals exhaust the unit circle. Sending the discarded distance to zero proves that the lower limit of the mean output modulus is at least one. The mean squared modulus tends to one by Parseval since the blocks have sizes $p/J+O(1)$. Thus the mean squared deviation of the modulus from one tends to zero. These estimates are uniform in the slice, in permutations of the labels by blocks, and in the constant phases. The bounds involve only the fixed weights and $J$, once the primes are large. Applying §2.1 with sufficiently large auxiliary primes proves the lemma.

## 3. Angularly separated copies

Let $M$ tend to infinity through odd primes. The $DM$ consecutive centered frequencies are $nM+r$ for $|n|\le N$, $|r|\le(M-1)/2$. For $1\le r\le (M-1)/2$ the real responses
$$
                     F_{j,r}(v)=2\sqrt D\,\cos(rv) f_j(Mv)
$$
use one group of frequencies $nM\pm r$. There are $d=D$ positive frequencies in this group, namely $r$ and $nM\pm r$ for $1\le n\le N$. List them in this order as $k_i$. Their coefficients are $a_{ji}=\sqrt D\,c_{j,n}$ with the corresponding $n\ge0$, independent of $M,r$. The negative ones have the conjugate coefficients.

For all but $o(M)$ groups we can apply the lemma with minimum prime tending uniformly to infinity. Indeed fix a threshold $T>2N$. The number of integers in $[1,DM]$ with no prime divisor above $T$ is at most $(1+\log_2(DM))^{\pi(T)}=o(M)$ by counting prime exponents. All positive frequencies are distinct across the groups. Any prime above $T$ dividing one of the $k_i$ differs from $M$ and cannot divide another in that group. Otherwise, adding or subtracting to cancel $r$ would give a multiple $hM$ divisible by this prime with $0<|h|\le 2N$. Letting $T$ increase sufficiently slowly proves the assertion. Call the retained groups good and omit also the $r=0$ frequencies.

For each good $r$ choose $m_r,j_{r,l},\theta_{r,l}$ by the lemma, with errors tending uniformly to zero. Choose shifts $\phi_r$ making the finitely many angles
$$
              x_{r,l}=\phi_r+2\pi l/m_r\quad(0\le l<m_r)
$$
distinct modulo $2\pi$, which requires only avoiding finitely many values at each step. Now take $L$ odd tending to infinity at fixed $M$. With
$$
 H_L(x)=L^{-1/2}\sum_{|b|\le(L-1)/2} e^{ibx},
$$
form the real polynomial
$$
 F_0(x)=\frac1{\sqrt{DM}}\sum_{r\ {\rm good}}\sum_{l=0}^{m_r-1}
 \sqrt{\frac{J}{m_r}}\,H_L(x-x_{r,l})
 F_{j_{r,l},r}\big(L(x-x_{r,l})+\theta_{r,l}\big).               \tag{7}
$$
The frequencies lie in the $DML$ consecutive centered channels. At $k_i L+b$, $|b|\le(L-1)/2$, only the group containing $k_i$ contributes. Its coefficient is
$$
        \frac{e^{-i(k_i L+b)\phi_r}}{\sqrt{DML}}\,Z_i(k_i L+b)
$$
using that group's periodic (3). The negative frequencies are paired by conjugation.

Round all coefficient magnitudes to $1/\sqrt{DML}$, retaining phases and choosing positive coefficients at zeros, including missing channels. The result $F$ remains real and meets the exact single-mask requirement. For $E=F-F_0$ and the probability measure $dx/(2\pi)$,
$$
                \lim_{M\to\infty}\limsup_{L\to\infty}\|E\|_2^2=0.   \tag{8}
$$
Indeed Parseval counts the fraction of missing groups' channels (including $r=0$), which tends to zero, and the remaining mean squared deviations of $|Z_i|$ from one. At fixed $M$ the average over $b$ converges to the periodic average in (3), regardless of the starting index.

## 4. Stability of the slope sum

Put $q=ML$. For a single summand of (7) write $a=(r,l)$, $x_a=x_{r,l}$, $\theta_a=\theta_{r,l}$, $j_a=j_{r,l}$ and $u=L(x-x_a)$. The summand equals
$$
 G_a(x)=C_a h_L(u)\cos\big(r(u+\theta_a)\big)f_{j_a}\big(M(u+\theta_a)\big),
 \qquad C_a=2\sqrt{\frac{JL}{M m_r}},\qquad
 h_L(u)=\frac{H_L(u/L)}{\sqrt L}=\frac{\sin(u/2)}{L\sin(u/(2L))}.
$$
Removable values are taken by continuity. For $i=0,1,2$ we have
$$
                       q^{-i}\|G_a^{(i)}\|_\infty\le C C_a          \tag{9}
$$
by the finite Fourier sums, with $C$ depending only on the fixed family. The same convention on $C$ applies below.

For each simple zero $z$ of $f_{j_a}$ on one circle consider all $q$ points $x_*$ on the circle given by
$$
 u_*=(z+2\pi k)/M-\theta_a,\qquad -\pi L\le u_*<\pi L,\qquad
 x_*=x_a+u_*/L.
$$
They are zeros of $G_a$ with scaled slope
$$
 d_*=\frac{|G_a'(x_*)|}{q}
 =C_a |h_L(u_*)\cos(r(u_*+\theta_a)) f_{j_a}'(z)|.
$$
For these $q$ samples the squared envelope times the squared cosine sums to $M/2$ exactly. In fact for fixed $k\bmod M$ the $L$ values of $h_L^2$ sum to one by orthogonality of the $L$ characters in $h_L$ under $u\mapsto u+2\pi$. The cosine is constant in each such class, and its square averages to $1/2$ over the $M$ classes since $2r\not\equiv0\bmod M$. Thus the full list, with multiplicity across summands for now, gives
$$
 \frac1q\sum_* d_*^2
   =\sum_{r\ {\rm good}}\frac{2J}{M m_r}\sum_{l=0}^{m_r-1} S(f_{j_{r,l}})
      \longrightarrow \sum_j S(f_j)                               \tag{10}
$$
by the label proportions and the number of good groups. Multiple zeros of the rows contribute zero.

Keep only $|u_*|\le R$ for a fixed $R\ge 1$. The loss in (10) is at most $C/R$. Indeed $|h_L(u)|\le C/(1+|u|)$ on the indicated half-open period and the grid spacing is $2\pi/M$, so the omitted sum of $h_L^2$ for each $a,z$ is at most $CM/R$. Each $a$ now has at most $CM(R+1)$ retained points, so
$$
                     \frac1q\sum_{*\ {\rm kept}} C_a^2\le C(R+1).  \tag{11}
$$
For sufficiently large $L$ at fixed $M,R$, these points have disjoint windows $I_*=\{|x-x_*|\le\kappa/q\}$ in circle distance with a fixed $\kappa>0$ depending only on the family. For a given summand use the minimum spacing of distinct simple zeros of each fixed row including periodic translates. For distinct summands the finitely many centers $x_a$ at fixed $M$ are separated, and $R/L$ tends to zero.

On each such window define
$$
 \epsilon_*=\sup_{I_*}\left(|F-G_a|+q^{-1}|F'-G_a'|\right).
$$
Then
$$
        \lim_{M\to\infty}\limsup_{L\to\infty}
                       \frac1q\sum_{*\ {\rm kept}}\epsilon_*^2=0. \tag{12}
$$
For $E$ the squared local supremum of $|E|+|E'|/q$ is bounded by
$$
 C_\kappa q\int_{I_*}\left(|E|^2+q^{-2}|E'|^2+q^{-4}|E''|^2\right)dx
$$
by the elementary one-dimensional Sobolev inequality after rescaling the interval. Sum over disjoint windows and use Parseval with degree at most $Dq/2$ and (8). For the other summands of $F_0$, these windows stay a positive distance from their centers at fixed $M$ for all sufficiently large $L$. By the sine quotient for $H_L$ we have $|H_L|+|H_L'|/L=O_M(L^{-1/2})$ there. Thus their combined contribution to the scaled local norm tends to zero, with the number of retained points bounded independently of $L$ at fixed $M,R$. This proves (12).

Finally take $\eta>0$ small with $\eta^2<\kappa$. Discard retained points where $d_*<\eta C_a$ or $\epsilon_*>\eta^4 C_a$. The first loss in (10) is at most $C(R+1)\eta^2$ by (11), and the second tends to zero for fixed $\eta,R$ by (9) and (12). At every remaining point use the coordinate $t=q(x-x_*)$ on $|t|\le\eta^2$. By (9) the derivative of $G_a$ in this coordinate varies by at most $C\eta^2 C_a\le C\eta d_*$. Its endpoint values have opposite signs and magnitudes at least $(1-C\eta)\eta^2 d_*$. The error bound $\eta^4 C_a$ preserves these signs for small $\eta$. Consequently the real function $F$ has a zero in this interval with $|F'|/q\ge(1-C'\eta)d_*$. All these zeros are distinct.

It follows from (10)–(12) that
$$
 \liminf_{M\to\infty}\liminf_{L\to\infty}\frac{S(F)}{(ML)^3}
 \ \ge\ (1-C'\eta)^2
             \left(\sum_j S(f_j)-C/R-C(R+1)\eta^2\right).
$$
First let $\eta\downarrow0$, then $R\to\infty$. This proves (2) by diagonal selection. The enlarged value of $B$ is $BML$, so ZC's fixed-size formula gives $P\ge\sum_j S(f_j)/(4B^3)$ for every (1). Hence $P=A$. In particular ZC's strict lower bound $A>0.25207$ also holds for $P$. The construction uses one fixed mask at each chosen size and needs no knowledge of the input parameters. It asserts neither finite-size equality nor a numerical value for the common supremum.

## 5. Removing the subsequence

In fact $P_N/(N+1/2)^3\to A$. For fixed starting family and fixed $M$, take an arbitrary odd target size $D'=2N'+1$ tending to infinity and let $L$ be the largest odd integer at most $D'/(DM)$. Retain the above $F$ on its centered $DML$ channels, multiply it by $\sqrt{DML/D'}$, and put equal positive coefficients $1/\sqrt{D'}$ in all remaining channels. Call the resulting real mask response $F_*$. By Parseval
$$
 \|F_*-F\|_2^2=
       (1-\sqrt{DML/D'})^2+\frac{D'-DML}{D'}=O(1/L)
$$
since $0\le D'-DML<2DM$. Thus (8) still holds with $F_*-F_0$, using $D'\to\infty$ for the inner limit. In (12) we only need degree $O_D(q)$, which still holds. All comparisons with the $G_a$ therefore apply to $F_*$, and $D'/(DML)\to1$ in the inner limit. For each fixed $M$ these masks cover every sufficiently large odd size. Taking the lower limit in $N'$ first, and then sending $M$ to infinity as in §4, gives
$$
 \liminf_{N'\to\infty}\frac{P_{N'}}{(N'+1/2)^3}
                     \ \ge\ \frac{\sum_j S(f_j)}{4B^3}.
$$
Take the supremum over (1) to conclude.
