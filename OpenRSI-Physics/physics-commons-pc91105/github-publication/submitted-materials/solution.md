# Alternating or paired baths maximize heat input on the harmonic ring

**A computer-assisted proof for [PC-91105, Issue 9729](https://github.com/OpenRSI-Foundation/physics-commons/issues/9729).**

**Theorem.** With unit masses, $\kappa,a,\gamma>0$, $b\ge0$, $T_H>T_C>0$, and a periodic assignment of these two temperatures as in the problem, the limiting normalized input satisfies

$$
   J(\sigma)\le \max\{J(+-),J(++--)\}.
$$

Only a maximizing candidate, up to translation and repetition, attains equality. This includes both candidates when their inputs agree. No restriction on the hot fraction or on the finite word length is needed. We make no assertion about the number of switches on general parameter paths.

The main observation is that an individual Fourier mode can beat both candidate modes. A binary sequence, however, cannot place its power arbitrarily. Two nonnegative products of binary spins give enough control to use a cubic polynomial below the response. We evaluate the response by a scalar root with a unique positive branch and certify the polynomial comparison on a compact four-dimensional domain. In a small corner where the margin vanishes we instead use explicit Fourier coefficient bounds.

The full check requires the C++ verifier and the exact Python check in Section 7. The supplementary numerical diagnostics have no role in the proof.

## 1. Reduction to a spectral average

We recall the temperature multiplier from Sections 2–3 of [Zhang and Cui's pinned note](https://github.com/DelicateNorman/harmonic-bath-patterns/blob/cf6ef0da28009a68caa57e9e6ec26cf977227e89/proof.tex), giving the derivation to fix the normalization. Write $s_j=1$ at a hot site and $s_j=-1$ at a cold one. For a period $m$ let

$$
 \widehat s(q)=m^{-1}\sum_{j=0}^{m-1}s_j e^{-iqj},
 \qquad q=2\pi n/m,\quad 0\le n<m .
$$

For a finite ring repeated an integral number of times, the dynamical modes are damped oscillators with squared frequencies

$$
 X(k)=\kappa+2a(1-\cos k)+2b(1-\cos 2k).
$$

They are strictly stable, so a unique stationary Gaussian covariance exists. For two modes $k,l$ in unitary Fourier coordinates with the second mode conjugated, denote their position-position, velocity-position and velocity-velocity covariances by $Q_*,R_*,P_*$. With $X=X(k),Y=X(l)$, stationarity gives the position-velocity covariance $-R_*$ and

$$
  P_*=(X+Y)Q_*/2,\quad 2\gamma R_*=(Y-X)Q_*,
  \quad 2\gamma P_*=(X-Y)R_*+2\gamma\widehat T(k-l).
$$

Here $\widehat T$ uses the same average convention as $\widehat s$. It follows that $P_*=H(k,l)\widehat T(k-l)$ where

$$
  H(k,l)=\frac{2\gamma^2(X+Y)}{(X-Y)^2+2\gamma^2(X+Y)}.
$$

Thus the linear map from temperatures to the diagonal of the velocity covariance multiplies the frequency $q$ by the ring-mode average of $H(k,k+q)$. For the fixed word only its $m$ frequencies occur. Continuity gives the limiting multiplier, with $x=\cos q$,

$$
 h(x)=\int_0^{2\pi}H(\theta-q/2,\theta+q/2)\,\frac{d\theta}{2\pi}.
$$

It depends only on $x$ by periodicity and symmetry, and $h(1)=1$. The mean of $T_j-\mathbb E v_j^2$ vanishes, the hot indicator is $(1+s_j)/2$, and the temperature is a constant plus $(T_H-T_C)s_j/2$. Consequently

$$
 J(\sigma)=\frac14\left[1-\sum_q|\widehat s(q)|^2 h(\cos q)\right]. \tag{1}
$$

The weights sum to one. The alternating and paired words concentrate them at $x=-1$ and $x=0$, respectively.

## 2. A cubic comparison for arbitrary periods

Write $\mathcal E$ for expectation under the weights in (1), and $C_n=m^{-1}\sum_i s_i s_{i+n}$. Then $\mathcal E\cos(nq)=C_n$. Two useful inequalities are

$$
\begin{aligned}
 2\mathcal E[x(1+x)]&=1+2C_1+C_2
   = m^{-1}\sum_i(s_i+s_{i+1})(s_i+s_{i-1})\ge0,\\
 2\mathcal E[x(1+x)(2x-1)]&=1+C_1+C_2+C_3
   = m^{-1}\sum_i(s_i+s_{i+1})(s_i+s_{i+3})\ge0 .
\end{aligned}
$$

Each product is zero or four. Let $L$ be any increasing affine rescaling of $h$ and put $A=L(-1), B=L(0)$. For a real $c$ independent of $x$ define

$$
 g_c(x)=
 \begin{cases}
 c x(1+x), & c\ge0,\\
 c x(1+x)(1-2x), & c<0 .
 \end{cases}
$$

It suffices to prove

$$
 L(x)\ge\min(A,B)+g_c(x)\quad(-1\le x\le1). \tag{2}
$$

Indeed $\mathcal E g_c\ge0$ by the preceding two inequalities. In the numerical certificate $c$ is either zero or $L'(0)$, with the choice depending only on the physical parameters. Strictness in (2) for $x\notin\{-1,0\}$ forces a maximizing word to have spectrum supported on $\pi,\pm\pi/2$ modulo $2\pi$. In that case $s_i+s_{i+2}=2\widehat s(\pi)(-1)^i$, interpreting an absent coefficient as zero. Its left side lies in $\{-2,0,2\}$. If the coefficient has absolute value one, Parseval gives alternation. Otherwise it is zero and $s_{i+2}=-s_i$, giving pairs.

## 3. Evaluating the response without quadrature

Normalize by

$$
 D=\kappa+2(a+b),\qquad p=\frac{a}{a+b},\qquad z=\frac{2(a+b)}D,\qquad
 \lambda=\frac{\gamma\sqrt D}{\sqrt2(a+b)} .
$$

Thus $0<p\le1$, $0<z<1$, $\lambda>0$. By evenness and periodicity choose $q\in[0,\pi]$. Put $u=zp$, $v=z(1-p)$, $t=\cos\theta$, $c_q=\cos(q/2)=\sqrt{(1+x)/2}$, and

$$
 \begin{aligned}
 V(t)&=1-u c_q t-v x(2t^2-1),\\
 P&=p^2(1-x),\qquad Q=8(1-p)^2(1-x^2),\qquad
 \alpha=\sqrt P,\quad\beta=\sqrt Q,\\
 Z(t)&=\lambda^2V(t)+(1-t^2)(\alpha+\beta t)^2 .
 \end{aligned}
$$

For $X_\pm=X(\theta\pm q/2)$ the trigonometric difference formula gives $X_++X_-=2DV$ and $(X_+-X_-)^2=8(a+b)^2(1-t^2)(\alpha+\beta t)^2$. Thus $h=\langle\lambda^2 V/Z\rangle_\theta$. In particular $V\ge1-z>0$. Define

$$
 \begin{aligned}
 f^2&=\tfrac12\left(1-vx+\sqrt{(1-vx)^2-u^2(1+x)/2}\right),\qquad f>0,\\
 d&=u c_q/(2f),\qquad C=f^2+2vx,\qquad
 j=v(1+x)/f,\qquad R=2v+j^2 .
 \end{aligned}
$$

Then $f>d\ge0$, $f^2+d^2=1-vx$, $\beta d=\alpha j$ and $(f+j)^2=C+R$. Also $d^2\le u/2$ because $fd=u c_q/2$, hence $C=1+vx-d^2>0$.

Let $G^2>\max(P,Q)$ be the unique solution of

$$
 r=P/G^2,\qquad W=\sqrt{C+rR},\qquad F=f+rj+W,\qquad
 (1-r)\sqrt{G^2-Q}=\lambda F . \tag{3}
$$

The left side increases from zero to infinity and the right side is positive and nonincreasing. Set $Y=\sqrt{G^2-Q}$ and $H_0=(\alpha\beta-\lambda Yd)/G$. Equation (3) is equivalent on this branch to

$$
 (Y-\lambda f)^2=\lambda^2 C+r(Y+\lambda j)^2,\qquad Y>\lambda f .
$$

Indeed the quadratic in $Y$ has larger root $\lambda F/(1-r)$ and is negative at $Y=\lambda f$. By expansion, using $G^2=Y^2+\beta^2$, this gives

$$
 Z(t)=[\lambda(f-dt)-Y(1-t^2)]^2+(1-t^2)(Gt+H_0)^2 .
$$

More explicitly, subtracting $Z(t)$ from the right side gives $(1-t^2)[(Y-\lambda f)^2-\lambda^2 C-r(Y+\lambda j)^2]$. For $\xi=e^{i\theta}$ the function

$$
 \xi^2\big[\lambda(f-dt)-Y(1-t^2)-i\sin\theta\,(Gt+H_0)\big]
$$

is a polynomial in $\xi$ of degree at most four with constant term $(Y+G)/4$. Its squared modulus is $Z(t)>0$. To see that it has no zeros inside the circle, first continuously scale $\alpha,\beta$ together to zero keeping the other input data $f,d,j,C,R$ fixed and recomputing (3). This preserves $\beta d=\alpha j$ and the factorization. Next decrease $z$ continuously to zero with $\alpha=\beta=0$. The unique root varies continuously and the circle stays zero-free. At the end the polynomial equals the constant $\lambda$. The zero count is therefore zero throughout. Averaging the log modulus, e.g. by the harmonic mean value property, gives $\langle\log Z\rangle=2\log((Y+G)/4)$.

Differentiate with respect to $\lambda$ at fixed $p,z,x$. All functions are smooth by strict positivity and the positive derivative of the residual in (3). It follows that $h=\lambda Y'/G$. Write $w=1-Q/G^2$, $T=f+j+W$, and $\Delta=(1-r)WF+rwT^2$. Differentiating $Y=\lambda F/(1-r)$ uses $dr/dY=-2rw/Y$ and

$$
 2\left(\frac1{1-r}+\frac{F_r}{F}\right)
 =\frac{T^2}{(1-r)WF},
$$

which follows from $(f+j)^2=C+R$. Consequently

$$
  h=\frac{\sqrt w(1-r)WF}{\Delta},\qquad
  \frac h\lambda=\frac{F^2 W}{G\Delta}. \tag{4}
$$

### Why a constant spectral bound would fail

For example, fix $p=2/5$ and let $z,\lambda$ approach zero from above. In (3), $G^2$ tends to $\max(P,Q)$ since its left side increases from zero and $F$ remains bounded. At $x=-1$ formula (4) then gives $h/\lambda\to 1/(\sqrt2 p)$. Near $x=0$, where $Q>P$, it gives $h/\lambda\to 2\sqrt Q/(Q-P)$. At zero the latter value is $15\sqrt2/17$, smaller than $5\sqrt2/4$ at $-1$, and its derivative in $x$ is negative because $Q'(0)=0$ and $P'(0)=-p^2$. Thus some fixed small $x>0$ beats both candidate modes for sufficiently small positive $z,\lambda$. This observation concerns the unrestricted multiplier and explains why the binary inequalities in Section 2 are useful.

### Compact parameter boxes

Both charts below have $0<s\le1$. Each uses a root $\tau>\max(P_0,Q_0)$ with $r=P_0/\tau$, $w=1-Q_0/\tau$, and

$$
 (1-r)\sqrt{\tau-Q_0}=\ell F. \tag{5}
$$

* For $\lambda\le1$ take $s=\ell=\lambda$, $(P_0,Q_0)=(P,Q)$, $\tau=G^2$ and $L=h/\lambda$ given by (4). Use $c=0$ for $p\ge9/16$ and $c=L'(0)$ below.
* For $\lambda\ge1$ take $s=\lambda^{-2}$, $\ell=1$, $(P_0,Q_0)=s(P,Q)$, $\tau=G^2/\lambda^2$ and
$$
 L=\frac{h-1}{s}
   =-\frac1\tau\left(\frac{Q}{1+\sqrt w}
                 +\frac{P w\sqrt w\,T^2}{\Delta}\right).
$$
  Use $c=0$ for $p\ge11/16$ and $c=L'(0)$ below. The formula avoids subtraction of nearly equal responses.

At a shared chart or threshold boundary one may consistently choose either adjacent prescription. All subsequent box arguments concern the admissible parameters inside the closed boxes. They do not require a response at a singular artificial boundary such as $\lambda=0$.

## 4. The weak corner by exact arithmetic

For the entire cylinder

$$
 \lambda\ge1,\quad 9/16\le p\le11/16,\quad 0<z\le1/8,\quad
 0<s=\lambda^{-2}\le1/32, \tag{6}
$$

we prove the theorem directly. This handles the loss of strict margins in (2) at the joint weak limit.

Let $K_n$ be the $(n,-n)$ Fourier coefficient of $H(k,l)$, equal to its mean against $\cos(nk)\cos(nl)$ by separate evenness. It is nonnegative. On a finite ring the corresponding discrete coefficient is the velocity variance at displacement $n$ when just one bath has temperature one and all others have temperature zero. This follows by linearity of the stationary covariance, and the Riemann sum converges to $K_n$. Smoothness gives absolutely summable Fourier coefficients with all polynomial weights, so (1) becomes

$$
 J=\sum_{n\ge1} K_n D_n,\qquad D_n=\Pr(s_i\ne s_{i+n})
$$

with $i$ uniform in the word. Here we used $h(1)=1$.

We recall the bond comparison in Section 3 of the proposers' note. Put $e_i=\mathbf1_{s_i=s_{i+1}}$, $t_*= \Pr(e_i=e_{i+1}=1)$ and $\eta=\Pr(e_i=1,e_{i+2}=0)$. Compare the mismatch over $n$ bonds with the one computed by periodically repeating $e_i,e_{i+1}$. They agree for $n\le2$. For $n\ge3$ their difference in expectation has absolute value at most $2(n-2)\eta$ by a union bound on $e_j\ne e_{j+2}$. For $n=3$ the signed difference is

$$
 4t_*-2\eta-4\Pr(e_i=e_{i+1}=e_{i+2}=1).
$$

Indeed, the true mismatch is the indicator that the sum of three bond bits is even, while the reference mismatch is $1-e_{i+1}$. Expanding the parity product gives the formula. The reference scores for $00$ and $11$ are respectively the alternating input and zero. The two equally frequent mixed pairs average to the paired input. Writing $M$ for the larger of the two candidate inputs gives

$$
 M-J\ge (M-4K_3)t_*+2\left(K_3-\sum_{n\ge4}(n-2)K_n\right)\eta.
$$

Since $M\ge K_1+K_3$, it suffices that both

$$
 G_*=K_1-3K_3,\qquad D_*=K_3-\sum_{n\ge4}(n-2)K_n
$$

be positive. Equality then requires $t_*=\eta=0$, so the bond sequence has period dividing two and never has two successive ones. This gives just the candidate words.

For the explicit bounds write $U=p\cos k+(1-p)\cos2k$ and $U'=p\cos l+(1-p)\cos2l$. In this paragraph only, $U'$ denotes the function of the second angle. Directly from $H$,

$$
 \frac{2(H-1)}s=-(U-U')^2
 \sum_{n\ge0}\left(\frac{z(U+U')-s(U-U')^2}2\right)^n.
$$

In the norm given by the sum of absolute Fourier coefficients the geometric ratio is at most $z+2s\le3/16$. A term with $j$ factors of $z$ and $k$ factors of $s$ has total degree $d=2+j+2k$ in $U,U'$. It equals

$$
 \frac{\binom{j+k}k}{2^{j+k}}z^j s^k(-1)^{k+1}
 (U-U')^{2+2k}(U+U')^j . \tag{7}
$$

The functionals applied to this series yield $2G_*/s$ and $2D_*/s$. Degree two contributes $p^2/2$ to the former. In the latter no degree below four contributes, since an index of magnitude three requires at least two factors of each variable. At degree four only $U^2(U')^2$ contributes, with coefficient $z^2/2+3s$. Its contribution after applying the weights is this coefficient times

$$
 \delta=\left(\frac{p(1-p)}2\right)^2
      -2\left(\frac{(1-p)^2}4\right)^2 .
$$

`check.py` splits (6) into four closed $p$-intervals $[i/32,(i+1)/32]$, $18\le i\le21$. It bounds every remaining coefficient through $d=20$ by convolving the nonnegative Fourier coefficients of $U$ using rational interval endpoints. In (7) each signed summand uses its lower endpoint if positive and its upper magnitude if negative. Only negative lower bounds need to be charged at the maximum $Z_0=1/8,S_0=1/32$. For $2D_*/s$ a negative contribution is charged to the coefficient of $s$ if $k\ge1$ and otherwise to that of $z^2$, after removing the corresponding factor.

For the remainder $d>20$ implies $n=j+k\ge10$. At fixed $n$ the sum of the individual Fourier norm bounds is at most $4q_0^n$, $q_0=Z_0+2S_0$. A surviving diagonal index has magnitude at most $d\le2n+2$, so either weight has magnitude at most $2n+2$. The omitted contribution to $2G_*/s$ thus has absolute value bounded by

$$
 E_0=8q_0^{10}\left(\frac{11}{1-q_0}+\frac{q_0}{(1-q_0)^2}\right).
$$

For $2D_*/s$ separate terms with and without an $s$ factor. They are bounded respectively by $E_0s/S_0$ and $E_0z^2/Z_0^2$. The following are lower bounds rounded down in units of $10^{-6}$, including these deductions.

| $i$ | $2G_*/s$ | coefficient of $z^2$ in lower bound on $2D_*/s$ | coefficient of $s$ in same bound |
|---:|---:|---:|---:|
|18|147692|3819|20783|
|19|165371|4081|22359|
|20|184010|4126|22700|
|21|203591|3981|21987|

Both required signs follow.

## 5. Checking the complement by enclosing functions on boxes

The remainder of the proof is a finite verification of (2). All variable bounds are simultaneous over closed boxes with independent coordinates $p,z,s,x$. Each chart starts with $[0,1]^3\times[-1,1]$, split into 16 equal $p$ intervals. The threshold for the choice of $c$ is a boundary of this partition. Rule 0 sets aside only boxes inside (6). The other rules use the following comparisons, all with a strictly positive lower bound on the displayed difference.

* Rule 1 checks $L(x)-U-g_c(x)>0$ with $U$ any of $A$, $B$ or $B+x^2(A-B)$. Each is at least $\min(A,B)$.
* Rule 2 uses the same test with a lower bound for $L(x)$ from Section 6.
* Rule 3 divides $L(x)-A-g_c(x)$ by $1+x$. At $x=-1$ the undivided comparison holds by equality.
* Rule 4, used only with $c=L'(0)$, divides $L(x)-B-g_c(x)$ by $x^2$. If $D_2=L[0,0,x]$ is a second divided difference, the result is $D_2-c$ for $c\ge0$, and $D_2+c(1+2x)$ for $c<0$. The point $x=0$ again permits equality.
* Rules 5 and 6 use $U=B+x^2(A-B)$ with $c=L'(0)>0$. They test respectively $L[-1,x]-(1-x)(B-A)-cx>0$ and $D_2-(A-B)-c>0$. These divide the same comparison by $1+x$ or $x^2$.

Whenever the sign of $c$ is uncertain the code tests both formulas, or subdivides. All successful rules are strict off $\{-1,0\}$. Although the comparison value $U$ may vary over leaves, the function $g_c$ is fixed for the entire frequency interval at any given physical point. At a shared $p$ endpoint select the side carrying the specified prescription for all $x$.

### Affine arithmetic

The type `A` in `core.hpp` represents

$$
 a+\sum_{i=0}^3 b_i\epsilon_i+[-e,e],\qquad |\epsilon_i|\le1.
$$

Identical noise symbols throughout a box keep the dependence on its four coordinates. Put $u_x=e_x+\sum|b_{xi}|$. Linear combinations use the indicated centers and slopes. Products use first-order multiplication of centers and slopes and error $|a_x|e_y+|a_y|e_x+u_xu_y$. For inverses and square roots with center $a$ and certified lower bound $l>0$, use the value and first derivative at $a$ and errors

$$
 \frac{e+u_x^2/l}{a^2},\qquad
 \frac{e+u_x^2/(\sqrt a+\sqrt l)^2}{2\sqrt a},
$$

respectively. These follow by subtracting the linear Taylor polynomial and rationalizing the remainder. If an operand lacks a valid enclosure, the resulting enclosure cannot discharge a sign test.

For reproducibility the code assumes IEEE binary64, round-to-nearest with correctly rounded basic operations and square root, gradual underflow, and no reassociation or contraction. Here are details of the outward error allowances. Write $\varepsilon=2^{-53}$, $E=10^{-14}>89\varepsilon$. The radius sum and the final nonnegative error sums are inflated by $1+E$ and given an absolute floor term $10^{-100}$. The endpoint calculations subtract or add a further $E|a|+10^{-100}$. These cover the fewer than 40 elementary roundings along a path through any single radius or error expression, since $(1-\varepsilon)^{-40}-1<41\varepsilon$. For the reciprocal the computed positive $1/a$ is squared in the error expression. For the square root the positive sums, squares and inverses in the denominator propagate each input rounding with its multiplicity, still below the same 40-factor bound.

The rounding of the new center and four slopes is separately covered in the error term. Addition charges $E$ times their computed absolute sum. For multiplication each slope is a sum of two products, so the sum of all rounding errors including the center is at most $4\varepsilon(|a_x|+u_x)(|a_y|+u_y)$ before underflow. The code charges $E$ times this product of magnitudes. For the inverse the slope magnitudes sum to at most $1/a$, and for the square root to at most $\sqrt a/2$, since $u_x<a$. The computed center and slopes then cost less than $10\varepsilon$ times the magnitude of the new center. The code charges $E$ times that magnitude. Rounding of the positive charges themselves fits in the preceding inflation. To bound underflow effects one may add $2^{-1074}$ to the relative-error model at each operation. Valid operands have magnitudes below $10^{30}$, and inversion and square root require a lower endpoint above $10^{-30}$. Within one such formula an additive underflow error is amplified by less than $10^{150}$ (even the reciprocal remainder uses at most three inverse factors), leaving it negligible compared with $10^{-100}$. Invalid or unbounded intermediates fail the affected test. Splits, endpoints and centers of physical boxes are exact dyadics with the depth cap in `verify.cpp`.

### Enclosing the implicit root

Put $u_0=1-r$, $h_0=\tau-Q_0$. The two residuals used are

$$
 \rho=u_0\sqrt{h_0}-\ell F,\qquad
 \rho_2=u_0^2 h_0-\ell^2 F^2 .
$$

The first requires $h_0>0$ and the second requires $u_0>0$ throughout the tested tube. In either case a zero there is the desired branch for admissible parameters. A numerical bisection at the center gives a guess and the first-order correction supplies an affine predictor $a+\sum b_i\epsilon_i$. These guesses require no trust. The verifier encloses the residual at the predictor by absolute value $D_0$, then encloses its derivative in $\tau$ over a tube of radius $e$ around the predictor. With $F_r=j+R/(2W)$ the derivatives are respectively

$$
 \frac{u_0}{2\sqrt{h_0}}+\frac r\tau(\sqrt{h_0}+\ell F_r),
 \qquad
 u_0^2+\frac{2r}\tau(u_0 h_0+\ell^2 F F_r).
$$

Only a positive derivative lower bound $m_0$ with $e m_0>D_0$ certifies the tube. The intermediate value theorem gives the root enclosure separately at every parameter value. All intervals that fail a required test are subdivided or handled by another valid rule.

### Enclosing the divided differences

For nodes $x_i$ in order, associate to a scalar function $a$ the upper triangular matrix with entries $a[x_i,\ldots,x_j]$ for $i\le j$, using derivatives at repeated nodes. Constants give scalar matrices, the variable gives the nodes on the diagonal and ones immediately above. The divided-difference product rule is matrix multiplication, by induction from the first divided difference and continuity. Thus division solves $ZY=X$, and square roots solve $Z^2=X$ from positive diagonal entries upward. This is `Jet` in `core.hpp`. The nodes are $(-1,x)$, $(0,0)$ or $(0,0,x)$.

For the implicit root first enclose the diagonal by (5). Solve the residual matrix one superdiagonal at a time. At entry $i,j$ temporarily set $\tau_{ij}=0$ and compute the residual there. Its dependence on this entry is affine. In the division $r\tau=P_0$ the coefficient of $\tau_{ij}$ in $r_{ij}$ is $-b$, $b=r_i/\tau_j$. The corresponding coefficient in $F_{ij}$ is $-bD$, where

$$
 D=j(x_j)+R(x_j)/(W_i+W_j)
$$

and $j(x)$ denotes the scalar function from Section 3. This uses the order $rj$ and $rR$ in the code. Thus the coefficient in $\rho_{ij}$ or $(\rho_2)_{ij}$ is respectively

$$
 \frac{u_{0i}}{\sqrt{h_{0i}}+\sqrt{h_{0j}}}
   +b(\sqrt{h_{0j}}+\ell D),\qquad
 u_{0i}^2+b[(u_{0i}+u_{0j})h_{0j}+\ell^2(F_i+F_j)D].
$$

Divide the negative temporary residual by this coefficient, requiring a positive denominator enclosure. The resulting matrix of the response provides the divided differences even for arbitrarily close nodes. No differencing of two uncertain nearby point evaluations is needed.

## 6. Additional lower bounds used by rule 2

These bounds keep the check finite and efficient near angular endpoints and near the degeneracy $P=Q$, $\lambda\to0$. Write

$$
 D_t=\frac{(1-t^2)(\alpha+\beta t)^2}{V(t)}.
$$

Thus in the first chart $L=\langle s/(s^2+D_t)\rangle$, and in the second $L=-\langle D_t/(1+sD_t)\rangle$.

**Near $x=-1$.** For $x\le-7/8$ and $p\le1/8$ we have $V(t)\ge p/2+(4/5)t^2$. This follows at $z=0$ and $z=1$ by inspection using $c_q\le1/4$ and $2(1-p)|x|\ge49/32$, and hence at intermediate $z$ by linearity. Now $(a+b)^2\le2(a^2+b^2)$ gives

$$
 D_t\le K(1-t^2),\qquad K=2\max\{4p,20(1+x)\}.
$$

Indeed the numerator after removing $1-t^2$ is at most $4p^2+32(1+x)t^2$. Therefore $L\ge 1/\sqrt{s^2+K}$ in the first chart, by integrating the bound with $1-t^2=\sin^2\theta$ (substitute $\tan\theta$ on a quadrant). In the second chart $L\ge-K/2$.

**Near $x=1$.** When $x\ge1/2$, $V(t)\ge(1-t^2)/2$. This follows from $1-c_q t\ge1-|t|$ and $1-x(2t^2-1)\ge1-t^2$ in the decomposition of $V$ into its constant, first and second neighbor contributions. Hence

$$
 \langle D_t\rangle\le 2(1-x)[p^2+8(1-p)^2]=K.
$$

Jensen's inequality gives $L\ge s/(s^2+K)$ on the first chart, and $L\ge-K$ on the second. On the first chart two further bounds are available.

* On $t\le0$, $V\ge p$. Restricting to this half and using the preceding sine-squared integral gives
$$
 L\ge \frac{1/2}{\sqrt{s^2+(1-x)(p+4(1-p))^2/p}} .
$$
* For $p<1/4$ put $t_0=-p/(\sqrt{8(1+x)}(1-p))$. The interval $[t_0-1/2,t_0+1/2]$ is inside $[-1,1]$. There $D_t\le32(1-x)(t-t_0)^2$. The density of $t$ is at least $1/\pi$, so integration on this interval, using $\arctan y\ge y/\sqrt{1+y^2}$ for $y\ge0$, gives
$$
 L\ge\frac{1}{\pi\sqrt{s^2+8(1-x)}}\ge\frac{0.31}{\sqrt{s^2+8(1-x)}} .
$$

**Monotonicity bound on the first chart.** In (5) the root is nondecreasing in each of $P,Q,f,j,C,R,\ell$ regarded as independent nonnegative data. Indeed increasing any of them decreases the residual at fixed $\tau$ on the common branch, or raises the lower endpoint of the branch. Use simultaneous lower and upper bounds of these data in (5). The auxiliary scalar bisections only propose endpoints for $\tau$. Each endpoint is verified by enclosing the square-root residual at those data, or by the trivial lower bound $\max(P,Q)$ for a lower endpoint. Failure to get a usable bracket simply discards this bound. Use (4) in the form

$$
 \frac1L=\sqrt{\tau}\left[
 \frac{1-r}{F}+\frac{rw}{W}\left(1+\frac{(1-r)j}{F}\right)^2
 \right].
$$

The bracket gives separate upper bounds on $\sqrt{\tau},r,w,1-r$ and lower bounds on $W,F$. Inserting these with the upper bound on $j$ gives the final lower bound. All endpoint substitutions in `coarse.hpp` use the affine arithmetic of Section 5, including validation of a proposed bracket.

## 7. Reproduction, result and scope

In a local directory containing `verify.cpp`, `core.hpp`, `coarse.hpp` and `check.py` run

```sh
python3 -B check.py
g++ -std=c++17 -O3 -fno-fast-math -ffp-contract=off -fno-math-errno -fopenmp verify.cpp -o cert
OMP_NUM_THREADS=4 ./cert
```

OpenMP is optional. Use the binary64 environment specified in Section 5, with gradual underflow enabled and both flush-to-zero and denormals-are-zero disabled. The weak certificate uses only the Python standard library. The C++ code recursively bisects each region, with a heuristic choosing the dimension. Only certified leaves discharge boxes. Hitting the depth or count limit is an error. Both checks must exit successfully. The 32 regions all closed, with 915,338 tests and maximum depth 31. The leaf counts were

| Rule | 0 | 1 | 2 | 3 | 4 | 5 | 6 |
|---|---:|---:|---:|---:|---:|---:|---:|
| Leaves |248|235833|25810|96435|33265|42794|26096|

These counts were reproduced at optimization levels `-O3` and `-O2` with GCC 13.3.0 on x86-64. The proof consists of the comparisons and enclosures, with the counts as reproducibility checks. No sampling argument, period cutoff or unbounded search for a numerical maximum is involved. The optional `audit.cpp` compares (4) with direct angular averages and tests the divided-difference identities and short binary words. It does not enter either certificate.

Outside (6), Sections 5–6 therefore establish (2) strictly away from $-1,0$. Section 2 proves the asserted maximum and its equality cases there, and Section 4 establishes the same conclusions on (6). This proves the theorem.

### Relation to earlier work

The self-consistent reservoir model of [Bonetto, Lebowitz and Lukkarinen, Eq. (2.25) and Section 3](https://arxiv.org/pdf/math-ph/0307035) includes the linear mapping to kinetic temperatures and the reservoir input convention. [Kalantar, Agarwalla and Segal, Eqs. (3)–(4)](https://arxiv.org/pdf/2103.00046) express classical multi-bath heat exchange using transmission coefficients. The [problem authors' note](https://github.com/DelicateNorman/harmonic-bath-patterns/tree/cf6ef0da28009a68caa57e9e6ec26cf977227e89) supplies the specific ring response and the bond comparison, with proofs proposed for sufficiently weak springs and a fixed one-dimensional parameter slice. Those ingredients have been attributed and rederived here. The extension to all physical parameters uses the binary cubic comparison, the scalar factorization and the box and weak-corner certificates above. This work does not rely on the correctness of the earlier numerical certificates.
