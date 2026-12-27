# A real magnet with bounded scaled peak and energy excess of order $1/L$

**Answer to [PC-91124](https://github.com/OpenRSI-Foundation/physics-commons/issues/9731).** Yes. For every sufficiently large real $L$ there is a smooth real $u$ on $[0,L]$ with
$$
 Q(k)\ge\tfrac12\quad(1\le k\le2),\qquad
 \|u\|_\infty=O(L^{-1/2}),\qquad
 E(u)=\frac{\log 2}{\pi}+O(L^{-1}).
$$
All constants are independent of $L$. This proves the requested order under the peak constraint. It does not identify the best constant.

We specify the complex conversion amplitude, giving each band a quadratic phase. Its Fourier support will be exact, and a small correction protects the floor at the edges. We then recover the field by a positive matrix factorization. The crucial peak estimate uses two features of this factorization. A scalar conjugation allows us to change the order of triangular factors wherever the phase derivative changes sign. The nonlinear error in the field is then bounded by the **square** of a Fourier projection error. Both estimates remain uniform when a stationary point crosses a band edge.

## 1. A prescribed amplitude

Use $\widehat f(\xi)=\int e^{-ik\xi} f(k)\,dk$. Set $B=[1,2]\cup[-2,-1]$ and define the odd phase on $B$ by
$$
 \phi(k)=k/2+(k-3/2)^2/8\quad(1\le k\le2),\qquad
 b_0(k)=2^{-1/2}\mathbf1_B(k)e^{-iL\phi(k)}.
$$
We use the same polynomial for the positive band in a neighborhood of it. We claim there is a Schwartz function $b$ with
$$
 \begin{gathered}
 \operatorname{supp}\widehat b\subset(-L,0),\qquad b(-k)=\overline{b(k)},\\
 |b|\ge 2^{-1/2}\ \text{on }B,\qquad \|b\|_\infty\le9/10,\qquad
 \|b-b_0\|_1=O(L^{-1}).
 \end{gathered} \tag{1}
$$

Choose a real smooth multiplier $\psi$ compactly supported in $(-1,0)$ and equal to one on $[-3/4,-1/4]$. Let $K$ be its inverse transform. For large fixed $M,R$, set
$$
 W(k)=\sum_{e=1,2}\frac{1}{1+(L(k-e)/M)^2},\qquad
 h(k)=\chi(k)\big(1+R/L+W(k)/40\big).
$$
Here $\chi$ equals one on $[1,2]$, vanishes outside $[1-M/L,2+M/L]$, lies in $[0,1]$ and has derivative bounded by $C L/M$. Use fixed smooth rescaled tapers. Apply $\psi(\xi/L)$ to the Fourier transform of $h e^{-iL\phi}$ and denote the inverse transform by $p$. In this construction $\phi$ is the positive-band polynomial on the whole line. We have
$$
 |p(k)-h(k)e^{-iL\phi(k)}|
 \le C W(k)/M +C/L. \tag{2}
$$
Indeed the convolution uses $K(y)$ and the point $k-y/L$. Replacing $h(k-y/L)$ by $h(k)$ costs at most $C W(k)/M$ after integration, since $|h'|\le C(L/M) W$ and $W(k-sy/L)\le C(1+y^2) W(k)$ for $0\le s\le1$. Replacing the phase by its tangent costs $O(\int y^2 |K(y)|\,dy/L)$. The tangent multiplier is $\psi(-\phi'(k))=1$ wherever $h(k)\ne0$. These constants are independent of $M,R$ for $M\ge1$, $L$ sufficiently large relative to both.

Take $b(k)=(p(k)+\overline{p(-k)})/\sqrt2$. The reflection preserves Fourier support. Outside $[0,3]$, $p(k)=O_N(L^{-N}(1+|k|)^{-N})$ for each $N$ by convolution and support separation. First choose $M$ with $C/M<1/80$, then $R>C+1$ in (2). On $[1,2]$ the added margin now dominates both errors and the reflected tail. By symmetry this holds at the negative band too. The global upper bound follows from (2), $W\le2$ and the tail bound. Finally $\int W=2\pi M/L$, the two tapers have total length $2M/L$, and integrating (2) on $[0,3]$ suffices in view of the tails. This proves (1).

## 2. Exact inverse construction

Write $P_\pm$ for the orthogonal Fourier projections onto positive and negative $\xi$, with ranges $\mathcal H_\pm$ in $L^2(\mathbb R)$. Products of two elements of the same range have integral zero, by Plancherel without conjugation. If one factor is bounded the product still belongs to that range. Indeed the Fourier supports add, as one sees by first approximating both factors in $L^2$ by functions with smooth compactly supported transforms in the respective open half-line and passing to $L^1$ in the product.

For real bounded $h\in L^2$, the functions $\exp(\pm P_\pm h)$ and their inverses are bounded, with difference from one in the corresponding range. This follows first for Schwartz $h$ by the power series and then by real Schwartz approximation in $L^2$ with a uniform sup bound. In fact $\Re P_\pm h=h/2$, and the exponential is Lipschitz on any strip of bounded real parts.

Define
$$
 \ell=\log(1-|b|^2),\quad a=\exp(P_+\ell),\quad
 q=e^{ikz}b/a,\quad d=1+|q|^2=e^{-\ell},\qquad
 J=\begin{pmatrix}d&\bar q\\q&1\end{pmatrix}.
$$
Here $|a|^2=1-|b|^2$. The Hermitian matrix $J$ has determinant one and satisfies $cI\le J\le CI$ uniformly. Solve
$$
 m_+=m_-J,\qquad m_\pm-I\in\mathcal H_\pm \tag{3}
$$
entrywise. Indeed $g=m_--I$ solves $P_-(gJ)=-P_-(J-I)$. On rows in $\mathcal H_-$ the operator on the left is self-adjoint and bounded below by $cI$, hence invertible with norm of the inverse at most $1/c$. The same argument proves the estimate
$$
 \|e_-\|_2+\|e_+\|_2\le C'\|e_+-e_-J\|_2
 \quad(e_\pm\in\mathcal H_\pm), \tag{4}
$$
also for any jump with the same positive bounds.

Let $D=\operatorname{diag}(0,1)$ and define
$$
 f=m_+-m_-=m_-(J-I),\qquad
 U(z)=\frac{1}{2\pi}\left[D,\int_{\mathbb R} f(k)\,dk\right].
$$
The smooth $z$ dependence of $J-I$ in $L^2\cap L^\infty$ and the bounded inverse give smooth dependence of $m_\pm-I$ in $L^2$. Likewise $f$ is smooth in $z$ with values in $L^1\cap L^2$ and $kf\in L^2$, by rapid decay of $J-I$ and its $z$ derivatives. The symmetry $J(-k)=\overline{J(k)}$ holds since $\ell$ is even. By uniqueness $m_\pm(-k)=\overline{m_\pm(k)}$. Also, for $S=\left(\begin{smallmatrix}0&-1\\1&0\end{smallmatrix}\right)$, $S\bar J S^{-1}=J^{-1}$, giving $m_\pm=S\overline{m_\mp} S^{-1}$. Hence $\int f$ is real with equal off-diagonal entries and $U=u S$ for a smooth real $u$.

To verify the evolution, $m_\pm-I=\pm P_\pm f$ gives
$$
 k(m_\pm-I)=\pm P_\pm(kf)+\frac{i}{2\pi}\int f
$$
by differentiating the Fourier cutoff in distributions. Thus $\partial_z m_\pm-ik[D,m_\pm]-U m_\pm$ lie in $\mathcal H_\pm$. They satisfy the homogeneous jump in (3) since $\partial_z J=ik[D,J]$. By (4) they vanish. Consequently $X=a m_+ (1,0)^t$ satisfies
$$
 X'=(ikD+uS)X .
$$
At the two endpoints the factorizations are explicit:
$$
 \begin{array}{ll}
 z=0:\quad m_+=\begin{pmatrix}1/a&\bar b\\0&a\end{pmatrix},
 &m_-=\begin{pmatrix}\bar a&0\\-b&1/\bar a\end{pmatrix},\\[4pt]
 z=L:\quad m_+=\begin{pmatrix}1&0\\q&1\end{pmatrix},
 &m_-=\begin{pmatrix}1&-\bar q\\0&1\end{pmatrix}.
 \end{array}
$$
Direct multiplication verifies the jump. The Hardy conditions follow from (1), since $b\in\mathcal H_-$ and $e^{ikL}b\in\mathcal H_+$. Thus $X=(A,i\Gamma)^t$ solves precisely the stated input problem and
$$
 A(L,k)=a(k),\qquad i\Gamma(L,k)=e^{ikL}b(k).
$$
The differential equation can first be read in $L^2$ on each bounded $k$ interval, where uniqueness is immediate. Continuity of the actual output and of $a,b$ gives the identities at every real $k$.

The energy identity in this normalization is
$$
 E(u)=-\frac{1}{2\pi}\int\ell(k)\,dk. \tag{5}
$$
Indeed $a(k)=1+i\int\ell/(2\pi k)+O(k^{-2})$ at real infinity by integration by parts in the positive-frequency representation of $P_+\ell$. On the other hand write $Y=i\Gamma=\int_0^z e^{ik(z-s)}u(s)A(s)\,ds$. Unitarity and $A'=-uY$ bound $(uA)'$ for fixed $L$, so one integration by parts gives $Y=O(1/k)$ uniformly in $z$. Then $A=1+O(1/k)$ and $Y'=uA+ikY=O(1)$, bounding $(uA)''$. A second integration by parts gives
$$
 Y=\frac{e^{ikz}u(0)-u(z)A(z)}{ik}+O(k^{-2}).
$$
Using $A'=-uY$ again gives $A(L)=1+E/(ik)+O(k^{-2})$, proving (5). By (1) the integral differs from its value for $b_0$ by $O(L^{-1})$ because $\log(1-|b|^2)$ is Lipschitz as a function of $b$ in the fixed disk. This gives the claimed energy and the floor is already exact.

## 3. An estimate for the off-diagonal integral

Fix $z$. On the two bands let $\theta(k)=kz-L\phi(k)$ and let $F$ be the subset of $B$ where $\theta'<0$. Put
$$
 h=\mathbf1_F\log d,\qquad
 \delta_+=\exp(P_+h),\quad \delta_-=\exp(-P_-h),\quad
 \Delta_\pm=\operatorname{diag}(\delta_\pm,\delta_\pm^{-1}).
$$
Since $h$ is real, $\delta_+/\delta_-=e^h$ and $|\delta_+\delta_-|=1$. The matrices $n_\pm=m_\pm\Delta_\pm^{-1}$ are still normalized in $I+\mathcal H_\pm$. Their jump is
$$
 V=\Delta_- J\Delta_+^{-1}
 =\begin{pmatrix}d e^{-h}&\bar p\\p&e^h\end{pmatrix},
 \qquad p=q/(\delta_+\delta_-).
$$
Here and below $p$ denotes this new coefficient. The jump is uniformly positive and bounded since it is Hermitian with determinant one and bounded trace. The off-diagonal entries of $\int(n_+-n_-)$ equal those of $\int f$. In fact the change in each off-diagonal entry on either side is a product of two functions of the same Hardy sign, with zero integral. The jump difference is integrable since $V-I\in L^1\cap L^2$.

With $E_{ij}$ denoting the matrix units, use
$$
 V=(I+w_-)(I+w_+),\qquad
 (w_-,w_+)=
 \begin{cases}
  (\bar p E_{12},p E_{21}) & k\notin F,\\
  (p E_{21},\bar p E_{12}) & k\in F.
 \end{cases} \tag{6}
$$
Define the size of the projections onto the opposite frequency half-lines by
$$
 \eta=\|P_+w_-\|_2+\|P_-w_+\|_2.
$$
We claim
$$
 |u(z)|\le C\left(\left|\int (w_-+w_+)\right|+\eta^2\right). \tag{7}
$$
To see the square, approximate $n_-$ by $I-P_-w_-$ and $n_+$ by $I+P_+w_+$. Because $w_\pm^2=0$, the jump defect of these approximants is
$$
 I+P_+w_+-(I-P_-w_-)V=-P_-w_+-(P_+w_-)V .
$$
It has $L^2$ norm $O(\eta)$. Applying (4) with $V$ gives
$\|\operatorname{diag}(n_\pm-I)\|_2\le C\eta$, since the approximants have diagonal equal to the identity. On the other hand $n_-(I+w_-)=n_+(I-w_+)$, so
$$
 n_+-n_-=n_-w_-+n_+w_+ .
$$
In the off-diagonal integral the correction to $\int(w_-+w_+)$ uses only those diagonal errors. They have Hardy signs $-$ and $+$ respectively, hence can be paired just with $P_+w_-$ and $P_-w_+$. Cauchy–Schwarz proves (7). In particular no smallness assumption on the reflection amplitude is required.

## 4. Uniform estimates including moving stationary points

For estimates on the right of (7) first replace $b$ by the discontinuous $b_0$ throughout the definitions of $a,q,d,\delta_\pm,p,w_\pm$, leaving $F$ fixed. Mark the resulting quantities with subscript zero. From (1),
$$
 \|b-b_0\|_2=O(L^{-1/2}),\quad
 \|\ell-\ell_0\|_2+\|h-h_0\|_2=O(L^{-1/2}).
$$
The same $L^2$ estimate holds for the changes in $a^{\pm1}$ and $\delta_\pm^{\pm1}$ by orthogonal projection and the strip estimate for exponentials in Section 2. All factors are uniformly bounded. Hence
$$
 \|w_\pm-w_{\pm,0}\|_2+\|w_\pm-w_{\pm,0}\|_1=O(L^{-1/2}). \tag{8}
$$
For the $L^1$ estimate use (1) for the change in $b$ itself and Cauchy–Schwarz against $b_0$ for the other changes. Thus the spectral rounding needs no derivative control in this step.

For the ideal data $\ell_0=-(\log 2)\mathbf1_B$ and $h_0=(\log 2)\mathbf1_F$. Each projection of an interval indicator is half that indicator plus or minus
$$
 \frac{i}{2\pi}\log\left|\frac{k-a}{k-b}\right|
 \qquad\text{for the interval }[a,b].
$$
This follows by integrating the Hilbert transform kernel, or by damping the positive and negative Fourier inversions. Thus each nonzero entry of $w_{\pm,0}$ is a sum of a bounded number of terms
$$
 \mathbf1_I(k)\,A(k)e^{i\Theta(k)},\qquad
 |A|\le C,\qquad |A'(k)|\le C\sum_{e\in\mathcal E}|k-e|^{-1}
 \tag{9}
$$
off the endpoints. Here $\mathcal E$ consists of the band endpoints and the endpoints of $F$, with uniformly bounded cardinality. On each interval $I$ the phase is $\pm\theta$, with $\Theta'\ge0$ for $w_{+,0}$ and $\Theta'\le0$ for $w_{-,0}$. It is quadratic with $|\Theta''|=L/4$. These sign choices are the reason for (6).

We give details of the uniform Fourier estimate for (9). Conjugate if necessary to take $\Theta'\ge0$. Write $s$ for the zero of the derivative of the extended quadratic, possibly outside $I$. Remove the intervals of radius $r=L^{-1/2}$ around $\mathcal E\cup\{s\}$. The removed part has $L^1$ norm $O(L^{-1/2})$ and $L^2$ norm $O(L^{-1/4})$. On the remaining intervals, for Fourier frequency $-\xi$ with $\xi\ge0$, the phase derivative is
$$
 \Theta'(k)+\xi=L|k-s|/4+\xi.
$$
Set $T=\sqrt L+\xi$. One integration by parts bounds the boundary and phase-curvature terms by $C/T$, using monotonicity on each interval. For each amplitude derivative term the required integral is bounded by
$$
 C\int_{\substack{|k-e|\ge r\\|k-s|\ge r}}
 \frac{dk}{|k-e|(L|k-s|+\xi)}
 \le \frac{C'}{T}\left(1+\log\frac{T}{\sqrt L}\right). \tag{10}
$$
Indeed on $r\le |k-e|\le T/L$ use $L|k-s|+\xi\ge T$. Farther away, bound $1/|k-e|$ by $L/T$ on $|k-s|\le T/L$. Where both distances exceed $T/L$ apply Cauchy–Schwarz to their reciprocal functions and use the factor $1/L$. This bound is independent of all relative endpoint distances.

At $\xi=0$ we obtain $O(L^{-1/2})$ for the integral. Squaring (10) and integrating over $\xi\ge0$ costs $O(L^{-1/2})$, since $\int_1^\infty(1+\log v)^2v^{-2}\,dv<\infty$. By Plancherel and the removed-part bounds, (9) contributes $O(L^{-1/4})$ in the opposite Hardy projection. This reasoning permits an endpoint and $s$ to coincide.

Finally (8) gives $\eta=O(L^{-1/4})$ and $\int(w_-+w_+)=O(L^{-1/2})$ for the actual data. Equation (7) proves $\sup_{0\le z\le L}|u(z)|\le C L^{-1/2}$. Together with (1) and (5) this proves the assertion.

## Context and scope

[Zhang and Cui's pinned note](https://github.com/DelicateNorman/axion-magnet-edge/blob/afc068073f0e0ff7e82eb42cfd788183aa5c93cc/proof.tex) gives the unrestricted edge law, raises the question of phase freedom on page 6, and uses a tapered physical-space chirp on pages 7–9 to achieve bounded scaled peak with excess $O(L^{-3/8})$. Their length-64 example is a separate finite construction.

Several ingredients used here have established precedents. Quadratic spectral phase to spread pulse energy is familiar in [RF pulse design](https://pubmed.ncbi.nlm.nih.gov/17331765/). For minimum-energy inverse scattering see [Epstein](https://pubmed.ncbi.nlm.nih.gov/15040975/) and for discrete pulse synthesis [Magland](https://arxiv.org/abs/0903.4363v1). Designing time-limited signals by prescribing $b$ is developed by [Shepelsky et al., Theorem 2.6](https://arxiv.org/pdf/1907.01331v2). The use of triangular factors, sign-dependent scalar conjugation and Hardy projections follows the nonlinear stationary phase framework of [Deift and Zhou](https://arxiv.org/abs/math/9201261) and [Do, Sections 3–6](https://arxiv.org/pdf/0910.2533v2).

The argument above proves the specific uniform bounds directly. In particular it combines a one-sided spectral cutoff with a pointwise floor correction and controls the nonlinear field even when a stationary point approaches a discontinuity of the comparison data. The numerical script checks matrix identities and a discrete rotation analogue. The continuous estimates use no discretization.
