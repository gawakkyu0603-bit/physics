# PC-91597 · Analytic reduction and orientation of the minimum

Supplement to [#16046, The full phase profile of the hidden zonal shear](https://github.com/OpenRSI-Foundation/physics-commons/issues/16046).

## 1. Scope and conclusion

Use the even, 1-Lipschitz, belt-supported class and the two absolute errors in [Zhang and Cui, #15798](https://github.com/OpenRSI-Foundation/physics-commons/issues/15798). Denote their [model](https://github.com/DelicateNorman/zonal-wind-line-moments/blob/b1b98d8a3ba9beabb7c04da89ae4e32363193e31/proof.md) and [spectral notes](https://github.com/DelicateNorman/zonal-wind-line-moments/blob/b1b98d8a3ba9beabb7c04da89ae4e32363193e31/spectral.md) by Z and S. Denote [曹皓玮 (gitchw), #15974](https://github.com/OpenRSI-Foundation/physics-commons/issues/15974), [fixed proof](https://github.com/gitchw/physics-commons-contributions/blob/451c3867b2ec761375307c9c4d6ebcc3fd0ca12d/pc91597/proof.md), by G and the [fixed phase paper](https://github.com/gawakkyu0603-bit/physics/blob/84b468afb6fde03ce7491d4ca4c6f5fb2a2be17d/OpenRSI-Physics/physics-commons-pc91597/proof.md) by P. G established nonconvergence and the sharp upper limit. The scales, boundary weights, reflected modes and nonlinear correction below are due to G, building on Z and S. P determines the full phase profile.

This note proves the inputs to P (3)–(4) without assuming any limiting result from G §§3–6. In particular, a positive trigonometric test extracts the sharp factor two and a compact operator argument rules out loss of outer norm at either endpoint in recovery. The physical reduction is Z §1. The only special geometric input is the conformal annulus coordinate described below. We include the spectral identities used from S. P §§4–5 still supply the evaluation of the resulting annular extremum.

Write $L=-\log\sigma$, $\rho=\sigma^\omega$, $k=1+\omega$, $\Lambda=kL$, $p=\omega/k$ and $\beta=9/2-7p$. Put

$$
 S_N=N^{-9/2}\rho^N,\qquad U_N=N^{-5/2}S_N,\qquad e_N=\sigma^N U_N .
$$

For **every** $d_N\to d>0$, the conclusion is

$$
 \frac{M(d_Ne_N)}{S_N}\ \longrightarrow\ a_0\sqrt{U(d/d_0)}. \tag{A}
$$

Here $M$ is the largest physical size, $U$ is P (5), and the zero-winding constants are constructed in §6 below. The same limit holds if the second channel must vanish exactly. Section 7 spells out the two phase conventions used by the [revised certificate program](check.py).

## 2. Exact physical inputs

Let $A^2=\int_0^{1/2} f(q)^2(1+q^2)^{-3/2}\,dq$. For any real input $u$ set

$$
 H_u(s)=\int_0^{1/2}\frac{u(q)(1-sq^2)^{3/2}}{(1+q^2)^3}\,dq,\qquad
 m_j(u)=\int_0^{1/2}\frac{q^{2j}u(q)}{(1+q^2)^{7/2}}\,dq
 \quad(0\le j\le2).
$$

We use Z (1), (3), taking continuous limits at $\alpha=0,\pi$. At $s=(1+2\cot^2\alpha)^{-1}$ the maximum of $|D_1|$ over the paired phases is

$$
 \frac23\sqrt{\frac{s}{1+s}}
 \left(|H_f(0)|+\sqrt{1-s}\,|H_f(s)|\right),
 \qquad \|D_2\|_\infty\asymp |m(2f+f^2)|.
$$

Here is a check starting with the raw moments of Z. Put $a=\sqrt2\cot\alpha$ temporarily. Parametrizing the visible normal by $(\sqrt{1-r^2},r,q)/\sqrt{1+q^2}$ and pairing latitudes gives a kernel

$$
 K_j=\sum_{\tau=\pm q}\int_{-1}^{1}r^j(a\sqrt{1-r^2}+r+\tau)_+\,dr
$$

against $((1+f)^j-1)(1+q^2)^{-(5+j)/2}dq/\sqrt{a^2+2}$. Write $l=\sqrt{1+a^2-q^2}$. The integration starts at $R=(-\tau-al)/(1+a^2)$ with $Y=\sqrt{1-R^2}=(l-a\tau)/(1+a^2)$. Then $\partial_a K_1=\sum Y^3/3$ and $K_1(0,q)=2/3$. Integration gives $K_1=\tfrac23[1+a\sqrt{s}(1-sq^2)^{3/2}]$, yielding the paired absolute bound. For $K_2$ the initial value and derivative are $1/2+q^4/6,\pi/8$. Since $R'=-Y^2/l$, with $v=a^2$,

$$
 \partial_a^2 K_2=\sum_{\tau=\pm q}R^2Y^3/l=
 \frac{2}{(1+v)^5}\left[v l^4+(1-6v+3v^2)q^2l^2+(3v-2v^2)q^4\right].
$$

Thus the span is contained in $1,q^2,q^4$ and the first three jets at $a=0$ span all three. The coefficients after division by $\sqrt{a^2+2}$ are uniformly bounded by evaluation at three fixed distinct nonnegative latitudes. Norm equivalence in this finite-dimensional space gives the stated second constraint, including equivalence at zero. The rows taking $m(u)$ to the value and two derivatives of $H_u$ at $-1$ are $(1,2,1),(0,-3/2,-3/2),(0,0,3/4)$. Also $H_{f^2}(-1)=A^2$.

Put $s(w)=16w/(1+w)^2$, $a_*=(2-\sqrt3)/(2+\sqrt3)$, $w_*=(2-\sqrt5)/(2+\sqrt5)$. Use $X=8q^2-1$ for the spectral variable, reserving $x$ for phase. Then

$$
 \begin{aligned}
 B_f(w)&=(1+w)^3H_f(s(w))
 =\int_{-1}^1 \mu(X)(1-2Xw+w^2)^{3/2}\,dX,\\
 \mu&=\frac{f(q)}{16q(1+q^2)^3},\qquad
 J=16q(1+q^2)^{9/2},\qquad A^2=\int_{-1}^1J|\mu|^2\,dX .
 \end{aligned}
$$

Use the branch from $w=0$. Let $W$ map $\sigma<|z|<1$ onto the disk slit along $[0,a_*]$, with $W(1)=1$ and the outer circle going to the outer circle. The inverse is $b$, with $b(w_*)=z_0=-\rho$ and $b(e^{i\theta})=e^{i\psi(\theta)}$. Indeed opening the slit by $w=a_*(2+v+1/v)/4$, $|v|>1$, gives analytic Jordan boundaries. Annulus uniformization and reflection give analytic boundary diffeomorphisms before composing back. Uniqueness gives conjugation symmetry, $\psi'>0$, and the two quadratic contacts $W(\sigma)=a_*$, $W(-\sigma)=0$. The slit harmonic measure at $w_*$ is $\omega=\log\rho/\log\sigma$. These are the coordinates of G §2.

Write $C_f=B_f\circ W$, $T(z)=1-\sigma^2/z^2$, $\kappa=(1+w_*)^3/2$. On the inner circle, with $w=W(\sigma e^{it})$, define

$$
 v_0(t)=\frac{1}{3|\sin t|(1+w)^3}\sqrt{\frac{s(w)(1-s(w))}{1+s(w)}} .
$$

This is smooth and strictly positive after cancellation at the two contacts. The first constraint gives $v_0|TC_f|\le\delta$ there, with $\|D_1\|_\infty=\|v_0TC_f\|_\infty$ if $B_f(0)=0$. The jet map from $m(f)$ to $(C_f,C_f',C_f'')(z_0)$ is invertible because $s'(w_*)W'(z_0)\ne0$. Thus

$$
 C_f(z_0)=-\kappa A^2+O(\delta),\quad C_f^{(j)}(z_0)=O(A^2+\delta)\quad (j=1,2).
$$

Here $C_{f^2}(z_0)=2\kappa A^2$ exactly and its first two derivatives are $O(A^2)$.

## 3. Compactness and the sharp real-data constraint

Set $h=(1-X^2)\mu$, $Q=J/(1-X^2)^2$, so $A^2=\int Q|h|^2$ and $\inf Q>0$. Denote ordinary Legendre polynomials by $P_j$ with $P_j(1)=1$, and let $b_n=[w^n]B_f$. In the orthonormal basis given by positive multiples of $(1-X^2)P_{n-2}''$, indexed by $n\ge4$, the coordinates of $h$ are

$$
 h_n=\tfrac13\sqrt{(2n-3)\lambda_n/2}\ b_n,\qquad
 \lambda_n=n(n-1)(n-2)(n-3). \tag{B}
$$

For detail, the kernel coefficient of order $n\ge4$ is $3(1-X^2)^2P_{n-2}''/\lambda_n$. Its second derivative is $3P_{n-2}$ by the generating function on one side and the differentiated Legendre equation on the other. Both vanish to order two at the endpoints. Two integrations by parts give the orthogonality and squared norms $2\lambda_n/(2n-3)$. Completeness follows from polynomial density after multiplication by $1-X^2$. Since $\|\mu\|_1\le C A$, including the low indices gives $\sum(1+n)^5|b_n|^2\le C A^2$.

For any admissible $f_N$ write $a_N=A(f_N)/S_N$, $\epsilon_N=(-1)^{N+1}$ and

$$
 F_N=\epsilon_N z^{-N}T C_{f_N}/U_N .
$$

All angular norms use $dm(t)=dt/(2\pi)$. The inner norm is bounded by $d_N/v_0$ pointwise. Each negative outer coefficient at index $-j$, $j>0$, is therefore $O(\sigma^j)$ by the Laurent relation. The nonnegative outer projection has norm $O(a_N)$. In fact this projection uses frequencies $l\ge N$ before the shift. The Taylor terms $n\ge c_1 N$ of $B_{f_N}/U_N$ already have that norm by (B), preserved up to constants by the smooth angle change and $T$. For the other terms let $\theta=\psi^{-1}(t)$ and choose $c_1\max\theta'<1/2$. Integrate $e^{i(n\theta-lt)}T(e^{it})$ by parts four times. The phase divided by $l$ has derivative bounded away from zero with bounded higher derivatives, giving $O(l^{-4})$ uniformly. The absolute Taylor sum after scaling is $O(N^{5/2}a_N)$ by Cauchy–Schwarz, so this tail has norm $O(a_N/N)$.

Cauchy's formula now bounds the first three jets of $F_N$ by $O(1+a_N)$. Put $\eta_N=d_NN^2(\sigma/\rho)^N$ and $c=\kappa T(z_0)/(2z_0^2)>0$. Since $\epsilon_N z_0^{-N}=-\rho^{-N}$ and $U_N\rho^N=N^2 S_N^2$, differentiation gives

$$
 F_N^{(j)}(z_0)=O((a_N^2+\eta_N)N^{j-2})\quad(j=0,1),\qquad
 F_N''(z_0)/2=c a_N^2+O(a_N^2/N+\eta_N).
$$

Comparison in the last equation bounds $a_N$. Along a subsequence $a_N\to a$ and both traces converge weakly in $L^2$. Their Fourier lists differ by $\sigma^l$ at index $l$. Consequently they are strong radial traces of one annular $H^2$ function $F$, and $F_N\to F$ locally with derivatives (bound the two Laurent tails by geometric sums). This gives $F=(z-z_0)^2G_1$ with $G_1(z_0)=ca^2$. Division preserves $H^2$ because the zero is removable and the boundary denominators stay separated from zero.

**Real data.** The real function $Y_N=\epsilon_N\,2\sin t\, C_{f_N}(\sigma e^{it})/e_N$ satisfies $|Y_N|\le d_N/v_0$ and $e^{-iNt}Y_N=-i e^{it}(F_N)_i\rightharpoonup H=-i e^{it}F_i$. For each fixed $j\ge2$, $e^{-ijNt}Y_N\rightharpoonup0$ since each tested Fourier coefficient comes from inner index $(j-1)N+O(1)$, exponentially small by the outer norm. Density extends this to $L^2$ tests. Reality gives the conjugate limits.

For $m\ge2$ use $K_m(u)=m^{-1}|\sum_{r=0}^{m-1}e^{iru}|^2$. Apply the bounds on $Y_N$ to its product with $K_m(Nt-\alpha)-K_m(Nt-\alpha-\pi)$, testing against any continuous nonnegative $\phi$. The constant cancels. In the limit only harmonics $\pm1$ survive, whereas the sum of the two positive kernels averages to two. Hence

$$
 \left|4(1-1/m)\int\phi\,\Re(e^{i\alpha}H)\,dm(t)\right|
 \le 2d\int\phi/v_0\,dm(t).
$$

Let $m\to\infty$ and take a countable dense set of angles. This proves $2v_0|F_i|\le d$ almost everywhere, including possible low-frequency offsets.

## 4. Outer boundary and the role of the spectral variable

We prove the necessity of

$$
 \mathcal B(F)^2=
 \int Q(\cos\theta)\frac{\psi'(\theta)^5}{9}
 \left|\frac{F_o(\psi(\theta))}{T(e^{i\psi(\theta)})}\right|^2dm(\theta)
 \ \le a^2. \tag{C}
$$

Here a trace with an angular argument is evaluated on its own circle. Two elementary transfer facts suffice.

1. Encode a list $v_n$ in the basis of (B) as $\widehat v(\theta)=\sum_{n\ge4} v_ne^{in\theta}$. If the lists are bounded in $\ell^2$ and each fixed entry tends to zero, then for any continuous $g$,

$$
 \int g(X)|v(X)|^2dX-\int g(\cos\theta)|\widehat v(\theta)|^2dm(\theta)\ \longrightarrow\ 0. \tag{D}
$$

Indeed multiplication by $X$ has zero diagonal and only two adjacent diagonals. For degree $\ell=n-2$ the upper coupling is $\sqrt{((\ell+1)^2-4)/((2\ell+1)(2\ell+3))}$ by parity, orthogonality and the ratio of normalized leading coefficients. It tends to $1/2$. Thus for polynomial $g$ the difference of matrices is compact, since each of finitely many diagonals tends to zero and truncation at the initial index changes only finitely many rows. The lists are weakly null. Uniform polynomial approximation proves (D).

2. Let $D_N$ be the angular Fourier multiplier $(j_+/N)^{5/2}$, $j_+=\max(j,0)$. For smooth periodic $P_0$,

$$
 D_N(e^{iN\psi}P_0)=e^{iN\psi}(\psi')^{5/2}P_0+o_{L^2}(1). \tag{E}
$$

On a fixed compact positive interval strictly enclosing the range of $\psi'$, approximate $s^{5/2}$ uniformly by a polynomial. For a polynomial in $-i\partial_\theta/N$ the claim with that polynomial follows by the product rule. Outside the interval in $j/N$, repeated integration by parts bounds the Fourier coefficients by $C_r(N+|j|)^{-r}$ for arbitrarily large fixed $r$, absorbing the growth of either multiplier. First fix the polynomial, then take $N\to\infty$ and finally let the approximation error decrease.

Use (D) for $v=h/S_N$. The outer $L^2$ bound gives $\|B_{f_N}/U_N\|_2=O(1)$ by dividing by $T$ and changing angle, so fixed entries of $v$ tend to zero. By (B),

$$
 \widehat v=\tfrac13 D_N(B_{f_N}/U_N)+o_{L^2}(1).
$$

Indeed the relative symbol error tends to zero at large indices, the weighted norm is bounded and every fixed low term vanishes. On multiplying by $\epsilon_N e^{-iN\psi}$ this relation gives weak convergence to $(\psi')^{5/2}F_o(\psi)/(3T(e^{i\psi}))$. To see this, move the self-adjoint multiplier onto a smooth modulated test, use (E), and use the weak trace convergence after changing angle. The uniform norm bound permits arbitrary $L^2$ tests. Apply (D) with $g=\min(Q,M)$ extended continuously at the endpoints. Weak lower semicontinuity and then monotone convergence prove (C). This argument only gives a lower bound on the physical norm.

## 5. Exact recovery on a fixed finite set of modes

Let $P(z)=\sum p_j z^j$ be a fixed Laurent polynomial with real coefficients. Put $E(w)=w(1-w^2)^6$ and $D_0=T E(W)$. Following G, prescribe for $N+j>0$ on the support

$$
 B=\epsilon_N U_N E(w)\sum_jp_j
 \left(b(w)^{N+j}+\sigma^{2(N+j)}b(w)^{-(N+j)}\right).
$$

The reflected pair agrees on both banks, so Morera's theorem and endpoint removability extend it through the slit. It is analytic past the outer circle by reflection. The coefficients are real and $B(0)=0$. The corresponding normalized function is

$$
 D_0(z)\left(P(z)+(\sigma/z)^{2N}P(\sigma^2/z)\right)
 \ \longrightarrow\ F_P=D_0P
$$

locally with derivatives. The convergence is also smooth on the outer circle. On the inner circle the two terms inside parentheses have equal absolute value. Hence the first error divided by $e_N$ is at most $2\|v_0(F_P)_i\|_\infty$.

**Exact inversion.** Use S (S2),

$$
 \mu=\tfrac16\sum_{n\ge4}(2n-3)[w^n]B\, P_{n-2}'',\qquad
 f(q)=16q(1+q^2)^3\mu(8q^2-1) \quad (0\le q\le1/2).
$$

The series converges smoothly for fixed $N$ by analyticity. Equation (B) recovers all indices from four onward. For the others, any such transform $B_f$ satisfies $B_f'=3B_f/2$, $B_f'''=3B_f''/2-3B_f/2$ at $1$, and likewise for $B_f(-w)$ at $1$. These follow directly from the kernel along real radii with $|w-X|/\sqrt{1-2Xw+w^2}\le1$ for domination. Our target satisfies them by its zeros. Applying the equations to the even and odd parts of the difference eliminates the remaining cubic. Also $P_{n-2}''(\pm1)=(\pm1)^n\lambda_n/8$, so the endpoint sums for $\mu$ are derivatives in $w\partial_w$ of order at most five at $\pm1$, all zero. The profile extends evenly and by zero. On the outer circle each fixed angular derivative of $B/U_N$ grows at most polynomially in $N$. Parseval and polynomial bounds on $P_j$ and its first three derivatives (e.g. the Markov inequality) give a Lipschitz norm bounded by $U_N$ times a polynomial, eventually below one.

**No missing endpoint mass.** For these inputs the convergence of the modulated $\widehat v$ in §4 is strong. The Taylor weight bound needed in (B) after scaling follows directly from the boundary formula for $B/U_N$, by Parseval at derivative orders two and three and interpolation. In (E) the main amplitude is $E(e^{i\theta})P(e^{i\psi(\theta)})$ and the reflected part is exponentially small even after three derivatives. Thus (D) gives equality in the limit for every fixed truncation of $Q$. To remove the truncation we show tightness in $dX$ for $|\mu/S_N|^2$ at both endpoints.

Write $B/U_N=(1-w^2)^6 L_N(w)$. Define the auxiliary operator $R_4$ by the inverse series above with input $(1-w^2)^4 L$, initially for polynomial $L=\sum l_m w^m$. Only the series is used in this definition. No physical endpoint conditions are imposed on $R_4 L$. Let $\mathcal D$ multiply the $m$th Taylor coefficient by $(1+m)^{5/2}$. In ordinary orthonormal Legendre coordinates the matrix $A_4=R_4\mathcal D^{-1}$ has finitely many diagonals and each has a finite limit at infinity.

Here is the verification. In the unnormalized $P_j$ basis, the $j$th coefficient of $R_4 L$ is

$$
 \frac{2j+1}{12}\!
 \sum_{n=j+4,j+6,\ldots}
 (2n-3)\big[(n-2)(n-1)-j(j+1)\big]
 \sum_{r=0}^4(-1)^r\binom4r l_{n-2r}.
$$

Missing indices are zero. This is the twice iterated derivative identity $P_k'=\sum_{i<k,\ k-i\ \mathrm{odd}}(2i+1)P_i$, which follows by integration by parts and orthogonality. For $m\ge j+4$ of the correct parity the multiplier of $l_m$ is a fourth difference of a cubic in $n$, hence zero. The only possible offsets $m-j$ are $-4,-2,0,2$. For each the multiplier is polynomial in $j$ of degree at most three since the square bracket is linear there. Multiplication by $\sqrt{2/(2j+1)}(1+m)^{-5/2}$ gives the asserted limits. In particular $A_4$ is bounded.

Let $S$ in this calculation denote the unilateral forward shift on coefficient lists, identifying input index $m$ and output degree $j$ as nonnegative indices. We work modulo compact operators. The preceding matrix commutes with $S$ and $S^*$ modulo compact operators, since replacing its diagonals by their limits leaves a compact remainder and $S^*S=I$, $SS^*=I$ modulo rank one. Also $\mathcal D S^r\mathcal D^{-1}-S^r$ is compact for fixed integers $r\ge0$ by the weight ratio. In ordinary orthonormal Legendre coordinates multiplication by $X$ agrees with $(S+S^*)/2$ modulo compacts, by the coefficients $(j+1)/\sqrt{(2j+1)(2j+3)}$. The identity

$$
 (S^2+S^{*2}-2I)S^2=(I-S^2)^2
$$

therefore gives

$$
 \big[R_4(1-w^2)^2+4(1-X^2) R_4 w^2\big]\,\mathcal D^{-1}
 \quad\text{compact from }\ell^2\text{ to }L^2(dX). \tag{F}
$$

Here the factors in $w$ act by multiplication before $R_4$. Compactness follows by writing the first term modulo compacts as $A_4(I-S^2)^2$ and the second as $(2I-S^2-S^{*2})A_4 S^2$.

The lists $\mathcal D L_N/N^{5/2}$ are bounded and weakly null. In fact $L_N$ on the circle is a fixed smooth amplitude times $\epsilon_N e^{iN\psi}$ plus a reflected term exponentially small with derivatives of each fixed order. Parseval and interpolation give boundedness as before, and fixed entries tend to zero after scaling. By (F),

$$
 \mu/S_N=-4(1-X^2)\,R_4(w^2L_N)/N^{5/2}+o_{L^2(dX)}(1).
$$

The factor $R_4(w^2L_N)/N^{5/2}$ is bounded in $L^2(dX)$ by boundedness of $A_4$ and the shifted weights. Thus on $1-X^2<\eta$ the limsup of the integral of $J|\mu/S_N|^2$ is $O(\eta^2)$ because $J$ is bounded. Outside that set $Q$ is bounded. This proves that truncating $Q$ costs uniformly vanishing mass in the limit and establishes

$$
 A(f)^2/S_N^2\longrightarrow\mathcal B(F_P)^2. \tag{G}
$$

All these conclusions extend to converging coefficients on a fixed finite support. In particular (G) is convergence of quadratic forms by polarization. No leading-symbol sum for the order-six inverse or assumption about an endpoint defect is required.

## 6. The exact second channel and normalization

Write $t=\psi(\theta)$ and put

$$
 B_o(t)=\frac{Q(\cos\theta)\psi'(\theta)^4 |e^{it}-z_0|^4}{9|T(e^{it})|^2},
 \qquad B_i(t)=2v_0(t)|\sigma e^{it}-z_0|^2.
$$

Set $b(G_1)^2=\int B_o|(G_1)_o|^2dm$, $i(G_1)=\|B_i(G_1)_i\|_\infty$, using $b$ with a function argument in the sense of P. The power four comes from $dt=\psi' d\theta$. Sections 3–4 give precisely

$$
 G_1(z_0)=c a^2,\qquad b(G_1)\le a,\qquad i(G_1)\le d. \tag{H}
$$

**Finite correction.** Fix a real Laurent polynomial $P$ divisible by $(z-z_0)^2$ and write $G_P=F_P/(z-z_0)^2$, $g_P=G_P(z_0)>0$. In §5 replace $P$ by $P_y=\lambda P+u+v(z-z_0)$ with real $y=(u,v,\lambda)$. Denote its inverse by $f$ and put $\mathcal J h=(h,h',h''/2)(z_0)$. The exact second-channel equation is

$$
 \Phi_N(y)=\mathcal J\left[\epsilon_N z^{-N}T(C_f+C_{f^2}/2)/U_N\right]=0.
$$

Indeed multiplication by a nonvanishing analytic factor preserves zero jets, and §2 gives the invertible moment map. Local convergence and (G) give convergence in $C^1$ on bounded sets to

$$
 \Phi(y)=\mathcal J(D_0P_y)-(0,0,c\,\mathcal B(D_0P_y)^2).
$$

For the quadratic term only two derivatives falling on $z^{-N}$ survive. The value before multiplication is $\kappa A^2$, so $\epsilon_N z_0^{-N}=-\rho^{-N}$ gives the minus sign. All terms are polynomials of degree at most two in $y$, hence convergence of coefficients suffices. The first two limiting rows force $u=v=0$ with diagonal $D_0(z_0)\ne0$. The third then reads $\lambda g_P-c\lambda^2 b(G_P)^2=0$. The positive root and Jacobian determinant there are

$$
 \lambda_P=\frac{g_P}{c b(G_P)^2},\qquad
 \det D\Phi(0,0,\lambda_P)=-D_0(z_0)^2 g_P\ne0 .
$$

On a small closed ball around this root, $y\mapsto y-D\Phi(0,0,\lambda_P)^{-1}\Phi_N(y)$ eventually has derivative norm below $1/2$ and moves the center by $o(1)$. The fixed points give admissible Lipschitz profiles for all large $N$ with $D_2\equiv0$, size ratio tending to $\lambda_P b(G_P)$ and first error ratio of upper limit at most $\lambda_P i(G_P)$. This is P (4) for every such polynomial.

**Zero winding.** Let $\Pi_o,\Pi_i$ be the harmonic measure densities at $z_0$ relative to $dm$, smooth positive and even by reflection, symmetry and the Hopf lemma. Their masses are $m=1-\omega$ and $\omega$ by the radial harmonic function. Define

$$
 r_o=\sqrt{\Pi_o/(m B_o)},\quad r_i=1/B_i,\quad
 C_*=\exp\left(\int\Pi_o\log r_o\,dm+\int\Pi_i\log r_i\,dm\right).
$$

Take $A_*=(C_*/c)^{1/k}$, $a_0=A_*d_0^p$, with $d_0$ fixed by

$$
 \log a_0+\int\log r_o\,dm=\log d_0+\int\log r_i\,dm.
$$

This fixes a unique positive value since $p<1$. These are G's constants. In fact $r_o$ is a smooth positive multiple of $|1-e^{it}|^2|1+e^{it}|^{3/2}$, directly from $Q$ and the smooth angle change. The harmonic extension of the two logarithms $\log(a_0 r_o),\log(d_0 r_i)$ has constant circular mean, hence zero conjugate period. After subtracting $2\log|1-z|+\tfrac32\log|1+z|$ the data are smooth and the period stays zero. The subtracted functions are the extensions of their traces by radial approximation in $L^1$. Exponentiate with the conjugate and normalize the phase at $z_0$. This gives a real-symmetric zero-free $G_*$ with a smooth nonvanishing factor times $(1-z)^2(1+z)^{3/2}$, using the disk branch. Its moduli are the prescribed ones, and

$$
 G_*(z_0)=C_* a_0^m d_0^\omega=c a_0^2.
$$

For $G_1$ in (H), $h=G_1/G_*$ has square-integrable boundary quotients. To justify annular $H^2$, damp by
$[(1-z)/(1-rz)]^2[(1+z)/(1+rz)]^{3/2}$ for $r<1$ near one. Each damped quotient belongs to $H^2$ by the factorization. Each unfactored ratio has modulus at most $2/(1+r)$ on the closed disk. Fatou's lemma for the two Laurent lists gives $h\in H^2$ as $r\uparrow1$. Conversely multiplication by $G_*$ preserves $H^2$. Thus (H) becomes P (5) with $D=d/d_0$,

$$
 U(D)=\max\left\{h(z_0)\ :\ \int |h_o|^2\Pi_o\,dm/m\le h(z_0),\
                         \|h_i\|_\infty\le D\right\},
 \qquad a=a_0\sqrt{h(z_0)}.
$$

Here the maximum is over real-symmetric annular $H^2$. Constant tests give positivity. The two-circle Cauchy estimate bounds the evaluation by $C(\sqrt{h(z_0)}+D)$, giving bounded traces. Weak compactness, closed Laurent relations and weak closedness of the convex constraints give attainment. Mixing gives concavity, hence continuity in $D>0$. Every maximizer saturates the outer inequality, since otherwise multiplication by $\exp(\tau(\sigma^2/z-z))$ preserves the inner modulus and increases the evaluation for small $\tau>0$. At $D=1$ the maximum equals one. Indeed the harmonic majorant for $\log|h|$ and Jensen give $\log h(z_0)\le(m/2)\log h(z_0)$ for positive evaluation. One can first use $\log(|h|+\varepsilon)$ on interior subannuli, pass to the strong traces, then let $\varepsilon$ decrease to zero. The constant one attains equality.

**Recovery of the optimum with a strict margin.** Fix $0<d'<d$ and take a maximizer at $d'/d_0$. Its coefficient $G_1$ has $i(G_1)\le d'$ and $b(G_1)^2=G_1(z_0)/c>0$. Approximate it by $G_P=D_0Y$ for real Laurent polynomials $Y$, so $P=(z-z_0)^2Y$. For clarity, multiply $G_1$ by

$$
 A_r(z)=\prod_{\xi=z,-z,\sigma/z,-\sigma/z}\left(\frac{1-\xi}{1-r\xi}\right)^6.
$$

As $r\uparrow1$ this tends to one locally and almost everywhere with uniform bound tending to one. Dominated convergence applies to the weighted outer norm and the bound controls the inner supremum. The zeros of $D_0$ on the closed ring occur only at $1,-1,\sigma,-\sigma$ with orders $6,6,1,3$. For fixed $r$, $Y^{(r)}=A_rG_1/D_0$ is therefore in $H^2$ with bounded inner trace. Its angular Fejér means converge locally and in both $L^2$ traces. This suffices on the outer circle since $B_o|(D_0)_o|^2$ is bounded. For $w=B_i|(D_0)_i|$, the error in commuting $w$ through the inner Fejér average is at most

$$
 \|Y_i^{(r)}\|_\infty \sup_t\int K_j(t-s)|w(t)-w(s)|\,dm(s)=o(1)
$$

by uniform continuity. Positivity bounds the averaged product by its original essential supremum. Taking $j$ large for each fixed $r$ gives local convergence, $b(G_P-G_1)\to0$ and $\limsup i(G_P)\le d'$. Thus $\lambda_P\to1$ and $\lambda_P i(G_P)<d$ eventually. Each such fixed polynomial is feasible after exact correction for every sufficiently large $N$, even for $d_N\to d$. Take the lower limit in $N$, improve the approximation and then let $d'\uparrow d$. Continuity of $U$ gives (A) together with (H). This argument for the optimum avoids any need to exchange the inverse limit with a growing degree. P §3 additionally treats realization of nonsaturating coefficients.

## 7. The reported phase

Because $(\rho\sigma)^p=\rho$ and $\beta=9/2-7p$, (A) gives P (1) for $R(\delta)=\delta^{-p}(\log(1/\delta))^\beta M(\delta)$,

$$
 R(d_0 e^x e_N)/K\to e^{-px}\sqrt{U(e^x)},\qquad
 K=\Lambda^\beta d_0^{-p}a_0.
$$

The convergence is uniform on compact phase intervals by extraction of convergent multipliers in (A). Multiplying $h$ by $-\rho z$ is a bijection from the feasible set at $D$ to that at $\rho\sigma D$, scaling its objective by $\rho^2$. This gives period $\Lambda$. P §§4–5 identify the minimum using the positive Green function $g$ with pole $z_0$ and the unique critical point $r_c$ on the positive ray.

Take $x_c=k\log r_c-g(r_c)$, $y_c=-\log r_c/L$. The [interval calculation](check_output.txt) puts this representative in $(-\Lambda,0)$. Thus in the convention $\delta=d_0 e^x e_N$ the locations are

$$
 \begin{aligned}
 s_\downarrow&=-x_c/\Lambda=y_c+g(r_c)/\Lambda
       \in[0.568324857450,0.568324857451],\\
 (x_c/\Lambda)\bmod 1&=1-s_\downarrow
       \in[0.431675142549,0.431675142550].
 \end{aligned}
$$

The first is the distance **downwards from** $d_0$ in periods. The second is the phase **in the direction of increasing** $x$, reduced to $[0,1)$. Both describe the same minimum. The multiplier $d_{\min}/d_0=e^{-\Lambda s_\downarrow}$ uses the downward representative. The ratio $\liminf R/\limsup R=\exp(-g(r_c)/k)$ remains in $[0.815220057339,0.815220057340]$.

Run `python -I -B check.py` for the enclosures. The [original certificate](https://github.com/gawakkyu0603-bit/physics/blob/84b468afb6fde03ce7491d4ca4c6f5fb2a2be17d/OpenRSI-Physics/physics-commons-pc91597/certificate.md) supplies the series and tail estimates. The proof of (A) is analytic. The numerical enclosures rely on the geometric formulas and critical-point characterization, and do not certify operator limits.

[Review #17431](https://github.com/OpenRSI-Foundation/physics-commons/issues/17431) discusses the exact second-moment condition and the strict half-period gap. Section 6 above enforces the second channel, and the strict phase loss uses the original extremal calculation. The review itself does not certify this proof.
