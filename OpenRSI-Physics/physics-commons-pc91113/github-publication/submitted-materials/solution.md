# A logarithmic correction for diffusion in the cosine potential

For [PC-91113](https://github.com/OpenRSI-Foundation/physics-commons/issues/9752), in the normalization and at the temperature of the question, the limit is

$$
 \boxed{\displaystyle \frac{\alpha^2}{64}} .
$$

The proof uses the primitive and the limiting optimizer of Zhang and Cui in their [pinned note](https://github.com/DelicateNorman/cosine-lattice-friction/blob/48b052635a2b7874d0963d04db349a9c72d11983/proof.tex), abbreviated ZC. We give the details needed from that construction. The new steps are a quantitative comparison with the full kinetic solution, a cancellation between two singular derivatives at the end of the cut, and evaluation of the resulting weighted trace integrals.

## 1. Exact comparison

Put $\delta=\sqrt\gamma$, $\ell=J_0=4/\pi$, $v(x,E)=\sqrt{2(E-V(x))}$ on $E>V(x)$ and

$$
 \xi=\int_0^x v(y,0)\,dy,\qquad r=E/\delta,\qquad
 a(\xi)=v(x,0)^2=\pi^2\xi(\ell-\xi),\qquad
 d=\min(\xi,\ell-\xi).
$$

Use the circle $0\le\xi\le\ell$, write a bar for the spatial average and set

$$
 \mathcal O=\{a+2\delta r>0\},\qquad
 w=\sqrt{1+2\delta r/a},\qquad T=\partial_r^2+\delta\partial_r .
$$

Values below the turn are extended by zero. On the actual primitive $X_*$ and the trials below, use the forms

$$
 \begin{split}
 B_\delta(X)&=\int_{\mathcal O}e^{\delta r}
       \left[w(TX)^2+w^{-1}X_\xi^2\right]d\xi\,dr,\\
 L_\delta(X)&=-\bar X_r(0)-\delta\bar X(0)
 +\int_{r>0} b\,TX\,d\xi\,dr,\qquad
 b=\frac{w}{J(\delta r)}-\frac1\ell .
 \end{split} \tag{1}
$$

A second argument of $B_\delta$ indicates polarization. The exact identities needed are

$$
 \frac{\mathcal D_\gamma-\mathcal D_0}{\delta}
   =B_\delta(X_*)=L_\delta(X_*),\qquad
 B_\delta(X_*,U)=L_\delta(U). \tag{2}
$$

Here the trials $U$ are compact in $r$ and vanish near the closed complement of $\mathcal O$.

For clarity we derive (2) following ZC §§1–5. Use the scalar product for $e^{-E}dx\,dp/2$. The equilibrium cell solution satisfies

$$
 (S-\gamma^{-1}A)\phi=p,\qquad
 S=-\partial_p^2+p\partial_p,\qquad A=p\partial_x-V'\partial_p,\qquad
 \mathcal D_\gamma=\langle p,\phi\rangle=\|\phi_p\|^2 .
$$

See [Hairer and Pavliotis](https://arxiv.org/pdf/0707.2352), Theorems 3.1 and 6.7 and Proposition 6.5, for the cell representation and weighted estimates. Smoothness follows from hypoellipticity. For the stated long-time mean square, Itô's formula for $\phi/\gamma$ leaves an endpoint term bounded in equilibrium $L^2$ and a martingale of variance rate $2\mathbb E_\mu|\phi_p|^2/\gamma$.

Take $f=\operatorname{sgn}(p)\int_0^{E_+}du/J(u)$ and write $\phi=f+D+P$ with $D$ odd and $P$ even in momentum. Since $Af=0$ weakly and
$\langle p,f\rangle=\|f_p\|^2=\mathcal D_0$, testing gives $\langle f_p,D_p\rangle=0$ and

$$
 \mathcal D_\gamma-\mathcal D_0
 =\|D_p\|^2+\|P_p\|^2
 =\langle p,D\rangle-\langle f_p,D_p\rangle.
$$

On $p>0$ set

$$
 h(x,E)=\int_E^\infty e^{-u}D(x,v(x,u))\,du-C=\delta^2 X_*(\xi,r),
$$

where $C$ is the value of the integral at $E=V(x)$. This value is independent of $x$. Indeed the even equation $SP=\gamma^{-1}AD$ integrates to $h_x=\gamma e^{-E}P_p(x,v)$ at fixed energy, before subtracting the constant. The derivative of the lower limit contributes zero at the turn since $D(x,0)=0$, and $P_p(x,0)=0$. These integrations follow by momentum cutoff using the fixed-friction weighted bounds, with $AD=A\phi_{\rm odd}$. The primitive and its first energy derivative are continuous and zero at the turn. Locally one can also write it as the negative integral from the turn. Its zero extension has locally integrable second energy derivative, including the possible inverse square-root singularity.

The changes of variables $dp=dE/v$, $d\xi=v(x,0)dx$ give the first equality of (2). For the linear functional before division by $\delta$ one gets

$$
 C+\int_{E>0}(v/J)(h_{EE}+h_E)\,dx\,dE .
$$

Separate the constant $1/\ell$ from $w/J$. Integration of the mean gives (1) since $\bar X_*(\infty)=-C/\delta^2$, $\bar X_{*,r}(\infty)=0$. The first limit follows from the weighted integrability of $D$ and the second also follows from (3) below. For a trial $k=\delta^2 U$ the associated odd function is $-\operatorname{sgn}(p)e^E k_E$ and the turn constant is zero. Test the odd equation with this function. Its $A$ derivative on $p>0$ is $-ve^E k_{Ex}$, so the term from $P$ after integration by parts in energy pairs $h_x$ with $k_x$ with weight $e^E/(\gamma^2 v)$. This proves the trial identity initially for smooth functions. We justify the specific trial by approximation below.

## 2. Bounds on the forcing

Write $N(X)=\sqrt{B_\delta(X)}$. Throughout we only need $X$ in the span of the actual solution and our trials. Uniformly for small $\delta$,

$$
 \|X(\cdot,0)\|_2+\|X_r(\cdot,0)\|_2\lesssim N(X),\qquad
 \|X_r(\cdot,r)\|_2\lesssim
   (1+\sqrt{|r|})e^{-\delta r_+/2}N(X). \tag{3}
$$

Indeed $X(0,r)=0$ for $r<0$, and on $-1<r<0$ spatial Poincaré controls the strip norm of $X$ by $N(X)$. For fixed $\xi$, $(e^{\delta r}X_r)'=e^{\delta r}TX$ with no atom at the turn. On a negative interval from $r$ to zero the integral of $w^{-1}$ above the turn is at most $2|r|$, by direct integration. On positive intervals $w^{-1}\le1$. Thus the variation from zero on $[-1,0]$ has spatial $L^2$ norm bounded by $C N(X)$ by Cauchy–Schwarz. The level is controlled by averaging $e^{\delta r}X_r$ against a smooth probability density inside $(-1,0)$ and integrating by parts. This gives the first bound, including $X$ by integration. Integrating the same derivative on longer intervals gives the second since $\delta r\ge-2$ on $\mathcal O$.

With $L_0(X)=-\bar X_r(0)$ we claim

$$
 |L_\delta(X)-L_0(X)|\lesssim\sqrt\delta\,N(X). \tag{4}
$$

For $0<E=\delta r\le1$, $a\asymp d$. Splitting at $d=E$ gives

$$
 \int (w-1)^2/w\,d\xi\lesssim E,\qquad
 \int (w-1)\,d\xi\lesssim E(1+|\log E|).
$$

Indeed the first integrand is bounded by $C\sqrt{E/d}$ inside and $CE^2/d^2$ outside. As $J(E)=\int w\,d\xi$, also $\int b^2/w\,d\xi\lesssim E$. This handles $r\le2$ by Cauchy–Schwarz. On the rest multiply $b$ by a smooth cutoff $\theta$ vanishing up to $1$ and equal to one from $2$ on, and move $T$ onto $\theta b$ by parts. The resulting $F=(\partial_r^2-\delta\partial_r)(\theta b)$ has zero spatial mean. For $E\le1$,

$$
 \|\partial_E b\|_1\lesssim 1+|\log E|,\qquad
 \|\partial_E^2 b\|_1\lesssim 1/E
$$

by integrating $w_E=1/\sqrt{a(a+2E)}$ and $|w_{EE}|=w_E/(a+2E)$ and differentiating the normalization. Thus $\|F\|_1\lesssim\delta(1+|\log\delta|)$ on $[1,2]$ and $\lesssim\delta/r$ on $[2,1/\delta]$. For $E>1$ the bound is $\delta^2$ times a polynomial in $E$. Since the spatial oscillation of $X$ is at most $J(E)^{1/2}(\int w^{-1}X_\xi^2)^{1/2}$, the pairing costs at most

$$
 N(X)\left(\int_1^\infty e^{-\delta r}J(\delta r)\|F\|_1^2\,dr\right)^{1/2}
 \lesssim \delta(1+|\log\delta|) N(X).
$$

Cutoffs at infinity justify the integrations by the same estimate. This proves (4).

## 3. The limiting field and its singular part

We recall the factorization of ZC §§8–10, giving extra detail on traces. For this section use unit variables $u=\xi/\ell$, $y=r/\sqrt\ell$ and denote the limiting field by $P_0(u,y)$, even in $u$. The transform convention in $y$ is $e^{-ity}$. Set

$$
 R(t)=\frac{t^2}{2}\coth(t^2/2),\quad
 l(t)=\log\frac{R(t)}{1+t^2/2},\quad
 B(\tau)=(1-i\tau/\sqrt2)
   \exp\left(\frac1{2\pi i}\int_\mathbb R\frac{l(s)}{s-\tau}\,ds\right)
 \quad(\Im\tau>0).
$$

Use $C(\tau)=\overline{B(\bar\tau)}$ in the lower half-plane, reusing the letter $C$ locally. On the line $BC=R$, $C(t)=B(-t)$ and $C(0)=1$. The logarithm with value zero there satisfies

$$
 \log C(t)=i\alpha t+O(t^3),\qquad
 \alpha=\frac1\pi\int_0^\infty\frac{\log R(t)}{t^2}\,dt
 =\frac1\pi\int_\mathbb R q(t)\,dt,\qquad
 q(t)=\frac1{t^2}-\frac1{\sinh(t^2)}. \tag{5}
$$

Indeed the real part on the boundary is $\frac12\log R=O(t^4)$ and the imaginary part is odd. Evaluating $\log B(i\epsilon)$ by evenness gives the linear coefficient $1/\sqrt2+(2\pi)^{-1}\int l(s)/s^2\,ds$, as claimed. The second integral follows by parts. Substituting $x=t^2$ and using the Mellin integral of $1/\sinh x$ gives the $\alpha$ of the question. Explicitly the odd exponential series gives $2\Gamma(s)(1-2^{-s})\zeta(s)$ for $\Re s>1$. Subtract $1/x$ at zero and add $1/(s-1)$ to continue to $s=1/2$.

We use smooth boundary values and expansions of $C$ starting with $it/\sqrt2+c_0+O(t^{-1})$, and of $B$ by reflection. Here are details. The Cauchy integral of $l$ is smooth to the line by local cutoff and Fourier inversion, with the remote part analytic. To obtain expansions to any fixed order, subtract a finite linear combination of $(1+s^2)^{-j}$ matching the inverse powers of $l$ at infinity. This is possible since $l=-\log(1+2/s^2)+O(e^{-s^2})$ there, with differentiated expansions. The rational terms have rational Cauchy transforms by residues. For the remainder expand $1/(s-\tau)$ in powers of $1/\tau$ with exact remainder $s^m/(\tau^m(s-\tau))$. Choose enough subtractions that $s^m$ times the remainder of $l$ and all required derivatives are integrable and bounded with bounded first derivatives. Their Cauchy transforms are uniformly bounded up to the boundary, by subtracting the value at the center on a symmetric unit interval about $\Re\tau$ and bounding the exterior absolutely. Differentiated transforms are treated by integration by parts. This gives the expansions, including derivatives, uniformly in the respective closed half-planes.

Define the mean-zero part $p_0$ of $P_0$ by its nonzero spatial modes, and its trace $z$ by

$$
 \widehat{p_{0,n}}(t)=\frac{-it}{B(t)(t^4+4\pi^2 n^2)},\qquad
 \widehat z(t)=\frac{-it}{B(t)}\,\frac{R(t)-1}{t^4}.
$$

The trace is $p_0(0,y)$ since the sum of $(t^4+4\pi^2 n^2)^{-1}$ over all integers is $R/t^4$ by the periodic Green function for $-\partial_u^2+t^4$. The modes have finite energy $\int(|p_{0,yy}|^2+|p_{0,u}|^2)$ by the same sum, and $z\in H^1$. Define

$$
 \widehat Y(t)=\frac i t(1-1/B(t)),\qquad
 -t^2\widehat z=\widehat Y+\frac{i(C-1)}t .
$$

The first transform is supported in physical space on $y\le0$, and $i(C-1)/t$ on $y\ge0$, by contour shift against smooth tests supported in the opposite open half-line. Throughout, support statements concern inverse transforms. The removable boundary values at zero and polynomial growth follow from the preceding factor estimates. Put $k=1/\sqrt2$ and define ordinary functions $h,g$ supported in $y\ge0$ by

$$
 \widehat h=k+\frac{i(C-1)}t,\qquad
 \widehat g=k-\frac{it}{2C}. \tag{6}
$$

All three $Y,h,g$ are bounded with rapidly decreasing tails and bounded one-sided first derivatives. Indeed their symbols are smooth with expansions starting at order $t^{-1}$. Subtract multiples of $(1\pm it)^{-1},(1\pm it)^{-2}$ in the appropriate half-plane to make the remainders and their products with $t$ integrable. Repeated differentiation of the symbols gives the tail estimates by parts. The same argument applies to higher derivatives on the open half-lines with more subtractions. In particular

$$
 z''=Y+h-k\delta_0,\qquad z'(0-)=\widehat Y(0)=\alpha,\qquad
 z(0)=\int_0^\infty y h(y)\,dy=\frac{\alpha^2}{2}. \tag{7}
$$

Here $z,z'$ decay rapidly on the tails by $z\in H^1$ and the identity for $z''$ there. The moment follows by differentiating (6) at zero using (5).

Complete $P_0$ by adding the mean $m=-z$ for $y<0$ and $m=-z(0)-\alpha y$ for $y\ge0$, so $m''=-Y$. For $0<u\le1/2$, summing the Green function now gives

$$
 \begin{split}
 \widehat{P_{0,yy}}&=-i/t+
   \frac{it}{2B}\frac{e^{-ut^2}+e^{-(1-u)t^2}}{1-e^{-t^2}},\\
 \widehat{P_{0,u}}&=
   \frac{it}{2B}\frac{e^{-ut^2}-e^{-(1-u)t^2}}{1-e^{-t^2}}.
 \end{split} \tag{8}
$$

The combinations at zero are regular. As $u\downarrow0$ the transforms tend distributionally to $\widehat h-k$ and $\widehat g(-t)-k$, respectively. For $y\ne0$ the limits are ordinary values $h(y), g(-y)$.

In fact with $G_u(y)=(4\pi u)^{-1/2}e^{-y^2/(4u)}$,

$$
 P_{0,u}=-kG_u+G_u*g(-\cdot)+S_u,\qquad
 P_{0,yy}-P_{0,u}=Q_u .
$$

Here $S_u$ is uniformly Schwartz, tending to zero as $u\downarrow0$. Its symbol follows by removing $e^{-ut^2}$ from the second fraction in (8), leaving a uniformly rapidly decreasing smooth difference. The symbol of $Q_u$ is smooth, equal to $-i/t$ up to a rapidly decreasing error at infinity, uniformly with derivatives. Hence $Q_u$ is bounded and rapidly decreasing in $|y|$, uniformly in $u$, by the same rational subtraction as above. The symbols depend continuously on $u$ through zero after those subtractions. This proves the ordinary limits and shows that both singular parts agree.

Return to $W(\xi,r)=P_0(\xi/\ell,r/\sqrt\ell)$ and put $A=W_{rr}$, $D=W_\xi$ for the remainder of the proof. Reflection reverses $D$. For every integer $n$ and some $c>0$,

$$
 |A|+|D|\lesssim_n F_d(r)+(1+|r|)^{-n},\quad
 |A^2-D^2|\lesssim_n F_d(r)+(1+|r|)^{-n},\quad
 F_d(r)=d^{-1/2}e^{-cr^2/d}. \tag{9}
$$

The second estimate uses the bounded difference after reflection. We will also use

$$
 \begin{split}
 |W|&\lesssim |r|+\sqrt d,\qquad |W_r|\lesssim1,\\
 |W|&\lesssim_n d(1+|r|)^{-n}+\sqrt d\,e^{-c r^2/d},\\
 |W_r|&\lesssim_n d(1+|r|)^{-n}+e^{-c r^2/d}
                  \qquad (r<0\text{ for the last two bounds}).
 \end{split} \tag{10}
$$

Indeed $W(0,r)$ vanishes on the negative side, equals $z(r/\sqrt\ell)+m(r/\sqrt\ell)$ on the positive side, and has bounded one-sided derivative. Integrate $D$ from the seam for $W$. For $W_r$ differentiate the same formula for $r\ne0$. The derivative of the convolution term has a bounded rapidly decreasing part and a multiple of $G_u$ from the jump at zero. The derivative of the Gaussian itself costs $C|r|d^{-3/2}e^{-cr^2/d}$, whose spatial integral up to $d$ is bounded by $Ce^{-c' r^2/d}$. Continuity in $r$ inside the circle supplies the bound at zero. Positive tails of $W-\bar W$ and its first $r$ derivative are rapidly decreasing by the same estimates.

## 4. Testing the limiting equation on the actual solution

Write $B_0(W)=\int(A^2+D^2)$. For $X=X_*$ and for the trials used below,

$$
 \int_{\mathcal O}(A X_{rr}+D X_\xi)=L_0(X),\qquad
 B_0(W)=L_0(W)=\alpha/\sqrt\ell . \tag{11}
$$

Here we address a possible issue with using the limiting equation. The actual solution can have a second $r$ derivative that fails to be square integrable at the turn.

On $0<\xi<\ell$, (8) gives
$W_{rrrr}-W_{\xi\xi}=\delta_0'(r)/\ell$ by multiplication and differentiation, the term $-i/t$ giving the source. Integrate by parts on $\epsilon<\xi<\ell-\epsilon$ first, with a compact cutoff in $r$. The two spatial boundary contributions are signed integrals of $D X$. They vanish as $\epsilon\downarrow0$. In fact $X$ is continuous on compact sets for each fixed $\delta$ and vanishes on $\xi=0,r\le0$. The bounded part of $D$ tends to zero for $r>0$, and the Gaussian converges to a point mass at $r=0$. This argument applies to $W$ itself as well. For the interior integrations, $W_{rr}$ is piecewise smooth in $r$ with a finite jump at zero away from the seam, and $X,X_r$ are continuous with locally integrable $X_{rr}$, so integration separately on the two half-lines gives the distributional formula including the trace of $X_r$.

For completeness, absolute integrability for the passage to the seam follows by writing $X_{rr}=TX-\delta X_r$ and applying Cauchy–Schwarz with (3), (9) and the weighted bounds in §5 below. In particular $\int_{\mathcal O}e^{-\delta r}(A^2/w+wD^2)<\infty$. For the $X_r$ term, $\|A(\cdot,r)\|_2\lesssim (1+|\log |r||)^{1/2}$ for $0<|r|\le1$ by (9), with rapid decay on the tails. Cutoff errors at infinity vanish using (3), which gives at most polynomial growth for $\|X(\cdot,r)\|_2$, and rapid decay of $A,D$. For $W$ use (9)–(10) directly. The mean slope of $W$ gives the last value in (11).

## 5. A trial with small residual

All constants below are independent of sufficiently small $\delta$. Fix a large constant $M$, say $16$, and then a small $c_0>0$ such that $2Mc_0<\ell/4$. Put $\rho=(r^2+\delta^2)^{1/2}$. Multiply $W$ by a smooth cutoff $\chi(\delta r)$ equal to one for $|\delta r|\le c_0/2$ and zero for $|\delta r|\ge c_0$. Also multiply by

$$
 \psi=1-\eta(r/\delta)\lambda\!\left(\frac d{M\delta\rho}\right),
 \qquad U=\chi(\delta r)\psi W ,
$$

where $\eta=1$ up to zero and vanishes from $1$ onwards, and $\lambda=1$ up to $1/2$ and vanishes from $1$ onwards. Take smooth cutoffs with values in $[0,1]$. As $a\ge2\pi d$, this trial vanishes on a neighborhood of the turn, including its tip. It is compact in $r$ and admissible in (2). To see this for fixed $\delta$, its first derivatives are bounded and $U_{rr}$ is bounded piecewise, since the tip has been removed. The function and its first $r$ derivative are continuous. Mollify in $\xi,r$ on the circle with support small enough to keep a gap from the turn. The derivatives entering the forms converge almost everywhere with uniform bounds. Both weights are locally integrable on the support, so (2) passes to the limit. Smooth trials in $\xi$ pull back to continuously differentiable trials in $x$, which suffices in §1.

We prove

$$
 \int_{\mathcal O}
 \left[
 \frac{|e^{\delta r}w TU-A|^2}{e^{\delta r}w}
 +\frac{|e^{\delta r}w^{-1} U_\xi-D|^2}{e^{\delta r}w^{-1}}
 \right]d\xi\,dr\ \lesssim\delta . \tag{12}
$$

The following estimates also control all the discarded terms when computing the energy to first order. Work initially on $|\delta r|\le c_0$.

**Narrow region.** On $d\le M\delta\rho$ one has

$$
 \int (A^2+D^2)\,d\xi\,dr+
 \int_{\mathcal O}\left[(w+w^{-1})(A^2+D^2)
             +w(TU)^2+w^{-1}U_\xi^2\right]d\xi\,dr\lesssim\delta ,
 \tag{13}
$$

where both integrals are restricted to this region. The unweighted one includes any part below the turn. To verify the bounds, the spatial integral of $1+w+w^{-1}$ above the turn is $O(\delta\rho)$ there. For positive $r$ integrate $1+C\sqrt{\delta r/d}$. For negative $r$ use $a'(d)$ bounded below and $w^{-1}=\sqrt{a/(a-2\delta|r|)}$. This suffices for squares of the regular parts in (9). For $|r|\ge\delta$ the Gaussian square is bounded by $C r^{-2} e^{-c|r|/\delta}$ on this region, giving cost $O(\delta)$. For $|r|\le\delta$ substitute $d=\delta^2 s$, $r=\delta y$. The measure times $F_d^2$ is bounded by $C\delta s^{-1}e^{-2c y^2/s}ds\,dy$ on a bounded rectangle. For $y>0$ the weights cost at most $C(1+\sqrt{y/s})$, with Gaussian integral in $y$ of order $O(\sqrt s+s^{1/4})$. For $y<0$ the integral of $w^{-1}$ above the turn in $y$ is $O(s)$, and the unweighted Gaussian integral is $O(\sqrt s)$. This proves the needed integrability.

For the derivative costs, those of $\psi$ satisfy

$$
 |\psi_\xi|\lesssim1/(\delta\rho),\qquad
 |\partial_r^j\psi|\lesssim\rho^{-j}\quad(j=1,2).
$$

They occur only for $r\le\delta$. By (10), contributions from differentiating $\psi$ to $U_\xi,TU$ are bounded by

$$
 C_n(1+|r|)^{-n}+C(\delta\rho)^{-1/2} e^{-c|r|/\delta}.
$$

Indeed for $r\le-\delta$ insert $d\le M\delta\rho$ in the negative-side estimates and use $\rho\ge\delta$. For $|r|\le\delta$ use $|W|\lesssim\delta$, $|W_r|\lesssim1$. Squaring and integrating against either weight costs $O(\delta)$. Finally the $\delta W_r$ term and the derivatives of $\chi$ are uniformly $O(\delta)$ by (10), over a strip of length $O(1/\delta)$ with bounded spatial weight integrals. This proves (13).

**Remaining strip.** On $d>M\delta\rho$ both weights are comparable to one and $\psi=1$. Write $\sigma=\delta r/a$. Then

$$
 |w-1-\sigma|+|w^{-1}-1+\sigma|\lesssim\sigma^2,\qquad
 \int \sigma^2(A^2+D^2)\,d\xi\,dr\lesssim\delta . \tag{14}
$$

For the regular parts integrate $\delta^2r^2/d^2$ in $d$ from $M\delta\rho$ up. For the Gaussian integrate in $r$ first, obtaining a bound $C\delta^2\int_{M\delta^2}^{\ell/2}d^{-3/2}\,dd$. This is $O(\delta)$. Also $|e^{\delta r}-1|\lesssim \delta |r|$, and $|TU-\chi A|\lesssim\delta$, $U_\xi=\chi D$. Thus this strip contributes $O(\delta)$ to (12), using rapid decay on the transition of $\chi$.

Outside $|\delta r|\le c_0$, $U=0$. The unweighted tails of $A,D$ are rapidly decreasing. The spatial weight integrals on $\mathcal O$ are bounded by $C(1+\sqrt{\delta r_+})$ since on the negative side

$$
 w^{-1}\le \frac{2}{\sqrt{4+2\delta r-\pi^2(\xi-\ell/2)^2}} .
$$

There $e^{-\delta r}\le e^2$. This completes (12) and verifies the integrability used for (11).

By (11), (12) and Cauchy–Schwarz,

$$
 |B_\delta(U,X)-L_0(X)|\lesssim \sqrt\delta\,N(X).
$$

The additional term from $X_{rr}=TX-\delta X_r$ costs only $O(\delta)N(X)$ by (3) and (9). Take $X=X_*-U$. By (2) and linearity $B_\delta(X_*,X)=L_\delta(X)$, so (4) gives $N(X)^2\lesssim\sqrt\delta\,N(X)$. Completing the square yields the quantitative comparison

$$
 \frac{\mathcal D_\gamma-\mathcal D_0}{\delta}
 =2L_\delta(U)-B_\delta(U)+O(\delta). \tag{15}
$$

In particular, changes to the optimizing field itself can be controlled at a smaller scale than the desired logarithm.

## 6. First variation and the seam traces

Let $s_\delta=\delta\log(1/\delta)$ and let a subscript $+$ on a field denote its trace at $\xi=0+$ for $r\ne0$. For either even field $F=A$ or $F=A^2-D^2$ we have

$$
 \frac{1}{s_\delta}\int_{|\delta r|\le c_0,\ d>M\delta\rho}
          \frac{\delta r}{a}F\,d\xi\,dr
 \longrightarrow \frac1{2\pi}\int_{\mathbb R} r F_+(r)\,dr . \tag{16}
$$

The same applies on the positive half alone, and with a bounded factor of $r,\delta$ converging pointwise in $r$ to a constant, multiplying the answer by that constant. Indeed $a=4\pi d+O(d^2)$ at each end. At fixed $r\ne0$, the logarithmic average therefore converges to the two endpoint values with coefficient $1/(4\pi)$ each. Since $\rho\ge\delta$, the normalized mass in $\xi$ is bounded. By (9), $|r|\sup_\xi |F|$ is bounded near zero and rapidly decreasing at infinity. This is where the equal Gaussian parts are essential.

By (13)–(14),

$$
 B_\delta(U)= B_0(W)
 +\int_{|\delta r|\le c_0,\ d>M\delta\rho}
       \frac{\delta r}{a}(A^2-D^2)\,d\xi\,dr+O(\delta).
$$

Indeed in the remaining strip the cross term from $TU-\chi A$ costs $O(\delta)\int|A|$, and the square costs $O(\delta^2)$ per unit length. The exponential error costs $O(\delta)\int |r|(A^2+D^2)$, finite by (9), and the tails of the principal terms are negligible.

For the linear functional, $L_0(U)=L_0(W)+O(\delta^2)$ by (10) and the size of the cutoff at $r=0$. The level term in (1) is $O(\delta)$. Also

$$
 \int_{r>0} b TU
 =\int_{0<\delta r\le c_0} b A+O(\delta).
$$

To check this on $0<r\le1$, the weighted squared integral of $TU-A$ with weight $w$ is $O(\delta)$ by (13)–(14) and the cutoff bounds. Use $\int b^2/w=O(\delta)$ on that strip. For $r>1$ we have $\psi=1$. All terms from $\chi W$ involving only the mean disappear since $\int b\,d\xi=0$. The remaining product-rule errors are $O(\delta)(1+r)^{-n}$ by (9)–(10), with the error from $\chi-1$ on a rapidly decreasing tail. Use $\|b\|_1\le2$.

For $r>0$, $\bar A=0$. Hence the last main integrand after spatial integration is $J(\delta r)^{-1}\int(w-1) A\,d\xi$. Restrict it to $d>M\delta\rho$ at cost $O(\delta)$ by Cauchy–Schwarz using (13) and $\int(w-1)^2/w\,d\xi\lesssim\delta r$ for $0<r<1$. For $r\ge1$ use the narrow region's $O(\delta\rho)$ spatial weight integral and rapid decay of $A$. On the remaining strip replace $w-1$ by $\sigma$ at cost $O(\delta)$ by (14). More explicitly, for $r<1$ use Cauchy–Schwarz with $\int\sigma^2 A^2=O(\delta)$ and $\int\sigma^2=O(\delta)$ on that part. For larger $r$ use $\int_{d>M\delta\rho}\sigma^2d\xi\lesssim\delta r$ and rapid decay.

Apply (16) and use $A_+(r)=h(r/\sqrt\ell)/\ell$ and $D_+(r)=g(-r/\sqrt\ell)/\ell$ for $r\ne0$. We obtain

$$
 \begin{split}
 L_\delta(U)&=L_0(W)+\frac{s_\delta}{2\pi\ell}\,z(0)+o(s_\delta),\\
 B_\delta(U)&=B_0(W)+\frac{s_\delta}{2\pi\ell}\,I+o(s_\delta),\\
 I&=\int_0^\infty y\left[h(y)^2+g(y)^2\right]dy .
 \end{split} \tag{17}
$$

The negative-energy side contributes the positive $g^2$ term to the energy since both $r$ and the sign of $D^2$ in (16) are negative there.

## 7. Evaluation of the weighted trace energy

Write $C(t)=\sqrt{R(t)}e^{i\varphi(t)}$, with continuous phase zero at zero. We claim $I=3\alpha^2/4$. Plancherel for multiplication by $y$ gives

$$
 I=\frac1{2\pi}\int_{\mathbb R}
 \left[
 \frac{\Im C'(t)}{t^2}
 -\left(\frac{R(t)}{t^2}-\frac{t^2}{4R(t)}\right)\varphi'(t)
 \right]dt . \tag{18}
$$

Indeed integrate $-\Im(\widehat h'\overline{\widehat h}+\widehat g'\overline{\widehat g})$. The constants $k$ in the conjugate factors cost zero by the vanishing of the transforms at both infinities. For $a_1=(C-1)/t$ one has $\Im(a_1'\bar a_1)=(R\varphi'-\Im C')/t^2$, and $a_2=t/(2C)$ contributes $-t^2\varphi'/(4R)$. This gives (18), with the combination regular at zero.

Set $H=(\log C)'$, analytic in the lower half-plane. On the boundary

$$
 H=t q(t)+i\varphi'(t),\qquad
 \frac{R}{t^2}-\frac{t^2}{4R}=\frac1{\sinh(t^2)}=\frac1{t^2}-q(t).
$$

For $F=C'$ or $H$ we use

$$
 {\rm PV}\int_{\mathbb R}\frac{F(t)-F(0)}{t^2}\,dt=-i\pi F'(0).
$$

Close downwards and indent below zero, using the bounds in §3 and the smooth boundary expansion. From (5), $C''(0)=-\alpha^2$, $H'(0)=0$, $C'(0)=H(0)=i\alpha$. Consequently (18) becomes

$$
 I=\frac{\alpha^2}{2}+\frac1{2\pi}\int q(t)\varphi'(t)\,dt .
$$

The same downward contour with a simple pole gives $\varphi'(t)=\pi^{-1}{\rm PV}\int s q(s)/(s-t)\,ds$ by taking the real part. Inserting this and interchanging $s,t$ in half the integral yields

$$
 \int q(t)\varphi'(t)\,dt
 =\frac1{2\pi}\left(\int q(t)\,dt\right)^2
 =\frac{\pi\alpha^2}{2}.
$$

One may first omit $|s-t|\le\epsilon$. The error in the inner principal value is uniformly $O(\epsilon)$ by the bounded derivative of $s q(s)$, and $q\in L^1$. This proves the claim.

Combining (7), (11), (15) and (17) gives

$$
 \mathcal D_\gamma-\mathcal D_0
 =\frac{\alpha\delta}{\sqrt\ell}
   +\frac{\delta^2\log(1/\delta)}{2\pi\ell}\frac{\alpha^2}{4}
   +o\big(\delta^2\log(1/\delta)\big).
$$

Since $\ell=4/\pi$ and $\log(1/\gamma)=2\log(1/\delta)$, the requested value is $\alpha^2/64$. It is strictly positive and finite by (5).

## 8. A remainder bound

The estimates also give an $O(\gamma)$ remainder after the logarithmic term. We supply the refinement separately since (16) already suffices for the limit.

In (8) the differences $S_u-S_0$ and $Q_u-Q_0$ are $O(u)(1+|y|)^{-n}$ for each $n$. Indeed the derivatives of their symbols with respect to $u$ are uniformly Schwartz for $0\le u\le1/2$, by the cancellation at $t=0$ and exponential decay at large $|t|$. For the convolution term,

$$
 \int |y|\left|G_u*g(-\cdot)(y)-g(-y)\right|\,dy\lesssim\sqrt u .
$$

To see this, the variation measure of $g(-\cdot)$ has finite mass and first absolute moment by §3, including any jump. Translation by $b$ thus has weighted difference at most $C(|b|+b^2)$ by integrating the variation on the intervening segments. Average with the Gaussian. Its own first absolute moment is $O(\sqrt u)$. These estimates imply

$$
 \int |r|\left|F(d,r)-F_+(r)\right|\,dr\lesssim\sqrt d
$$

for both fields in (16). For the squared difference use $A^2-D^2=(A-D)(A+D)$ on the first half of the circle, with $A-D$ uniformly bounded, its trace error $O(d)(1+|r|)^{-n}$, and the ordinary traces bounded off zero. The other half follows by symmetry.

Replacing the integrand field by its trace in (16) therefore costs $O(\delta)$ before normalization, since $\int_0^{\ell/2}\sqrt d\,dd/d<\infty$. The remaining spatial integral of $1/a$ equals $(2\pi)^{-1}\log(1/\delta)+O(1+|\log\rho|)$, whose error is integrable uniformly against $|r F_+(r)|$. Extending the trace integral past $|\delta r|=c_0$ costs a rapidly decreasing tail. For the positive-side forcing one can replace $1/J(\delta r)$ by $1/\ell$ at a further cost $O(\delta)$ by §2, since $\delta^2(1+|\log\delta|)^2=O(\delta)$ and the trace has all required moments. Thus the two error terms in (17) are $O(\delta)$, giving the stated stronger bound after (15).
