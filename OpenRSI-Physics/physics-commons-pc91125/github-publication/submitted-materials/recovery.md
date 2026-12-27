# A recovery theorem at the logarithmic pressure horizon

**Partial result for [PC-91125](https://github.com/OpenRSI-Foundation/physics-commons/issues/9764).** This is a construction for limiting profiles with a strict spectral margin. It handles the nonlinear temperature ratio, the exact mass and mean, positivity and the full observation interval. It does not yet identify all extremal profiles.

## 1. Statement

Let $p=5/2$. For a positive density $m$ put
$$
 Q(s)=\int_0^\infty e^{-sx}m(x)\,dx,\quad
 A(s)=\int_0^\infty e^{-sx}x^{3/2}m(x)\,dx,\quad
 D(s)=A(s)-\Gamma(p)Q(s)^p,\quad s>0.
$$
Define the constant
$$
 \kappa_*=\left(\int_2^\infty
 \frac{dv}{\sqrt{(v^2-1)(v^2-4)}}\right)^{-1}
 =\frac{2}{\displaystyle\int_0^{\pi/2}(1-\tfrac14\sin^2\theta)^{-1/2}\,d\theta}
 \simeq 1.1864 .
$$

**Theorem.** There exists a constant $\delta>0$ with the following property. Suppose
$$
 m(x)=m_0+\int_0^x b(v)\,dv,\qquad b\in L^1(0,\infty),\qquad
 m(\infty)=1,\qquad \|b\|_1<\delta .
$$
Assume the real-axis decay condition
$$
 \limsup_{s\downarrow0}s\log |D(s)|\le-\kappa_* . \tag{1}
$$
Then for every sufficiently small $\epsilon$ one can choose a feasible probability measure of mean one and finite $5/2$ moment such that, writing $L=\log(1/\epsilon)$,
$$
 (1+L)P_\epsilon(L)\longrightarrow Q(1).
$$
In fact $(1+\lambda L)P_\epsilon(\lambda L)\to \lambda Q(\lambda)$ for each fixed $\lambda>0$. The conclusion also holds under the local invertibility condition in Section 2 in place of smallness.

The [pinned note of Zhang and Cui, Sections 10–14](https://github.com/DelicateNorman/filtration-horizon/blob/b47449ee5957edd682681c918ec4ab062e681310/proof.md) supplies the convolution inverse near $m=1$. Its single Bessel family uses a dilation parameter strictly greater than 2 for direct exponential tilting. Here the parameter can be any number at least $\kappa_*$. The key is to replace each flat forcing before solving the nonlinear equation. This gains accuracy on $[1,2]/L$ while preserving the original profile in the limit. The number $\kappa_*$ here is a sufficient rate for recovery. A matching necessity statement for general positive measures is open in this argument.

## 2. The nonlinear coordinate

Fix $m_0>0$, $\|b\|_1<m_0$, and use convolution on $(0,\infty)$. Define
$$
 N_{m_0}(b)=\sum_{j\ge1}{p\choose j}m_0^{p-j} b^{*j},\qquad
 (Jf)(x)=\tfrac32\int_0^1 r\sqrt{1-r}\,f(rx)\,dr,\qquad
 \Phi(b)=b-JN_{m_0}(b).
$$
The convolution series is analytic and $\|J\|_{1\to1}\le1$. Put
$$
 H(x)=m(x)-m_0^p-\int_0^x (1-v/x)^{p-1}N_{m_0}(b)(v)\,dv .
$$
Thus $H(0)=m_0-m_0^p$, $H'=\Phi(b)$, $H(\infty)=0$ if $m(\infty)=1$, and
$$
 \int_0^\infty e^{-sx}x^{3/2}H(x)\,dx=D(s). \tag{2}
$$
Indeed $\widehat m=(m_0+\widehat b)/s$ and $m_0^p+\widehat N_{m_0}(b)=(m_0+\widehat b)^p$. Integrating $Jf$ recovers the kernel $(1-v/x)^{p-1}$.

We need that $\Phi$ admits a continuous local inverse at $b$. This is the promised more general hypothesis, together with $\|b\|_1<m_0$ and $m(\infty)=1$. It ensures a strict positive lower bound $m_0-\|b\|_1$ on $m$. For the stated small-data result, $|m_0-1|\le\|b\|_1$ and the derivative approaches $I-pJ$ in norm as $\delta\downarrow0$. The latter is invertible by the argument of Section 12 of the pinned note. Briefly, the isometry $f(x)\mapsto e^u f(e^u)$ with $x=e^u$ changes $J$ into convolution with $K(u)=\tfrac32 e^{-u}\sqrt{1-e^{-u}}\,\mathbf1_{u>0}$ of mass one. For $\xi>0$, writing $\sqrt{1-r}=1-\sum_{j\ge1} c_j r^j$ with $c_j>0$, $\sum c_j=1$, gives
$$
 -\Im\widehat K(\xi)=\tfrac32\xi\left[\frac1{1+\xi^2}
   -\sum_{j\ge1}\frac{c_j}{(1+j)^2+\xi^2}\right]>0.
$$
The other frequencies follow by conjugation and $\widehat K(0)=1$. The unitized $L^1$ Wiener theorem and the Banach inverse function theorem apply.

Consequently it suffices to construct real functions $H_L$ such that
$$
 H_L(0)=H(0),\qquad H_L(\infty)=0,\qquad \|H_L'-H'\|_1\to0, \tag{3}
$$
and with exponentially accurate transforms in a neighborhood of the observed interval. Inverting gives $b_L\to b$ in $L^1$, hence uniformly positive $m_L=m_0+\int_0^\cdot b_L$ converging uniformly to $m$. Equation (2) holds with the prescribed $H_L$. In particular $H_L(\infty)=0$ forces $m_L(\infty)=1$ by positivity.

## 3. A product that is small across the entire interval

For any $a>\kappa_*$ define the finite measure
$$
 d\rho(v)=\frac{a\,dv}{\pi\sqrt{(v^2-1)(4-v^2)}}\qquad(1<v<2).
$$
Its logarithmic potential $V(w)=\int\log|(w+v)/(w-v)|\,d\rho(v)$ is constant and equal to $a/\kappa_*>1$ on $[1,2]$. To check this, the analytic derivative of the complex logarithmic potential for real $w>2$ is
$$
 -\int\frac{2v}{w^2-v^2}\,d\rho(v)
 =-\frac{a}{\sqrt{(w^2-1)(w^2-4)}},
$$
by substituting $v^2=u$ and integrating the arcsine density on $[1,4]$. The latter integral follows from $u=(5+3\cos\theta)/2$ and the half-angle substitution. The derivative has purely imaginary upper boundary values inside the slit, so the real part is constant there. More explicitly one may integrate along compact subintervals at height $i\eta$ and let $\eta\downarrow0$. Continuity holds up to both ends since $\rho$ assigns every interval of length $h$ mass $O(\sqrt h)$, making the integrated logarithmic singularity uniformly small on short intervals. Integration from infinity to 2 gives the value above. Also $2\int v\,d\rho(v)=a$.

Take nodes $v_{j,L}\in[1,2]$ such that $L^{-1}\sum_j\delta_{v_{j,L}}\to\rho$ weakly, for example equal-mass mid-quantiles with count $\lfloor L\rho([1,2])\rfloor$. Set
$$
 B_L(s)=\prod_j\frac{s-v_{j,L}/L}{s+v_{j,L}/L}.
$$
There is a fixed complex neighborhood $\mathcal U$ of $[1,2]$ and $\eta>0$ such that for large $L$
$$
 |B_L(w/L)|\le e^{-(1+\eta)L}\quad(w\in\mathcal U). \tag{4}
$$
Indeed truncate the log kernel from above at a large height, defining it continuously on the diagonal. On $[1,2]$ its integral increases uniformly to $V$ by monotone convergence of continuous functions to a continuous limit on a compact set. For a large fixed truncation the strict inequality persists on a closed neighborhood, and weak convergence is uniform there by compactness of the set of continuous integrands. The original kernel dominates the truncation.

Two other facts will be used. First $B_L(s)\to e^{-a/s}$ locally uniformly in $\Re s>0$, by the logarithmic expansion and the first moment of $\rho$. Second there is $c>0$ such that, writing $\sigma=\Re s>0$,
$$
 |B_L(s)|\le\exp\left(-\frac{c\sigma}{|s|^2+L^{-2}}\right). \tag{5}
$$
This follows by using $|(s-u)/(s+u)|^2=1-4u\sigma/|s+u|^2$ for each $u=v_{j,L}/L$ and summing.

## 4. Stability of the forced inverse in the variation norm

Consider either exponent $\alpha=p$ or $\alpha=3$, and the transforms
$$
 D_a(s)=s^{-\alpha}e^{-a/s},\qquad
 D_{a,L}(s)=(s+1/L)^{-\alpha} B_L(s).
$$
Define $H_a,H_{a,L}$ by (2) using these right sides. At finite $L$ the inverse exists by convolving $x^{\alpha-1}e^{-x/L}/\Gamma(\alpha)$ with the finite convolution product of $\delta_0-2u e^{-ux}dx$, $u=v_{j,L}/L$, then dividing by $x^{3/2}$. In the limit use
$$
 H_a(x)=x^{\alpha-p}\sum_{j\ge0}
       \frac{(-ax)^j}{j!\,\Gamma(\alpha+j)} .
$$
For $\alpha=3$ this is $a^{-1}x^{-1/2}J_2(2\sqrt{ax})$. These inverses have value $1/\Gamma(p)$ at zero for $\alpha=p$, zero for $\alpha=3$. We prove that both vanish at infinity and
$$
 \|H_{a,L}'-H_a'\|_1\longrightarrow 0. \tag{6}
$$

Write $G=x^{3/2}H$ temporarily for any of these inverses and $D$ for its transform. On $[X,2X]$ put $\sigma=1/X$. Cauchy–Schwarz and Plancherel with the exponential weight give
$$
 \int_X^{2X}|H'|\,dx
 \le C\left[X^{-1}\|sD\|_2+X^{-2}\|D\|_2\right], \tag{7}
$$
where the norms integrate in $\Im s$ on $\Re s=\sigma$. Here $G(0)=0$. The formulas for $G$ ensure the weighted $G,G'$ are square integrable for every $\sigma>0$, also for the limit by the series bound $O(\mathrm{poly}(x)e^{2\sqrt{ax}})$ at infinity.

For $X\ge1$, (5) implies
$$
 \|s^j D\|_2\le C X^{(\alpha-j-1/2)/2},\qquad j=0,1 .
$$
In fact with $d=(|s|^2+L^{-2})^{1/2}$ the integrand before squaring is bounded by $C d^{j-\alpha}\exp(-c/(X d^2))$. For $|\Im s|\le X^{-1/2}$ bound this by $C X^{(\alpha-j)/2}$, and outside use $C|\Im s|^{j-\alpha}$. The same argument takes $L^{-1}=0$ for $D_a$. The right side of (7) is thus $O(X^{-1/4})$ or smaller at infinity. The finite total variation there gives a limit of $H$ at infinity, which must be zero since $s^p D(s)\to0$ as $s\downarrow0$.

For $X\le1$, subtract the leading term $s^{-\alpha}$. The remainder is bounded by $C |s|^{-\alpha-1}$ on the line. Indeed $|B_L-1|\le\sum_j 2u/|s+u|\le C/|s|$ by telescoping, and the shifted power has the same correction order. Therefore (7) for the remainder is $O(X^{\alpha-3/2})$. The leading term corresponds to $x^{\alpha-p}/\Gamma(\alpha)$ whose derivative is integrable at zero. On any fixed dyadic annulus use (7) for the difference and dominated convergence on the line. Both tails sum uniformly, proving (6).

## 5. Why these forcings suffice

Assume first that (1) holds with a strictly larger constant than $\kappa_*$. Pick $k_1>\kappa_*$ strictly smaller than this decay rate. Subtract from $H$ the forcing of exponent $p$ and any $a>k_1$ multiplied by $\Gamma(p)H(0)$. Call the remainder $H_0$. It vanishes at both ends, has integrable derivative, and its transform in (2) is $O(e^{-k_1/s})$ as $s\downarrow0$. We show that $H_0'$ can be approximated in $L^1$ by finite real linear combinations of the derivatives of the exponent-3 forcings with $a>\kappa_*$. Their primitives vanish at both ends.

Consider on $\mathbb R^6$ the radial tempered function
$$
 g(x)=\frac{H_0(|x|^2)}{|x|}.
$$
We use the Fourier convention with phase $-i x\cdot \xi$. Its Fourier transform vanishes in $|\xi|<2\sqrt{k_1}$. To verify this assertion, denote the transform of $H_0$ in (2) by $D_0$. Radial integration against a Gaussian and then Fourier transformation give
$$
 \langle\widehat g,e^{-t|\xi|^2/4}\rangle
   = c_6 t^{-3} D_0(1/t)
$$
for a nonzero constant $c_6$. Push forward $\widehat g$ by $v=|\xi|^2/4$, and denote the resulting distribution on $[0,\infty)$ by $h$. It acts on exponentials here by the displayed formula. Define a compactly supported distribution $W$ on $[0,1]$ by
$$
 \langle W,\varphi\rangle
 =\left\langle\widehat g,e^{-|\xi|^2/4}
       \varphi(e^{-|\xi|^2/4})\right\rangle .
$$
Its moments of order $n$ are $O(e^{-k_1 n})$. The Cauchy transform $\langle W,(z-x)^{-1}\rangle$ has a Laurent expansion at infinity with precisely these coefficients. It therefore extends by the same series to $|z|>e^{-k_1}$. This forces $W$ to vanish on $(e^{-k_1},\infty)$, since the jump of the transform from the two half-planes recovers $W$ up to a constant by the Poisson approximate identity. Explicitly the difference at heights $-i\varepsilon$ and $+i\varepsilon$ is $2\pi i$ times convolution with that identity, and tends to zero against tests on the interval of extension. Pulling back gives vanishing for $v<k_1$ in the radial variable. By rotation invariance this tests all functions supported in the open ball. The spherical average of a smooth test is smooth as a function of $|x|^2$ at zero, as follows by Taylor expansion with odd powers averaging to zero.

Here are the norm details needed when approximating this Fourier gap by ordinary smooth spectra. Write $e$ for one fixed unit vector and $\mathcal V(g)=\int_0^\infty |(r g(re))'|\,dr=\|H_0'\|_1$. Choose a real radial Schwartz function $\chi$ whose Fourier transform has compact support, with $\chi(0)=1$. Then $g_M(x)=\chi(x/M)g(x)$ still has a gap strictly larger than $2\sqrt{\kappa_*}$ for large $M$. Its Fourier transform is smooth. Moreover $\mathcal V(g-g_M)\to0$. For the cutoff derivative this follows from
$$
 \int_0^\infty |\chi'(v)|\,|H_0(M^2v^2)|\,dv\longrightarrow0,
$$
where $\chi'$ is the radial derivative. The other term follows by dominated convergence.

Next convolve $g_M$ in physical space with a real radial Schwartz approximate identity $\psi_\epsilon$, with compactly supported Fourier transform. This preserves the gap and produces a smooth compactly supported Fourier transform. It converges in $\mathcal V$. For details write $F(r)=r g_M(re)$, so $F(0)=F(\infty)=0$ and $F'\in L^1$. For a translation by $y\ne0$ put $d=|re-y|$ and $\theta$ the angle between $e$ and $y$. For $0<\theta<\pi$ the function in the norm becomes $rF(d)/d$. The ratio $r/d$ is bounded by $1/\sin\theta$ and has variation at most $2/\sin\theta$, by differentiating it. The map $r\mapsto d$ has at most two monotone pieces. Hence the derivative has $L^1(dr)$ norm at most $4\|F'\|_1/\sin\theta$. The same estimate applies to differences of two such $F$. For a fixed direction the derivative converges in $L^1$ under translations tending to zero, first for $F$ smooth and compactly supported away from zero and then by approximating $F$ in the derivative norm. This approximation follows by cutting off near both endpoints where $F$ vanishes and smoothing on the remaining compact interval. The angular bound is integrable on the five-sphere. Integration against the radial approximate identity and dominated convergence prove the assertion.

Finally, Fourier inversion for a smooth compactly supported radial spectrum at radius $\rho$ uses the kernel $(\rho r)^{-2}J_2(\rho r)$ up to a constant. This formula follows also by integrating the plane wave on the five-sphere, expanding in powers and using beta integrals. After multiplication by $r$ the kernel is a scalar multiple of $H_a(r^2)$ for $\alpha=3$, $a=\rho^2/4>\kappa_*$. These profiles vary continuously in the derivative norm with $a>0$ by dilation continuity in $L^1$ and (6). Thus the compact radial integral is approximated in that norm by real finite sums. This proves the required density.

## 6. Positivity, normalization and the whole ratio interval

Choose a finite sum from Section 5, with the fixed exponent-$p$ component restoring the value $H(0)$, sufficiently close in derivative norm to use the local inverse. In that fixed sum replace each $D_a$ by $D_{a,L}$. By Section 4 the resulting $H_L'$ converges in $L^1$ to the derivative of the finite sum. Invert $\Phi$ at the latter and at $H_L'$, calling the resulting densities $\widetilde m$ and $m_L$. Then $m_L\to\widetilde m$ uniformly, both have positive lower and finite upper bounds independent of $L$, and both tend to 1 at infinity. By Section 3, shrinking the neighborhood for Cauchy's estimate, the defect $D_L$ for $m_L$ satisfies
$$
 |D_L(w/L)|+L^{-1}|D_L'(w/L)|
 \le C L^3 e^{-(1+\eta)L}
$$
uniformly on a fixed neighborhood of $[1,2]$. The constants here may depend on the finite sum.

Give an auxiliary variable $v>0$ the probability density proportional to $e^{-v}m_L(Lv)$. Its mean $d_L$ tends to 1 by dominated convergence and uniform convergence to $\widetilde m$. Take the physical variable $\beta=v/d_L$, obtaining exact mean one, no atom at zero and finite moments of all positive orders. With $Q_L,A_L$ defined using $m_L$ and $s=(1+y/d_L)/L$, the actual pressure and the moment of order $3/2$ are
$$
 P_\epsilon(y)=\frac{Q_L(s)}{Q_L(1/L)},\qquad
 M_{3/2}(y)=\frac{A_L(s)}{(Ld_L)^{3/2}Q_L(1/L)} .
$$
The physical ratio is $Q_L A_L'/(Q_L' A_L)$. On $0\le y\le1$, $Ls$ lies in the chosen neighborhood for all large $L$. Since $Q_L\asymp L$, $-Q_L'\asymp L^2$ and $A_L\asymp L^p$ there,
$$
 |R-p|=\left|\frac{Q_L D_L'-pQ_L'D_L}{Q_L'A_L}\right|
 \le C L^{3-p}e^{-(1+\eta)L}\le e^{-L}.
$$
This checks the ratio for all points of the interval, including zero. At $y=\lambda L$, $s\to\lambda$ and $Q_L(1/L)/L\to1$. Thus the relative pressure tends to $\lambda\int e^{-\lambda x}\widetilde m(x)\,dx$.

Now take successively better finite sums. The local inverse ensures $\widetilde m\to m$ uniformly. For the $n$th approximation choose a threshold beyond which the measurement constraint holds and the relative pressure differs from that approximation's limit by at most $1/n$ on $1/n\le\lambda\le n$. This is possible by uniform convergence on compact subintervals of $(0,\infty)$. Take the thresholds increasing to infinity and use the corresponding construction between successive thresholds. This proves the theorem with a strict margin in (1).

For the endpoint rate replace $m(x)$ by $m(c x)$ with $c>1$. Its defect is $c^{-p}D(s/c)$, so the rate is at least $c\kappa_*$. The $L^1$ norm of $c b(c x)$ is unchanged and the operator $\Phi$ commutes with this dilation, so any stated local invertibility is preserved. Let $c\downarrow1$ and use the same increasing-threshold argument. This proves the full recovery assertion.

## 7. An explicit consequence and the gap remaining

For example take $m_0=1$ and use $H=\gamma H_a$ with $\alpha=3$, $a\ge\kappa_*$ and $\gamma\ne0$ sufficiently small. Sections 2 and 4 give a strictly positive profile with $D(s)=\gamma s^{-3}e^{-a/s}$, and the theorem applies. In particular the logarithmic prediction pressures obtainable by this construction include the whole range of such calibrated Bessel profiles at all these dilations. The sufficient cutoff is strictly below 2. It arises from allowing the forcing to vary with the tolerance while keeping its inverse close in variation norm.

The matching upper bound on the worst-case discrepancy would require more. The unshifted right half-plane continuation for bounded analytic residuals has far-field coefficient $2/\pi$, as in the direct setting of [Brown and Grabovsky, Theorem 2.1](https://arxiv.org/pdf/2401.15178). The construction here pays for the exponential base weighting, which moves the observation slit to $[1,2]$ in the auxiliary variable. Neither a necessary bound at $\kappa_*$ nor a reduction of all positive weak limits to the locally invertible densities of Section 2 follows from the proof. No conclusion on equality of the unrestricted liminf and limsup is claimed.
