# No bounded ambiguity near maximal mixing in mass-to-flavor tomography

**Answer to [PC-91110, Issue 9750](https://github.com/OpenRSI-Foundation/physics-commons/issues/9750).** The answer is **no**. In fact

$$
 \liminf_{c\downarrow0}\frac{D(c)}{\log^2(1/c)}\ \ge\ \frac1{36}.
$$

Here and below the logarithm is natural. This lower estimate is conservative. It does not decide whether there is an ambiguity at any fixed nonzero tilt.

We keep the problem's exact equation on $[0,1]$,

$$
 iU'=\tfrac12[kZ+V(x)(cZ+sX)]U,\qquad U(0)=I,\qquad s=\sqrt{1-c^2},
$$

where $Z=\operatorname{diag}(1,-1)$, $X$ interchanges the two coordinates, $V\ge0$ is $C^1$ with $|V'|\le1$, and the probability is $P_V=|e_c^t U(1,k)e_1|^2$. Here $e_1=(1,0)^t$ and $e_c=(\alpha,\beta)^t=(\sqrt{(1+c)/2},\sqrt{(1-c)/2})^t$. The two profiles share the same given $c$. We write $D(c)$ for the infimum of the larger sup norm over distinct profiles giving the same probability on $[-2,-1]$, with empty infimum $+\infty$.

**Theorem.** Suppose $L\ge5/3$ and

$$
  0<c,\qquad c L^2 e^{6\sqrt L}\le10^{-6}. \tag{1}
$$

Any two such profiles with columns $\int_0^1 V,\int_0^1 W\le L$ giving the same probability are identical.

Indeed, set $L=a\log^2(1/c)$ for any $0<a<1/36$. Then (1) holds eventually, and the columns are bounded by the sup norms. This proves the claimed estimate for the infimum.

**Idea and prior work.** Zhang and Cui's [problem note, pp. 2–3 and 11–13](https://github.com/DelicateNorman/neutrino-matter-ambiguity/blob/31f0ff2330e13a5419d71ecfe5d34b3502d1742b/proof.pdf) reduces the question to reflections of complex zeros and excludes ambiguity for columns up to $\pi$ at small positive tilt. Sections 1 and 2 recall the phase argument and give an elementary small-column estimate. The new count in Sections 3–5 concerns just the **common zeros** of one raw amplitude and the conjugate of its competitor. Each reflected zero must have this property. The scalar equation for the second mass component forces those zeros into a thin horizontal strip, except potentially near the imaginary axis. An energy bound handles that exception even as the column grows. Averaging the two raw amplitudes then gives a derivative with strictly signed real part in the only possible frequency window. We need no bound on the total number of zeros in the upper half-plane as the column increases.

## 1. Which zeros can matter?

Write $(a,b)^t=U(x,k)e_1,\ S(x)=\int_0^x V$ and $\mu=S(1)$. Put

$$
 (A_x,B_x)^t=e^{i(kx+cS(x))/2}(a,b)^t,\qquad
 F=A_1+\tfrac\beta\alpha B_1,\quad G=A_1-\tfrac\alpha\beta B_1 .
$$

Subscripts denote positions. For real $k$, $\alpha^2 |F|^2=P_V,\ \beta^2 |G|^2=1-P_V$. Write $H^*(z)=\overline{H(\bar z)}$. The integral equation makes these amplitudes entire. Thus equal data imply $H_V H_V^*=H_W H_W^*$ everywhere for $H=F,G$.

In the closed upper half-plane $F,G\to1$ at infinity, uniformly on bounded sets of profiles in this problem. Indeed

$$
 A_x'=-isVB_x/2,\quad
 B_x=-\tfrac{is}2\int_0^x e^{ik(x-t)+ic(S(x)-S(t))}V(t)A_t\,dt .
$$

The squared norm of the normalized pair has derivative $-2\Im(k)|B_x|^2$. Consequently $A_x'$ is bounded and integration by parts gives $B_x=O(1/|k|)$, then $A_x=1+O(1/|k|)$, uniformly in $x$. For real $k\to+\infty$ the same integration, using the Riemann–Lebesgue lemma on the fixed integrable terms, gives

$$
 B_1=\frac{s}{2k}\{V(1)-V(0)e^{i(k+c\mu)}\}+o(1/k).
$$

Since $|A_1|^2+|B_1|^2=1$, it follows that

$$
 P_V=\alpha^2+\frac{s^2}{2k}\{V(1)-V(0)\cos(k+c\mu)\}+o(1/k).
$$

Taking $k\to\infty$ along each residue class modulo $2\pi$ shows that the exit values agree and so do the complex numbers $V(0)e^{ic\mu}$ for the two profiles. In particular if either entrance value is positive, both are positive and the columns are equal by (1) and nonnegativity. At $k=0$ the coefficient matrices commute, giving

$$
 F(0)=e^{-i(1-c)\mu/2},\qquad G(0)=e^{i(1+c)\mu/2}. \tag{2}
$$


For either $H=F,G$, there are only finitely many upper zeros. Divide each amplitude by the product of $(k-z)/(k-\bar z)$ over its open upper zeros, with multiplicities. Real zeros match in order by the product identity. The quotient of the resulting functions and its inverse have unit boundary modulus and approach one uniformly at infinity in the closed upper half-plane. The maximum principle makes the quotient one. Consequently $R=H_W/H_V$ is a finite rational product, equal to one at infinity. Every pole $z$ of order $j$ after cancellation is nonreal and is a common zero of $H_V,H_W^*$, each of order at least $j$. This follows also by comparing the orders at $z,\bar z$ in the product identity. If the columns agree, (2) gives $R(0)=1$. A single simple pole is impossible, since then $R(k)=(k-\bar z)/(k-z)$.

It suffices to treat $F$ for signed tilt $\gamma=\pm c$. Indeed $G_V(k,c)=\overline{F_V(-\bar k,-c)}$, by conjugation of the evolution and changing the sign of the second mass component. We shall count common zeros using the raw entire function

$$
 h_V(k,\gamma)=\sqrt2\,e_\gamma^t U_V(1,k;\gamma)e_1 .
$$

It differs from $F_V(k,\gamma)$ by a nowhere vanishing factor.

## 2. Comparison with a constant column

Set $z=\xi+i\eta,\ \omega=\sqrt{\xi^2+\mu^2},\ \Omega^2=z^2+\mu^2$. Direct exponentiation for constant potential $\mu$ at zero tilt gives

$$
 h_0(z)=\cos(\Omega/2)-i\,(z+\mu)\frac{\sin(\Omega/2)}{\Omega}.
$$

The expression is entire, using the removable value. With $\varepsilon=0.205$,

$$
 |h_V-h_0|\le \varepsilon e^{|\eta|/2},\qquad
 |h_V'-h_0'|\le \tfrac12\varepsilon e^{|\eta|/2}. \tag{3}
$$

Here the primes denote complex derivatives in $z$. The norm of any propagator on a subinterval of length $t$ is at most $e^{|\eta|t/2}$ in either direction, from the Hermitian part of its evolution generator. Its derivative is bounded by $(t/2)e^{|\eta|t/2}$ by one insertion of $Z/2$. The Duhamel difference of the two propagators has a single potential difference inserted, independent of $z$. Differentiating the two outside propagators costs in total $1/2$ in the bound. The same cost holds for the detector difference. Since $\|e_\gamma-e_0\|\le c$, $\|\gamma Z+sX-X\|\le2c$, and

$$
 \int_0^1|V-\mu|\le\left(\tfrac12\int_0^1\int_0^1(V(x)-V(y))^2\,dx\,dy\right)^{1/2}\le1/\sqrt{12},
$$

the required coefficient is at most $\sqrt2(1/\sqrt{48}+c(\mu+1))<0.205$ by (1).

If $\mu\le5/3$ there is no real zero. At any such zero,

$$
 \cos^2(\omega/2)+\rho^2\sin^2(\omega/2)\le\varepsilon^2,\qquad
 \rho=|\xi+\mu|/\omega.
$$

The cases $\omega=0$ or $\mu=0$ are immediate exclusions. Thus $\rho\le0.205,\ \xi<0,\ |\xi|<1.35\mu$ and $2.72<\omega<2.81$. But $\cos(2.81/2)>0.16$, so $\rho^2\le(\varepsilon^2-0.16^2)/(1-0.16^2)<0.14^2$. This gives $|\xi|<1.23\mu$, hence $\omega<2.65$, a contradiction. The ratio bounds follow by substituting the endpoints into $|1-r|/\sqrt{1+r^2}$ for $r=|\xi|/\mu$.

Scaling the profile continuously from zero to $V$ preserves this exclusion, and no upper zero can enter from infinity by Section 1. The argument principle therefore excludes all open upper zeros too. If both columns are at most $5/3$, both rational quotients are now one. Otherwise a profile of larger column has entrance value at least $\mu-1/2>0$, by integrating the Lipschitz bound. Hence the columns agree. From now on set

$$
  5/3\le\mu=\int V=\int W\le L,\qquad m=\mu-\tfrac12,\quad M=\mu+\tfrac12.
$$

Both profiles lie in $[m,M]$ pointwise, and $V(1)=W(1)=v$.

## 3. An identity for a reflected pair

Consider any common zero of $h_V(z,\gamma)$ and $h_W^*(z,\gamma)$. Thus the two parameters in the original evolutions are $z,\bar z$ respectively. We show

$$
 |\xi|>200 c M,\qquad |\eta|\le\frac1{0.995 m},\qquad
 \left|\frac1{\xi}+\frac1v\right|\le\frac{2.01}{m^2}. \tag{4}
$$


For a zero of $h_V$, eliminate the first mass component. With primes again meaning position derivatives,

$$
 b''-\frac{V'}V b'+Qb=0,\quad
 Q=\frac{z^2+2\gamma zV+V^2}{4}+\frac{izV'}{2V},\quad
 b(0)=0,\qquad b'(1)=\frac i2(z+v)b(1).
$$

Indeed $b'=i(z+\gamma V)b/2-isVa/2$, and at the exit $a/b=-\sqrt{(1-\gamma)/(1+\gamma)}$. The solution cannot vanish in both components, so divide by $b(1)$ and henceforth normalize $b(1)=1$. Multiplying $(b'/V)'+Qb/V=0$ by $\bar b$ and taking imaginary parts after integration gives

$$
  1+\xi/v+
   \int_0^1 \left[\eta(\xi/V+\gamma)+\xi V'/V^2\right]|b|^2\,dx=0. \tag{5}
$$

The other equation has $W$ in place of $V$ and $-\eta$ in place of $\eta$, with its own normalized component.

### Near the imaginary axis

We first exclude $|\xi|\le200cM$. Choose the upper member of the pair, interchanging the profiles for this estimate if necessary, so $\eta\ge0$. From (1), $c\mu^2\le10^{-6}$, $M\le1.3\mu$, and $|\xi|\le0.00026/\mu$. The real part of the integrated equation is

$$
 \frac{\eta}{2v}+\int_0^1 |b'|^2/V=\int_0^1(\Re Q)|b|^2/V.
$$

Thus $\eta^2\le M^2+0.01+2\eta/m$, which implies $\eta< M+1.5=\mu+2$. For this last comparison the quadratic's left side minus right side is positive and increasing in $\eta$ from $M+1.5$ onwards, since $m\ge7/6,\ M=m+1$.

A bound growing like $\exp(O(\sqrt\mu))$ will be useful here. Set

$$
 \lambda^2=\mu+(\mu^2-\eta^2)_+/4,\qquad E=|b|^2+|b'|^2/\lambda^2 .
$$

Then

$$
 |\lambda^2-Q|\le \mu+\tfrac14(\eta^2-\mu^2)_+
  +\tfrac14(M^2-\mu^2)
  +\tfrac14(\xi^2+2|\xi|\eta+2c|z|M)+\tfrac{|z|}{2m}
 \le4\mu .
$$

In order, the five terms are bounded by $1,1.6,0.3,0.01,1$ times $\mu$, using $|z|\le\mu+2.01$ and $\mu\ge5/3$. Differentiating $E$ and pairing the cross terms gives

$$
 |E'|\le(2/m+|\lambda^2-Q|/\lambda)E\le6\sqrt\mu\,E,\qquad
 E(1)\le1+\frac{(2\mu+2.51)^2}{4\mu}\le5\mu.
$$

Consequently $|b|^2\le5\mu e^{6\sqrt\mu}$. The absolute value of the integral in (5) is at most

$$
 \big[(\eta/m+1/m^2)|\xi|+c\eta\big]5\mu e^{6\sqrt\mu}
 \le6000c\mu^2 e^{6\sqrt\mu}\le0.006.
$$

Here $\eta/m\le22/7,\ 1/m^2\le36/49,\ |\xi|\le260c\mu$. This contradicts $|1+\xi/v|>0.99$. This is the only step requiring exponential smallness in (1).

### The strip and the inverse real part

Now $1/V+\gamma/\xi\ge0.995/V$, and likewise for $W$. On dividing (5) by $\xi$, both integrals

$$
 \int_0^1\left[\eta(1/V+\gamma/\xi)+V'/V^2\right]|b|^2\,dx,
 \quad
 \int_0^1\left[-\eta(1/W+\gamma/\xi)+W'/W^2\right]|\tilde b|^2\,dx
$$

must equal $-1/\xi-1/v$. If $0.995m|\eta|>1$, their signs are strictly opposite. This proves the strip bound. Put $u=|\eta|$. For the member with positive imaginary part (or either at zero), the integrand before the component weight is bounded below by $-(1-0.995m\,u)/m^2$. For the other member it is bounded above by its positive counterpart. Each weight is at most $2e^u/(1+\gamma)\le2.01e^u$ by backward propagation of the normalized exit vector. Since $0.995m>1$, we have $e^u(1-0.995m\,u)\le1$. This proves all of (4).

## 4. Only one frequency window

Choose $\Omega=p+iq$ with $p>0$. This is possible by (4), since $u=|\eta|\le0.862<\mu$. The following relations follow by squaring:

$$
 \omega^2-u^2\le p^2\le\omega^2,\qquad
 q=\xi\eta/p,\qquad |q|\le u,\qquad |\Omega|^2\le\omega^2+u^2 .
$$

In particular $p>|\xi|$. Apply (3) to the two vanishing functions at the same $z$. The constant comparison functions are $h_0$ and $h_0^*$. Averaging the two squared bounds gives

$$
 |\cos(\Omega/2)|^2+
 \left|\frac{z+\mu}{\Omega}\sin(\Omega/2)\right|^2
 \le\delta^2,\qquad \delta=0.205 e^{u/2}. \tag{6}
$$

Thus for some positive odd multiple $J$ of $\pi$,

$$
 |p-J|\le2\arcsin\delta,\quad
 0\le\omega-p\le u^2/(2p),\quad
 \frac{|\xi+\mu|}{\omega}\le
 \frac{\delta}{\sqrt{1-\delta^2}}\sqrt{1+u^2/\omega^2}. \tag{7}
$$

The first bound uses $|\cos(\Omega/2)|^2=\cos^2(p/2)+\sinh^2(q/2)$. The last uses $|\sin(\Omega/2)|^2\ge1-\delta^2$.

Here are convenient outward estimates from (7). In the second row use $\pi\le\mu$.

| Column | $u\le$ | $\delta<$ | $\lvert p-J\rvert<$ | $p>$ | $\omega-p<$ | $\lvert \xi+\mu\rvert/\omega<$ | $-\xi/\mu$ lies in |
|---|---:|---:|---:|---:|---:|---:|---|
| $\mu\ge5/3$ | 0.862 | 0.32 | 0.66 | 2.48 | 0.15 | 0.36 | $(0.57,1.75)$ |
| $\mu\ge\pi$ | 0.381 | 0.25 | 0.51 | 2.63 | 0.024 | 0.261 | $(0.68,1.47)$ |

For the first row use $\omega\ge p>2.48$ in the ratio, and for the second use $\omega\ge\mu$ and $p\ge\sqrt{\pi^2-0.381^2}$ in the shift. The ratio below one forces $\xi<0$, and the last column follows as in Section 2.

**All common zeros use the same $J$.** To see this, compare the span of their real frequencies $\omega$ with the separation of distinct windows.

* For $5/3\le\mu\le\pi$, the span is at most $\pi(\sqrt{1+1.75^2}-\sqrt{1+0.57^2})<2.74$, less than $2\pi-2(0.66+0.15)$.
* For $\pi\le\mu\le9$, it is at most $9(\sqrt{1+1.47^2}-\sqrt{1+0.68^2})<5.14$, less than $2\pi-2(0.51+0.024)$.
* For $\mu\ge9$, (4) places $1/|\xi|$ in $[1/v-d,1/v+d]$ with $d=2.01/m^2$. Hence the span in $|\xi|$ is at most

$$
 \frac{2dv^2}{1-d^2v^2}\le
 \frac{4.02(9.5/8.5)^2}{1-(2.01\cdot9.5/8.5^2)^2}<5.42 .
$$

Indeed $v\le M$, and $M/m,\ M/m^2$ decrease. The derivative of $\omega$ with respect to $|\xi|$ is at most $1.47/\sqrt{1+1.47^2}<0.83$. The span in $\omega$ is therefore less than $4.50$, again smaller than the window separation.

## 5. Common zeros are simple in the common divisor

Consider the average

$$
 T(z)=\tfrac12(h_V(z,\gamma)+h_W^*(z,\gamma)).
$$

It vanishes at every common zero. The two constant comparison functions average to $\cos(\Omega/2)$, so throughout the strip in (4)

$$
 \left|T'(z)+\frac{z}{2\Omega}\sin(\Omega/2)\right|<0.16. \tag{8}
$$

We show that $\Re T'$ has a strict fixed sign on the straight segment between any two common zeros, including a segment consisting of a single point.

On this segment $-\xi/\mu\in(0.57,1.75)$ and $|\eta|\le0.862$. The function $\omega$ stays between its endpoint values because $\xi<0$. Hence $\omega>2.48,\ J-0.66<\omega<J+0.81$ throughout, with the same $J$ from Section 4. It follows that $p\ge\sqrt{2.48^2-0.862^2}>2.32$ and $\omega-p<0.17$. Thus $|p-J|<0.83$. In particular

$$
 |\sin(p/2)|>0.91,\quad |\cos(p/2)|<0.41,\quad
 |\sinh(q/2)|<0.45,
$$

and the first sine has constant sign. Also

$$
 \Re(z/\Omega)=\frac{\xi}{p}\left(1+\frac{\eta^2-q^2}{p^2+q^2}\right)
 \le-\frac{|\xi|}{\omega}<-0.49,\qquad
 |\Im(z/\Omega)|=\frac{|\eta|(p^2-\xi^2)}{p(p^2+q^2)}<0.38 .
$$

Consequently the real part of $-z\sin(\Omega/2)/(2\Omega)$ has the sign of $\sin(p/2)$ and magnitude greater than

$$
 (0.49\cdot0.91-0.38\cdot0.41\cdot0.45)/2>0.18.
$$

By (8) the signed real part of $T'$ stays strictly positive after multiplication by that same sign. Integrating $T'$ along a segment and dividing by the endpoint difference rules out two distinct common zeros. The derivative at a common zero cannot vanish, so the two functions cannot both vanish there to order at least two.

By Section 1 each rational quotient has at most one simple pole, which (2) excludes. We have therefore recovered both normalized amplitudes exactly.

## 6. From the two phases to the profile

For completeness we give the Volterra uniqueness step of Zhang and Cui, [p. 3](https://github.com/DelicateNorman/neutrino-matter-ambiguity/blob/31f0ff2330e13a5419d71ecfe5d34b3502d1742b/proof.pdf). Equality of $F,G$ gives equality of $A_1,B_1$. Thus the first columns of the two exit propagators are parallel for real $k$, and the $(2,1)$ entry of $U_W^\dagger U_V$ vanishes at both endpoints. Differentiation and the special unitary form give, for $g=V-W$,

$$
 0=\int_0^1 g(x)\big[s(a_Wa_V-b_Wb_V)-c(b_Wa_V+a_Wb_V)\big]\,dx .
$$

The bracket equals

$$
 s e^{-ic(S_V(x)+S_W(x))/2}e^{-ikx}
   +\int_{-x}^x K(x,t)e^{-ikt}\,dt
$$

with bounded measurable kernel. Indeed, in each propagator expand in off-diagonal transitions, retaining the diagonal phases. The no-transition term occurs only in the first component, with phase $e^{-i(kx+cS(x))/2}$. For $n\ge1$ transitions the Fourier variable is $x/2$ minus the total length in the second state. It lies in $[-x/2,x/2]$ and has derivative of magnitude one with respect to the last transition point. Integrating over that point gives a density bounded by $(\|V\|_\infty/2)^n x^{n-1}/(n-1)!$, or the corresponding bound for $W$. Summing and convolving the measures proves the kernel formula. Fourier uniqueness for positive $t\in(0,1)$ now gives $s|g(t)|\le C\int_t^1 |g(x)|\,dx$ almost everywhere. Backward Gronwall yields $g=0$, proving the theorem.

## Scope and sources

The proof uses no sampled probability matching and no numerical zero count. The accompanying `check.py` checks slack in the elementary constants with rational bounds. Positive tilt is necessary in the step recovering the column from the entrance phase. At $c=0$ the argument against a single reflected zero from (2) need not apply.

* X. Zhang and Z. Cui, [proposer's note at the pinned revision](https://github.com/DelicateNorman/neutrino-matter-ambiguity/tree/31f0ff2330e13a5419d71ecfe5d34b3502d1742b), especially pp. 2–3 and 11–13, supply the starting normalization, phase recovery, endpoint observations, constant comparison and earlier threshold bounds.
* E. Kh. Akhmedov, M. A. Tórtola and J. W. F. Valle, [Geotomography with solar and supernova neutrinos](https://arxiv.org/abs/hep-ph/0502154v2), give the mass-incidence motivation. J. Ilmavirta, [Coherent quantum tomography](https://arxiv.org/abs/1507.00558v2), studies reconstruction from path families. P. Jaming, K. Kellay and R. Perez III, [On the effect of zero-flipping](https://arxiv.org/abs/2103.05937v1), discuss the general phase-retrieval mechanism.
* The earlier Physics Commons contributions [9188](https://github.com/OpenRSI-Foundation/physics-commons/issues/9188), [9361](https://github.com/OpenRSI-Foundation/physics-commons/issues/9361) and [9572](https://github.com/OpenRSI-Foundation/physics-commons/issues/9572) concern a different incident basis and a uniqueness question up to reversal. The present common-zero estimate uses the second mass component's Dirichlet condition at the entrance and its zero-dependent Robin condition at the exit.
