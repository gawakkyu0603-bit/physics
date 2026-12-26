# A uniform width bound for optimal tracer stripes

**Yohtaro Soga** (Independent researcher)

## 1. Result and inputs

In [PC-90993, Zhang and Cui, #8937](https://github.com/OpenRSI-Foundation/physics-commons/issues/8937) let $m\in(0,1)$ and write $K=K(m)$ and $E=E(m)$ for the complete elliptic integrals in the parameter convention. Put
$$
 R=E/K,\quad Q=q^2=4\left(\frac{(4-2m)R+m-1}{3}-R^2\right),\qquad
 \lambda=2-m-2R,\qquad c_*=2-m+2\sqrt{1-m+m^2}.
$$
Take $q=\sqrt Q>0$. Use normalized averages on the rectangle of periods $2K$ and $2\pi$ in $x,y$, respectively. The threshold $c_{\rm g}$ is the infimum of $c>0$ such that, for every real periodic $H^1$ function $f$,
$$
 Q\operatorname{Var}(f^2)\le \langle f_x^2+c f_y^2+\lambda f^2\rangle^2. \tag{1}
$$
When (1) holds, the unit-mean-square stripe shear $U_*=(2/q)(\operatorname{dn}^2(x\mid m)-R)$ optimizes the tilted tracer growth rate.

**Theorem.** For all $0<m<1$,
$$
 c_*\le c_{\rm g}\le (29/25)c_* .
$$
In physical coordinates this guarantees stripe optimality up to at least $5/\sqrt{29}$ of the transverse period of the first linear instability. For example, at $m=1/2$ the test below also gives $c_{\rm g}\le3.468$, compared with $c_*=3/2+\sqrt3$. The narrower question whether $c_{\rm g}=c_*$ for all $m$ remains open here.

I use [Zhang and Cui's fixed note](https://github.com/DelicateNorman/shear-dispersion-threshold/blob/a2944abe8b8e3442b372bf440a2ba86d86ca66d6/proof.tex), Sections 1–4 and 7, for (1), the lower threshold, and the one-coordinate variational calculation. They also proved equality in unspecified neighborhoods of the two endpoints. The contribution here is an explicit global test, including the intermediate range. Its proof uses one numerical certificate in a single parameter. Section 5 explains all its interval tests.

Let $N(g)=\langle g^2\rangle_x$, $V(g)=\operatorname{Var}_x(g^2)$, and
$$
 L(t)=\sup_{N(g)=1}\{t\sqrt{V(g)}-\langle g'^2\rangle_x\},\quad t\ge0.
$$
We have $L(q)=\lambda>0$. For any auxiliary $0<\mu<1$, with $\kappa=K(\mu)/K$, the same one-dimensional result by rescaling gives
$$
 L\big(\kappa^2\sqrt{Q(\mu)}\big)=\kappa^2\lambda(\mu). \tag{2}
$$
Here $Q(\mu)$ and $\lambda(\mu)$ have the same definitions as above. At fixed reference period the tilt in (2) increases strictly with $\mu$ by Section 3 of that note. Hence $Q(\mu)K(\mu)^4$ and $\lambda(\mu)K(\mu)^2$ increase, the latter by monotonicity of $L$.

## 2. A transverse estimate

Write $f=a(x)+h(x,y)$ with $\langle h\rangle_y=0$. At each $x$ put $b^2=\langle h^2\rangle_y$, $b\ge0$, and $H=\langle h_y^2\rangle_y-b^2\ge0$. For smooth functions $b$ is Lipschitz and $b'^2\le\langle h_x^2\rangle_y$ almost everywhere. It suffices to prove (1) for smooth functions by density and the embedding into $L^4$.

At each $x$, write $h=g+\bar g$ using just the strictly positive frequencies in $g$. Let $A=\sum_{j\ge1}|g_j|^2=b^2/2$. Then $H=2\sum(j^2-1)|g_j|^2$. Cauchy–Schwarz on the ordered pairs with sum $n$ gives
$$
 \|g^2\|_2^2\le\sum_{i,j\ge1}(i+j-1)|g_i g_j|^2\le A^2+AH/3 .
$$
For the second inequality use $j-1\le(j^2-1)/3$. Pairing the arrays $g_i g_j$ and $g_{i+j}$ gives
$|\langle g^2\bar g\rangle_y|\le A\sqrt{H/6}$.
Pairing $g_i g_j g_k$ and $g_{i+j+k}$ gives the bound $A^{3/2}\sqrt H/2$, since $\binom{n-1}{2}\le(n^2-1)/2$. Thus
$$
 |\langle h^3\rangle_y|\le\sqrt{3/2}\,b^2\sqrt H,\qquad
 \langle h^4\rangle_y\le\tfrac32 b^4+b^2H+\sqrt2\, b^3\sqrt H . \tag{3}
$$

For $s>0$ write $\chi(s)=K\coth(K\sqrt s)/\sqrt s$. The periodic resolvent bound is
$$
 \|u\|_\infty^2\le\chi(s)E_s(u),\qquad E_s(u)=\langle u'^2+s u^2\rangle_x .
$$
This follows by Fourier Cauchy–Schwarz and $\sum_{j\in\mathbb Z}(s+\pi^2j^2/K^2)^{-1}=\chi(s)$, equivalently by solving the one-dimensional Green function equation with periodic boundary conditions. Consequently
$$
 \langle b^4\rangle_x\le\chi(W/3)\,E_{W/3}(b)N(b)\le\frac{3\chi(W/3)}{8W}E_W(b)^2,
 \qquad W=c+\lambda ,
$$
by maximizing the quadratic in $N(b)$.

## 3. An explicit sufficient test

Set $P=E_\lambda(a)$, $Z=E_W(b)$ and $J=\langle H\rangle_x$. The right side of (1) is at least $(P+Z+cJ)^2$. Suppose $2c>Q\chi(W)$ and define
$$
 C=\frac{3Q\chi(W/3)}{8W}\left(\frac32+
 \frac{3Q\chi(\lambda)}c+\frac{Q\chi(W)}{4c-2Q\chi(W)}\right).
$$
Expansion, (3) and Cauchy–Schwarz yield
$$
 Q\operatorname{Var}(f^2)\le Q V(a)+2Q[3\langle a^2 b^2\rangle_x-N(a)N(b)]
   + C Z^2+2c(P+Z)J . \tag{4}
$$
Indeed, discard $-Q N(b)^2$. The term $Q\langle b^2 H\rangle_x$ costs at most $Q\chi(W)ZJ$. The terms with $\sqrt H$ are bounded by
$$
 Q\big(\sqrt{24\chi(\lambda)P}+\sqrt{2\chi(W)Z}\big)
 \sqrt{\langle b^4\rangle_x J}.
$$
Absorb the two terms with Young's inequality using $2cPJ$ and $(2c-Q\chi(W))ZJ$, respectively. The remaining multiples of $\langle b^4\rangle_x$ give exactly the constant in (4), also when one component vanishes.

Suppose $C<1$. If $P=0$ the conclusion follows already. Otherwise put
$$
 z=\sqrt{QV(a)}/P\in[0,1],\qquad u=N(a)/P,\qquad
 A_0=(\pi/K)^2,\quad T=Q/\lambda,\quad r=A_0/T .
$$
Here $z\le1$ by (2). Cauchy–Schwarz on the centered squares and the definition of $L$ bound the mixed term in (4), divided by $2P$, by
$$
 2Q u N(b)+3q z\sqrt{V(b)}
 \le \langle b'^2\rangle_x+(2Q u+D)N(b)
$$
for any $D\ge L(3q)$.

The simple estimate $V(a)\le4N(a)\langle a'^2\rangle_x/A_0$ follows by taking a mean-zero periodic primitive $G$ of $a^2-N(a)$. Integrate by parts to get $V(a)=-2\langle Gaa'\rangle_x$ and use $\langle G^2a^2\rangle_x=N(a)\langle G^2\rangle_x$ and Poincaré's inequality. This gives $L(t)\le t^2/A_0$, so $0<r\le1$. Also $z^2\le4Q u(1-\lambda u)/A_0$. Hence
$$
 2Q u\le T(1+\sqrt{1-r z^2})
 \le T(1+\sqrt{1-r}+\sqrt r\sqrt{1-z^2}).
$$
It is therefore sufficient that either
$$
 W\ge 2T+D \tag{5}
$$
or both
$$
 W\ge T(1+\sqrt{1-r})+D,\qquad W^2(1-C)\ge T^2 r . \tag{6}
$$
Indeed the mixed term then costs at most $2PZ(1+\sqrt{1-z^2}\sqrt{1-C})$. The last summand fits into the unused squares $(1-z^2)P^2+(1-C)Z^2$ by Young's inequality. This proves (1). For every fixed $m$ these tests succeed for all sufficiently large $c$.

## 4. Analytic endpoints

Take $c=(29/25)c_*$ throughout. We have $c_*\ge3$ and $c_*\ge A_0$ by the formula and $K\ge(\pi/2)\sqrt{2/(2-m)}$.

For $m\le1/4$, $A_0\ge4(1-m)\ge3$, and $Q\le m^2$ by the range of $\operatorname{dn}^2$. Thus $\eta=q/A_0\le1/12$. The trial $1+\sqrt2\,\eta\cos(\pi x/K)$ in $L(q)$ gives $\lambda\ge(q^2/A_0)/(1+\eta^2)$ by retaining only the first harmonic in the variance. Consequently $T/A_0\le145/144$, $\sqrt{1-r}\le1/12$, and we may take $D=9Q/A_0$. The first condition of (6) follows since $(145/144)(13/12)+9/144<29/25$. The Fourier series bound $\chi(s)\le1/s+\pi^2/(3A_0)$ yields $Q\chi(\lambda)/A_0<1.04$, $Q\chi(W)/A_0<0.04$, $Q\chi(W/3)/A_0<0.05$. These imply $2c>Q\chi(W)$ and $C<0.08$, sufficient also for the second condition of (6).

For $v=-\log(1-m)\ge280$ write $h=1-m$. We have $K>130$ by monotonicity and the endpoint check in Section 5. Also $h<10^{-30}$, $K\sqrt h\le\pi/2$, and $1\le E\le1+\sqrt h$ by integrating the elementary pointwise bounds on its integrand. Thus $\lambda>0.984$, $QK<2.67$, $T<0.021$, $W>4.464$. Choose $\mu$ with $K(\mu)=2.1K$. Since $1-\mu<h$, the same estimates give
$$
 K(\mu)Q(\mu)\ge 8/3-(4/3)(1-\mu)K(\mu)-4E(\mu)^2/K(\mu)>2.65 .
$$
Since $2.1^3\cdot2.65>9\cdot2.67$, (2) permits $D=4.411$. This gives (5). For $s\ge0.984$ we have $\coth(K\sqrt{s})<1.01$, so $Q\chi(\lambda)<2.73$, $Q\chi(W)<1.29$, $Q\chi(W/3)<2.22$. These imply $2c>Q\chi(W)$ and $C<0.8$.

## 5. Certificate for the intervening range

The [checker](check.py) uses python-flint 0.9.0, with 224-bit Arb arithmetic. It evaluates $K=\pi/(2\operatorname{AGM}(1,\sqrt h))$ and $E=2R_G(0,h,1)$ using the arithmetic-geometric mean and Carlson's symmetric integral. See [DLMF 19.8](https://dlmf.nist.gov/19.8) and [19.25](https://dlmf.nist.gov/19.25).

Cover $0.28\le v\le280$ by recursive bisection with endpoints in millionths. This overlaps the first endpoint regime since $e^{-0.28}>3/4$. Each accepted interval uses the hulls of the endpoint enclosures of $K,h,QK^4,\lambda K^2$ by monotonicity. Divide the last two by the required powers of the interval for $K$. The formulas of Section 3 then give interval enclosures. In the square root of $1-r$ it suffices to use the lower endpoint of the enclosure for $r$ because analytically $0<r\le1$. To choose $D$, find a single auxiliary parameter by binary search on the same scale, then verify that $Q(\mu)K(\mu)^4$ exceeds nine times the upper-endpoint value of $QK^4$. Formula (2) now provides $D$ throughout that interval. The proof requires only the final verified inequalities, independent of how the auxiliary parameter is selected.

All 1,704 accepted intervals verify $2c>Q\chi(W)$, $0<C<1$ and (6). The same script verifies sharper pointwise tests using the auxiliary depths in its table, including the example in Section 1. These nine examples alone would not give an interval proof. The complete result uses Sections 3–5. No claim of optimality below the certified costs is implicit.
