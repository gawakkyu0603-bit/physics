# Uniform estimates and a quantitative return trace near an ellipse

Supplement to [PC-91645, solution #16395](https://github.com/OpenRSI-Foundation/physics-commons/issues/16395). This gives the detailed $9/20$ argument for §§1–4 of the [original proof](https://github.com/gawakkyu0603-bit/physics/blob/b6f529f9e854b674e72272f3a519130d3e52bf7f/OpenRSI-Physics/physics-commons-pc91645/proof.md) and uses its [two-zero certificate](https://github.com/gawakkyu0603-bit/physics/blob/b6f529f9e854b674e72272f3a519130d3e52bf7f/OpenRSI-Physics/physics-commons-pc91645/lower.md). Additional conclusions include an explicit sufficient radius, a two-sided trace estimate and, in §7, a construction of paired orbits at infinitely many prescribed periods on a single table without using the mesh certificate.

**Theorem.** Fix $\beta=9/20$. Send the reference ellipse to the unit disk by any fixed orientation-preserving affine map. Let $h_0$ be the support of the transformed table and suppose
$$
 \eta=\|h_0-1\|_{3,\beta}\le 10^{-120}.
$$
For every nonellipse there is an outer billiard orbit of least period $q$ with
$$
 \boxed{\quad \frac{1}{100}\,M q^{-29/20}
 < |\mathrm{tr}D T^q-2| < 2000\,M q^{-29/20} .\quad}       \tag{A}
$$
Here $T$ is the outer billiard map, and $M>0$ is the weighted Fourier supremum after the normalization in §1. In fact (A) holds for an orbit of each period $q\ge3$ satisfying $q^{3+\beta}|\widehat f(q)|\ge M/1.001$. At least one such $q$ exists. The return preserves area, so it has no multiplier $+1$. The radius is deliberately conservative. The estimate does not choose the sign of the trace difference or give a lower bound independent of the table and period.

**Provenance.** We use the signed tangent-polygon action of [Bo Chen, #8856, §§1–2](https://github.com/bochencs/pc12481-outer-billiard-coexisting-rational-curves/blob/831b69975e86dc60e15e8da0ef5696f36ea647f6/PROOF.md) and the winding, transverse norms and return determinant identity of [曹皓玮 (gitchw), #16177, fixed proof §§1–2](https://github.com/gitchw/physics-commons-contributions/blob/794b5ead567bbb8de063417474c24adc87ad6d8a/pc91645/proof.md), denoted by G. G obtains a pair of prescribed types near ellipses in $C^5$, two further quantitative ranges and a generic theorem. No uniform estimate from G §3 is assumed. The width coordinate, half-turn cancellation and two-zero test are from #16395. We quantify the coordinate normalization and compare the two determinants in the trace identity with the **same** constant-coefficient form. The latter choice prevents a loss exponential in the period.

## 1. Norms, affine normalization and Fourier scale

On the $2\pi$ circle, $\|g\|_{r,\beta}$ is the maximum of $\|g^{(i)}\|_\infty$ and $[g^{(i)}]_\beta$ over $0\le i\le r$, with shortest-arc distance. This is equivalent to including just the top seminorm, by the mean value theorem. For a function of two edge variables let $|g|_r$ be the largest sup norm of a partial derivative of total order at most $r$, including order zero. The respective product constants are $2^{r+1}$ and $2^r$ by Leibniz' rule. All averages below are normalized.

For a support $h$ near $1$, write
$$
 b(a)=\tfrac12(h(a)+h(a+\pi)),\qquad
 c=\mathrm{avg}_a b^{-2},\qquad
 B(a)=c^{-1}\int_0^a b(v)^{-2}\,dv,\qquad A=B^{-1}.
$$
An additive constant in $B$ is harmless. The two lifts commute with addition of $\pi$. Put
$$
 H=h\circ A=1+f,\quad w=b\circ A,\quad o=H-w.
$$
Then $A'=cw^2$, $c^{-1}=\mathrm{avg}_t w^2$, and $w,o$ are respectively even and odd under the half-turn.

### Removing the five modes with a radius

Use subscript $0$ for these objects before the additional affine change, with $B_0(0)=0$. The change $K\mapsto L(K+x)$ has support
$$
 E(a)\,[h_0(\theta(a))+x\cdot n(\theta(a))],\quad
 E(a)=|L^T n(a)|,\quad n(a)=(\cos a,\sin a),\quad
 \theta(a)=\arg(L^T n(a)).
$$
For $\det L>0$ one has $\theta'=\det L/E^2$ and the new half-width is $E(b_0\circ\theta)$. Thus $c=c_0/\det L$ and we may take $B=B_0\circ\theta$. In this coordinate the new height is
$$
 H(t)=\frac{H_0(t)+x\cdot n(A_0(t))}{|L^{-T}n(A_0(t))|}.
$$
This exact covariance avoids differentiating composition in the full Hölder topology.

Let $P$ project onto modes $|j|\le2$ and let $g$ be a real polynomial in these modes with $\|g\|_\infty\le10\eta$. Split $g=r+x\cdot n$ into half-turn even and odd parts, each bounded by $10\eta$. Write $r=n^TSn$ for a real symmetric matrix $S$ and set $L=(I-2S)^{-1/2}$. This is positive definite since $\|S\|=\|r\|_\infty$. The new height $H_g$ has the denominator $\sqrt{1-2r(A_0)}$.

We have $|c_0-1|\le4\eta$, $\|A_0'-1\|_\infty\le10\eta$, hence $\|A_0-\mathrm{id}\|_\infty\le100\eta$ on the lifts. Since $\|g'\|_\infty\le6\|g\|_\infty$, the replacement of $g\circ A_0$ by $g$ costs at most $6000\eta^2$. For $|y|\le10\eta$,
$$
 |(1-2y)^{-1/2}-1-y|\le10 y^2 .
$$
Multiplication by the numerator, which differs from $1$ by at most $11\eta$, now gives
$$
 \|H_g-1-(H_0-1)-g\|_\infty\le10^4\eta^2 .
$$
Since $\|P\|_{\infty\to\infty}\le5$, the continuous map $g\mapsto-P(H_g-1-g)$ carries this closed five-dimensional ball into itself. A Brouwer fixed point gives $P f=0$.

Here are bounds on the top norm at any such fixed point. For a lift $\phi$ put $D_\phi=\max(1,\|\phi'\|_{2,\beta})$. The chain rule yields
$$
 \|v\circ\phi\|_{3,\beta}\le 50 D_\phi^4\|v\|_{3,\beta}.
$$
Indeed each $v^{(i)}\circ\phi$ has seminorm at most $D_\phi^\beta\|v\|_{3,\beta}$, and the terms at order three have factors $(\phi')^3,3\phi'\phi'',\phi'''$. For $A_0$ the derivatives of $b_0^2$ of orders $1,2,3$ are bounded by $4\eta$. Differentiating $A_0'=c_0 b_0^2(A_0)$ successively gives bounds $10\eta,30\eta,100\eta$ for orders $2,3,4$. Hence $D_{A_0}\le2$. Each of $r,x\cdot n$ has norm at most $2000\eta$ through order $3$ including seminorms, by summing its five Fourier bounds through order $4$ and using $\pi^{1-\beta}<4$. After composition each has norm at most $2\cdot10^6\eta$. For $y=r\circ A_0$ the norm of $(1-2y)^{-1/2}-1$ is at most $10^5\|y\|_{3,\beta}$, by the same chain rule with the first four scalar derivatives bounded by $200$ on $[-.01,.01]$ and the mean value theorem for the value. Applying the product bound gives
$$
 \delta=\|f\|_{3,\beta}\le10^{15}\eta\le10^{-100}.             \tag{1a}
$$
The initial curvature radius is positive by the hypothesis, and invertible affine changes preserve strict positive curvature. They conjugate the billiards since tangencies and midpoints are preserved. If $f=0$ the table would be an ellipse.

For a radius in the original support norm, let $L_*$ be the linear part taking the reference ellipse to the disk, and $E_*,\theta_*$ the functions defined above for $L_*$. The support difference is transformed to $E_*((h-h_{\rm ellipse})\circ\theta_*)$. A sufficient radius is therefore $10^{-120}/(800\|E_*\|_{3,\beta}D_{\theta_*}^4)$.

### Two small quantities

For normalized Fourier coefficients define
$$
 M=\sup_{j\ge3}j^{3+\beta}|\widehat f(j)|,\qquad m=50M.
$$
Differencing $f'''$ at step $\pi/j$ yields $0<M\le\pi^\beta\delta/2<\delta$. Also
$$
 \|f\|_{2,\beta}\le m .                                      \tag{1b}
$$
In fact the supremum bounds for orders $0,1,2$ are at most $2M\sum_{j\ge1}j^{-1-\beta}$. The modulus at distance $0<u\le1$ costs at most
$$
 2M\left(u\sum_{j\le1/u} j^{-\beta}
       +2\sum_{j>1/u} j^{-1-\beta}\right)
 \le 2M\left(\frac1{1-\beta}+\frac{2^{1+\beta}}{\beta}\right)u^\beta
$$
by integral comparison and $\lfloor1/u\rfloor\ge1/(2u)$. Larger distances use twice the supremum. These operations are legitimate since the twice differentiated series is absolutely convergent. The bounds apply to $w-1,o$ and $w-o-1=f(\cdot+\pi)$ as well. In particular $c^{-1}-1=\mathrm{avg}(w-1)^2$ lies between $0$ and $\min(m^2,\delta^2)$.

## 2. The edge, with constants independent of the period

For $q\ge3$ use G's $p=(q-1)/2$ for odd $q$, $q/2-1$ for $4\mid q$, and $q/2-2$ otherwise. Then $(p,q)=1$, $\lambda=\pi(q-2p)\in\{\pi,2\pi,4\pi\}$ and $\alpha=2\pi p/q=\pi-\lambda/q\ge\pi/3$. Write
$$
 z_i=t+i\alpha+u_i,\qquad (Du)_i=q(u_{i+1}-u_i),\qquad
 s_i=\lambda-(Du)_i
$$
with $u$ periodic and mean zero. On $|s-\lambda|\le1/2$ set
$$
 R=\int_0^1w(z-rs/q)^2\,dr,\quad
 U=\tfrac12(H(z)+H(z+\pi-s/q)),\quad
 V=\tfrac12(H(z)-H(z+\pi-s/q)),\quad x=csR .
$$
The physical angle gap is $\pi-x/q$, by integrating $A'=cw^2$ backwards from $z+\pi$. Here $2<s<14$, $s/(2q)\le\pi/3+1/12$ and $|cR-1|\le .001$, so all gaps lie in $(0,\pi)$. With
$$
 e(x)=q^{-1}\cot(x/(2q)),\qquad j(x)=q\tan(x/(2q)),\qquad
 l(x)=q^2(e(x)-2/x),
$$
the area action divided by $q^2$ is
$$
 F(t,u)=\mathrm{avg}_i E(z_i,s_i),\qquad E=e(x)U^2-q^{-2}j(x)V^2.     \tag{2}
$$
Indeed the tangent-area edge at gap $d$ is $U^2\tan(d/2)-V^2\cot(d/2)$.

### Scalar bounds

On every segment from $s$ to $x$ the derivatives through order six of $e,j,l$ are bounded by $10^8$. To check this at once, enlarge any point of the segment to a complex disk of radius $1/2$. For its variable $y$ one has $1<|y|<15$, $|\xi|=|y/(2q)|<1.3$. Thus $|\cos\xi|\ge\cos(1.3)>1/8$ and $1/2<|\sin\xi/\xi|<4$. For the latter, the absolute tail after the constant is at most $(1.3^2/6)/(1-1.3^2/20)$. Also $|\xi\cos\xi-\sin\xi|\le4|\xi|^3/3$ by integrating $-\xi\sin\xi$. Now
$$
 j(y)=\tfrac y2\frac{\tan\xi}{\xi},\qquad
 l(y)=\tfrac y2\frac{\xi\cos\xi-\sin\xi}{\xi^2\sin\xi}.
$$
The three functions have modulus below $300$, so Cauchy's derivative bound $300\cdot2^6\,6!<10^8$ suffices. With $v=\lambda/(2q)\le\pi/3$,
$$
 e(\lambda)\ge1/13,\quad \kappa=e''(\lambda)=\frac{\cos v}{2q^3\sin^3 v}
 \ge\frac{2}{(4\pi)^3}>\frac1{2000},\quad
 2\le\frac{e(\lambda)}{\kappa}=2q^2\sin^2 v<80 .                \tag{2a}
$$
Use $2v/\pi\le\sin v\le v$ in the last bounds.

For later use, composing any scalar function whose first four derivatives and value are bounded by $10^8$ with an argument of norm at most $20$ costs at most $10^{14}$ in $|\cdot|_3$ or in the one-variable $\|\cdot\|_{3,\beta}$ norm. In the latter case the third derivative seminorm, divided by $10^8$, is at most
$$
 20^4+3\cdot20^3+3(20^3+2\cdot20^2)+20^2+20<10^6
$$
by the three terms of the chain rule. The same bounds hold at lower order. The scalar range must contain the interval traversed by the argument.

### Width cancellation

Set $a_2=m,\ a_3=\delta$ and abbreviate
$$
 P_*=\min(mq^{-\beta},\delta/q),\qquad T_*=m q^{-1-\beta},\qquad K=10^{22}.
$$
Define $a(s)=e(s)+2(c^{-1}-1)/s$, $B_q=E-a(s)$. We prove
$$
 \left|B_q-\frac{2o'}{cq w}\right|_1\le K T_*,\qquad
 |B_q|_2\le K P_*,\qquad |B_q|_3\le K\delta .                  \tag{3}
$$
Split the edge exactly as
$$
 B_q=\frac{2}{cs}\frac{U^2-R}{R}
       +q^{-2}\{l(x)U^2-l(s)-j(x)V^2\}.
$$
For $k=2,3$ the affine shifts give $|U-1|_k,|V|_k\le a_k$, $|R-1|_k\le3a_k$ and $|x-s|_k\le600a_k$. Indeed a shift derivative in $s$ contributes at most $1/q$, and $w^2-1=2(w-1)+(w-1)^2$. In particular $|x|_3\le20$. For the braces, write $l(x)-l(s)=(x-s)\int_0^1 l'(s+r(x-s))\,dr$. Its norm is at most $8\cdot600 a_k\cdot10^{14}$. The remaining terms are $l(x)(U^2-1)$ and $-j(x)V^2$, with $|U^2-1|_k\le3a_k$ and $|V^2|_k\le8a_k^2$. Thus the braces have norm at most $10^{20} a_k$. The prefactor $q^{-2}$ yields all three required powers of $q$, using both values of $k$ for the second bound.

For $g=w-o-1$ or $w^2-1$ and $0\le r\le1$, write $\Delta g=g(z-rs/q)-g(z)$. Then
$$
 |\Delta g|_1\le50m/q,\quad |\Delta g|_2\le50P_*,\quad
 |\Delta g|_3\le6\delta,\quad
 |\Delta g+(rs/q)g'|_1\le600T_* .                              \tag{3a}
$$
Indeed $\|g\|_{k,\beta}\le3a_k$. For two pure $z$ derivatives the difference is bounded both by $3m(14/q)^\beta$ and by $3\delta(14/q)$. Lower orders satisfy the same pair of bounds. Each mixed derivative with at least one $s$ derivative costs at most $3a_k/q$ through order $k$. For the last estimate put $h=rs/q$. For the value and the $z$ derivative, integrate the difference of $g'$ and of $g''$, respectively, to obtain $3m h^{1+\beta}/(1+\beta)$. The $s$ derivative costs at most $(r/q)3mh$. These estimates require no fourth derivative of the support.

Now $U-w$ is half the first difference in (3a) at $r=1$, while $R-w^2$ is the average of the second kind of difference. Thus
$$
 |U^2-R|_2\le10^3 P_*,\qquad |U^2-R|_3\le 200\delta
$$
by factoring $U^2-w^2$. For the leading term use
$$
 U^2-R=2w(U-w)-(R-w^2)+(U-w)^2.
$$
The linear contributions are $-(s/q)w(w'-o')+(s/q)ww'=(s/q)wo'$. The error has $|\cdot|_1$ norm at most $10^5 T_*$ by (3a) and $2(50m/q)^2\le5000 T_*$. Since $R,w^2\ge .9$ and their derivatives of orders $1$ to $3$ are bounded by $1$, each reciprocal has $|\cdot|_3$ norm below $10^4$ by direct differentiation. Consequently
$$
 |R^{-1}-w^{-2}|_1\le4\cdot50(m/q)\,10^8 .
$$
Replacing $R^{-1}$ by $w^{-2}$ in the leading term costs at most $10^{14}T_*$ before multiplying by $2/(cs)$, since $|(s/q)wo'|_1\le112m/q$. Finally $|2/(cs)|_3\le4$. Combining the bounds proves (3), including independence of the leading term from $s$.

## 3. Inversion and cancellation on the cyclic array

We include the correction depending only on $s$ in the reference form. Put
$$
 k_*=a''(\lambda)=\kappa+4(c^{-1}-1)/\lambda^3,\qquad
 J(v,y)=k_*\mathrm{avg}(Dv)(Dy).
$$
By (1a) and (2a), $\kappa\le k_*\le2\kappa$. On mean-zero variations take $\|v\|_*=\|Dv\|_\infty$ and measure functionals by $\|\ell\|_{\rm d}=\sup_{\mathrm{avg}|Dy|\le1}|\ell(y)|$. Summing differences gives $\|y\|_\infty\le\mathrm{avg}|Dy|$. The range of $D$ is the mean-zero space. Testing $J(v,\cdot)$ against $Dy$ equal to $q/2$ times the difference of coordinate vectors at a maximum and minimum of $Dv$ gives
$$
 \|J(v,\cdot)\|_{\rm d}\ge(k_*/2)\|v\|_*,\qquad \|J^{-1}\|\le4000 .
$$
Invertibility follows from injectivity in equal finite dimensions.

At $\|u\|_*\le\rho=10^{-16}$, each entry of the edge Hessian after subtracting the $ss$ entry $k_*$ is bounded by
$$
 r(u)=10^9\|u\|_*+K\delta/q
$$
since $|a'''|\le10^9$. Variations at an edge are $(v_i,-Dv_i)$. Thus
$$
 |(F_{uu}-J)[v,y]|\le r(u)\mathrm{avg}(|v|+|Dv|)(|y|+|Dy|).
$$
The last average is at most $4\|v\|_*\mathrm{avg}|Dy|$, and for $y=v$ it is at most $4\mathrm{avg}|Dv|^2$ by Cauchy–Schwarz. In particular $4000\cdot4r(u)<1/2$. This gives coercivity, $\|F_{uu}^{-1}\|\le8000$ in the two norms and contraction constant at most $1/2$ for $u\mapsto u-J^{-1}F_u$.

To bound the center displacement, the term $a'(\lambda)$ averages against $-Dy$ to zero. By (3) the rest of $F_u(t,0)[y]$ is
$$
 \frac2{cq}\mathrm{avg} b_i y_i
    +\text{an error bounded by }2K T_*\mathrm{avg}|Dy|,
 \qquad b_i=(o'/w)'(t+i\alpha).
$$
We have $\|(o'/w)'\|_{0,\beta}\le10^5m$ by (1b), the product bound and $\|1/w\|_{2,\beta}\le10^4$ (differentiate twice, using $w\ge .9$). This derivative changes sign under the half-turn, so
$$
 |b_i+b_{i+1}|\le10^5m(\lambda/q)^\beta,\qquad
 2\mathrm{avg} b_i y_i=
 \mathrm{avg}\big((b_i+b_{i+1})y_i+b_{i+1}Dy_i/q\big).
$$
The identity is cyclic for odd and even $q$. It yields $\|F_u(t,0)\|_{\rm d}\le10^{23}T_*$. Thus the displacement at zero is at most $4000\cdot10^{23}T_*<\rho/2$ and the contraction maps the ball into itself. Its unique fixed point $u(t)$ is $C^1$ by the implicit function theorem. The estimate at the center and $F_{uu}u'=-F_{ut}$ give
$$
 \|u\|_*\le10^{28}T_*,\qquad
 \|u'\|_*\le10^{28}P_* .                                      \tag{4}
$$
Indeed $\|F_{ut}\|_{\rm d}\le2K P_*$ since the $t$ derivative sees only $B_q$.

For $W(t)=F(t,u(t))$, uniqueness gives $W(t+\alpha)=W(t)$ by cyclic permutation and $W(t+2\pi)=W(t)$ by periodicity. Coprimality gives period $2\pi/q$. Differentiating $W'=F_t$ gives
$$
 \|W''-F_{tt}(\cdot,0)\|_\infty
 \le 2K\delta\,10^{28}T_*+2K\,10^{28}P_*^2
 \le 10^{53}\delta M q^{-1-\beta} .                           \tag{5}
$$
The first term bounds the change of $F_{tt}$ along the segment to $u$, by (3). The second bounds $F_{tu}[u']$. It is essential that $P_*^2\le(mq^{-\beta})(\delta/q)=\delta T_*$, using both estimates in (3).

## 4. The uncorrected grid and the short period

At $u=0$ put $f_i=f(t+i\alpha)$, $X=(f_i+f_{i+1})/2$, $Y=(f_i-f_{i+1})/2$, $Z=\lambda(cR(t+i\alpha,\lambda)-1)$, with the edge index implicit. Then $\mathrm{avg}_i Z=0$ identically in $t$. In fact the physical gaps $\pi-(\lambda+Z)/q$ telescope to $2\pi p$. The constant and linear parts of the edge are $e(\lambda)(1+2X)+e'(\lambda)Z$. The exact remainder is
$$
 \begin{aligned}
 &e(\lambda)X^2+e'(\lambda)ZX(2+X)\\
 &\quad+Z^2(1+X)^2\int_0^1(1-r)e''(\lambda+rZ)\,dr
       -q^{-2}j(\lambda+Z)Y^2 .
 \end{aligned}
$$
For $k=2,3$, each of $X,Y,Z$ has $\|\cdot\|_{k,\beta}$ norm at most $100a_k$. For $Z$ this follows from $\|w^2-1\|_{k,\beta}\le3a_k$ and the constant bound for $c$. Each coefficient multiplying $X^2,ZX,Z^2,Y^2$ has norm at most $10^{18}$ in $\|\cdot\|_{3,\beta}$ by §2. In particular the third derivative of $e''(\lambda+rZ)$ contains $e^{(5)}$ and its Hölder difference uses the bound on $e^{(6)}$. This is a derivative of a scalar trigonometric coefficient.

For each product of two small factors the norm is bounded by $16\cdot100^2m\delta$. In every Leibniz term at least one factor has derivative order at most two, whose supremum **and** seminorm use $100m$. The other uses $100\delta$. With $P_q f=\mathrm{avg}_i f_i$ we obtain
$$
 \|F(\cdot,0)-e(\lambda)-2e(\lambda)P_qf\|_{3,\beta}
 \le10^{30}\delta M .                                         \tag{6}
$$
All terms on the left have period $L_q=2\pi/q$. For the difference there, the third derivative has mean zero and supremum at most $10^{30}\delta M L_q^\beta$ by subtracting its average. Apply the same mean-zero argument to the second derivative using the bound on its derivative. Together with (5) this bounds $(W-2e(\lambda)P_q f)''$. One more use of periodicity bounds the first derivative. Explicitly,
$$
 \|(W-2e(\lambda)P_q f)^{(i)}\|_\infty
 \le10^{55}\delta M q^{i-3-\beta},\qquad i=1,2 .                \tag{7}
$$
This completes the uniform estimates. Only the uncorrected action was differentiated three times in the short-period argument.

## 5. Extracting a slope from the two-zero certificate

Take any $q$ as in the theorem and put $D_0=M/(q^{3+\beta}|\widehat f(q)|)\le1.001$. Write $\theta=qt+\arg\widehat f(q)$ and
$$
 V_0(\theta)=\frac{W'(t)}{4e(\lambda)q|\widehat f(q)|}.
$$
The projection $P_q$ retains exactly the multiples of $q$. Thus $V_0$ is $-\sin\theta$ plus harmonics of amplitudes at most $1.001\,k^{-2-\beta}$ for $k\ge2$ and an error whose value and first derivative are bounded by $10^{56}\delta<10^{-4}$, by (2a) and (7). The derivative series is absolutely convergent. In particular
$$
 \|V_0'\|_\infty\le 1+1.001/\beta+10^{-4}<4 .
$$

For precision, the computational input is the pair of scalar inequalities from [lower.md, certificate for (10)](https://github.com/gawakkyu0603-bit/physics/blob/b6f529f9e854b674e72272f3a519130d3e52bf7f/OpenRSI-Physics/physics-commons-pc91645/lower.md) and [grid.py](https://github.com/gawakkyu0603-bit/physics/blob/b6f529f9e854b674e72272f3a519130d3e52bf7f/OpenRSI-Physics/physics-commons-pc91645/grid.py). The first gives $\sum_{k\ge2} k^{-2-\beta}<.365$, hence a zero within $.38$ of $0$ and another within $.38$ of $\pi$ by the endpoint signs. Write them as $b\pm a$ where $a=\pi/2+d$, $b=\pi/2+\ell$, $|d|,|\ell|\le.38$. Set $\mu=2\tan(2d)$, $\nu=\mu/4$, $c_\gamma=\cos d+\gamma\sin d$. Then $|\mu|\le2$ and $c_\mu\ge c_\nu=\cos^3d/\cos(2d)\ge1$. For $V_\pm=V(b\pm a)$ use
$$
 \mathcal D V=\left(
  \frac{V'_+-V'_-+\mu(V_++V_-)}{2c_\mu},
  \frac{V_+-V_--\nu(V'_++V'_-)}{2c_\nu}
 \right).
$$
The fundamental contributes $(\cos\ell,\sin\ell)$. On the cosine and sine coefficients about $b$ this map is diagonal and kills harmonic two. Its operator norm at frequency $k$ is $k L_k$ with
$$
 L_k=\max\left\{\frac{|\sin(ka)-(\mu/k)\cos(ka)|}{c_\mu},
                   \frac{|\sin(ka)/k-\nu\cos(ka)|}{c_\nu}\right\}.
$$
The error contributes at most $\sqrt{3^2+1.5^2}\,10^{-4}<.0004$. The second certified inequality, uniform in $|d|\le.38$, gives
$$
 1.001\sum_{k\ge3} k^{-1-\beta}L_k+.0004
 \le\frac{229857775682793453312404420743037}
          {231300000000000000000000000000000}<.994 .
$$
Consequently $\|\mathcal D V_0\|_2>.006$. At the two zeros the values drop out, leaving an upper bound $\sqrt{1+1/4}\max(|V'_{0,+}|,|V'_{0,-}|)$. Thus at one zero
$$
 1/200<|V_0'|<4,\qquad
 |W''|=4e(\lambda)q^2|\widehat f(q)|\,|V_0'|.                   \tag{8}
$$
The extension here uses the slack in the original finite certificate. Sections 1–4 and 6 do not require a numerical approximation to the support or the orbit.

## 6. From a reduced second derivative to the return trace

At the selected $t$ both $F_u$ and $F_t$ vanish. The mean-free directions and the common shift span all $q$ angular variations. Let $\mathcal H$ be the full Hessian of $F$ in the independent $z_i$ coordinates. Write its mixed entries as $-\mathfrak b_i$ between $i$ and $i+1$ cyclically. In these coordinates
$$
 \mathfrak b_i=q E_{ss}(z_i,s_i)+E_{zs}(z_i,s_i).
$$
Indeed $\partial_{z_i}s_i=q$, $\partial_{z_{i+1}}s_i=-q$ and the edge has weight $1/q$. There is one such edge per neighboring pair even when $q=3$.

We recall why G §1 yields
$$
 \mathrm{tr}D T^q-2=\frac{\det\mathcal H}{\prod_i\mathfrak b_i}.       \tag{9}
$$
With physical normals and gaps $d_i$, the forward and backward tangent coordinates at normal $a_i$ based at $h_i n(a_i)$ are $R_i=(h_{i+1}-h_i\cos d_i)/\sin d_i$ and $-B_i=-(h_{i-1}-h_i\cos d_{i-1})/\sin d_{i-1}$. Strict support gives $-B_i<h'_i<R_i$. Differentiation of the signed area gives the stationarity equations $(R_i+B_i)(h'_i-(R_i-B_i)/2)=0$. These are precisely the midpoint equations with half-lengths $s_i^*=(R_i+B_i)/2>0$. The consecutive tangent angles are local coordinates on the intersection vertex, since the two normals are independent and the angle derivatives in the two line equations there have magnitudes $s_i^*,s_{i+1}^*$. The mixed area entry is $-s_i^*s_{i+1}^*/\sin d_i$ by differentiating $R_i$. Thus the linearized equations propagate the actual derivative, also after the change to $z_i$. The inverse orientation used in G has the same return trace, since the map from contact angle and half-length to either endpoint has Jacobian determinant $-s_i^*$ and the return has determinant one.

For a return eigenvalue $\zeta\ne0$, a nonzero linearized solution satisfies $v_{i+q}=\zeta v_i$. In the cyclic Hessian this multiplies the two corner entries by $\zeta$ and $\zeta^{-1}$ respectively. In its determinant only the two oriented full cycles have unbalanced powers, each with coefficient $-\prod\mathfrak b_i$. The twisted determinant is therefore $\det\mathcal H+(2-\zeta-\zeta^{-1})\prod\mathfrak b_i=0$, proving (9). Equivalently, at stationarity the transformation to the width angles and the scaling by $q^{-2}$ multiply the determinant and the product by the same factor.

### Uniform comparison of the two products

At the solution, (4) and (1a) give
$$
 r(u)\le(10^9\cdot10^{28}\cdot50+K)\delta/q
        < k_* /(40q).
$$
This is where the $s$-only correction inside $k_*$ matters. Put $\epsilon_q=1/(10q)$. We obtain
$$
 (1-\epsilon_q)J\le F_{uu}\le(1+\epsilon_q)J,\qquad
 1-\epsilon_q\le\frac{\mathfrak b_i}{qk_*}\le1+\epsilon_q .
$$
The first uses $4r(u)\mathrm{avg}|Dv|^2$, and the second uses $(1+1/q)r(u)$ for the error in $\mathfrak b_i/q$. In an **orthonormal Euclidean** basis of the mean-zero subspace, $J$ is $qk_*$ times the cycle Laplacian restricted to that subspace. Its determinant is $(qk_*)^{q-1}q^2$, since $\prod_{j=1}^{q-1}|1-\exp(2\pi i j/q)|^2=q^2$ by evaluating $(x^q-1)/(x-1)$ at one.

In the remaining unit direction $\mathbf1/\sqrt q$ the Schur complement is $W''/q$ by differentiation of $F_u=0$. Thus $|\det\mathcal H|=|W''|\det F_{uu}/q$ in these bases. Substituting in (9) gives
$$
 \frac{(1-\epsilon_q)^{q-1}}{(1+\epsilon_q)^q}
 \le\frac{|\mathrm{tr}D T^q-2|}{|W''|/k_*}
 \le\frac{(1+\epsilon_q)^{q-1}}{(1-\epsilon_q)^q}.
$$
The bounds lie between $3/4$ and $5/4$, using $(1-\epsilon_q)^q\ge.9$ and $(1+\epsilon_q)^q\le e^{.1}\le10/9$. By (2a) one has $1\le e(\lambda)/k_*<80$. Equations (8) and (9) now give (A), since
$$
 \frac{3}{4}\frac{4}{200\cdot1.001}>\frac1{100},\qquad
 \frac54\cdot4\cdot80\cdot4<2000,\qquad
 q^2|\widehat f(q)|=\frac{M q^{-1-\beta}}{D_0}.
$$
Finally the winding is $p$. A repetition would divide both $p$ and $q$, so $q$ is the least period. The statement is local and leaves the general $C^2$ problem and optimal Hölder exponent open.

## 7. A paired-orbit criterion and prescribed periods

**Corollary.** With the same normalization and period condition as in the theorem, suppose also
$$
 \sum_{k\ge2}k^2|\widehat f(kq)|\le \frac25|\widehat f(q)| .      \tag{10}
$$
Then there are a positive hyperbolic orbit and an elliptic orbit of least period $q$. Both satisfy (A) with the lower constant $1/100$ increased to $1$. This corollary is independent of the mesh certificate.

Indeed the harmonic of frequency $k$ in §5 has exact amplitude $k|\widehat f(kq)|/|\widehat f(q)|$. Thus the tail of $V_0$ has sup norm at most $1/5$ and its derivative has sup norm at most $2/5$, apart from the error bounded by $10^{-4}$ in both norms. In each arc of radius $.38$ about $0,\pi$ there is a zero by the endpoint signs, since $.38-.38^3/6>1/5+10^{-4}$. The slopes throughout these arcs have opposite signs and magnitudes greater than $1/2$, since $1-.38^2/2-2/5-10^{-4}>1/2$. In §6 the sign of $\mathrm{tr}D T^q-2$ equals that of $W''$, and hence that of the slope. The bounds follow from the same determinant comparison with $1/2$ in place of $1/200$. The negative difference has magnitude less than $4$ by (1a) and (A), so that orbit is elliptic. The positive one is positive hyperbolic.

**A single table with infinitely many pairs.** Prescribe any infinite sequence of odd integers $n_1\ge3$, $n_{j+1}\ge3n_j$, and any phases $\phi_j$. For $0<\tau\le10^{-121}$ take
$$
 h_0(t)=1+\tau\sum_{j\ge1}n_j^{-3-\beta}\cos(n_j t+\phi_j).
$$
Then every $q=n_j$ occurs as the least period of such a pair, for instance every $3^j$ with $j\ge1$. The table has constant width, and its support belongs to $C^{3,\beta}$ but to no $C^{3,\gamma}$ with $\beta<\gamma\le1$.

To check regularity, derivatives up to order three converge uniformly by the geometric bound $\sum_j n_j^{-\beta}\le(1-3^{-\beta})^{-1}<3$. For each derivative the modulus at distance $d>0$ is at most
$$
 \tau \sum_j n_j^{-\beta}\min(2,n_jd)
 \le \tau d^\beta\left(\frac1{1-3^{-(1-\beta)}}+\frac2{1-3^{-\beta}}\right)
 <9\tau d^\beta .
$$
Sum backwards below $1/d$ and forwards above it. Thus $\eta<9\tau$ and the curvature radius is positive. All frequencies are odd, hence $b_0=1$, $A_0=\mathrm{id}$ and $g=0$ is a valid fixed point in §1. The nonzero higher odd coefficients rule out an ellipse, since translating a centrally symmetric table adds only first harmonics. Here $M=\tau/2$ and every $q=n_j$ attains it. A higher Hölder exponent would bound $n_j^{3+\gamma}|\widehat f(n_j)|$ by the differencing argument in §1, contradicting divergence. Finally the ratio of the left side of (10) to $|\widehat f(q)|$ is bounded by
$$
 \sum_{\ell\ge1}(n_{j+\ell}/n_j)^{-1-\beta}
 \le\sum_{\ell\ge1}3^{-\ell(1+\beta)}<2/7<2/5.
$$
Only integer multiples of $q$ actually contribute. This proves the simultaneous conclusions for the prescribed periods without a genericity assumption.
