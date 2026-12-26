# An upper bound on the source radius for maximal point lenses

**Yohtaro Soga** (Independent researcher)

## Result

For the fixed point-mass lenses of [PC-91004, Zhang and Cui, #8983](https://github.com/OpenRSI-Foundation/physics-commons/issues/8983), I obtain
$$
 C_*=\limsup_{n\to\infty}\sqrt n\,R_n<0.432.
$$
Sections 1–3 give an analytic bound of $1/2$ without a numerical certificate. Sections 4–6 give the stronger bound above using a rational certificate. This improves the upper constant $1/\sqrt2$ in [Sections 1–4 of their note](https://github.com/DelicateNorman/maximal-lens-disks/blob/96e0546ff0f12e88aed922b3e943d77d20804354/proof.pdf). Their lower bound $47/(250\sqrt{11})$ leaves a gap. I do not determine the sharp constant.

I retain their localization to the coincidence set of the limiting deflection. The additional constraint comes from integrating the divergence of a bounded vector field weighted by the positive part of the lens Jacobian. Its derivative cost can be controlled by the degree of a different rational function, the derivative of the deflection.

## 1. Notation and positive images

Take $n\ge2$, distinct poles $a_j\in\mathbb C$, and $b_j>0$ of sum one. Write
$$
 r(z)=\sum_{j=1}^n\frac{b_j}{z-a_j},\quad f(z)=z-\overline{r(z)},\quad
 g=|r'|,\quad P=\{g<1\},\quad J_+=(1-g^2)_+.
$$
The real symmetric matrix $Df$ has eigenvalues $1\pm g$. This follows from the differential $h\mapsto h-\overline{r'h}$. Hence $P$ is the positive-parity region.

Assume that all sources in $|u|\le R$ have $5n-5$ images, all regular, with the same lens. We may suppose $R>0$. The signed count is $1-n$ by the winding on a large circle minus the windings around the $n$ poles. Thus $2n-2$ images have positive parity. With $S=\{|f|\le R\}$ and $dA$ planar area,
$$
 A_n:=\int_S J_+\,dA=(2n-2)\pi R^2. \tag{1}
$$
This is change of variables with multiplicities. Radii of such lenses tend to zero. Indeed, even just the kernel estimate in Section 3 below gives $|S\cap\{|z|>2R\}|\le4\pi/R^2$. Together with (1) this implies $(2n-6)R^4\le4$. Vertical bars on planar sets denote area.

## 2. An estimate for a single lens

Let $0\le\eta\le1$ be smooth with compact support, and set
$$
 B=\int_S\eta J_+\,dA,\qquad M=\int\eta\,dA.
$$
Then
$$
 B\le\frac R2\int|\nabla\eta|\,dA
       +R\sqrt{2n\pi}\sqrt{M-B}. \tag{2}
$$

To prove this, let $V$ be Euclidean projection onto the closed disk of radius $R$ centered at the origin. It is the identity inside and $V(u)=Ru/|u|$ outside. Its derivative outside is $R/|u|$ times orthogonal projection onto the tangent line. On $P$ we have
$$
 \operatorname{div}(V\circ f)=\operatorname{tr}(DV(f)\,Df)\ge0,
$$
since the trace of the product of two positive semidefinite matrices is nonnegative. On $P\cap S$ the divergence is $2$ almost everywhere. The preimage of the boundary circle has zero area by regularity.

The compactly supported field $\eta J_+ (V\circ f)$ is locally Lipschitz, extended by zero near the poles. Its divergence integrates to zero. No term on the critical curves is required, because the positive part is Lipschitz locally and vanishes there. Holomorphicity gives $|\nabla J_+|=2g|r''|$ almost everywhere on $P$, and the gradient vanishes almost everywhere off $P$. Thus
$$
 2B\le R\int|\nabla\eta|\,dA+
 2R\left(\int_P\eta g^2\,dA\right)^{1/2}
 \left(\int_P\eta |r''|^2\,dA\right)^{1/2}.
$$
The first integral under a radical is at most $M-B$ since $g^2=1-J_+$ on $P$. For the second,
$$
 \int_P |r''|^2\,dA=2n\pi. \tag{3}
$$
Indeed $r'$ has exactly $n$ double poles, and is regular at infinity. Its degree on the Riemann sphere is $2n$. Counting preimages of almost every point of the unit disk under $r'$ gives (3) by the area formula. This proves (2).

## 3. Applying the localization of Zhang and Cui

Here we detail the version of the earlier localization needed to place the cutoff. Take any sequence of admissible lenses, with $n\to\infty$. Write $\mu_n$ for their mass measures, so $r=T\mu_n$ for $T\nu(z)=\int(z-a)^{-1}\,d\nu(a)$. Pass to a subsequence converging vaguely to a positive measure $\mu$ of mass at most one. With $E=\{T\mu(z)=\bar z\}$ up to null sets, we use
$$
 |E|\le\pi,\qquad |S\setminus E|\to0. \tag{4}
$$

For clarity, for a positive finite measure $\nu$ and a set $D$ of finite area, integrating $|z-a|^{-1}$ over a disk of the same area gives
$$
 \int_D|T\nu|\,dA\le 2\sqrt{\pi |D|}\,\nu(\mathbb C).
$$
Here $S$ is compact for each fixed lens by properness. The estimate gives $|S\cap\{|z|>K\}|\le4\pi/(K-R)^2$ for $K>R$. On bounded disks $T\mu_n\to T\mu$ in $L^1$ by removing the singularity with a continuous cutoff at scale $\epsilon$ (uniform error $O(\epsilon)$ in $L^1$) and using vague convergence for the truncated kernels, which vanish at infinity. Hence for any $\delta>0$ the portion of $S$ in a fixed disk with $|z-\overline{T\mu}|>\delta$ has vanishing area. Letting $\delta\downarrow0$ and then $K\to\infty$ gives the second assertion.

For the first assertion use [Ambrosio, Ponce and Rodiac, Theorem 1.1](https://arxiv.org/abs/1810.03924) as in Zhang and Cui, Section 3. The locally integrable potential
$$
 U=\tfrac12 |z|^2-\int\log\frac{|z-a|}{1+|a|}\,d\mu(a)
$$
has gradient $z-\overline{T\mu}$ almost everywhere and distributional Laplacian $2\,dA-2\pi\mu$. The normalization makes the logarithm bounded at infinity in $a$ for $z$ in any fixed compact set and its local singularity is integrable. The absolutely continuous density of that Laplacian vanishes almost everywhere on the zero-gradient set, so $d\mu_{\rm ac}/dA=1/\pi$ there. This gives $|E|\le\pi$. Section 4 of the same note gives an alternative disk-moment proof of this step.

Fix $\epsilon>0$. Choose a compact $K_0\subset E$ with $|E\setminus K_0|<\epsilon$ and a bounded open neighborhood of $K_0$ of area at most $\pi+\epsilon$. Choose $\eta$ as above supported in this neighborhood with $\eta=1$ on $K_0$. This choice is fixed along the subsequence. By (4) and $J_+\le1$,
$$
 A_n-\epsilon-o(1)\le B\le A_n,\qquad M\le\pi+\epsilon.
$$
In particular $A_n$ stays bounded. For any subsequential limit $a$ of $A_n$, we have $2n\pi R^2\to a$ on that subsequence. In (2) the first term vanishes for each fixed cutoff. Taking the limit and then letting $\epsilon\downarrow0$ gives
$$
 a\le\sqrt{a(\pi-a)},\qquad a\le\pi/2.
$$
The argument applies to every subsequence, passing first to a vague limit. Taking achievable radii within $o(1/\sqrt n)$ of each nonzero supremum in (1) proves $C_*\le1/2$. Empty classes and zero radii make no positive contribution.

## 4. A radial test that uses the entire source disk

I now strengthen the estimate. The role of the source variable is that $|u|^2/R^2$ is uniform on $[0,1]$ under normalized area. Similarly, the derivative variable $|r'|^2$ is uniform under the area formula (3). The test below works pointwise for every pair of these variables, without any independence assumption.

Put $x=g^2$ and fix
$$
 c=58/25,\quad b=9/25,\quad d=1/10,\quad
 e=19/20,\quad k=21/25,\quad \alpha=1/30.
$$
Use
$$
 h(x)=(1-x)(c-bx-dx^2),\quad
 W(x)=-h'(x)=c+b-2(b-d)x-3dx^2\qquad(0\le x\le1)
$$
and extend $h$ by zero on $x>1$. Both $h$ and $W$ decrease on $[0,1]$ and $W(1)>0$. For $s=|u|/R$ replace the projection with the continuous field
$$
 V(u)=
 \begin{cases}
 u,&s\le1,\\
 R\,\dfrac{u}{|u|}\dfrac{1}{1+\alpha(s-1)},&s>1.
 \end{cases}
$$
Use the source weight $\Lambda(t)=1+2c-et-kt^2$ for $0\le t\le1$, zero for $t>1$. Its mean on $[0,1]$ is $L=977/200$.

For $s=|f|/R$, the following inequality holds almost everywhere, with a nonnegative function $m$ constructed in Section 5:
$$
 J_+\Lambda(s^2)\le
 1+\operatorname{div}\big(h(x)V(f)\big)
 +R^2\mathbf1_P m(x)|r''|^2. \tag{5}
$$
The last term is taken as zero outside $P$. There (5) is immediate off the critical curves. On $P$ the part of the divergence involving the derivative of $h$ is bounded below by $-2gW(x)|r''|\,|V(f)|$. By completing the square, it therefore suffices that
$$
 1+h(x)\operatorname{div}(V\circ f)-(1-x)\Lambda(s^2)
 \ \ge\ \frac{xW(x)^2}{m(x)}\frac{|V(f)|^2}{R^2}. \tag{6}
$$

For $0<s<1$, write $t=s^2$. The left side divided by $t$ is exactly
$$
 e(1-x)+\frac{x[1-2(b+dx)(1-x)]}{t}+k(1-x)t. \tag{7}
$$
At $s=0$ use (6) directly. For $s>1$, let $v=1/[1+\alpha(s-1)]$. The derivative of the new field has radial eigenvalue $-\alpha v^2$ and tangential eigenvalue $v/s$. The corresponding diagonal entries of $Df$ lie between $1-g$ and $1+g$. Thus the left side of (6) divided by $v^2$ is at least
$$
 (1+\alpha(s-1))^2+h(x)\left[\frac{(1-g)(1-\alpha)}s-2\alpha g\right]. \tag{8}
$$
This accounts for the negative radial derivative outside the disk.

## 5. Rational verification in one variable

The following defines the step function $m$ and gives a finite certificate for the two continuous ranges (7) and (8). Set $N=4096$, $Q=2^{30}$. On the interval $\ell=i/N\le g\le u=(i+1)/N$ put $l=\ell^2$, $U=u^2$. Endpoint overlaps can use either value. Define $F(A,B)$ for $A,B\ge0$ by
$$
 F(A,B)=
 \begin{cases}
 A+B,&B\le A,\\
 2\lfloor Q\sqrt{AB}\rfloor/Q,& B>A .
 \end{cases}
$$
It is a lower bound on $Az+B/z$ for every $z\ge1$, by monotonicity in the first case and the arithmetic-geometric mean in the second.

For (7) take $z=1/t$. A uniform lower bound is
$$
 D_1=e(1-U)+F\big(l[1-2(b+dU)(1-l)],\,k(1-U)\big).
$$
The bracket is positive since $2(b+d)<1$. For (8), use $(s-1)^2\ge2j(s-1)-j^2$ with $j=0,\ldots,6$. A lower bound is the maximum over these seven $j$ of
$$
 D_{2,j}=1-2\alpha-2\alpha u h(l)-\alpha^2(2j+j^2)
 +F\big(2\alpha+2\alpha^2 j,\,(1-u)(1-\alpha)h(U)\big).
$$
Set $D=\min(D_1,\max_j D_{2,j})$. The [certificate](check.py) verifies $D>0$ on each interval by integer and rational arithmetic. Define on that interval
$$
 m(x)=m_i=\frac1Q\left\lceil \frac{Q U W(l)^2}{D}\right\rceil .
$$
Then $m_i>0$ and $xW(x)^2/m_i\le D$, proving (6). The certificate uses an integer square root after rounding $Q^2AB$ down, which gives exactly the floor in $F$. Its second calculation is
$$
 M_*=\int_0^1 m(x)\,dx=\frac{1}{N^2}\sum_{i=0}^{N-1}(2i+1)m_i
 =\frac{39701552177868423}{18014398509481984}.
$$
The intervals are in $g$, while the integral is in $x$. There is no sampling of lenses, source points or image positions.

## 6. Conclusion of the weighted estimate

By the two area formulas,
$$
 \int J_+\Lambda(|f|^2/R^2)\,dA=A_n L,\qquad
 \int_P m(|r'|^2)|r''|^2\,dA=2n\pi M_*.
$$
Multiply (5) by the same cutoff $\eta$ from Section 3. The boundary term after integration by parts is bounded in absolute value by $cR\int|\nabla\eta|\,dA$ since $0\le h\le c$. As before the field is locally Lipschitz, vanishes near the poles and has no jump at either interface. Using (4) and the bounded source weight gives
$$
 A_n L-\|\Lambda\|_\infty(\epsilon+o(1))
 \le\pi+\epsilon+cR\int|\nabla\eta|\,dA+2n\pi R^2 M_* .
$$
Take the subsequential limit and then let $\epsilon\downarrow0$. This gives $a(L-M_*)\le\pi$, where $a$ is the limit of $A_n$ as in Section 3. Consequently
$$
 C_*^2\le\frac{1}{2(L-M_*)}=
 \frac{225179981368524800}{1207469613523776721}
 <\left(\frac{432}{1000}\right)^2 .
$$
This estimate is uniform over the choices of masses and pole locations in the asymptotic question. It does not imply the same inequality at every finite $n$.
