# Two global classes of detunings satisfying the axial polarization bound

## Result and remaining case

Consider [Physics Commons PC-91106, issue 9733](https://github.com/OpenRSI-Foundation/physics-commons/issues/9733), proposed by Xinglang Zhang and Zhiqing Cui. Write
$$
 W(v)=\frac4{4+|v|^2},\qquad A(b)=\int_0^\infty W(t^2-bt)\,dt,\qquad A_*=\max_{b\in\mathbb R}A(b).
$$
For the effective polynomial in their [pinned note, Sections 3 and 7–12](https://github.com/DelicateNorman/quartic-axis/blob/59cf298499275f7c76810b75da3daae1e9548e9b/proof.md),
$$
 F(z)=z^2|z|^2+a z^2+b_0 |z|^2+c\bar z^2+d z+e\bar z+f,
$$
I obtain the following partial answer.

**Theorem.** For real $a$ and complex $b_0,c,d,e,f$, either of the conditions

1. $|f|\le1/96$ with no restriction on the other coefficients, or
2. $|d|+|e|\le\delta_0$ for some absolute $\delta_0>0$, with no restriction on the other coefficients

implies
$$
 \frac1\pi\int_{\mathbb R^2} W(F(x+iy))\,dx\,dy\ \le\ A_* .
 \tag{1}
$$
The bound is sharp in each class because both include axial tuning. The first proof uses an integer subdivision and a rational local calculation. For $d=e=0$ the proof is purely analytic. Extending this to small linear terms uses the first result near $f=0$ and yields no numerical value of $\delta_0$. Arbitrary simultaneous constant and linear detunings remain open here.

The constant coefficient represents residual polar splitting after the coupling to the third mode has been eliminated. Section 6 gives the precise conditions for the original elastic family. The cited note gives an axial solution and a Hessian test local in all effective variables. The arguments below use one-dimensional inequalities valid far from that local maximum.

## 1. Antipodal rays

For real $b,D,C$ put
$$
 I(b,D,C)=\int_{\mathbb R}|r|\, W(r^4-br^2+Dr+C)\,dr.
$$
By changing $r$ to $-r$ we can assume $D\ge0$. We will prove that for a **single** real number $\alpha$ and $\epsilon=1/96$,
$$
 I(b,D,C)\le A_*+\alpha C \qquad(|C|\le\epsilon).
 \tag{2}
$$

Parameterize the plane by $z=r e^{i\theta}$ with $r$ signed and $0\le\theta<\pi$. Rotate the value of $F$ by $e^{-2i\theta}$ and drop its imaginary part. This can only increase $W$. The real polynomial on the resulting line is of the form in (2) with
$$
 b=-\Re(a+b_0 e^{-2i\theta}+c e^{-4i\theta}),\quad
 D=\Re(d e^{-i\theta}+e e^{-3i\theta}),\quad C=\Re(f e^{-2i\theta}).
$$
The integral of $C$ over these directions is zero. Averaging (2) gives (1). Allowing $b$ and $D$ to vary freely from one line to another makes this bound insensitive to large nonaxial coefficients.

Sections 2–4 prove (2). First we establish
$$
 I(b,D,0)<2.720\quad\text{outside }\mathcal R=[2,11/4]\times[0,1/2],
 \tag{3}
$$
for $D\ge0$. Inside $\mathcal R$ we prove that dropping $D$ increases the integral, and that the reduced integral is jointly concave in $b,C$ over the relevant rectangle. This yields a common supporting line.

## 2. Bounds at infinity for (3)

Write $I=I_++I_-$ at $C=0$, where
$$
 I_\pm=\int_0^\infty x\,W(x^4-bx^2\pm D x)\,dx.
$$
Take $x_0\ge\sqrt{\max(b,0)}$ satisfying $x_0^3-bx_0=D$. Then
$$
 x(x^3-bx-D)=(x^2-x_0^2)
     \left[x^2+\frac{x(x_0^2-b)}{x+x_0}\right].
$$
Consequently $I_-\le A(x_0^2)/2$ by setting $t=x^2$. For $B>0$ splitting at $t=B/2$ gives $A(B)\le 6\pi/B$, using $|t(t-B)|\ge Bt/2$ below the cut and $|t(t-B)|\ge B|t-B|/2$ above it.

We will also use
$$
 T(a)=\int_{\mathbb R} W(y^2-a)\,dy
   =\frac{\sqrt2\,\pi\sqrt{S+a}}{S},\qquad S=\sqrt{a^2+4}.
 \tag{4}
$$
Indeed, scaling $y=\sqrt S\,u$ reduces this to the integral of $1/(u^4-2(a/S)u^2+1)$. On the positive half-line average its integrand with the change $u\mapsto1/u$, then put $v=u-1/u$ to get the usual integral of a reciprocal quadratic. Differentiating (4) gives $\max T=\pi\sqrt{3\sqrt3/4}<3.59$ at $a=2/\sqrt3$. Also $\sqrt a\,T(a)\le2\pi$ for $a\ge0$. Completing the square gives $A(B)\le T(B^2/4)$ for any real $B$.

If $b\le0$, then $I_+\le\pi/4$ by dropping the nonnegative lower terms. Together with $I_-\le3.59/2$ this gives (3). If $0\le b\le128$ and $D\ge1024$, the cubic $x^3-bx+D$ is at least $400$ on the positive half-line by minimization. For $x\ge16$ it is at least $x^3/2$. Hence
$$
 I_+\le\tfrac12+\int_1^{16}\frac4{400^2 x}\,dx+
 \int_{16}^\infty 16x^{-7}\,dx <0.51 ,
$$
again sufficient.

### The large positive quadratic parameter

Take $b\ge128$. The minus branch satisfies $I_-\le 3\pi/b$. For the plus branch we may reduce $D$ to $2(b/3)^{3/2}$ if it exceeds that value, because at this threshold $x^3-bx+D\ge0$. There is now $t_0\in[b/3,b/2]$ with
$$
 2t_0-b+D/(2\sqrt{t_0})=0.
$$
Set $\delta=D/(2\sqrt{t_0})\in[0,t_0]$ and $q(t)=t^2-bt+D\sqrt t$.

For $0\le x\le(2/3)\sqrt{t_0}$ the derivative of $x^3-bx+D$ is at most $-b/3$. With $x_1$ its zero on this interval, or the right endpoint if no zero occurs, we have $|x^3-bx+D|\ge (b/3)|x-x_1|$. Change variables to $y=x\sqrt{b/3}$ and put $Y=x_1\sqrt{b/3}$. The contribution to $I_+$ is bounded by
$$
 \frac3b\int_0^\infty y W(y(y-Y))\,dy
 \ \le\ \frac3b\left[\frac\pi2+\frac Y2 T(Y^2/4)\right]\le\frac{15\pi}{2b}.
$$
Here the part with numerator $y-Y/2$ integrates by the primitive $\arctan(y(y-Y)/2)$.

For larger $x$ use $t=x^2$ and the exact identity
$$
 q(t)-q(t_0)=(t-t_0)^2\left[1-\frac{\delta}{(\sqrt t+\sqrt{t_0})^2}\right].
$$
Let $y$ be $t-t_0$ times the positive square root of the bracket. With $r=\sqrt{t/t_0}\ge2/3$ and $u=\delta/t_0\in[0,1]$ this is increasing, with
$$
 \frac{dt}{dy}=
 \frac{\sqrt{1-u/(r+1)^2}}{1-u/[2r(r+1)]}
 \le\frac{2r\sqrt{r(r+2)}}{2r(r+1)-1}.
$$
The ratio increases in $u$, by logarithmic differentiation. At $u=1$ the logarithmic derivative in $r$ is $-3/[r(r+2)(2r(r+1)-1)]$. Thus $dt/dy$ is bounded by $16/11$ on the negative side of $y$ and by $2/\sqrt3$ on its positive side. The remaining integrand $W(y^2+q(t_0))$ is even. Accounting for $x\,dx=dt/2$, the total is bounded by
$$
 I(b,D,0)\le \frac{21\pi}{2b}
    +\frac14\left(\frac{16}{11}+\frac2{\sqrt3}\right)3.59
    <2.720 .
$$

## 3. The finite complement by integer arithmetic

It remains for (3) to check $[0,128]\times[0,1024]$ outside $\mathcal R$. This is the role of **verify.cpp**. If $x\ge16$, then
$$
 |x^4-bx^2\pm D x|\ge x^4(1-128/16^2-1024/16^3)=x^4/4.
$$
The two tails together cost at most $64/(3\cdot16^6)$.

On a closed parameter box and a radial interval $[l,r]\subset[0,16]$, the polynomial $p(x)=x^4-bx^2\pm Dx$ has its value at each endpoint bounded by using the appropriate corners of the box, by linearity and $x\ge0$. Interpolating between the two endpoints adds an error of at most
$$
 (12r^2+2b_{\max})(r-l)^2/8
$$
by the second derivative bound. Taking the interval of all such values, let $m$ be a lower bound on its distance from zero. The integral over this radial interval on the corresponding ray is at most
$$
 \frac{2(r^2-l^2)}{4+m^2}.
$$

The verifier stores $x,b,D$ in units of $1/Q$, $Q=2^{20}$, evaluates the polynomials and rounds the interpolation error upward in units $Q^{-4}$, then rounds $m$ down to units $Q^{-1}$. It rounds contributions and the tail up in units $Q^{-2}$ by positive integer division plus one. Acceptance requires a total strictly below the floor of $2.720 Q^2$. Each parameter box is accepted by this test, set aside if wholly in $\mathcal R$, or split at a common midpoint with both children visited. The refinement heuristic only selects mesh sizes and subdivision order. Any unresolved or too small box yields a nonzero exit status.

All coordinates are dyadic on the integer grid. A scaled $x$ is at most $2^{24}$, $b$ at most $2^{27}$ and $D$ at most $2^{30}$. The 64-bit products for the interpolation factor are below $2^{53}$. Polynomial and error evaluations use signed 128-bit arithmetic and have magnitude below $2^{100}$. The scaled $m$ is below $2^{40}$, so the rational bound uses fewer than 100 bits as well. The summed contributions fit in 64 bits since the integrand is bounded by $x$ for each ray, giving at most $256Q^2$ plus the tail and one unit per cell. The heuristic comparisons use either 128-bit products or 64-bit differences and triples bounded by $3\cdot 2^{58}$. Thus no floating-point calculation or unbounded integer overflow assumption is used.

## 4. The local comparison, including a constant term

Write
$$
 X=(t(t-b)+C)^2/4,\quad Y=D^2t/4,\quad
 H(b,C)=\int_0^\infty W(t^2-bt+C)\,dt .
$$
The two antipodal rays contribute the mean of the two weights at $t(t-b)+C\pm D\sqrt t$, integrated against $dt$. Combining these fractions and subtracting the weight without $D$ gives
$$
 I(b,D,C)-H(b,C)
 =D^2\int_0^\infty
 \frac{t(3X-1-Y)}{4(1+X)[(1+X-Y)^2+4Y]}\,dt.
 \tag{5}
$$
For $t\ge8$ in the local box with $|C|\le\epsilon$, we have $X\ge t^4/16$ and $Y\le X/2$. Thus the integrand following $D^2$ is at most $3t/X^2\le768/t^7$, giving a tail at most $128/8^6$.

The code in **check.py** bounds the integral in (5) by a negative number. More explicitly, in a cell $t\in[i/n,(i+1)/n]$, $b\in[B/n,(B+h)/n]$, take the distances to zero of the interval $[i-B-h,i+1-B]$. Use its minimum absolute value times $i$ and maximum absolute value times $i+1$ to bracket $n^2|t(t-b)|$. Widen both ways by $n^2/96$ for $C$, clip the lower end at zero and square, obtaining $X$ in units of $(4n^4)^{-1}$. For (5) use $n=384,h=4$ and split $D^2$ in steps $8/n$ on $[0,1/4]$. On $[0,8]$ we have $Y\le1/2$, so $1+X-Y$ stays positive. For the upper bound use $3X_{\max}-1-Y_{\min}$ and, according to its sign, the larger or smaller $t$ and the smaller or larger denominator. Each integrated cell is rounded up by integer floor plus one in units of $2^{-48}$. The maximum over the parameter boxes, **including** the tail, is bounded by
$$
 -9804681122187/281474976710656 <0 .
$$
In particular $I\le H$ on the local box.

We also need joint concavity in $b,C$. Differentiation under the integral is valid by uniform tail decay. The Hessian of $H$ is
$$
 \int_0^\infty g(X)
 \begin{pmatrix}t^2&-t\\-t&1\end{pmatrix}dt,\qquad
 g(X)=\frac{3X-1}{2(1+X)^3}.
$$
The matrix factor is positive semidefinite. Hence an upper bound for $g$ on each cell gives an upper bound **in the sense of quadratic forms** by integrating the matrix factor exactly. The maximum of $g$ on an interval occurs at the point nearest 1. The checker uses $n=768,h=4$ and rounds $g$ up in units of $2^{-48}$. On $t\ge8$ use $g\le384/t^8$ with the same positive semidefinite matrix. The resulting upper matrices each have negative lower-right entry and positive determinant, as checked in exact rational arithmetic. This proves strict concavity throughout $[2,11/4]\times[-\epsilon,\epsilon]$.

For a benchmark lower bound the checker uses $b=157/64$ on $0\le t\le20$, with steps $1/8192$. The square of the largest absolute endpoint of the interval for $t-b$ times the square of the right endpoint for $t$ gives an upper bound on $t^2(t-b)^2$. The weights rounded down in units $2^{-48}$ yield
$$
 A_*\ge A(157/64)\ge
 \frac{6321867581961129795}{2305843009213693952}
 =:A_{\rm low},\qquad
 \frac{2.720}{1-\epsilon/2}<A_{\rm low}-\epsilon/2.
 \tag{6}
$$

By (3) and (6), the global maximum of $A(b)=I(b,0,0)$ is attained in $[2,11/4]$, since $A$ is continuous there. At a maximizer $b_*$ the derivative in $b$ vanishes. Let $\alpha=H_C(b_*,0)$. The supporting-plane inequality for $H$ at $(b_*,0)$ now proves (2) inside $\mathcal R$. For the complement, stationarity gives $\int_0^\infty tW'(t^2-b_*t)\,dt=0$. Integrating $(2t-b_*)W'(t^2-b_*t)$ over the same interval gives $-1$, so $\alpha=1/b_*\le1/2$. Since $|W'(v)|\le W(v)/2$ for real $v$,
$$
 I(b,D,C)\le e^{\epsilon/2} I(b,D,0)
 \le \frac{2.720}{1-\epsilon/2}< A_*-\epsilon/2 \le A_*+\alpha C .
$$
This finishes (2) and proves the first part of the theorem.

## 5. Arbitrary constant detuning without linear terms

Here the argument is entirely analytic. We prove a stronger scalar statement. Put
$$
 h(B,C)=\int_0^\infty W(t^2-2Bt+C)\,dt,\qquad
 M(C)=\max_{B\in\mathbb R} h(B,C).
$$
Then $M(C)+M(-C)$ is strictly decreasing for $C>0$. Since $M(0)=A_*$, pairing the rays $\theta$ and $\theta+\pi/2$ in Section 1 proves (1) whenever $d=e=0$. Their projected constants are opposite, and their quadratic coefficients may be optimized independently.

To prove the scalar statement, put $a=B^2-C$ within this section. By (4), $h\le T(a)\to0$ as $|B|\to\infty$ at fixed $C$, so a maximum exists. All maximizers have $B>0$. Indeed for $B<0$ integration by parts gives
$$
 h_B=-\int_0^\infty\frac{t}{t-B}\frac{d}{dt}W(t^2-2Bt+C)\,dt
 =\int_0^\infty\frac{-B}{(t-B)^2}W(t^2-2Bt+C)\,dt>0 ,
$$
and at $B=0$ the derivative is $W(C)>0$.

For $B>0$ we have $h=T(a)-\int_B^\infty W(y^2-a)\,dy$. Differentiating at fixed $C$ and integrating the term involving $W'$ by parts gives
$$
 \frac{h_B}{B}=2T'(a)+\int_B^\infty\frac{W(y^2-a)}{y^2}\,dy=:K(a,B).
 \tag{7}
$$
In particular $K$ is strictly decreasing in $B$ **at fixed $a$**. At a stationary point we need $T'(a)<0$, hence $a>2/\sqrt3$.

We need a second comparison, in $a$. Define $S=\sqrt{a^2+4}$ and
$$
 D_0(a)=-\frac{T'(a)}{W(a)}=\frac{(2a-S)T(a)}8 .
$$
The identity
$$
 \int_0^\infty\frac{W(y^2-a)-W(a)}{y^2}\,dy=-T'(a)
$$
follows by integration by parts. Thus
$$
 \frac{K(a,B)}{W(a)}
 =\frac1B-D_0(a)-\int_0^B\frac{2a-y^2}{4+(a-y^2)^2}\,dy.
 \tag{8}
$$
For $a\ge0$ the derivative of $D_0$ is $T(a)(3/2+q-2q^2)/8>0$ with $q=a/S$. For $0\le a\le2$ the integrand in (8) is nondecreasing in $a$, since its derivative has numerator $2(4-a^2+ay^2)$. Thus (8) strictly decreases on that range.

For $a\ge2$ we claim $K(a,B)<0$ whenever $B\ge16/15$. By (7) it suffices to take $B=16/15$. Directly from (4), $D_0(2)>1/2$ and $D_0(3)>15/16$ (one may use $\pi>3.14$, $\sqrt8<2.829$ and $\sqrt{13}<3.606$). If $a\ge3$ the integrand in (8) is positive throughout this interval. If $2\le a\le3$, it is at least $2a/(4+a^2)\ge6/13$, because the sign of the difference from $2a/(4+a^2)$ is that of $y^2(3a^2-4-2ay^2)$. Now $1/2+(16/15)(6/13)>15/16$. This proves the claim.

Fix $C>0$ and take any maximizer $B_+$ at $C$. Then $a_+=B_+^2-C>2/\sqrt3$ and $B_+>16/15$. For any $B\ge B_+$ put $a_-=B^2+C>a_+$. If $a_-\ge2$, the claim gives $K(a_-,B)<0$. Otherwise use (8) at the fixed $B$ and then (7) at the fixed $a_+$ to get
$$
 \frac{K(a_-,B)}{W(a_-)}
 <\frac{K(a_+,B)}{W(a_+)}
 \le \frac{K(a_+,B_+)}{W(a_+)}=0 .
$$
Thus $h_B(B,-C)<0$ for all $B\ge B_+$. Every maximizer $B_-$ at $-C$ is strictly smaller than $B_+$.

Finally $M$ is Lipschitz, since $|W'|\le W/2$ and $h\le\max T$. At a differentiability point of $M$, any maximizing $B$ gives $M'(C)=h_C(B,C)$ by touching from below. At that maximizer
$$
 h_B=W(C)-2B h_C=0
$$
by integration of the derivative in $t$. Since $W$ is even, almost everywhere on $C>0$ we obtain
$$
 \frac{d}{dC}\big(M(C)+M(-C)\big)
 =\frac{W(C)}2\left(\frac1{B_+}-\frac1{B_-}\right)<0 .
$$
Absolute continuity proves the strict decrease. No uniqueness assumption on the maximizing argument is used.

### A uniform neighborhood in the linear coefficients

The argument gives a uniform gap below $A_*$ for $d=e=0$ and $|f|\ge1/96$. Indeed on a fraction $2/3$ of directions we have $|C|\ge |f|/2$, and there the paired upper bound is at most $(M(1/192)+M(-1/192))/2<A_*$. The remaining pairs are bounded by $A_*$.

For completeness the functional on the left of (1) is continuous and decays at infinity on the strip $|d|+|e|\le1$. Here is the special case of the proposers' argument in Sections 10–12 that we need. On bounded parameter sets continuity follows by quartic dominance in the tail. For any escaping sequence let $Q$ denote its homogeneous quadratic part and put $R=\max(\|Q\|^{1/2},|f|^{1/4})\to\infty$. Pass to a subsequence so $R^{-4}F(RZ)$ converges on compact sets with derivatives to
$$
 G(Z)=Z^3\bar Z+Q_0(Z)+f_0,
$$
where $Q_0,f_0$ are not both zero. There are only finitely many zeros with vanishing full derivative. Indeed $\partial_{\bar Z}G=Z^3+\beta Z+2\gamma\bar Z$ with $\beta,\gamma$ the coefficients of $|Z|^2,\bar Z^2$ in $Q_0$. This is a cubic if $\gamma=0$. Otherwise solve for $\bar Z$ and substitute in the conjugate equation, obtaining a degree-nine polynomial with nonzero leading term. At each critical zero a real second directional derivative of some component is nonzero. At zero this follows from $Q_0\ne0$ when $f_0=0$. Away from zero, vanishing of both radial derivatives would give $4Z^3\bar Z+2Q_0(Z)=12Z^3\bar Z+2Q_0(Z)=0$, impossible.

On a fixed disk the area where $|R^{-4}F(RZ)|\le u$ is consequently bounded by $C\eta\sqrt u+C_\eta u$ for sufficiently small $u$ and large $R$. Within a disk of radius $\eta$ around each critical zero, slice in the indicated direction. A second derivative bounded away from zero gives sublevel length $O(\sqrt u)$ by removing the interval on which the first derivative has magnitude below $\sqrt u$ and using monotonicity on the two remaining pieces. On the compact remainder a finite cover uses first derivatives or a positive modulus bound. For $\tau=R^{-4}$ the integral carries the prefactor $R^2=\tau^{-1/2}$. Summing the weight bound $\min(1,4\tau^2/u^2)$ on dyadic shells gives a limsup at most $C'\eta$. The exterior of a sufficiently large fixed disk costs $O(R^{-6})$ by quartic dominance. Sending $\eta$ to zero proves the decay by subsequences.

If no such $\delta_0$ existed, there would be violations with $|d|+|e|\to0$ and, by the first result, $|f|>1/96$. The decay just proved forces a bounded subsequence. Continuity and the strict gap for its limit give a contradiction. This proves the second assertion.

## 6. Consequence for the elastic problem

Here is the application to the original families. This section rechecks the part of the proposers' reduction needed for (1). For a given stiffness $C(k)$ let the **unnormalized** north-chart Christoffel matrix be
$$
 B(x,y,1)^T C(k) B(x,y,1).
$$
Subtract the mean of the first two diagonal entries times the identity. Write the resulting planar block as
$$
 T(A)=\tfrac12\begin{pmatrix}\Re A&\Im A\\\Im A&-\Re A\end{pmatrix},
$$
the coupling column as $v$, $w=v_1+i v_2$, and the last diagonal entry as $D_0$. Let $G$ be the root near 3 of $G=D_0+|w|^2/(2G)$ and set $\mathscr L=A-w^2/G$. Our first sufficient condition is
$$
 \limsup_{k\downarrow0}\frac{|\mathscr L(0,0)|}{k}\le 1/96 .
 \tag{9}
$$
A second sufficient condition, independent of (9), is
$$
 \limsup_{k\downarrow0} k^{-3/4}\|\nabla\mathscr L(0,0)\|_2\le\delta_0.
 \tag{10}
$$
Condition (9) is a restriction on the residual splitting at the pole. It does not bound the other scaled detunings. In particular it applies whenever the real elastic shear doublet remains exactly degenerate there. Condition (10) holds, for example, if the stiffness is invariant under a half-turn about the third axis. Then $A$ and $G$ are even in the chart and $w$ is odd. The Euclidean norm of the gradient of $dZ+e\bar Z$ is $\sqrt{2(|d|^2+|e|^2)}\ge|d|+|e|$. Use the same $O(\sqrt k)$ stiffness assumption as in the issue.

Indeed the Schur complement at $\lambda_*=D_0-G$ is $T(\mathscr L)$. Elimination is a congruence with uniformly bounded factors and inverses near the pole. Hence the two small singular values after subtracting $\lambda_*$ are comparable to $|\mathscr L|$. Inertia puts the eigenvalues on opposite sides of $\lambda_*$ if $\mathscr L\ne0$, and the local real gap is comparable to $|\mathscr L|$ including the bounded normalization by $1+x^2+y^2$.

For the reference, $z=x+iy$, $A=3z^2,w=3z,D_0=3-|z|^2/2$. The planar tangential eigenvalue before subtraction is $2+|z|^2$ and subtracting it from the radial-axial pair leaves determinant $3|z|^4$. The radial-axial coupling is nonzero for $|z|>0$, and the equator has eigenvalues $1,2,4$. Thus only the two poles matter. At the reference $G=3+|z|^2+O(|z|^4)$. By smooth dependence on the entries, setting $\rho=k^{1/4}$ gives
$$
 \mathscr L(z)=z^2|z|^2+Q(z)+P(z)+U+O(|z|^5+\rho^2|z|^3),
$$
where $Q,P,U$ are homogeneous of degrees $2,1,0$ with coefficients $O(\rho^2)$. This expansion follows by Taylor expansion of the reference and of the difference from the reference, with the corresponding derivative estimates to order one. Here $U=\mathscr L(0,0)$. We may even allow a complex coefficient of $z^2$ in $Q$ because the ray projection discards its imaginary part.

For clarity, at a real gap $g>4k$ the components of a perturbed unit eigenvector perpendicular to its original real line are $O(k/g)$, by projection of the eigenvalue equation and the eigenvalue bound for an additive perturbation of norm $k$. Since a real vector has zero expectation of $J_n$, the polarization integrand is bounded by a constant times $\min(1,k^2/g^2)$ everywhere. This gives $O(k^2)$ outside fixed caps.

If $P/\rho^3$ and $U/k$ have bounded coefficients, pass to a subsequence on which $Q/\rho^2,P/\rho^3,U/k$ converge. Then $\mathscr L(\rho Z)/k$ converges on bounded disks to a polynomial $F$ as in (1) with $|f|\le\epsilon$ under (9), or with $|d|+|e|\le\delta_0$ under (10). On each such disk the real pair lies within $O(k)$ of $\lambda_*$ before normalization, and the coupling $v$ is $O(\rho)$. In the full equation multiplied by $1+|z|^2$ the third component of either close polarization is $O(\rho)$. Replacing $G$ in the denominator of the Schur elimination by $G+O(k)$ and adding off-block chiral terms costs $O(k|v|^2+k|v|+k^2)=o(k)$. After division by $k$ the planar matrix governing the shifted pair tends to
$$
 T(F)+\begin{pmatrix}0&-i\\i&0\end{pmatrix}.
$$
Its projections have opposite expectations of the second summand, with squared magnitude $W(F)$, by squaring the matrix or evaluating its two spectral projectors. The third polarization tends to the axial line. The area element in this chart is $(1+|z|^2)^{-3/2}dx\,dy$. Reciprocity gives the same contribution from the opposite pole, so the normalized limit on the disk has the factor $1/\pi$ in (1). On $M\rho\le|z|\le r_0$ the quartic dominates for sufficiently large $M$ and small fixed $r_0$, giving a normalized tail $O(M^{-6})$ by integrating $k^{3/2}|z|^{-8}$.

If the scaled coefficients escape, put $R=\max(\|P\|^{1/3},|U|^{1/4})$ and $\delta=k/R^4$ on a subsequence where $R/\rho\to\infty$. Here $R\to0$ and $\delta\to0$. After another subsequence, $\mathscr L(RZ)/R^4$ converges on bounded disks in $C^1$ to $Z^2|Z|^2$ plus either a nonzero real-linear polynomial under (9), or a nonzero constant under (10). In either case no zero of this limit has vanishing full real derivative. At zero this follows from the lower term, and at a nonzero root the radial derivative in the direction $Z$ equals $3Z^2|Z|^2$ or $4Z^2|Z|^2$, respectively. A finite cover of a fixed disk therefore gives area $O_M(u)$ below modulus $u$ for the rescaled functions uniformly at small $u$, by slicing in a direction in which one component has derivative bounded away from zero. Summing the bound $\min(1,\delta^2/u^2)$ on dyadic shells shows the normalized disk contribution is $O_M(\delta^{1/2})$. The exterior from $MR$ to $r_0$ costs $O(M^{-6}(\rho/R)^6)$. Thus this case has limit zero. The two subsequence alternatives prove the requested limsup inequality for all families satisfying (9) or (10).

## 7. Reproduction and scope

Use Python 3 and a C++17 compiler supporting signed 128-bit integers. Both checks are required for the first class and for the uniform extension to small linear coefficients. The case $d=e=0$ uses neither check.

```sh
python3 -B check.py
g++ -std=c++17 -O3 -Wall -Wextra -fsanitize=undefined -fno-sanitize-recover=undefined verify.cpp -o verify
./verify
```

The integer subdivision completed with 65,213 boxes, 32,605 accepted outside tests, two local leaves, maximum depth 40 and largest radial mesh count 16,384. The 560,276,928 radial cells include retries at finer resolutions. The Python checker gives the bounds in (5)–(6) and a positive least determinant of the local upper matrices. No numerical optimizer is used in either check.

For arbitrary simultaneous constant and linear detuning there is a concrete obstruction to using the scalar relaxation alone. If $b=6R^2$, $D=8R^3$ and $C=-3R^4$, then the scalar polynomial is $(r-R)^3(r+3R)$. On $[R,R+R^{-1/3}]$ with $R\ge1$ its magnitude is at most 5, so $I\ge(4/29)R^{2/3}$. Thus even pairing the scalar optima at $C$ and $-C$ cannot give a global bound of $2A_*$. This example disregards the imaginary part and the relations among coefficients on different rays. It does not disprove the original inequality. The unrestricted question remains open here.

