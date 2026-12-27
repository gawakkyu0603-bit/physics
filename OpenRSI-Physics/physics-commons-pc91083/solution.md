# A quantitative towing gap from area one eighth

**Partial result for [PC-091083](https://github.com/OpenRSI-Foundation/physics-commons/issues/9433).** In the strip $\Omega=\mathbb R\times(-1,1)$ let $D(B)$ be the minimum of $\int_\Omega|\nabla u|^2$ among divergence-free $u\in H^1_0(\Omega;\mathbb R^2)$ equal to $(1,0)$ on $B$. The competing bodies are bounded connected Lipschitz domains compactly contained in the strip, of area $A$. Write $M(A)$ for the infimum over all such bodies and $S(A)$ for that over bodies invariant under $y\mapsto-y$.

**Theorem (computer-assisted).** Put $A_0=1/8$. For every $A\ge A_0$,

$$
 S(A)\ \ge\ \frac{25}{2}+45(A-A_0),\qquad
 M(A)\ \le\ \frac{249}{20}+43(A-A_0).
$$

In particular $S(A)-M(A)\ge 1/20+2(A-A_0)$. The [note by Zhang and Cui](https://github.com/DelicateNorman/channel-towing-symmetry/tree/0840b9809dd6faa7758cc6b1df709774b836c5e3) already establishes strict improvement for $A\ge 9/8$ and all sufficiently small areas. The additional comparison here covers $[1/8,9/8)$. We leave the all-area assertion open.

The main issue at moderate areas is the energy required to enter and leave the flow around the body. The purely transverse estimate loses this energy. We retain a finite number of modes to measure the cost of longitudinal variation, solve their one-dimensional comparison problems, then add the cost back to a transverse estimate by completing squares. For the opposite bound we insert a straight segment between the two halves of a single off-center polygon.

## 1. Transverse constraints and a shifted profile

For an admissible $u$, the full horizontal flux is constant by incompressibility and the wall condition. It is zero by square integrability. Thus $\psi(x,y)=\int_{-1}^y u_1(x,s)\,ds$ has $(\psi_y,-\psi_x)=u$, lies in $H^2$, and has zero value and gradient on the walls. Conversely such a stream function gives an admissible field when its gradient is $(0,1)$ on the body. The energy is

$$
 E=\int_\Omega \big(v_y^2+2v_x^2+\psi_{xx}^2\big),\qquad v=\psi_y.
$$

For a symmetric body we may average $\psi$ with $-\psi(x,-y)$ without increasing energy. Thus $v$ is even and $\psi$ odd in $y$. The gradient constraint and connectedness give $\psi=y+c$ in $B$, with $c=0$ by symmetry. The horizontal projection $I$ of $B$ is an interval of length $L$. At almost every $x\in I$ let $h=h(x)$ be the upper extreme of its section. Then $0<h<1$, $\int_I2h\,dx\ge A$, and

$$
 v(h)=1,\qquad \int_0^h v\,dy=h,\qquad \int_0^1 v\,dy=0,\qquad v(1)=0.
$$

These facts use one-dimensional continuous representatives on almost every slice and limits of interior points. They hold with holes or disconnected vertical sections.

Choose an even smooth function $T$ of mean zero with $T(1)=0$. Write

$$
 V(h)=1+T(h),\quad B_1(h)=\int_0^h V,\quad
 C=B_1-hV,\quad G=B_1+(1-h)V/2,\quad
 g_T(h)=\frac{2V^2}{1-h}+\frac{6C^2}{h^3}+\frac{24G^2}{(1-h)^3}.
$$

The derivative energy of $p=v+T$ on $(-1,1)$ is at least $g_T(h)$. In the core $[0,h]$, $\int_0^h y p'(y)\,dy=-C$, giving the middle term after reflection. On $[h,1]$, subtract the linear interpolant of $V,0$. The remainder has integral $-G$ and vanishes at its endpoints, so its derivative has squared norm at least $12G^2/(1-h)^3$ by pairing with $y-(1+h)/2$. The interpolant contributes $V^2/(1-h)$ on this half.

Set $k_n=n\pi$, $P_2(y)=(3y^2-1)/2$ and choose

$$
 T(y)=\sum_{n=1}^{5} t_n\cos(k_n y)-zP_2(y),\qquad
 z=\sum_{n=1}^5(-1)^nt_n.
$$

The polynomial keeps the shifted profile zero on the walls. For the modal amplitudes $p_n(x)=\int_{-1}^1 v(x,y)\cos(k_ny)\,dy$,

$$
 \int_{-1}^1 v_yT'=\sum k_n^2t_np_n,\qquad
 \int_{-1}^1(T')^2=\sum k_n^2t_n^2-6z^2.
$$

Indeed $\int v_y P_2'=0$ by integration by parts using the wall and mean constraints. The same identity holds with $v=T$.

## 2. Longitudinal variation and the exterior cost

Translate $I$ to the origin. Keep the full transverse energy on $I$. For the remainder, Bessel's inequality gives

$$
 E-\int_{I\times(-1,1)} v_y^2\ \ge\
 \sum_{n=1}^5\left\{
 \int_\mathbb R (2(p_n')^2+(p_n'')^2/k_n^2)\,dx+
 \int_{\mathbb R\setminus I}k_n^2p_n^2\,dx\right\}.
$$

Both sine and cosine functions of positive integer frequencies have norm one on $(-1,1)$. The sine coefficient of $v_y$ is $-k_np_n$ and that of $\psi$ is $p_n/k_n$. In particular $p_n\in H^2(\mathbb R)$. No completeness or high-frequency approximation is required.

For a single $k=k_n$ and $a=kL/2$ set $\xi=kx$ and write the modal profile as $q(\xi)$. Its cost above is $k\,\mathcal E_a(q)$, with

$$
 \mathcal E_a(q)=\int_{\mathbb R}\left(2(q')^2+(q'')^2+
 \mathbf1_{|\xi|>a}q^2\right)\,d\xi .
$$

There is an even function $w$ with $\mathcal E_a(w,q)=\int_{-a}^a q$ for the polarized form. To verify it, write

$$
 b=\sqrt2\coth(\sqrt2a),\quad d=\frac{1/2+a/4}{3/2+b},\quad
 P=3a/4-d/2,\quad U=-a/2+d.
$$

Use for $0\le\xi\le a$

$$
 w=P+\frac{a^2-\xi^2}{4}
   +\frac{d[\cosh(\sqrt2\xi)-\cosh(\sqrt2a)]}{\sqrt2\sinh(\sqrt2a)}
$$

and for $\xi=a+s$ with $s\ge0$ use $w=(P+(P+U)s)e^{-s}$. Its first four traces at the join from inside are $P,U,-1/2+bd,2d$. Those from outside are $P,U,-P-2U,2P+3U$, equal by the definitions. The odd derivatives at zero vanish. The equation $w''''-2w''+\mathbf1_{|\xi|>a}w=\mathbf1_{|\xi|<a}$ now proves the identity by integration by parts. Its mean on the interval is

$$
 R(a)=\frac{1}{2a}\int_{-a}^a w
 =\frac{5a}{8}-\frac14+\frac{a^2}{6}+
 \frac{(2+a)^2}{16a(3/2+b)}.
$$

Applying $\mathcal E_a(q-t_nw)\ge0$ yields a lower bound on the modal cost of $2k_n^2t_n\int_I p_n-Lk_n^2t_n^2R(a)$. This cancels the cross term from the shifted transverse estimate. Hence

$$
 E\ge\int_I g_T(h(x))\,dx-LW(L),\qquad
 W(L)=\sum k_n^2 t_n^2\big(1+R(k_nL/2)\big)-6z^2. \tag{1}
$$

## 3. A finite certificate uniform over all symmetric bodies

When $T=0$, $g_0(h)=8(1+h+h^2)/(1-h)^3$ as in Zhang and Cui. This function is increasing and convex. If $L\le 1/8$, its mean argument $H=L^{-1}\int_I h$ is at least $1/2$ since $A\ge1/8$. On $[1/2,1)$, $g_0(h)/(2h)$ is increasing from $112$. Jensen gives $E\ge112A$. If $L\ge7$, $g_0(h)\ge 1+90h$ on $[0,1)$ by its tangent at $24/125$, whose slope exceeds 90 and whose intercept exceeds 1. Thus $E\ge7+45A$. Both bounds imply the theorem.

On the remaining lengths let $\overline W$ denote $W$ with $b$ replaced by $1.4142$ and $\pi$ by $355/113$ throughout $k_n^2(1+R)$. This is an upper bound since $b>1.4142$ and after the substitution for $b$ the expanded expression has only nonnegative coefficients in positive powers of $k_n$. Also $L\overline W(L)$ is convex in $L>0$, being a positive combination of constant, linear, quadratic and cubic terms plus a linear term of either sign.

The ten rows of the field **lower** in the accompanying certificate have the form $[1000l,1000r,\lambda,10^6t_1,\ldots,10^6t_5]$. They cover $[1/8,7]$ by adjoining closed intervals $[l,r]$. Each $\lambda\ge45$. For every row the finite check establishes

$$
 g_T(h)-2\lambda h >
 \max_{L\in\{l,r\}}\left(\overline W(L)+\frac{25/2-\lambda/8}{L}\right)
 \qquad(0<h<1). \tag{2}
$$

Multiply by $L$ and use concavity of $L(g_T(h)-2\lambda h-\overline W(L))$ to extend the endpoint test to the entire interval. By (1) and the area constraint, $E\ge25/2+\lambda(A-1/8)$. This proves the lower bound.

### Details of the interval check

The file **check.py** uses rational arithmetic. It encloses $\pi$ between $p=3.141592653589793$ and $p+10^{-15}$ by Machin's formula and alternating sums. It encloses cosine at dyadic multiples of $\pi$ by repeated half-angles with integer square roots, using symmetry for signs. The width is checked to be at most $10^{-17}$, also for the shifted cosine representing sine. At a cell midpoint $m$, replace $\pi$ by $p$ outside the trigonometric functions. Compute $V,B_1,V'$ using cosine, the sine primitive, and the derivative of cosine. Each midpoint error is bounded by $\epsilon=(1+\sum|t_n|)10^{-14}$ since $n\le5$.

On a closed cell $[m-r_0,m+r_0]$, bound $|V|,|V'|,|V''|$ by

$$
 M_0=1+\sum|t_n|+|z|,\qquad
 M_1=3|z|+\sum4n|t_n|,\qquad M_2=3|z|+\sum10n^2|t_n|.
$$

For cells near one, $G(1)=1$ and $|G'|\le(M_0+M_1)/2$ can give $G\ge1/2$. The checker then tests the lower bound $6/(1-m+r_0)^3-2\lambda$. Otherwise apply $y^2/D\ge 2cy-c^2D$ separately to $(y,D)=(V,1-h),(C,h^3),(G,(1-h)^3)$ with each $c$ fixed at the computed midpoint ratio. This minorant is smooth up to the endpoints. Use $C'=-hV'$, $G'=(V+(1-h)V')/2$. Each $y,y'$ at the midpoint has error at most $4\epsilon$. Bounds for the three $|y''|$ are $M_2,M_1+M_2,M_2/2$. Multiplying by weights $2,6,24$ and subtracting $2\lambda h$ gives a minorant $F$. The test uses

$$
 F(m)-|F'(m)|r_0-\frac12 \sup|F''|r_0^2
$$

with the midpoint errors subtracted. Cells failing the sufficient test are bisected. The ten rows use 241 accepted cells in total with maximum depth 7. This checks the continuous height variable even for bodies whose sections change abruptly.

## 4. An off-center trial function and a straight extension

The field **upper** gives integer knot coordinates $X,Y$ in units of $10^{-8}$ and a coefficient matrix in units of $1/(3\cdot10^{14})$. Use tensor products of cubic B-splines on the right half-box, with simple internal knots, endpoints of multiplicity four, and the usual partition-of-unity normalization. Indices start at zero. $X_0=0$ and $Y$ ranges from $-1$ to $1$. Take the interior of the union of the following closed rectangles and their reflections in $x=0$:

$$
 [X_i,X_{i+1}]\times[Y_{J-(N-i-1)},Y_{J+(N-i-1)}],
 \qquad 0\le i\le N-2.
$$

Here $X,Y$ in formulas stand for the scaled physical coordinates. The nested vertical spans give a connected Lipschitz polygon strictly between the walls. Let $A_*$ be its area. Multiply the horizontal coordinate of the entire construction by $\sigma=1/(8A_*)$, composing the stream function with the inverse scaling. This gives area exactly $1/8$.

The first two rows of coefficients coincide. Thus $\psi_x(0,y)=0$ and even extension in $x$ gives an $H^2$ function. The last two rows and the first and last two columns vanish, implementing a clamped outer boundary and allowing zero extension past the end of the box. On each body cell all active coefficients are the vertical Greville abscissa plus a common constant. This reproduces $y+\mathrm{const}$, as checked by **upper**. Indeed the abscissa for column $j$ is the mean of the three full vertical knots numbered $j+1,j+2,j+3$. The partition of unity and linear reproduction follow directly from the B-spline recurrence, or by differentiating the resulting spline, whose derivative coefficients are all one. Horizontal scaling preserves this affine function on the body.

Write $Q_{ij}$ for the right-half integral of the square of the derivative of order $i$ in $x$ and $j$ in $y$ before scaling. The energy after reflection and scaling is

$$
 E_* = 2\big(\sigma Q_{02}+2\sigma^{-1}Q_{11}+\sigma^{-3}Q_{20}\big).
$$

For larger areas insert a straight segment of length $(A-A_0)/H_*$ at $x=0$, with height $H_*=Y_{J+N-1}-Y_{J-N+1}$ and the same vertical span as the first rectangle. Continue the stream function there by $\psi(0,y)$. The values and both first derivatives match, giving a clamped $H^2$ field on the enlarged configuration. Its energy is

$$
 E_* + (A-A_0)H_*^{-1}\int_{-1}^1|\psi_{yy}(0,y)|^2\,dy .
$$

The last integral uses the first row of coefficients alone. The two verified upper bounds are respectively $249/20$ for $E_*$ and $43$ for the energy per added area. The actual computed enclosures give upper endpoints below $12.43626$ and $42.87123$.

### Details of the energy calculation

For each axis, **gram** constructs local power polynomials on each knot cell by the Cox–de Boor recursion. It differentiates and integrates products exactly as rational numbers to form the three Gram matrices. Each matrix entry is then enclosed in $[a,a+1]/10^{32}$ using the floor. The routine **quadratic** bounds every summand in the tensor product separately. If the two lower integers are $a,b$ and the signed product of scaled control coefficients is $w$, the upper numerator is

$$
 abw+\max(0,aw,bw,(a+b+1)w).
$$

This follows by taking the maximum over the four corners. Thus neither the accuracy of a linear solver nor mesh convergence enters the upper bound. The output decimals are for orientation only. The comparisons use rationals.

## Reproduction and scope

Run **python -I -B check.py** in the directory with **certificate.json**. It uses only the Python standard library. **generate.py** is an optional floating-point search with NumPy and SciPy that writes a separate **candidate.json**. A new candidate can be tested with **python -I -B check.py candidate.json**. No optimality of the five coefficients, the polygon, or the computed trial flow is assumed.

This result concerns translation without rotation, arbitrary transverse force and torque, and zero far-field flow. It does not give an explicit endpoint for the small-area theorem of Zhang and Cui, or resolve the question for the entire region $0<A<1/8$.
