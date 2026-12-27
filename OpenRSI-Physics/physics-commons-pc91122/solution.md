# Two transit curves determine the sharp radius error even with unknown contacts

**Result for [PC-91122, Issue 9666](https://github.com/OpenRSI-Foundation/physics-commons/issues/9666).** With the hypotheses and normalization there, for all sufficiently small $\epsilon$ and $\epsilon^{3/5}\le g\le1/32$,
$$
 M(\epsilon,g)\le C(\epsilon^{3/4}+\epsilon/g).
$$
Together with the bounds in [Zhang and Cui's revised note](https://github.com/DelicateNorman/transit-radius-gap/blob/0aa90675bddf3d53beee9211138f6ef6bcb91a8f/proof.pdf), this gives the sharp order $\min(\epsilon^{2/5},\epsilon^{3/4}+\epsilon/g)$ uniformly in the gap. Their lower construction for fixed contacts follows the [review suggestion on the proposal](https://github.com/OpenRSI-Foundation/physics-commons/issues/9666#issuecomment-8111808380). The new step is the uniform upper bound with both pairs of contact times free.

The idea is to compare the two inferred stellar profiles **before** estimating the influence of errors in the timings. If the proposed rate fails, the same limiting profile must solve an infinitesimal identity throughout the partial transit. The leading inner-contact singularity fixes the timing correction. The outer contact then determines the first radial derivative of the intensity at the limb, even though that derivative is not assumed to exist. With this derivative the next inner singularity would require an unbounded slope in the stellar interior.

## 1. Coordinates and inputs

Use $F=\pi L$ for blocked area weighted by intensity, $k$ for the planet radius and
$$
 x=1-r,\quad f(x)=I(\sqrt{x(2-x)}),\quad
 y=\frac{1-t^2/T^2}{1-q^2},\quad
 A=1+k-z,\qquad z=\sqrt{(1+k)^2-4ky}.
$$
On $0\le A\le2k$, $y=y_k(A)=A(2+2k-A)/(4k)$. Write $F(k,y;f)$, extending by zero at $y<0$, and
$$
 V_k f(A)=F(k,y_k(A);f)
 =\int_0^A \sqrt{A-x}\sqrt{2k-A+x}\,J(k,A,x)f(x)\,dx.
$$
The geometry on pp. 3–4 of the note gives smooth positive $J$ up to this triangle, with $J(k,A,A)=2\sqrt{(1-A)/(1+k-A)}$. We use $|f(x)-f(0)|\le C\sqrt{x}$ and $|f'(x)|\le C/\sqrt{x}$ almost everywhere there. These follow from the Lipschitz hypothesis in the problem.

We use two estimates from pp. 4–7 of the revised note. Write $\tau=\epsilon^{3/4}$. For systems whose two pairs of curves differ by at most $\epsilon$ the changes of the positive contact parameters are $O(\tau)$ and the radius changes are $O(\tau/g)$. Also they tend to zero uniformly by the single-curve preliminary $O(\epsilon^{1/4})$ estimate on p. 5. For a given event the two $y$ coordinates at the same physical time are related by $\widetilde y=y+\alpha+\beta y$ with $|\alpha|+|\beta|=O(\tau)$, by the compact parameter ranges. The entire partial transit lies inside the observed time range.

On each closed subtriangle $A\le a<2k$ we use the factorization of pp. 5–6,
$$
 Bf(A)=\int_0^A\sqrt{A-x} f(x)\,dx,\qquad V_k=R_k B .
$$
Here $R_k$ is multiplication by the positive diagonal of the smooth kernel after removing $\sqrt{A-x}$, plus an integral from zero to $A$ with smooth kernel. Its inverse has the same form. Both depend smoothly on $k$ on each such subtriangle. We use this construction also with another smooth kernel, without requiring positivity for the forward factorization. Indeed, subtract the diagonal, leaving $(A-x)^{3/2}$ times a smooth function. For this remaining kernel $\psi(A,x)$ the smooth kernel multiplying $Bf(t)$ under the integral is
$$
 \frac{2}{\pi}\int_t^A \frac{\partial_x^2\psi(A,x)}{\sqrt{x-t}}\,dx.
$$
This follows by interchanging the integrations. The operator $B$ is injective on integrable functions (also on measures on $[0,a)$ from data on $0<A<a$), by a further convolution with $A^{-1/2}$ followed by two derivatives.

## 2. The identity forced by a violation

For a profile $f$, abbreviate the following derivatives evaluated at $y_k(A)$ by
$$
 G=\left.\partial_k F\right|_y,\qquad E=F_y,\qquad T_1=yF_y.
$$
Write $H=V_k^{-1}G$ and $J_1=V_k^{-1}T_1$ on $0<A<2k$. We justify these inverses below. Derivatives of pulled-back functions, indicated by a dot, are taken with respect to $k$ at fixed $A$ and fixed profile. The identity we will rule out is
$$
 \dot H+cH+bJ_1=0. \tag{1}
$$

Suppose the desired bound fails along a sequence with $\epsilon\to0$. Set $d_j=\tilde k_j-k_j$, $s=k_2-k_1$ and $h=\max |d_j|$. Then $h/\tau\to\infty$, $\epsilon/(sh)\to0$, and $s\to0$ by the two-radius estimate. Both radii tend on a subsequence to some $k\in[1/10,1/5]$. Pass also to a uniformly convergent subsequence of the tilded profiles by compactness. Denote its limit by $f$, and in the next display the untilded profile of the sequence by $f_{\rm old}$.

For $v=(d,\alpha,\beta)$ let
$$
 W(k,v;\tilde f)=R_k^{-1}
 [F(k+d,(1+\beta)y_k(A)+\alpha;\tilde f)-F(k,y_k(A);\tilde f)].
$$
For each $a<2k$ and both $j$, $W(k_j,v_j;\tilde f)=B(f_{\rm old}-\tilde f)+O_a(\epsilon)$ uniformly on $[0,a]$. In particular their difference is $O_a(\epsilon)$.

Test against smooth functions compactly supported in $0<A<a$. The resulting scalars have continuous parameter derivatives through order two near $(k,0)$, jointly with uniform convergence of $\tilde f$. Here is the endpoint detail. Moving $R_k^{-1}$ onto the test gives a smooth weight up to $A=0$, zero near the right endpoint. Change integration variable to the perturbed depth $A'=1+k+d-\sqrt{(1+k+d)^2-4(k+d)((1+\beta)y_k(A)+\alpha)}$. It is a smooth local diffeomorphism on and slightly beyond the interval. With the weight extended smoothly across zero, one integrates the curve in $A'$ starting at zero, correcting for an omitted interval from zero to $A'(0)$ when $A'(0)>0$. The curve at fixed $A'$ and its radius derivatives are $O((A')^{3/2})$ and their first depth derivatives are $O((A')^{1/2})$, directly from the kernel. The correction thus has two continuous derivatives, including when the moving lower endpoint changes sign. All derivatives used here are continuous linear functionals of the profile with uniformly bounded norms.

The three first variations in $v$ at zero are $R_k^{-1}$ applied to $G,E,T_1$. They are linearly independent as functions on $0<A<2k$. At zero only $E$ has a nonzero term of order $\sqrt A$. Near $A=2k$, only $T_1$ among $G,T_1$ has a nonzero square-root cusp. Indeed, writing $u=1-y$ and $C_i=(16/3)(k/(1-k))^2$, the constant limb value contributes $-C_i f(0)u^{3/2}$ to the singular part of $F$, differentiated at fixed $u$ for $G$. The residual limb profile contributes a Lipschitz term to $G$ and $o(\sqrt u)$ after subtracting a constant from its contribution to $T_1$. These facts also follow from the estimates in Section 4. The upper integration endpoint is in the Lipschitz interior. Finally the outer coefficient of $G$ is nonzero. Invertibility on every strict subinterval transfers independence to the tested operators.

Choose three tests giving a nonsingular matrix. Vary $v$ from $v_1$ to $v_2$ at $k_1$, then vary $k$ by $s$ at $v_2$. Since $W(k,0)=0$, the second change is $O(sh)$ for each test. The averaged first derivative matrix tends to the nonsingular matrix. Thus $v_2-v_1=O(sh)$ and $|d_2|/h\to1$. After extracting a subsequence let $(v_2-v_1)/(s d_2)\to(c,a_0,b)$. Divide the tested differences by $s d_2$. The mixed derivative limit, using $v_2/d_2\to(1,0,0)$, gives
$$
 \partial_k(R_k^{-1}G)+R_k^{-1}(cG+a_0 E+b T_1)=0
$$
for every test. The functions are continuous in the open interval. Only the $E$ term can have order $\sqrt A$ at zero, so $a_0=0$. This last assertion also follows from the inverse description next.

For clarity we record that description. Put $z=1+k-A$ and
$$
 C(A)=\frac{A(2-A)}{2kz},\qquad D(A)=\frac{A(2+2k-A)}{2z}.
$$
Thus $G=\dot V_k f+C(A)\partial_A V_k f$ and $T_1=D(A)\partial_A V_k f$. Both $C,D$ vanish at zero. For either multiplier $m$, integration by parts gives
$$
 m(A)\partial_A V_k f= V_k(m f')+\int_0^A\sqrt{A-x}\,K_m(A,x) f(x)\,dx,
$$
with smooth $K_m$ on strict subtriangles. The singular derivative of the square root is multiplied by $m(A)-m(x)$, and there is no boundary term. The same smooth-kernel form holds for $\dot V_k$. Consequently
$$
 H=C f'+L_k f,\qquad J_1=D f'+M_k f, \tag{2}
$$
where $L_k,M_k$ are smooth multipliers plus smooth Volterra integrals. To see the last assertion for an arbitrary smooth-kernel remainder, conjugate its factorization by $R_k^{-1}$ and $B$. For any multiplier or smooth Volterra operator $P$, the kernel of $PB$ is $\sqrt{A-x}$ times a smooth function, by rescaling. Applying $B^{-1}$ by the extra convolution and two derivatives gives just a multiplier and a smooth Volterra integral, since the convolved kernel is $(A-x)$ times a smooth function. These facts hold also for parameter derivatives. They justify (1) almost everywhere, the $O(A^{3/2})$ order of $B\dot H$ used above, and ordinary differentiation of $V_k H=G$ on strict subtriangles.

## 3. What the outer endpoint requires

Divide the limiting profile by its positive value at zero so that $f(0)=1$. Write
$$
 \lambda=\frac{k}{1+k},\quad \rho=\frac{k}{1-k},\quad
 C_o=\frac{16}3\lambda^2,\quad C_i=\frac{16}3\rho^2,
 \quad p=C_o'/C_o,\quad D_*=C_i'/C_i-p.
$$
Here primes on coefficients denote ordinary $k$ derivatives. The leading terms at the outer contact in $G$ and $T_1$ are $p C_o y^{3/2}$ and $\tfrac32 C_o y^{3/2}$. Formula (2) and $f'=O(x^{-1/2})$ give $H(0)=p$, $J_1(0)=3/2$ in the sense of essential limits. Hence
$$
 p'+cp+3b/2=0. \tag{3}
$$

We will first use the inner endpoint at leading order only. Section 4 proves that
$$
 b=D_*/\rho=4/[k(1+k)]. \tag{4}
$$
Assuming this for the moment, (3) gives $c=(1+2k)/(k(1+k))-3$. By (2), equation (1) now reads
$$
 [\dot C(A)+cC(A)+bD(A)] f'(A)+m(A) f(A)
 +\int_0^A n(A,x) f(x)\,dx=0
$$
with smooth coefficients near zero. The multiplier $m(0)$ vanishes by (3). The first bracket has expansion $(b/4)A+O(A^2)$ by direct differentiation. Dividing by $A$ shows that $f'$ has a finite essential limit $F_1$ at zero. The equation also gives a smooth extension to the endpoint: after division the integral becomes $\int_0^1 n(A,At)f(At)\,dt$, so continuity first gives a continuous derivative and then one can iterate. In particular $H$ is smooth there.

For a smooth profile near zero the first two outer terms are
$$
 F=C_o y^{3/2}\{1+(M_o+N_o F_1)y+O(y^2)\},\qquad
 M_o=\tfrac35(-\tfrac12+4k/(1+k)^2),\quad N_o=\tfrac45\lambda .
$$
The constant-profile coefficients follow by integrating the uniform derivative on p. 3 of the note. For a linear term in $x$, the leading mean depth in the kernel is $2A/5$ and $A=2\lambda y+O(y^2)$. These expansions are differentiable in parameters by rescaling $x$ by $A$. Thus the coefficients of $x$ in $H,J_1$ are respectively
$$
 h_1=M_o'/N_o+(p+N_o'/N_o)F_1,\qquad
 j_1=M_o/N_o+\tfrac52 F_1.
$$
Equation (1) gives $h_1'+c h_1+b j_1=0$, with the profile held fixed in $h_1'$. Solving yields
$$
 F_1=\frac{3(1+5k-5k^2-5k^3)}{2k(1+k)^2}. \tag{5}
$$

## 4. Separating the two endpoints at inner contact

The delicate point is that the interior profile is only Lipschitz. Set $t_*=2k$, $u=1-y$ and $d=t_*-A$. Then $d=2\rho u+O(u^2)$, and at fixed $A$
$$
 \dot u=\frac{A(2-A)}{4k^2}=\rho^{-1}+u_1 u+O(u^2),\quad
 u_1=-\frac{1-2k}{k(1-k)}.
$$
Differentiate $V_k H=G$ and use (1). On the open interval,
$$
 0=\dot G+cG+bT_1-r(A)G-(\dot V_k-r(A)V_k)H,\qquad
 r(A)=\frac1{2k}-\frac1{2(1+k-A)}. \tag{6}
$$
The purpose of $r$ is to annihilate the diagonal coefficient of the kernel at its moving upper endpoint. Split the integrals at a fixed $a$ strictly between zero and $t_*$, with $A$ in a left neighborhood of $t_*$. We may take $a$ small. Derivatives in (6) act with this split fixed.

Here are the regularity details used to read singular coefficients in (6).

* For the upper pieces of $G,\dot G,T_1$ the expressions at fixed $A$ involve at most one $\partial_A$ acting on an integral with kernel $\sqrt{A-x}$ times a smooth function. In particular $\dot G=\ddot V_k f+\dot C\,\partial_A V_k f+C\,\partial_A\dot V_k f$. Integrating by parts once moves the derivative onto the Lipschitz profile and smooth factors, with a smooth term from $a$. Thus these pieces, including smooth multiples, are a smooth function plus integrals with kernel $\sqrt{A-x}$ times a smooth factor and bounded density. They have bounded first derivatives. Moreover their half integrals from any nearby fixed lower endpoint have Lipschitz first derivatives (bounded weak second derivatives) near $t_*$: by interchange and rescaling the composite kernel is $(A-x)$ times a smooth function. A change in the lower endpoint away from $t_*$ costs a smooth term.
* For the last term in (6) we need no a priori bound on $H$ near $t_*$. The upper piece of $V_k H$ is $G$ minus the lower piece of $V_k H$. It is Lipschitz near $t_*$: $H$ is bounded near zero by (2), and the lower kernel has an integrable first derivative of size at most $C(x+d)^{-1/2}$. The lower part of $G$ is also Lipschitz by the estimates below. On the upper triangle the factorization of Section 1 from $a$ applies to $V_k$ and $\dot V_k-r(A)V_k$. The latter has zero diagonal, hence the upper part of the last term in (6) is a smooth Volterra integral of the upper part of $V_k H$. In particular it has a Lipschitz first derivative near $t_*$. The same is true of its half integral locally, by splitting off a smooth part away from $t_*$ and commuting derivatives with convolution after cutoff.
* Consequently, after adding any smooth terms, the upper contribution cannot have a nonzero term proportional to $d^{1/2}$ following a constant. Nor can it have the form $a_0+a_1d+a_2d^{3/2}+o(d^{3/2})$ with $a_2\ne0$. For the latter assertion subtract the affine part. Take the second backward difference with step $h$ of the half integral at $t_*$, using values at $t_*,t_*-h,t_*-2h$. It is $O(h^2)$ by bounded second derivative. But integrating the kernel difference against the remainder gives
$$
 \tfrac34 a_2 h^2\log(1/h)+o(h^2\log(1/h)).
$$
Indeed for distances $v=t_*-x\ge4h$ the kernel difference is $\tfrac34 h^2 v^{-5/2}+O(h^3v^{-7/2})$. Smaller distances contribute $O(h^2)$, and the little-oh error is controlled by first fixing an arbitrarily small neighborhood of zero. This proves the assertion. The same exclusions hold in the smooth coordinate $u$.

We now describe the lower pieces. At fixed $u$, the kernel there is $\sqrt{x+d}$ times a smooth factor, with $d=u\,b_0(k,u)$ for smooth positive $b_0$. Each fixed-$u$ parameter derivative of order at most two has the same size bound $C(x+u)^{1/2}$, and $j$ further $u$ derivatives cost a factor $(x+u)^{-j}$. For a residual density $O(\sqrt x)$ the integral after one $u$ derivative differs from its endpoint value by $O(u(1+|\log u|))$, by splitting at $x=u$. Without this derivative the integral is Lipschitz. These estimates apply to $f-1$ and $H-p$ by (2). For the constant profile the inner singular term of $F$ is $-C_i u^{3/2}$. Its coefficient follows from the disk derivative and is unchanged by the split since the upper piece for a smooth profile is smooth. Parameter derivatives at fixed $u$ differentiate just the coefficient at this order. Therefore the coefficient of $u^{1/2}$ in (6) is
$$
 \tfrac32\left[-(C_i'-pC_i)/\rho+bC_i\right].
$$
Its vanishing proves (4) without having assumed a radial derivative at the limb.

## 5. The incompatible inner coefficient

Now use the regularity proved in Section 3. For a profile $w$ smooth near zero, the lower contribution to $F$ has singular terms through order $5/2$
$$
 -C_i w(0)u^{3/2}+C_i(Mw(0)+Nw'(0))u^{5/2},
 \quad M=\tfrac35(\tfrac12+4k/(1-k)^2),\quad N=\tfrac45\rho .
$$
For constants integrate the disk derivative as above. For the linear term the primitive of $x\sqrt{x+d}$ gives a singular contribution $4d^{5/2}/15$ at zero compared with $-2d^{3/2}/3$ for the constant term. Smooth multiplier corrections on the linear term are higher order. Taylor remainders $O(x^2)$ have three bounded integrated derivatives in $u$, using the lower-kernel bounds of Section 4. The same bounds apply with fixed-$u$ parameter derivatives. Thus after one $u$ derivative the discarded parts contribute a constant and a linear term with error $o(u^{3/2})$. This calculation only uses smoothness at the limb.

Put $r_*=r(2k)$ and
$$
 Y=(C_i M)'-p C_i M+(C_iN)'F_1-C_iN h_1 .
$$
In (6) apply $\partial_k|_A=\partial_k|_u+\dot u\,\partial_u$ to the lower pieces, holding $H$ fixed in $\dot V_k H$. After the cancellation of the square-root term the coefficient of $u^{3/2}$ divided by $C_i$ is
$$
 \begin{aligned}
 Z={}&-C_i''/C_i+(p+r_*-c)C_i'/C_i-r_*p\\
 &-\tfrac32 D_* u_1+\frac{5Y}{2\rho C_i}
 +b\big[-\tfrac32-\tfrac52(M+NF_1)\big].
 \end{aligned}
$$
In particular the term $r_*D_*$ comes from subtracting the diagonal contribution of the upper kernel. Omitting that subtraction changes the matching condition. By (3)–(5),
$$
 Z=\frac{2(15k^4-8k^3-24k^2+24k+1)}
          {k(1-k)^2(1+k)^3}>0.
$$
Indeed $24k(1-k)>0$ and $8k^3<1$ on the allowed interval. But (6) and the half-integral test in Section 4 require $Z=0$. This contradicts the assumed sequence and proves the claimed uniform bound.

## Scope and verification

The argument uses the common stellar profile within each system, allows different profiles in the two systems and never aligns their contact times by assumption. It concerns continuous light curves with the stated intensity regularity and no exposure averaging. It gives a uniform order estimate without a numerical value of its constant. The separate symbolic check in `check.py` verifies the rational coefficient identities only. The compactness and regularity arguments are analytic.
