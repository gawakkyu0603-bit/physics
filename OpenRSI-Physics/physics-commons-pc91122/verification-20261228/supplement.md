# The two-contact obstruction for a Lipschitz stellar profile

**Yohtaro Soga · Independent researcher · PC-91122**

This note responds to the [verification request on #10519](https://github.com/OpenRSI-Foundation/physics-commons/issues/10519#issuecomment-8128499807). It isolates the compactness, endpoint and half-integral steps of the [submitted result](https://github.com/OpenRSI-Foundation/physics-commons/issues/10519). The model, preliminary stability bounds and matching examples are from [#9666](https://github.com/OpenRSI-Foundation/physics-commons/issues/9666) and [Zhang and Cui's fixed note](https://github.com/DelicateNorman/transit-radius-gap/blob/0aa90675bddf3d53beee9211138f6ef6bcb91a8f/proof.tex). We retain their normalization. The only conclusion needed is
$$
 h=\max_j|\widetilde k_j-k_j|=O(\epsilon^{3/4}+\epsilon/g),\qquad
 \epsilon^{3/5}\le g\le1/32 .
$$
The proof uses one common profile per two-planet system. The profiles of the two systems need not agree.

## 1. A compactness argument that avoids pointwise timing derivatives

Use pp. 3–7 of the fixed note. Write $\tau=\epsilon^{3/4}$, $s=k_2-k_1\in[g,2g]$, $d_j=\widetilde k_j-k_j$, and $v_j=(d_j,\alpha_j,\beta_j)$, with $\widetilde y=(1+\beta_j)y+\alpha_j$ for $y=(1-t^2/T^2)/(1-q^2)$. The preliminary bounds are $h\le C\epsilon^{1/4}$, $h\le C\tau/g$, and $|\alpha_j|+|\beta_j|\le C\tau$. Suppose a sequence violates the conclusion by factors tending to infinity. Then $h\to0$, $\tau/h\to0$, $\epsilon/(sh)\to0$, and $s\le 2C\tau/h\to0$. Both untilded radii converge on a subsequence to $k\in[1/10,1/5]$. On $0\le x\le1/2$ the profiles $\tilde f(x)=\widetilde I(\sqrt{x(2-x)})$ have a common modulus $C\sqrt{|x-x'|}$ and bounds $1/2\le\tilde f\le2$. Take a uniform limit $f$, absolutely continuous with $|f'|\le C/\sqrt x$ by the integrated Lipschitz bound. We only need compactness of this one sequence.

Write $F(k,y;f)$ for the blocked flux multiplied by $\pi$ if expressed as fractional light loss. Use $A=1+k-\sqrt{(1+k)^2-4ky}$, $y_k(A)=A(2+2k-A)/(4k)$ and
$$
 V_k f(A)=F(k,y_k(A);f)=\int_0^A\sqrt{A-x}\sqrt{2k-A+x}\,J(k,A,x)f(x)\,dx.
$$
Here $J$ is smooth and positive as in the fixed geometry. On $0\le A\le a<2k$, for all nearby radii, $V_k=R_k B$ where $B$ uses just $\sqrt{A-x}$ and $R_k$ has a positive smooth multiplier and a smooth Volterra kernel. Indeed, after removing the diagonal multiplier, the remaining kernel $\psi$ vanishes as $(A-x)^{3/2}$. Its factor multiplying $Bf(t)$ is $(2/\pi)\int_t^A\psi_{xx}(A,x)(x-t)^{-1/2}dx$, smooth after rescaling. Fubini and the beta integral verify this formula. The inverse of $R_k$ has the same form by the iterated triangular series (the $n$th integral kernel is bounded by $C^n a^{n-1}/(n-1)!$). Differentiating a fixed number of times introduces only polynomial factors in $n$ and a fixed loss of factorial order. All bounds are local in $a$.

For a smooth test $\phi$ supported inside $(0,a)$ define
$$
 W(k,v;f)=R_k^{-1}\{F(k+d,(1+\beta)y_k(A)+\alpha;f)-V_k f(A)\},
 \quad w=\int\phi W .
$$
At the observed arguments $W_j=B(f_{\rm old}-\tilde f)+O_a(\epsilon)$, since $R_{k_j}^{-1}$ is bounded on continuous functions. The unknown right hand function cancels between events.

**Differentiability of the test.** Move the inverse onto $\phi$. The resulting weight is smooth up to zero and vanishes near $a$. In the first term use the perturbed depth $u=A'(A)$ as variable, a smooth increasing change on a slightly extended interval for all small parameters. The unperturbed derivative is one. Extend the transformed weight across zero using the same smooth formulas. With a fixed upper limit beyond its support the integral from zero uses $V_{k+d}f(u)$ and a smooth weight. The only correction, because the flux is zero at negative depths, subtracts the integral from zero to $[A'(0)]_+$. At fixed depth, up to two radius derivatives of the integrand are $O(u^{3/2})$, and a single depth derivative is $O(\sqrt u)$ uniformly for bounded profiles, by integration of the differentiated kernel. Thus the correction, its first derivatives and its second derivatives are bounded by constants times $[A'(0)]_+^{5/2},[A'(0)]_+^{3/2},[A'(0)]_+^{1/2}$ respectively. This gives joint continuity of the needed derivatives even across zero and under uniform profile convergence.

At $v=0$ the three columns before applying $R_k^{-1}$ are $G=\partial_k F|_y$, $E=F_y$ and $T_1=yF_y$, pulled back to $A$. Only $E$ has order $\sqrt A$ at zero. Among $G,T_1$ only $T_1$ has a nonzero square-root cusp at $2k$ by §3 below, and $G$ has nonzero leading outer coefficient. Inverses are consistent on nested intervals. Thus the columns after inversion are independent as distributions on $(0,2k)$. Three tests give an invertible matrix, since otherwise all test vectors would lie in one proper linear subspace. Their supports fit in one strict interval.

For this vector of tests the difference satisfies the **exact** relation
$$
 O(\epsilon)=M_n(v_2-v_1)+s N_n v_2 .
$$
Here $M_n$ averages $w_v$ along the segment at $k_1$ and $N_n$ averages $w_{kv}$ on $[k_1,k_2]\times[0,v_2]$ with normalized segment parameters, using $w(k,0)=0$. Thus $M_n$ has bounded inverse eventually and $N_n$ is bounded. We obtain $v_2-v_1=O(sh)$ and $|d_2|/h\to1$. Extract $(v_2-v_1)/(sd_2)\to(c,a_0,b)$. For each further test the same identity and $v_2/d_2\to(1,0,0)$ give
$$
 \partial_k(R_k^{-1}G)+R_k^{-1}(cG+a_0 E+bT_1)=0.
$$
This estimate avoids dividing a bare quadratic Taylor error by $sh$. At zero the other columns and $\partial_k(R_k^{-1}G)$ are $O(A^{3/2})$, so $a_0=0$.

## 2. The profile equation

Dots now mean radius differentiation at fixed depth $A$ and fixed profile. Let $H=V_k^{-1}G$, $J_1=V_k^{-1}T_1$ on strict triangles. With $z=1+k-A$,
$$
 H=C f'+L f,\quad J_1=D f'+N_1 f,\quad
 C=\frac{A(2-A)}{2kz},\qquad D=\frac{A(2+2k-A)}{2z}.
$$
Indeed $G=\dot V_k f+C\partial_A V_k f$ and $T_1=D\partial_A V_k f$. Subtract $V_k(m f')$ from $m\partial_A V_k f$ by parts. At zero $m=0$, and the singular kernel derivative is multiplied by $m(A)-m(x)$. What remains factors through $B$. The conjugate $B^{-1}PB$ of a smooth multiplier plus smooth Volterra integral again has that form. To verify it, $PB$ has kernel $\sqrt{A-x}$ times a smooth factor. Convolution with $A^{-1/2}$ gives $(A-x)$ times a smooth factor. Apply $(2/\pi)\partial_A^2$ to finish. This also proves injectivity of $B$ and smooth parameter dependence of $L,N_1$. In particular $H=p f(0)+O(\sqrt A)$, where $p=2/(k(1+k))$, by comparison with the leading constant-disk coefficient. These statements are almost everywhere.

Consequently
$$
 \dot H+cH+bJ_1=0,\qquad
 0=\dot G+(c-r)G+bT_1-(\dot V_k-r V_k)H,\quad
 r(A)=1/(2k)-1/(2z).
 \tag{A}
$$
The second equality applies $V_k$ to the first and differentiates $V_kH=G$. Subtracting the identity multiplied by $r$ removes the diagonal of the last kernel, since $r$ is the logarithmic derivative of $2\sqrt{2k(1-A)/z}$.

## 3. The separation of singularities

Normalize $f(0)=1$. Put $t_*=2k$, $d=t_*-A$, $u=1-y$, $\rho=k/(1-k)$, so $d=2\rho u+O(u^2)$ and $\dot u=1/\rho+O(u)$. Split at a fixed $0<a<t_*$, taking $A$ close to $t_*$ from below.

**Interior part, $x\ge a$.** For $G,\dot G,T_1$ at most one depth derivative acts on a square-root integral with smooth factors. Integration by parts moves it to the factor and the Lipschitz density, leaving a smooth endpoint term. The result has bounded first derivative. Moreover the half integral from $a$ of each such expression, including any smooth multiplier, has bounded weak second derivative near $t_*$. For the nonsmooth part the composite kernel is
$$
 \int_x^A (A-v)^{-1/2}(v-x)^{1/2}P(v,x)\,dv
 =(A-x)\int_0^1(1-t)^{-1/2}t^{1/2}P(x+t(A-x),x)\,dt .
$$
Its second derivative as an operator uses a bounded diagonal term and a bounded integral. With a different local lower limit, differences away from $t_*$ are smooth. For $H$ we cannot assume regularity near $t_*$. Instead write the upper $V_kH$ as $G$ minus its lower integral. Both are Lipschitz near $t_*$ by the next paragraph and $H=O(1)$ near zero. Factor the upper $(\dot V_k-r V_k)$ through the upper $V_k$ on $a\le x\le A\le t_*$. The zero diagonal leaves a smooth Volterra integral, hence the upper last term of (A) is locally $W^{2,\infty}$ up to $t_*$. Its half integral has the same property by cutting off to the left and moving two derivatives onto the function.

**Limb part, $x<a$.** Here the kernel is $\sqrt{x+d}$ times a smooth function of $k,u,x$. Up to two derivatives in $k$ at fixed $u$ preserve the bound $C\sqrt{x+u}$ because $\partial_k^j d=O(u)$ for $j\ge1$. Each additional $u$ derivative costs one power of $x+u$. Thus integrated terms without a $u$ derivative are Lipschitz for bounded densities. After one such derivative the contribution of an $O(\sqrt x)$ residual differs from its limiting constant by at most
$$
 C\int_0^u\sqrt{x}\,x^{-1/2}\,dx
 +Cu\int_u^a \sqrt{x}\,x^{-3/2}\,dx=O(u+u|\log u|).
$$
A constant density gives the familiar singular term $-C_i u^{3/2}$ with $C_i=16\rho^2/3$ by the uniform disk formula. This proves the independent cusp assertions in §1 without using (A). For (A) the first noninteger coefficient, at $u^{1/2}$, is $\tfrac32[-(C_i'-pC_i)/\rho+bC_i]$. Interior Lipschitz terms cannot cancel it. Thus $b=4/(k(1+k))$.

**Bootstrap at zero.** The constant term of the first equation (A) gives $p'+cp+3b/2=0$. Substituting the operators in §2 gives
$$
 (\dot C+cC+bD) f'+m f+\int_0^A n(A,x)f(x)\,dx=0
$$
with smooth coefficients, $m(0)=0$ and $\dot C+cC+bD=bA/4+O(A^2)$. Divide by $A$ and rescale $x=At$. The resulting expression for $f'$ is continuous up to zero for continuous $f$. Absolute continuity upgrades the almost everywhere equality to a classical one. Differentiation under this now fixed-interval integral iterates to every order. Only at this point do we use an ordinary limb derivative. This also gives smoothness of $H$ there.

## 4. A direct half-integral obstruction

We give a test requiring no differentiated error expansion at the inner endpoint. If $w$ is an interior contribution from §3, its left half integral $\mathcal A w(A)=\int_{a'}^A w(v)(A-v)^{-1/2}dv$ is locally $W^{2,\infty}$ up to $t_*$ for any nearby fixed $a'<t_*$. Hence its second backward difference at $t_*$ is $O(h^2)$. Suppose after subtraction of an affine function
$$
 w(t_*-d)=d^{3/2}(L+e(d)),\qquad e(d)\to0.
$$
The affine subtraction changes the half integral by a smooth function near $t_*$. Set $D_0=t_*-a'$. For $4h\le d\le D_0$ the difference kernel is
$$
 d^{-1/2}-2(d-h)^{-1/2}+(d-2h)^{-1/2}
 =\int_0^h\!\int_0^h\tfrac34(d-v-w)^{-5/2}\,dv\,dw.
$$
Consequently its product with $d^{3/2}$ lies between $3h^2/(4d)$ and $3h^2/(4d)+C h^3/d^2$. On $[0,4h]$ the three separately integrated terms with the corresponding lower cutoffs $0,h,2h$ cost $O(h^2)$ by rescaling. On $[4h,D_0]$ the $e$ term is $o(h^2\log(1/h))$ by splitting at a fixed small radius and then shrinking that radius. Dividing the second difference by $h^2\log(1/h)$ therefore gives exactly $3L/4$ in the limit. It follows that $L=0$. Since $du/dd$ at zero equals $1/(2\rho)>0$, the exclusion applies equally to the $u^{3/2}$ coefficient after subtracting the affine terms in $u$.

## 5. Application to the verified coefficient

For the smooth limb pieces the expansion of $F$ modulo regular terms is
$$
 -C_i f(0)u^{3/2}+C_i(M f(0)+N f'(0))u^{5/2},\qquad
 M=\tfrac35(1/2+4k/(1-k)^2),\quad N=4\rho/5 .
$$
The coefficient for a linear density follows from the primitive of $x\sqrt{x+d}$, giving $4d^{5/2}/15$ at the lower limit compared with $-2d^{3/2}/3$ for a constant. Multiplier corrections to the linear density are of higher singular order. For the quadratic residual the third $u$ derivative is bounded after integration by $C\int_0^a x^2(x+u)^{-5/2}dx$. The same argument applies after the fixed-$u$ radius derivatives. Hence even after one depth derivative the omitted contribution is affine plus $o(u^{3/2})$.

Use now the algebra of equations (3)–(6) of the original submission, with the derivative at the limb justified above. In particular
$$
 f'(0)=\frac{3(1+5k-5k^2-5k^3)}{2k(1+k)^2}.
$$
The $u^{3/2}$ term in the limb part of (A) has coefficient
$$
 C_i Z=C_i\frac{2(15k^4-8k^3-24k^2+24k+1)}{k(1-k)^2(1+k)^3}>0.
$$
Indeed $1-8k^3>0$ and $24k(1-k)>0$. The interior part must cancel this coefficient by (A), while §4 forbids it. This contradiction proves the uniform estimate. The argument takes the profile limit only on strict subintervals before approaching inner contact. It never requires a uniform bound for the inverse Volterra operator at that contact.
