# A square-root lower count of soft modes without a lattice assumption

**Partial solution of [PC-91118, Issue 9855](https://github.com/OpenRSI-Foundation/physics-commons/issues/9855).** For the square, fixed magnetic potential and natural boundary conditions in the question, every global minimizer satisfies
$$
 \boxed{N_\kappa(u)\ge c\sqrt\kappa}
$$
for all sufficiently large $\kappa$, with the count on the real orthogonal complement of $iu$. More generally, write $\epsilon=\kappa^{-1}$, $L=\log(1/\epsilon)$. For $\epsilon^{1/4}\le R\le R_0$ there are at least $a R^{-2}$ eigenvalues at most $C\epsilon^3/R^4$ on this complement. Thus the ordered eigenvalues with multiplicity satisfy
$$
 \lambda_m\le C' m^2\kappa^{-3}\qquad(1\le m\le a\sqrt\kappa).
$$
All constants, including the fixed radius $R_0>0$, are uniform in the minimizer. The matching upper bound on the count remains open here.

[Zhang and Cui, Sections 7–9](https://github.com/DelicateNorman/vortex-soft-count/blob/3f05f82f7c871f8392b6e9bbd19bbc978034d96b/proof.md) use a local rotation to obtain the count $c\sqrt{\kappa/\log\kappa}$. The shear of that rotation costs a component of the full kinetic energy, including a logarithmic contribution. We add a real phase correction chosen from the current. The two components of a symmetric traceless shear have a useful Fourier identity. Averaging over the centers of rotation makes both components enter with the same weight and cancels the logarithmic cost. A first variation estimate controls the current lost by removing low frequencies. Neither a list of vortex centers nor any local lattice structure is required.

Sections 1–7 prove the count and the radius estimate up to $1/L$. Section 8 extends the radius estimate to $R_0$. This also removes the logarithm from the proposers' fixed-index bound.

## 1. Energy estimates and notation

Put $J(x_1,x_2)=(-x_2,x_1)$, $A(x)=Jx/2$, $D=\epsilon\nabla-iA$, and on $\Omega=(0,1)^2$ write
$$
 W=1-|u|^2,\quad q=|Du|^2,\quad j=\operatorname{Im}(\bar u Du),\qquad
 e=q/2+W^2/4.
$$
The real Hessian is $Q_u(v)=\int_\Omega |Dv|^2-W|v|^2+2(\operatorname{Re}(\bar u v))^2$. It is nonnegative at a global minimum, and its closed form has compact resolvent. Projection to the unit disk gives $|u|\le1$, and $D^*Du=Wu$ gives smoothness in the interior.

We use the two uniform estimates in [Zhang and Cui, Sections 3–6, (6)](https://github.com/DelicateNorman/vortex-soft-count/blob/3f05f82f7c871f8392b6e9bbd19bbc978034d96b/proof.md),
$$
 \int_\Omega e\le C\epsilon L,\qquad
 \int_\Omega W^2\le C\epsilon. \tag{1}
$$
We recall the input to the second estimate, since losing a logarithm here would affect the result. Write $H=\epsilon^{-1}$ and use
$$
 F_l(w;U)=\int_U \tfrac12|(\nabla-iHA)w|^2+(1-|w|^2)^2/(4l^2),
 \qquad L_l=\log(1/(l\sqrt H)).
$$
The lattice trial of the cited Section 4, at spacing $\sqrt{2\pi/H}$ and averaged over translates, gives a field of modulus at most one on any bounded $U$ with $F_l\le |U|(HL_l/2+CH)$ for $l=\epsilon,2\epsilon$. The phase gradient off the lattice is $HA$ plus a periodic field of curl $2\pi\sum_p\delta_p-H$. A cutoff logarithm and the periodic Poisson equation give that field with singular part $J(x-p)/|x-p|^2$ and bounded remainder after rescaling the cell. Cutting the modulus linearly to zero within distance $l$ costs a bounded amount per cell in addition to $\pi L_l$.

For $l=2\epsilon$ apply [Sandier and Serfaty, Theorem 5, parts 1 and 3, and (1.40)–(1.41)](https://arxiv.org/pdf/1011.4617v2#page=19) on a fixed smooth disk $B\supset\overline\Omega$ to the minimum **also over the magnetic potential** with applied field $H$. Here $H/|\log l|\to\infty$ and $Hl^2\to0$. Their bounded-below renormalized term at limiting density one and the two rounded choices $N=O(H)$ give the lower bound
$$
 \min_N\left[\pi N L_l+\tfrac12\|h_{l,N}-H\|_{H^1(B)}^2\right]-CH .
$$
This also bounds the fixed-field minimum from below by taking the potential $HA$ in the larger class. The obstacle constraint gives total variation at most $2\pi N$ for $-\Delta h_{l,N}+h_{l,N}$. Testing with a cutoff from zero to one in a strip of width $H^{-1/2}$ gives
$$
 2\pi N\ge H|B|-C\sqrt H-CH^{1/4}\|h_{l,N}-H\|_{H^1(B)} .
$$
Completing the square gives a lower bound $|B|HL_l/2-CH$ since $\sqrt H L_l^2=o(H)$.

To return to the square, glue an $F_l$ minimizer there to the lattice trial on its exterior in $B$, cutting both to zero at the interface. For $\rho=\sin((\pi/2)\min(1,\operatorname{dist}(\cdot,\partial\Omega)/l))$ the extra kinetic density on the strips is bounded by $|\nabla\rho|^2/(2(1-\rho^2))\le C/l^2$ by Cauchy–Schwarz. The extra potential density has the same bound. This costs $O(H)$, so $\min F_{2\epsilon}(\cdot;\Omega)\ge HL_{2\epsilon}/2-CH$. Comparing $F_\epsilon$ and $F_{2\epsilon}$ at the given minimizer yields $(3/(16\epsilon^2))\int W^2\le CH$, as asserted.

One further consequence of global minimality is needed. If $B_{2s}(y)\Subset\Omega$ and $s=\epsilon^{3/10}$, then
$$
 \int_{B_s(y)}e\le C(\epsilon Ls^2+\epsilon s)\le C\epsilon s . \tag{2}
$$
Indeed, replace $u$ inside $B_s$ by the lattice trial there and use the same sine cutoff on both sides of the circle over width $\epsilon$. In the original energy units the extra cost is bounded by $C\epsilon s$. Outside the circle the original energy is retained up to this error. The comparison with $u$ proves (2). The proof applies also to any fixed multiple of $s$ away from the boundary.

## 2. Kinetic energy carried by the current

For any fixed interior compact set $K\subset\Omega$,
$$
 0\le\int_K(q-|j|^2)\le C_K\epsilon . \tag{3}
$$
Here and below we can enlarge $K$ slightly within the interior. To prove this, the equation and the commutators of the components of $D$ give
$$
 (-\epsilon^2\Delta+2)W=2q+2W^2,\qquad
 -\epsilon^2\Delta q\le Cq.
$$
For the second estimate, apply the squared-norm formula to $D_i u$. Since $[D_j,D_i]$ is an imaginary constant of size at most $\epsilon$, one has
$$
 \sum_j D_j^2D_i u=-W D_i u-\epsilon\,\partial_i W\,u
                     +2\sum_j [D_j,D_i]D_j u .
$$
In $\epsilon^2\Delta q/2$ the term involving $\partial_i W$ gives $+\epsilon^2|\partial_i W|^2/2$ and the squared second derivatives are nonnegative. This proves the inequality.

On balls of radius $\epsilon$ in the interior, the subsolution mean bound and then the equation for $W$ give
$$
 q(x)\le C\epsilon^{-2}\int_{B_{\epsilon/2}(x)}q
 \le C\epsilon^{-2}\int_{B_\epsilon(x)} W .
$$
For the first inequality apply the mean-value inequality to $q(x+\epsilon y)e^{\sqrt C t}$, subharmonic in $(y,t)$. For the second test the $W$ equation with a rescaled smooth cutoff equal to one on the smaller ball, transferring the Laplacian to the cutoff. Squaring and integrating gives $\int_K q^2\le C\int_\Omega W^2$. Testing the $W$ equation against $W$ times a squared interior cutoff and using Cauchy–Schwarz gives $\epsilon^2\int_K|\nabla W|^2\le C_K\epsilon$. Finally use the pointwise identity
$$
 q-|j|^2=Wq+\tfrac14\epsilon^2|\nabla W|^2.
$$
There is no division by $u$, including at its zeros.

## 3. Control of a smoothed current

Fix a real smooth cutoff $\chi$ with compact support in $\Omega$, between zero and one, equal to one on a fixed interior square of positive area. Set $g=\chi j$ extended by zero to the plane. Let $K_s$ denote convolution on the plane with $s^{-2}K_0(\cdot/s)$ for a real, even, nonnegative smooth function $K_0$ supported in the unit disk with integral one. We claim
$$
 \|K_s g\|_2^2\le C\epsilon^{1+1/20} L,\qquad s=\epsilon^{3/10}. \tag{4}
$$

For a smooth compactly supported vector field $Y$ the stationarity identity is
$$
 \int_\Omega j\cdot JY
   =\int_\Omega \left[e\,\operatorname{div}Y
    -\sum_{i,k}\operatorname{Re}(\overline{D_i u}D_k u)\partial_iY_k\right]. \tag{5}
$$
To see this, transport the field by the flow $\Phi_t$ of $Y$ with $u_t(\Phi_t x)=\exp(it A(x)\cdot Y(x)/\epsilon)u(x)$. The first derivative of the pulled-back potential one-form is $d(A\cdot Y)+\iota_Y dA$, with $\iota_Y dA$ the one-form $JY$. The phase cancels the exact term. The Jacobian and the inverse transpose of the spatial derivative give the two stress terms. This proves (5) with the applied potential held fixed.

Choose $JY=\chi K_s K_s g$. By self-adjointness the left side is $\|K_s g\|_2^2$. For the right side, (2) and $|j|^2\le q$ give
$$
 \|\nabla Y\|_\infty\le C s^{-2}\sup_{y\in\operatorname{supp}\chi}
            \|g\|_{L^2(B_{2s}(y))}
 \le C\sqrt\epsilon\,s^{-3/2}=C\epsilon^{1/20}.
$$
Indeed the derivative of the convolved kernel has $L^2$ norm $O(s^{-2})$ and the undifferentiated kernel costs $O(s^{-1})$. Equation (1) now proves (4).

## 4. A rotation with an additional phase

Fix a nonzero smooth radial bump $F$ compactly supported in the unit disk. For a center $z$ and radius $R$, use $f_z(x)=F((x-z)/R)$, $X_z=J\nabla f_z$. With polar coordinates about $z$, define
$$
 \omega_z=f_z'(r)/r,\quad \gamma_z=r\omega_z'(r),\quad
 B_z=\gamma_z e_\theta\otimes e_r,\quad S_z=B_z+B_z^t .
$$
The matrices extend smoothly through the center, since the radial factor $\gamma_z$ vanishes to at least second order. Let $\chi_z=\chi(z)$. For a smooth real correction $h_z$ supported inside this disk use the variation
$$
 v_z=\chi_z X_z\cdot Du+i(\chi_z f_z-h_z)u .
$$
Whenever the disk is interior, the exact identity is
$$
 \epsilon^{-2} Q_u(v_z)=\int_\Omega
 \left[\chi_z^2\gamma_z^2|e_\theta\cdot Du|^2
 -2\chi_z(S_z j)\cdot\nabla h_z+|u|^2|\nabla h_z|^2\right]. \tag{6}
$$

Here is a derivation extending the rotation formula of Zhang and Cui. After a linear gauge change the potential one-form about $z$ is $r^2 d\theta/2$. Take the twist $(r,\theta)\mapsto(r,\theta+t\chi_z\omega_z(r))$ and transport $u$ with the multiplier
$$
 \exp\left(\frac{it}{\epsilon}
      [\chi_z(r^2\omega_z/2-f_z)+h_z]\right).
$$
The negative derivative of the transported field times $\epsilon$ is $v_z$. The pullback of the potential differs from the original by $t\chi_z d(r^2\omega_z/2-f_z)$. Thus the pulled-back kinetic norm in the corresponding polar frames is exactly
$$
 \left|(I-t\chi_z B_z^t)(Du+it u\nabla h_z)\right|.
$$
The Jacobian is one. The potential term in the energy is unchanged. Differentiating the kinetic energy twice gives both cross terms, one with $B_z$ and one with $B_z^t$. Stationarity removes the acceleration of the path, proving (6). Restoring the gauge changes neither the identity nor the norms.

Introduce the symmetric matrices
$$
 E_1=\begin{pmatrix}1&0\\0&-1\end{pmatrix},\qquad
 E_2=\begin{pmatrix}0&1\\1&0\end{pmatrix},\qquad
 S_z=\sum_{a=1}^2 \sigma_{z,a} E_a .
$$
Here $(\sigma_{z,1},\sigma_{z,2})=\gamma_z(-\sin 2\theta,\cos 2\theta)$. Integrals over centers $z$ at each fixed $x$ give
$$
 \begin{aligned}
 \int \gamma_z^2 e_\theta\otimes e_\theta\,dz&=b_R I,\qquad
 \int \sigma_{z,a}\sigma_{z,b}\,dz=b_R\delta_{ab},\\
 b_R&=\tfrac12\int\gamma_z^2\,dz=b_1/R^2,\qquad
 \int |\nabla_x\sigma_{z,a}|^2\,dz\le C b_R/R^2 .
 \end{aligned} \tag{7}
$$
These follow by angular integration and scaling. The constant $b_1$ is positive because a compactly supported radial function with zero shear is zero.

## 5. Choosing the correction

Let $P$ be the orthogonal projection onto gradients on the plane, with Fourier matrix $\xi\otimes\xi/|\xi|^2$ away from zero. Define real scalar functions $\varphi_a$ by
$$
 \widehat{\varphi_a}(\xi)=
   \frac{-i\xi\cdot\widehat{E_a g}(\xi)}{|\xi|^2}
       (1-\widehat K_0(s\xi)),\qquad
 L_a=\nabla\varphi_a=P(I-K_s)E_a g .
$$
The Fourier transform uses $e^{-ix\cdot\xi}$. The bound $|1-\widehat K_0(s\xi)|\le Cs|\xi|$ and Plancherel show
$$
 \sum_a\|\varphi_a\|_2^2\le Cs^2\|g\|_2^2,\qquad
 \sum_a\|L_a\|_2^2\le C\|g\|_2^2 .
$$
The functions are smooth since $g$ is smooth and compactly supported, with the multiplier bounded at low frequencies. The key identity is
$$
 \sum_a\left(2\langle E_a g,L_a\rangle-\|L_a\|_2^2\right)
       =\|g\|_2^2-\|K_s g\|_2^2 . \tag{8}
$$
For a unit vector $\nu$, the vectors $E_1\nu,E_2\nu$ are orthonormal. Thus $\sum_a |P(\xi)E_a w|^2=|w|^2$ even for a complex vector $w$. The multiplier remaining in (8) is $2(1-t)-(1-t)^2=1-t^2$ for the real $t=\widehat K_0(s\xi)$.

Take another smooth cutoff $0\le\zeta\le1$, compactly supported in $\Omega$, equal to one on the support of $\chi$. Put
$$
 h_z(x)=\zeta(z)\sum_a \sigma_{z,a}(x)\varphi_a(x).
$$
The global auxiliary potentials are multiplied by the local shear, so $h_z$ is supported strictly inside the rotation disk. Take $R$ sufficiently small that all disks with $z\in\operatorname{supp}\zeta$ are interior. For all other centers take $v_z=0$.

## 6. Cancellation after integration over centers

We prove
$$
 \int_{\mathbb R^2} Q_u(v_z)\,dz\le C\epsilon^3/R^2 . \tag{9}
$$
In this calculation write $\|\cdot\|_{x,z}$ for the joint $L^2$ norm over positions and centers, extending by zero as needed. Put $H_z=\sum_a\sigma_{z,a} L_a$. By (7) and the bounds in Section 5,
$$
 \|H_z\|_{x,z}\le C\sqrt{b_R}\|g\|_2,\qquad
 \|\nabla h_z-\zeta(z)H_z\|_{x,z}
       \le C\sqrt{b_R}(s/R)\|g\|_2 .
$$
Also $\|\chi_z S_z j\|_{x,z}\le C\sqrt{b_R}\|j\|_2$. In the integrated (6) we may therefore replace $\nabla h_z$ by $\zeta(z)H_z$ with error at most $C b_R(s/R)\int q$ by Cauchy–Schwarz, since $s\le R$. We may bound the positive phase cost by $\int\!\!\int |H_z|^2$ because $|u|,\zeta\le1$. For the cross term $\chi_z\zeta(z)=\chi_z$.

In the two remaining shear terms replace $\chi(z)$ by $\chi(x)$. On their supports the difference is at most $C R$. In the first term the error is at most $C b_R R\int q$. In the cross term the joint norm of $(\chi(z)-\chi(x))S_zj$ is at most $C R\sqrt{b_R}\|j\|_2$, giving the same error bound. Thus (6)–(8) give
$$
 \begin{aligned}
 \epsilon^{-2}\int Q_u(v_z)\,dz
 &\le b_R\left[
 \int \chi^2 q-2\sum_a\langle E_a g,L_a\rangle
             +\sum_a\|L_a\|_2^2
             +C(R+s/R)\int q\right]\\
 &=b_R\left[\int\chi^2(q-|j|^2)+\|K_sg\|_2^2
             +C(R+s/R)\int q\right].
 \end{aligned} \tag{10}
$$
For $\epsilon^{1/4}\le R\le1/L$, one has $RL\le1$ and $(s/R)L\le\epsilon^{1/20}L$. By (1), (3) and (4) the bracket in the last line is $O(\epsilon)$. This proves (9).

## 7. From the average to an eigenvalue count

Restrict centers to the fixed square where $\chi=1$. In this square
$$
 \int \|v_z-i f_z u\|_2^2\,dz
 \le C\int q+C b_R\sum_a\|\varphi_a\|_2^2
 \le C\epsilon L ,
$$
because $\int|X_z(x)|^2dz$ is constant under rescaling. Also $\|f_z\|_2^2=R^2\|F\|_2^2$ and
$$
 \int \left(\int f_z^2 W\,dx\right)dz\le C R^2\sqrt\epsilon
$$
by (1). As $\epsilon L=o(R^2)$ uniformly, all but a set of centers of area $o(1)$ have $\|v_z\|_2\ge c_0R$. Nonnegativity of $Q_u$ is essential now. From (9) and Markov's inequality, a set of area bounded below independently of $\epsilon,R,u$ has both this norm bound and $Q_u(v_z)\le C\epsilon^3/R^2$.

Take a maximal $2R$-separated subset of that set. Its $2R$ disks cover the set, so its cardinality is at least $c_1R^{-2}$. The variations have disjoint supports, and their entire real span satisfies
$$
 Q_u(v)\le C_1\epsilon^3 R^{-4}\|v\|_2^2 .
$$
Orthogonality to $iu$ costs at most one dimension. Since $R\le1/L\to0$, the band estimate in this range follows by the min–max principle. Finally take $R=A_0\epsilon^{1/4}$ with fixed $A_0\ge1$ large enough that $C_1/A_0^4\le1$. This proves the square-root lower count including any additional zero modes.

## 8. A fixed upper radius and fixed-index eigenvalues

At a fixed radius, exchanging $\chi(z)$ with $\chi(x)$ in Section 6 could reintroduce a logarithm. To avoid that exchange, we first control the corrected shear cost of each direction separately with a smooth spatial weight. We use nonnegativity of the Hessian on oscillatory variations. This refinement arose in the independent review of the count.

Choose a small fixed $R_0>0$ and take $\zeta=1$ on the closed $2R_0$-neighborhood of $\operatorname{supp}\chi$, still with compact support in the interior. In (4) and the Fourier construction now use $g=\zeta j$. Let $\eta$ be any translate of $\chi$ by a vector of length at most $R_0$. For a unit vector $\nu$ let $\tau=J\nu$, $U=\tau\otimes\nu+\nu\otimes\tau$. Write $\varphi_U$ for the same linear combination of $\varphi_a$ as $U$ is of $E_a$, and $L_U=\nabla\varphi_U$. We claim the uniform bound
$$
 \left|\mathcal A(\nu,\eta)\right|\le C\epsilon,\qquad
 \mathcal A(\nu,\eta)=
 \int_\Omega\eta^2\big[|\tau\cdot Du|^2-2(Uj)\cdot L_U+|L_U|^2\big].
 \tag{11}
$$

### Lower estimate by oscillatory test functions

For smooth real $f,h$ compactly supported in $\Omega$, set $X=J\nabla f$, $B=\nabla X$ with $B_{ij}=\partial_j X_i$, and $C_X=\nabla((X\cdot\nabla)X)$. Put $G=Du$. The flow $\Phi_t$ of $X$ preserves area and pulls the magnetic one-form back to
$$
 \Phi_t^*A=A+dS_t,\qquad S_t=\int_0^t(A\cdot X-f)\circ\Phi_r\,dr ,
$$
since $JX=-\nabla f$. Transport $u$ by $u_t(\Phi_t x)=e^{i(S_t(x)+t h(x))/\epsilon}u(x)$. Its derivative at fixed spatial coordinates, multiplied by $-\epsilon$, is $v=X\cdot G+i(f-h)u$. Up to the unit phase the kinetic vector at $\Phi_t x$ is
$$
 (D\Phi_t)^{-t}(G+it u\nabla h),\qquad
 (D\Phi_t)^{-t}=I-tB^t+t^2(B^2-C_X/2)^t+O(t^3)
$$
where the superscript denotes inverse transpose and $D\Phi_t$ is the ordinary Jacobian. As in (6), stationarity removes the path acceleration. Thus
$$
 \epsilon^{-2}Q_u(v)=\int_\Omega\left[
 |B^t G|^2+\operatorname{Re}\big(\bar G\cdot(2B^2-C_X)^tG\big)
 -2((B+B^t)j)\cdot\nabla h+|u|^2|\nabla h|^2\right].
 \tag{12}
$$

Set $T=s^{-1/2}$ and for $\rho=\cos,\sin$ use
$$
 a_\rho(x)=\eta(x)\rho(T\nu\cdot x),\qquad
 f_\rho=T^{-2}a_\rho,\qquad h_\rho=-a_\rho\varphi_U .
$$
Then $B_\rho=-a_\rho\,\tau\otimes\nu+O(T^{-1})$, so $B_\rho^2=O(T^{-1})$ since $\tau\perp\nu$. To handle the second flow derivative, use $\operatorname{div}X_\rho=0$ and the exact identity
$$
 \sum_\rho X_\rho\otimes X_\rho
 =T^{-2}\eta^2\tau\otimes\tau+T^{-4}J\nabla\eta\otimes J\nabla\eta .
$$
Indeed the mixed term vanishes by $\sum_\rho\rho\rho'=0$. Taking a divergence and then a gradient gives $\sum_\rho C_{X_\rho}=O(T^{-2})$. Also $\|\nabla h_\rho+a_\rho L_U\|_2\le CTs\|g\|_2$ by Section 5. In (12) use $|u|^2\le1$, insert these approximations, and sum the two nonnegative forms. Cauchy–Schwarz, (1), and $\sum_\rho a_\rho^2=\eta^2$ give
$$
 0\le\sum_\rho\epsilon^{-2}Q_u(v_\rho)
 \le \mathcal A(\nu,\eta)+C(T^{-1}+Ts)\epsilon L .
$$
This proves $\mathcal A(\nu,\eta)\ge-C\epsilon$.

### Upper estimate by summing four directions

Keep $\eta$ fixed and rotate $\nu$ successively through angles $k\pi/4$, $0\le k\le3$. The resulting four vectors $\tau_k$ satisfy $\sum_k\tau_k\otimes\tau_k=2I$. The coefficient vectors of $U_k$ in the basis $E_1,E_2$ rotate by twice these angles by (7), so their outer products also sum to $2I$. Thus
$$
 \tfrac12\sum_k\mathcal A(\nu_k,\eta)
 =\int\eta^2q-2\sum_a\langle E_a(\eta g),\eta L_a\rangle
                      +\sum_a\|\eta L_a\|_2^2 .
$$

Write $M_s=P(I-K_s)$. Its multiplier is globally Lipschitz with constant $Cs$, defining it to be zero at frequency zero. In fact $|\nabla_\xi P|\le C/|\xi|$ and $|1-\widehat K_0(s\xi)|\le Cs|\xi|$, while the derivative of $\widehat K_0(s\xi)$ is bounded by $Cs$. Fourier convolution and Young's inequality imply
$$
 \|[\eta,M_s]\|_{2\to2}+\|[\eta,K_s]\|_{2\to2}
 \le Cs\int |\xi|\,|\widehat\eta(\xi)|\,d\xi\le C' s .
$$
Consequently $\eta L_a$ may be replaced by $M_s E_a(\eta g)$ at cost $O(s\epsilon L)$ in the preceding sum. By (8) its right side becomes
$$
 \int\eta^2(q-|j|^2)+\|K_s(\eta g)\|_2^2+O(s\epsilon L)=O(\epsilon)
$$
using (3), (4), the commutator estimate and $\eta g=\eta j$. The lower bound on each of the other three directions now proves (11).

### Applying the estimate at a fixed radius

In the rotation (6) take $h_z=\chi(z)\sum_a\sigma_{z,a}\varphi_a$. By the same joint norm estimate as in Section 6, discarding the derivatives on $\sigma_{z,a}$ in $\nabla h_z$ costs at most $C b_R(s/R)\epsilon L$ in the integrated scaled form. Bound $|u|^2$ by one in the positive term. At each $x$ change variables in the center integral to $x-z=r\nu$, where $\nu=(\cos\theta,\sin\theta)$. Writing $\gamma_R(r)$ for the common radial shear, the result is
$$
 \epsilon^{-2}\int Q_u(v_z)\,dz
 \le\int_0^R\int_0^{2\pi}\gamma_R(r)^2\,
    \mathcal A(\nu,\chi(\cdot-r\nu))\, r\,d\theta\,dr
       + C b_R(s/R)\epsilon L .
$$
The integral is at most $2 C b_R\epsilon$ by (11), so (9) holds up to $R_0$. Section 7 applies unchanged to the norms and packing. After obtaining the packing constant, decrease $R_0$ if necessary so that subtracting one dimension still leaves at least $a R^{-2}$ dimensions for a fixed $a>0$. For $1\le m\le a\sqrt\kappa$ take $R=\min(R_0,\sqrt{a/m})$. This proves the eigenvalue bound in the introduction.

The argument supplies trial directions. It does not bound the dimension of other low-energy subspaces, including ones concentrated near cores or the boundary. In particular it does not establish the upper half of the proposed two-sided estimate.
