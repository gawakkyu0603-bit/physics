# A deterministic $C^{3,1/2}$ neighborhood for the outer billiard multiplier problem

**Theorem.** Every ellipse has a neighborhood in the $C^{3,1/2}$ norm of the support function in which each nonellipse has a periodic orbit of its outer billiard with no multiplier $+1$ at its least period. We use the usual Hölder norm, including the full $1/2$-Hölder seminorm of the third derivative.

This is a partial result for [PC-91645](https://github.com/OpenRSI-Foundation/physics-commons/issues/15976), [Baracco et al., Conjecture 5.14](https://arxiv.org/abs/2612.25586). The accepted [gitchw submission #16177](https://github.com/OpenRSI-Foundation/physics-commons/issues/16177), henceforth [G, fixed version](https://github.com/gitchw/physics-commons-contributions/blob/794b5ead567bbb8de063417474c24adc87ad6d8a/pc91645/proof.md), proves a pair of orbits in a $C^5$ neighborhood and in additional quantified ranges allowing rough errors. We use its choice of winding numbers, uniform transverse inversion and multiplier test. For the tangent-polygon reduction see also [Bo Chen, #8856](https://github.com/OpenRSI-Foundation/physics-commons/issues/8856). The gains here come from changing the angular coordinate using the width, cancelling a term odd under the half-turn, and testing simultaneous degeneracy at two critical points. We only need one of the two orbits to be nondegenerate. General $C^2$ tables remain outside the theorem.

## 1. Coordinates and scale

Orientation-preserving affine changes conjugate the billiard maps. First map the given ellipse to the unit disk. In what follows $h$ is a support function close to $1$. In terms of its half-width $b(a)=(h(a)+h(a+\pi))/2$ define the change of angle
$$
 c=\frac1{2\pi}\int_0^{2\pi} b(a)^{-2}\,da,\qquad
 t=B(a)=\frac1c\int_0^a b(v)^{-2}\,dv,\qquad a=A(t)=B^{-1}(t).
$$
Both changes commute with translation by $\pi$. Write
$$
 H(t)=h(A(t))=1+f(t),\qquad
 w(t)=\tfrac12(H(t)+H(t+\pi)),\qquad o(t)=H(t)-w(t).
$$
Then $A'=cw^2$, $w$ has period $\pi$, and $o$ changes sign after a half-turn.

We may remove the five real Fourier coefficients of $f$ at $|j|\le2$ by a further affine transformation. Indeed for $n(a)=(\cos a,\sin a)$ a symmetric linear perturbation $I+S$ and translation $v$ transform the support to
$$
 |(I+S)n(a)|\,h(\arg((I+S)n(a)))+v\cdot n(a).
$$
Recompute $B$ for the transformed support. The low coefficients of $H-1$ are continuously differentiable functions of the parameters and the support near the disk, as is seen by changing variables back to $a$ in their integrals. The map into continuous functions before integration only requires one derivative of $h$. At the disk the variation of $A$ contributes zero, leaving $n\cdot Sn+v\cdot n$, an isomorphism onto the five modes. The implicit function theorem applies. The resulting $\delta=\|f\|_{C^{3,1/2}}$ tends to zero with the original distance to the disk. Indeed the smooth affine factors and the reparametrizations have uniformly bounded $C^{3,1/2}$ norms on one turn, with the affine factors tending to the identity smoothly. Apply the chain and product rules to the small difference from the constant support. No continuity of translations in the top Hölder seminorm is needed. The curvature radius stays positive.

For a nonellipse the resulting $f$ is nonzero. Use normalized Fourier coefficients and set
$$
 M=\sup_{j\ge3} j^{7/2}|\widehat f(j)|,\qquad
 0<M\le C\delta,\qquad \|f\|_{C^{2,1/2}}\le CM .                   \tag{1}
$$
The first bound follows by differencing $f'''$ with step $\pi/j$. For the second, sum the Fourier series of $f''$, using
$\sum_{j\ge3} j^{-3/2}\min(2,j|u|)\le C|u|^{1/2}$
for its modulus of continuity. We will choose a period $q$ with $q^{7/2}|\widehat f(q)|$ arbitrarily close to $M$. Attainment of the supremum is unnecessary.

## 2. The reparametrized edge

For each $q\ge3$ take the winding $p$ from G §2, namely $(q-1)/2$ for odd $q$, $q/2-1$ for $4\mid q$, and $q/2-2$ otherwise. Then $(p,q)=1$ and
$$
 \alpha=2\pi p/q=\pi-\lambda/q,\qquad
 \lambda\in\{\pi,2\pi,4\pi\},\qquad \alpha\ge\pi/3.
$$
Write $z_i=t+i\alpha+u_i$ with periodic $u$ of mean zero, $(Du)_i=q(u_{i+1}-u_i)$, $s_i=\lambda-(Du)_i$. The actual normals are $a_i=A(z_i)$. For $|s-\lambda|\le1/2$ put
$$
 R(z,s)=\int_0^1 w(z-rs/q)^2\,dr,\quad
 U=\tfrac12(H(z)+H(z+\pi-s/q)),\quad V=\tfrac12(H(z)-H(z+\pi-s/q)).
$$
The physical gap from $A(z)$ to $A(z+\pi-s/q)$ is $\pi-csR/q$ and belongs to $(0,\pi)$ when $\delta$ is small. The signed area action divided by $q^2$ from G §1 is therefore
$$
 F(t,u)=\operatorname{avg}_i E(z_i,s_i),\qquad
 E(z,s)=\frac1q\cot\left(\frac{csR}{2q}\right)U^2
          -\frac1q\tan\left(\frac{csR}{2q}\right)V^2 .          \tag{2}
$$
Here and throughout, the average is normalized. Define
$$
 e_q(s)=q^{-1}\cot(s/(2q)),\quad
 B_q(z,s)=E(z,s)-e_q(s)-\frac{2(c^{-1}-1)}s .
$$
All estimates below have constants independent of $q$. On the stated intervals, $e_q$ and its derivatives up to order five are uniformly bounded, as are $1/e_q$ and $1/e_q''$. This follows from the limit $2/s$ for each fixed $\lambda$ and strict positivity in the finitely many remaining cases.

The key estimates, with norms in both edge variables, are
$$
 \begin{aligned}
 \left\|B_q-\frac{2o'}{cq w}\right\|_{C^1}&\le CM q^{-3/2},\\
 \|B_q\|_{C^2}&\le C\min(M q^{-1/2},\,\delta q^{-1}),\\
 \|B_q\|_{C^3}&\le C\delta .
 \end{aligned}                                                    \tag{3}
$$
For details, $c^{-1}=\operatorname{avg}_{t}w^2$ on the circle, so $|c-1|\le CM$. Write $e_q(x)=2/x+q^{-2}l_q(x)$ and $q^{-1}\tan(x/(2q))=q^{-2}j_q(x)$. The regular functions $l_q,j_q$ have uniformly bounded derivatives through order four on the slightly enlarged intervals needed for $x=csR$, by removal of the singularities at $1/q=0$. Thus
$$
 B_q=\frac{2}{cs}\left(\frac{U^2}{R}-1\right)
       +q^{-2}\left[l_q(csR)U^2-l_q(s)-j_q(csR)V^2\right].
$$
The bracket is $O(M)$ through order two and $O(\delta)$ through order three. For the first term $U-w$ and $R-w^2$ have $C^2$ norms bounded by $C\min(Mq^{-1/2},\delta/q)$, by (1) and the displacement $O(1/q)$. Each $s$ derivative of a shifted argument contributes $O(1/q)$. The third derivatives of the differences are $O(\delta)$. Finally Taylor expansion in the shift gives
$$
 U=w-\frac{s}{2q}(w'-o')+O_{C^1}(Mq^{-3/2}),\qquad
 R=w^2-\frac{s}{q}ww'+O_{C^1}(Mq^{-3/2}).
$$
For the $z$ derivative the remainder uses the half-Hölder bound on $f''$, and the $s$ derivative has error $O(Mq^{-2})$. Taking the quotient proves (3). In particular the first correction is independent of $s$ and changes sign under $z\mapsto z+\pi$.

## 3. The transverse correction

On mean-zero arrays use $\|v\|_*=\|Dv\|_\infty$ and on functionals use the supremum over $\operatorname{avg}|Dv|\le1$. In particular $\|v\|_\infty\le\operatorname{avg}|Dv|$. As in G §2,
$$
 J(v,y)=e_q''(\lambda)\operatorname{avg}(Dv)(Dy)
$$
has uniformly bounded inverse between these norms, since $Dy$ ranges over mean-zero arrays and one can test the difference of the largest and smallest entries of $Dv$. On $\|Du\|_\infty\le\rho$ the difference $F_{uu}-J$ has operator norm $O(\rho+\delta)$ by (2)–(3), using the variations $(v_i,-Dv_i)$. More precisely its bilinear form is bounded by
$$
 C(\rho+\delta)\operatorname{avg}_i
 (|v_i|+|Dv_i|)(|y_i|+|Dy_i|).
$$
For small fixed $\rho$ and then small $\delta$, the equation $F_u=0$ has a unique small solution $u(t)$ by contraction of $u\mapsto u-J^{-1}F_u$, since $F_u(t,0)=O(\delta)$. It is $C^1$ by implicit differentiation and $F_{uu}$ is positive definite there. Define $W(t)=F(t,u(t))$. Uniqueness and cyclic permutation give period $2\pi/q$ for $W$, by coprimality.

We claim the sharper bounds
$$
 \|Du\|_\infty\le CM q^{-3/2},\qquad
 \|Du'\|_\infty\le C\min(Mq^{-1/2},\delta/q).                   \tag{4}
$$
The terms depending on $s$ alone make no contribution to $F_u(t,0)$, since $\sum_i Dv_i=0$. By (3) the remaining leading term acting on $v$ is
$2\operatorname{avg} b_i v_i/(cq)$ with $b_i=(o'/w)'(t+i\alpha)$. This function of angle is antiperiodic under a half-turn and its $C^{0,1/2}$ norm is at most $CM$. Thus $|b_i+b_{i+1}|\le CM q^{-1/2}$. Twice the average of $b_i v_i$ equals the average of
$(b_i+b_{i+1})v_i+b_{i+1}(v_{i+1}-v_i)$.
The absolute value is at most $CM q^{-1/2}\operatorname{avg}|Dv|$. Including the remainder in (3) gives the first bound of (4) by contraction. For the second, $F_{ut}$ only sees derivatives of $B_q$. Apply (3) and uniform inversion to $F_{uu}u'=-F_{ut}$.

The identity $W''=F_{tt}(t,u)+F_{tu}(t,u)[u']$ now gives
$$
 \|W''-F_{tt}(\,\cdot\,,0)\|_\infty\le C\delta M q^{-3/2}.       \tag{5}
$$
For the first term use the $C^3$ estimate and the first bound of (4). For the second use $\min(Mq^{-1/2},\delta/q)^2\le M\delta q^{-3/2}$.

## 4. The uncorrected grid

Let $P_q f(t)=\operatorname{avg}_i f(t+i\alpha)$. Then
$$
 \|F(\,\cdot\,,0)-e_q(\lambda)-2e_q(\lambda)P_q f\|_{C^{3,1/2}}
 \le C\delta M .                                                \tag{6}
$$
Indeed put $d_i=cR(t+i\alpha,\lambda)-1$. Their sum vanishes identically because the physical gaps sum to $2\pi p$. The linear terms of the edge are
$$
 e_q(\lambda)\,[f(t+i\alpha)+f(t+(i+1)\alpha)]
                  +\lambda e_q'(\lambda)d_i .
$$
The errors are products of at least two small factors among $d_i$ and the endpoint deviations, times smooth coefficients uniformly bounded in $C^{3,1/2}$. This follows by Taylor expansion of the two scalar trigonometric coefficients around $\lambda$. Each small factor is $O(M)$ in $C^{2,1/2}$ and $O(\delta)$ in $C^{3,1/2}$. Leibniz' rule and the Hölder product inequality give $O(M\delta)$ for each product, since at most one factor receives three derivatives. This proves (6).

The expression in (6) has period $2\pi/q$. Its third derivative has mean zero and half-Hölder seminorm $O(\delta M)$, hence supremum $O(\delta M q^{-1/2})$. Integrating on one period and using (5) gives
$$
 \|(W-2e_q(\lambda)P_q f)^{(j)}\|_\infty
 \le C\delta M q^{j-7/2},\qquad j=1,2 .                         \tag{7}
$$
The first derivative bound uses periodicity once more.

## 5. Two zero tests

Choose $q$ so that $D_0=M/(q^{7/2}|\widehat f(q)|)\le1.001$. Put $\theta=qt+\arg\widehat f(q)$. By (7), after making the initial neighborhood small enough,
$$
 V_0(\theta)=\frac{W'(t)}{4e_q(\lambda)q|\widehat f(q)|}
     =-\sin\theta+\sum_{k\ge2} V_k(\theta)+\epsilon(\theta),
 \quad \|\epsilon\|_{C^1}\le10^{-4},
$$
where $V_k$ is a real sinusoid at frequency $k$ of amplitude at most $D_0 k^{-5/2}$. In fact the averaging selects precisely the multiples of $q$. Both the displayed series and its first derivative converge absolutely.

There is a zero in each of $[-.36,.36]$ and $[\pi-.36,\pi+.36]$, since $\sum_{k\ge2} k^{-5/2}<.343$ and $\sin(.36)>.352$. Choose one zero in each. Write them as $\ell-d$ and $\ell+\pi+d$, so $|\ell|,|d|\le.36$. Set $a=\pi/2+d$, $b=\ell+\pi/2$ and $\mu=2\tan(2d)$. For a function $V$ define
$$
 \mathcal L V=
 \tfrac12\big(V'(b+a)-V'(b-a)\big)
 +\tfrac\mu2\big(V(b+a)+V(b-a)\big).
$$
If both zeros are degenerate, $\mathcal L V_0=0$. We prove this impossible. The fundamental term gives
$$
 \mathcal L(-\sin)=\cos\ell\,(\cos d+\mu\sin d)>0.
$$
For each $k$ only the cosine part of $V_k(b+\cdot)$ contributes. The second harmonic is killed exactly by the choice of $\mu$. Consequently
$$
 \left|\sum_{k\ge2}\mathcal L V_k\right|
 \le D_0 \sum_{k\ge3} k^{-3/2}
        \left|\sin(ka)-\frac{\mu}{k}\cos(ka)\right| .              \tag{8}
$$

Here are uniform estimates for the sum. Write
$$
 A_*=\sum_{k\ge3} k^{-3/2}<1.26,\quad
 B_*=\sum_{k\ge3,\ k\ {\rm odd}} k^{-3/2}<.69,\quad
 C_*=\sum_{k\ge3} k^{-7/2}<.04.
$$
These bounds and the preceding bound for the exponent $5/2$ follow by summing through $k=7$ and using the midpoint integral bound on each remaining term of a convex power function. For the odd sum take intervals of length two.

For $|d|\le.36$,
$$
 U_*(d)=\sum_{k\ge3}(-1)^{k+1}k^{-3/2}\cos(2kd)
       \le U_*(0)=2B_*-A_*<.2 .                                 \tag{9}
$$
Indeed $k^{-3/2}$ is a positive mixture of $r^{k-3}$ on $0<r<1$ via the density $r^2\sqrt{-\ln r}/\Gamma(3/2)$. Absolute summability permits the exchange. With $x=2d$ the geometric sum of the integrand is
$$
 \frac{\cos(3x)+r\cos(2x)}{1+2r\cos x+r^2}\le \frac1{1+r}.
$$
Both cosines in the numerator are at most $\cos x$ here, and $(1+r)^2\cos x\le1+2r\cos x+r^2$. The last strict bound in (9) follows from the alternating series test.

Since $a=\pi/2+d$, the sum of $k^{-3/2}\sin^2(ka)$ over $k\ge3$ is $(A_*+U_*(d))/2\le B_*$. The cross term in the sum of weighted squares in (8) is
$$
 -\mu\sum_{k\ge3}k^{-5/2}\sin(2ka)
   =2\mu\int_0^d U_*(v)\,dv\le .4|\mu d|.
$$
The inequality uses the agreement of the signs of $\mu,d$. We have $4|d|\le|\mu|\le6|d|$ by elementary tangent bounds. Cauchy–Schwarz therefore gives
$$
 \left(\sum_{k\ge3} k^{-3/2}
        \left|\sin(ka)-\frac{\mu}{k}\cos(ka)\right|\right)^2
 \le A_* (B_*+.4|\mu d|+C_*\mu^2)
 < .8694+4.8384d^2 .
$$
By contrast $\sin |d|\ge.97|d|$ and $\cos d\ge 1-d^2/2$, so
$$
 \big(\mathcal L(-\sin)\big)^2
 \ge (1-.36^2/2)^2(1+3.38d^2)^2
 > .874+5.90d^2.
$$
After multiplication by $D_0^2$ the upper bound still falls short of the latter lower bound by more than $.0028$. The sum of the two compared amplitudes using these bounds is less than $3$, so the amplitude margin exceeds $.0028/3$. This exceeds $|\mathcal L\epsilon|\le(1+6\cdot .36)10^{-4}$. Thus $\mathcal L V_0\ne0$. At least one chosen zero has nonzero derivative.

## 6. Return map

At the corresponding $t$ we have $W'=0$ and $W''\ne0$. The mean-free and common-shift directions span all angular variations. As $F_{uu}$ is invertible and $W''$ is its Schur complement in the full Hessian, that Hessian is nonsingular. At stationarity the change of angular coordinate is a congruence of Hessians and $q^{-2}$ is an irrelevant nonzero scale. Hence the original tangent-polygon area Hessian is nonsingular.

For clarity, G §1 identifies critical points at gaps in $(0,\pi)$ with the tangent-midpoint orbits. It uses the inverse orientation to the question. Consecutive tangent angles are local coordinates on the exterior vertex, and the mixed second derivative on each edge at an orbit equals $-s_i^*s_{i+1}^*/\sin(a_{i+1}-a_i)$, where $s_i^*>0$ are the tangent half-lengths. Thus the linearized stationarity equations propagate the derivative in these coordinates. A multiplier $+1$ would give a nonzero periodic solution of this recurrence, contradicting nonsingularity. The winding is $p$ and the period $q$ is primitive by coprimality. Passing to the inverse does not change the multiplier test. This proves the theorem.
