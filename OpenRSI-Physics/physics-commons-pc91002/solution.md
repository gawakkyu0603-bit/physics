# Uniform rotation is the unique optimal waveform for a repulsive quadratic trap

**Yohtaro Soga** (Independent researcher)

## Result

For [Physics Commons PC-91002, proposal #8977](https://github.com/OpenRSI-Foundation/physics-commons/issues/8977), the answer is **yes**. For every $0<k<1/4$,
$$
 P(k)=k .
$$
Moreover the only drives attaining this cost are $q(t)=\sqrt{k}\exp(i(\theta\pm t))$ up to equality almost everywhere. The phase and sense of rotation are arbitrary.

Zhang and Cui's [fixed paper](https://github.com/DelicateNorman/rotating-saddle-threshold/blob/054f0e18976f579bed6bcca615f38a10c3eade46/proof.pdf), Sections 1–3, gives the Floquet and product reductions and the rotating upper bound. Their Sections 5–10 establish first-harmonic, local and small-$k$ results. We prove a stronger, parameter-free product estimate that works at every frequency. The special part of its proof is the accounting for separations one and two in a sum of fourth-order products.

## 1. Product estimate

All norms and brackets use the normalized period measure. For any real $\nu$ put $D_\nu=-i\partial_t+\nu$ and $E_\nu(f)=\|D_\nu f\|_2^2+k\|f\|_2^2$. For all complex periodic $H^1$ functions we claim
$$
 \operatorname{Var}(u\overline v)
 \le \big(\|D_\nu u\|_2\|v\|_2+\|u\|_2\|D_\nu v\|_2\big)^2,
 \qquad \operatorname{Var}(f)=\|f\|_2^2-|\langle f\rangle|^2 . \tag{1}
$$
Assume both $L^2$ norms are one by homogeneity, the zero cases being immediate. Let $x_i=|\widehat u_i|$ and $y_i=|\widehat v_i|$. Write $p_i=x_i^2$, $q_i=y_i^2$ for two probability laws on $\mathbb Z$ (the latter symbol is unrelated to the drive). Let $\mu_x,\mu_y$ and $\sigma_x,\sigma_y$ denote the means and standard deviations of $i+\nu$ in these laws. Define, for $h>0$ and signed $l$,
$$
 X_h=\sum_i p_i p_{i+h},\quad Y_h=\sum_i q_i q_{i+h},\quad
 D_l^*=\sum_i p_i q_{i-l},\quad
 C_{h,l}=\sum_i x_i x_{i+h} y_{i-l}y_{i+h-l}.
$$
All indices here are integral. Variance by independent copies gives
$\sum_{h>0}h^2 X_h=\sigma_x^2$, and similarly for $Y$. Also
$$
 \sum_l l^2 D_l^*=\sigma_x^2+\sigma_y^2+(\mu_x-\mu_y)^2.
$$
By Parseval and the triangle inequality,
$$
 \operatorname{Var}(u\overline v)
 \le\sum_{l\ne0}\left(\sum_i x_i y_{i-l}\right)^2
 =\sum_{l\ne0}D_l^*+2\sum_{h>0,\ l\ne0}C_{h,l}. \tag{2}
$$
The Fourier coefficients are absolutely summable by $H^1$, and all the expanded sums are nonnegative. The estimate we need is
$$
 2\sum_{h>0,\ l\ne0}C_{h,l}
 \le\sum_{l\ne0}(l^2-1)D_l^*+2\sigma_x\sigma_y . \tag{3}
$$

## 2. Proof of (3)

The same four factors can be paired in two ways. Applied to $x_i y_{i-l}$ and its translate, or to $x_i x_{i+h}$ and a translate of $y_i y_{i+h}$, Cauchy–Schwarz gives
$$
 C_{h,l}\le D_l^*,\qquad C_{h,l}\le\sqrt{X_hY_h}. \tag{4}
$$
Use the first bound for $1\le h<|l|$. This uses $2(|l|-1)D_l^*$ on the right of (3) and leaves $(|l|-1)^2D_l^*$. Use the second bound for $0<|l|\le h$ with two exceptions, $h=|l|=1$ and $h=|l|=2$. For fixed $h$ the number of signed shifts covered by this second step is
$$
 m_1=0,\qquad m_2=2,\qquad m_h=2h\quad(h\ge3).
$$

### Separation two

For each $l=\pm2$, set $z_i=x_i y_{i-l}$. In each parity class the chain with step two splits into two alternating classes modulo four. Every edge joins the two classes. Let their sums within one chain be $a,b$. The edge sum of products is at most $ab$, and $2ab\le a^2+b^2$. Adding over both chains and expanding the four squares gives
$$
 2C_{2,l}=2\sum_i z_i z_{i+2}
 \le D_l^*+2\sum_{j\ge1}C_{4j,l}
 \le D_l^*+2\sum_{j\ge1}\sqrt{X_{4j}Y_{4j}} . \tag{5}
$$
The first term uses precisely the remaining coefficient for this $l$. The last sum is an extra charge, counted separately even if the same indices appeared in (4).

### Separation one

Set $a_i=x_i x_{i+1}$, $b_i=y_i y_{i+1}$. Write $a_E,a_O$ for the sums on even and odd indices, and likewise for $b$. Then
$$
 C_{1,1}+C_{1,-1}
 =\sum_i a_i(b_{i-1}+b_{i+1})
 \le a_E b_O+a_O b_E
 \le\sqrt{A_x A_y},
$$
where
$$
 a_E^2+a_O^2=X_1+2\sum_{j\ge1}\sum_i a_i a_{i+2j}
 \le X_1+2\sum_{j\ge1}X_{2j}=:A_x ,
$$
and $A_y$ is defined analogously. Indeed the inner sum is the correlation at shift one of $x_i x_{i+2j}$ with itself and is bounded by its squared norm.

### Adding the estimates

The terms remaining after the $D_l^*$ allocations are bounded by
$$
 2\left(\sqrt{A_xA_y}+\sum_{h\ge1}b_h^*\sqrt{X_hY_h}\right),
 \qquad b_h^*=m_h+2\mathbf1_{4\mid h},
$$
where $m_h$ denotes the number of signed shifts in the second step above. The extra two account for the two signs in (5). The total coefficient of $X_h$ in $A_x+\sum b_h^*X_h$ is
$$
 t_h=\mathbf1_{h=1}+2\mathbf1_{2\mid h}+b_h^*.
$$
We have $t_1=1$, $t_2=4$, $t_3=6$, and $t_h\le2h+4<h^2$ for $h\ge4$. Hence Cauchy–Schwarz bounds the last display with square roots by
$$
 2\sqrt{\sum t_h X_h}\sqrt{\sum t_h Y_h}\le 2\sigma_x\sigma_y .
$$
This proves (3).

## 3. Equality and the trap

Put $A=\mu_x^2+\sigma_x^2=\|D_\nu u\|_2^2$ and $B=\mu_y^2+\sigma_y^2=\|D_\nu v\|_2^2$. By (2)–(3) and the scalar product of $(\sigma_x,\mu_x)$ with $(\sigma_y,-\mu_y)$,
$$
 \operatorname{Var}(u\overline v)
 \le A+B+2(\sigma_x\sigma_y-\mu_x\mu_y)
 \le (\sqrt A+\sqrt B)^2 .
$$
This proves (1). Consequently for every $k>0$,
$$
 E_\nu(u)E_\nu(v)-k\operatorname{Var}(u\overline v)
 \ge (\sqrt{AB}-k)^2,\qquad E_\nu(u)=A+k,\quad E_\nu(v)=B+k \tag{6}
$$
under our unit normalization.

For equality in (6) with zero left side we need $AB=k^2>0$. The two vectors in the scalar product above must be positive multiples of each other. Thus either both standard deviations vanish or both are positive. For each $|l|\ge2$, if $D_l^*>0$ the first bound in (4) at $h=1$ is strict, since a nonzero square-summable sequence cannot coincide with its shift by one. Equality therefore requires that every index of the first support be within one of **every** index of the second support.

If both standard deviations are positive, each support has at least two distinct integers. The cross-distance condition forces both supports to be the very same pair of consecutive integers. Then $C_{1,1}+C_{1,-1}=0$ but $A_x A_y>0$, making the bound at separation one strict. This excludes that case.

Thus both functions are single modes. Their indices must differ by exactly one, as equal indices give zero variance. Their shifted frequencies have opposite signs and product $-k$. In the range $0\le\nu\le1/2$ this means indices $0,-1$ in either order and $\nu(1-\nu)=k$.

Finally, a nonzero trajectory bounded in both time directions supplies a unit-modulus Floquet multiplier. In fact the acceleration has uniformly bounded integrals of its modulus on unit intervals for bounded position, so the velocity is bounded as well. Apply the Jordan decomposition to the invertible period map. Complexifying the real coordinates and taking the combinations $X+iY,X-iY$ of a Floquet solution, then removing the Floquet factor, gives periodic functions satisfying
$$
 (D_\nu^2+k)u=qv,\qquad (D_\nu^2+k)v=\overline q u .
$$
Both are nonzero since $D_\nu^2+k$ has trivial kernel, and one can use the conjugate multiplier to take $0\le\nu\le1/2$. The two energy pairings are equal and real. Since the drive has zero mean, centering the product in the pairing gives
$$
 E_\nu(u)E_\nu(v)\le\langle |q|^2\rangle\operatorname{Var}(u\overline v).
$$
Here the energies are the original quadratic forms, before normalization. Their strict positivity and the homogeneous version of (6) imply cost at least $k$. At equality the single-mode conclusion and either differential equation force the asserted pure rotating drive. Conversely let $s=\pm1$, $q(t)=\sqrt{k}\exp(i\theta+ist)$ and $\nu=(1-\sqrt{1-4k})/2$. Then
$$
 z(t)=e^{is\nu t}+\frac{\nu}{\sqrt{k}}e^{i\theta+is(1-\nu)t}
$$
is bounded, nonzero and solves $z''=kz-q\overline z$ directly by $\nu(1-\nu)=k$. This gives the upper bound without any stability requirement on the other modes.
