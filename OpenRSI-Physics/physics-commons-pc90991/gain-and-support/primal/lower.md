## A trial profile with an explicit error bound

Use the variational formula (2) in [#9739](https://github.com/OpenRSI-Foundation/physics-commons/issues/9739). Write $g=ih$, $q=e^{-2iu}$, $T(q)=(1-q)/(1+q)$ and $W=T^{-1/2}$ with $W(0)=1$. By the coefficient identities in that paper,
$$
 J=[q^0](gW)-\frac{2}{\sqrt\pi}\int_0^\infty P(h,y)\,dy.
$$
Whenever $J>0$, optimization in $c$ gives the lower bound $3J^2/\pi$. The idea is to use poles on many different scales near both ends of the real diameter. Each pole adds a single vector to the Hankel calculation.

Index from $0$ through $89$. Set $x_i=0.47(i-44.5)$ and use the exact decimal shifts $d_i$ in d90.txt. Set $r_i=\tanh x_i$, $a_i=\tanh(x_i-d_i)$. Use
$$
 g(q)=\prod_i\frac{q-a_i}{q-r_i}\frac{1-r_i q}{1-a_i q}.
$$
This has modulus one on the circle and real coefficients. Put $D_i=\operatorname{sech}x_i$, $s_i=T(r_i)=e^{-2x_i}$. The residue at $r_i$ is $D_i^2\lambda_i$, where
$$
 \lambda_i=\tanh d_i\prod_{j\ne i}
 \frac{\tanh(x_i-x_j+d_j)}{\tanh(x_i-x_j)}>0 .
$$
Indeed, the factor at $i$ contributes $(1-r_i^2)(r_i-a_i)/(1-a_ir_i)$, and each other factor gives the displayed ratio. No $r_i$ is zero. Consequently
$$
 [q^0](gW)=\prod_i a_i/r_i+\sum_i D_i^2\lambda_i e^{x_i}/r_i .
$$
This follows by taking residues of $gW/q$ inside the circle, with radial passage at 1 by the integrable square-root bound.

Let $U_{ji}=D_i r_i^{j-1}$ for $j\ge1$, $C=U^TU$, so $C_{ik}=\operatorname{sech}(x_i-x_k)$. For real $y$ let
$$
 b_i=D_i\lambda_i e^{-s_i y^2},\qquad p_i=r_i\lambda_i e^{-s_i y^2}.
$$
Using the residues of $q^{j-1}g(q)\exp(-y^2 T(q))$ for $B_j$, $j\ge1$, gives $v=Ub$ and $K=U\operatorname{diag}(p)U^T$. The exponential has modulus at most one inside the disk, which justifies the radial limit. The code checks the row sums of $C$ are less than $S=7$, and
$$
 -S r_i\lambda_i<0.45,\qquad S |r_i|\lambda_i <1.1 .
$$
Thus $I+K\ge0.55I$ and $P=v^T(I+K)^{-1}v$ by density. At each sampled $y$ take any real vector $z$, set $e=b-z-\operatorname{diag}(p)Cz$, and evaluate
$$
 0\le P-(Cz)^T(b+e)\le 4S\|e\|_2^2 .
$$
The subtracted expression is the quadratic trial at $Uz$. Its deficit equals $(Ue)^T(I+K)^{-1}Ue$. This certifies the floating-point linear solves regardless of their conditioning.

### Controlling the infinite quadrature

With $y=e^t$, integrate $f(t)=e^tP(h,e^t)$ on the line. For $|\Im t|\le\delta=0.28$ continue by the same resolvent formula using transpose. For $z_0=s_i e^{2\Re t}$ the change in the exponential from the real axis is at most
$2\delta z_0\exp(-z_0\cos(2\delta))\le2\delta/(\mathrm e\cos(2\delta))$
by integration along an arc. Thus the operator perturbation has norm at most $1.1$ times the latter bound, less than $0.55-1/4$. The continued inverse is analytic with norm below 4. Hence
$$
 |f(t)|\le4S e^{\Re t}\sum_i D_i^2\lambda_i^2
 \exp(-2s_i e^{2\Re t}\cos(2\delta)).
$$
Its integral on any horizontal line in the strip is bounded by
$$
 R=\frac{4S\sqrt\pi}{2\sqrt{2\cos(2\delta)}}\sum_i D_i^2\lambda_i^2 e^{x_i}.
$$
The infinite trapezoid of step $H=0.06$ therefore has error at most $2R/(\exp(2\pi\delta/H)-1)$. Indeed periodize $H f$ with period $H$. The bound above gives normal convergence, and shifting each nonzero Fourier coefficient to the appropriate edge bounds it by $R\exp(-2\pi|k|\delta/H)$. The mean is the target integral. Sum the absolutely convergent series at zero.

Keep samples $-480\le k\le420$ and let $l=e^{-480H}$, $u_*=e^{420H}$ and $s_*=s_{89}$. The discarded sums are bounded together by
$$
 4S\sum_i D_i^2\lambda_i^2
 \left(l+\frac{\exp(-2s_*u_*^2)}{4s_*u_*}\right).
$$
Compare with the integrals of the increasing majorant $e^t$ on the left and the decreasing $e^t\exp(-2s_* e^{2t})$ on the right, including the constant factor. For the latter $4s_*u_*^2>1$, and after changing variables the ordinary Gaussian tail estimate applies.

The 144-bit ball calculation in lower.py uses all three allowances before squaring the positive lower bound for $J$. The resulting limit is strictly greater than $1.53543309$. The trial coordinates were selected by numerical optimization. Their optimality is not assumed.
