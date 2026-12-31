# An obstruction from the ends of the exterior lift

We use the setting of [PC-91642, proposal #15978](https://github.com/OpenRSI-Foundation/physics-commons/issues/15978). The local analytic setup and the Cauchy identities below are from [Cao, #16181, §2](https://github.com/gitchw/physics-commons-contributions/blob/1c6a0e9c23d0b71ccdef2a7217df2c314dc3e7dc/pc91642/proof.md). Work on the compact normalization $X$ of the irreducible complex curve carrying the interface. In coordinates $z=x+iy$, $w=x-iy$ the lifted boundary $L$ is a regular oval, both projections are unramified there and $w=\bar z$ there. The centroid is the origin. For a nondisk the angular-velocity reduction cited there gives $0<\lambda=1-2\Omega<1$.

Let $E$ be the component of $z^{-1}(\widehat{\mathbb C}\setminus\overline D)$ adjacent to $L$. It exists since the local exterior collar is connected. Call a pole $p$ of $z$ eligible if one of the following holds.

1. $w$ also has a pole at $p$.
2. $w(p)=b\ne0$ is finite and $\mu_p+1\le \mu_{\max}(b)$.
3. $w(p)=0$ and $\mu_{\max}(0)\ge1$.

For finite $b$ occurring at a pole of $z$ put
$$
 h_p=-\operatorname{ord}_p z,\qquad e_p=\operatorname{ord}_p(w-b),\qquad
 \mu_p=h_p/e_p,\qquad
 \mu_{\max}(b)=\max_{z(p)=\infty,\ w(p)=b}\mu_p .
$$

**Theorem.** For a rotating nondisk every pole of $z$ in $E$ must be eligible. If the sum of $h_p$ over eligible poles in all of $X$ is at most one, the domain is a disk.

**Proof.** Define, with the boundary oriented positively,
$$
 C(z)=\pi^{-1}\int_D(z-\zeta)^{-1}dA(\zeta),\qquad
 f(z)=(2\pi i)^{-1}\oint_{\partial D}\frac{\bar\zeta}{\zeta-z}d\zeta
 \quad(z\in D),\qquad f^*(w)=\overline{f(\bar w)}.
$$
In the collar the velocity condition and the Cauchy jump give
$$
 f(z)dz+f^*(w)dw=\lambda\,d(zw),\qquad f(z)=w-C(z)
$$
on the distinguished branch on the exterior side. Thus there
$$
 f^*(w)=\lambda z+\big((\lambda-1)w+C(z)\big)\frac{dz}{dw}.
 \tag{E}
$$
The right side is a single-valued meromorphic function throughout $E$. At a pole of $z$, $C(z)=M/z+O(1/z^2)$ where $M=|D|/\pi>0$.

Fix $p\in E$ with $z(p)=\infty$ and $w(p)=b$ finite. Along a path from the exterior collar to a sector approaching $p$, the continued left side is $O(|w-b|^{-\mu_{\max}(b)})$. To justify the bound, choose the path in $E$ avoiding the finitely many exceptional fibers of the $w$ projection before the endpoint. These include branch values and values supporting poles or coincidences of inverse sheets. Its image under $w$ may be chosen to cross the conjugate oval only finitely many times, transversally. Perturb the compact part in local charts and take the last part over a straight ray toward $b$ missing the oval except possibly at $b$. When $b$ belongs to that oval choose a nontangent ray. The conjugate Cauchy integral on the two sides gives a bounded local term even up to the oval. Each crossing adds or subtracts one branch of the inverse coordinate $z_j(w)$ by the Cauchy jump, as in Cao §3. At the last sector we thus have a bounded term plus a finite sum of inverse branches with signs. A branch with pole above $b$ grows like $|w-b|^{-h/e}$ by the local parameter on $X$. This proves the bound for the chosen path without a finite-monodromy assumption on the Cauchy integral.

Write $s=w-b$ on this sector. With $c\ne0$ and $\mu=\mu_p$ one has $z\sim c s^{-\mu}$ and $dz/dw\sim-\mu c s^{-\mu-1}$ by Puiseux expansion. If $b\ne0$, the leading term in (E) is $(1-\lambda)b\mu c\,s^{-\mu-1}$, nonzero and forcing condition 2. If $b=0$ and $\mu_{\max}(0)<1$, then $\mu<1$ and the leading term in (E) is $-M\mu/s$, again impossible.

The projection from $E$ onto the exterior including infinity is proper, since the preimage of a compact set in this target intersects the component in a closed subset of a compact set. Its image is open and closed. Its degree equals the sum of the orders of its poles. The bound of one would imply degree one and hence biholomorphy. The whole preimage in $E$ of a sufficiently thin exterior collar is then the distinguished collar, by uniqueness and compactness of $L$. Thus the boundary of $E$ on $X$ is just $L$. In particular $L$ separates $X$ and $E$ is the side called $K$ in Cao §4. With $n=\deg z$, the other side has $k=n-1$. Cao's extreme-count argument (or his §2 for $n=1$) gives an ellipse including the disk. A noncircular centered ellipse has the parametrization $z=A(t+Q/t)$, $w=A(1/t+Qt)$ up to opposite rotations, with $0<Q<1$. Its poles over $z=\infty$ are both shared and simple, contradicting the assumed bound. This proves the theorem.


**Corollary 1.** Suppose the pole sets of $z$ and $w$ are disjoint. If the spread of $\mu_p$ at each nonzero finite $w$-value of a $z$-pole is less than one, and the total $z$-pole order above $w=0$ is at most one, any rotating patch is a disk. This includes the case of simple $z$-poles with pairwise distinct $w$-values.

**Corollary 2.** Every rotating smooth Jordan component of a polynomial lemniscate $|P(z)|=r$ with $P$ nonconstant and $r>0$ must be a circle. It suffices that the boundary be contained in the level set. No connectedness of the remaining level set is assumed.

After translating the polynomial to center the patch we have $P(z)P^*(w)=r^2$ on the normalization. At each pole of $z$ of order $h$, $w$ approaches a finite root $b$ of $P^*$ of multiplicity $l_b$. Equating orders gives $h\deg P=l_b e$. Every $\mu$ above that value equals $l_b/\deg P$. No nonzero $b$ is eligible. Unless $P$ is a constant times $z^{\deg P}$, any root at zero has ratio strictly less than one as well. Thus there are no eligible poles at all, which is impossible. The monomial gives a circle.

**Examples outside high transitivity.** For $d\ge3$ and real $0<a<1$, $|z^d-a|=1$ is a smooth centered Jordan oval by the positive polar solution
$$
 \rho^d=a\cos(d\theta)+\sqrt{1-a^2\sin^2(d\theta)}.
$$
The complex equation is $w^d=a+1/(z^d-a)$. Each simple pole inside gives a full $d$-cycle, and all continuations act by multiplying $w$ by $d$-th roots of unity. The cover is connected with cyclic monodromy, with trivial point stabilizer. Simple zeros in the exterior ($|z^d-a|=1/a>1$) and simple poles in the interior imply that the preimages of each open side are connected. The lifted boundary has $d$ disjoint components since the distinguished branch closes and the action is regular. The other components connect the interior and exterior lifts even after removing $L$, hence $L$ is nonseparating. Thus Cao's nonseparating double transitivity hypothesis does not apply.
