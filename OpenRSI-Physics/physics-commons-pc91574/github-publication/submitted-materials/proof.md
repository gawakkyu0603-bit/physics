# A sharp limit for moment ambiguity in a short Josephson junction

**Theorem.** In [Physics Commons PC-91574, issue 15731](https://github.com/OpenRSI-Foundation/physics-commons/issues/15731), the liminf and limsup coincide. Their common value is the following computable real number, defined without junctions, moment constraints or a large-degree limit.

For $u>0$ put
$$
 g_u(s)=\sqrt{\frac{u}{u+s^2}}\qquad(s\in\mathbb R).
$$
Let $\mathcal E$ consist of even entire functions, real on the real axis, with
$$
 |F(z)|\le \exp(2|\operatorname{Im} z|)\qquad(z\in\mathbb C).
$$
Define
$$
 V(u)=\min\{v\ge u \mid \exists F\in\mathcal E,\quad
                         g_u\le F\le g_v\text{ on }\mathbb R\}.
$$
Then
$$
 \boxed{\displaystyle
 \lim_{n\to\infty} n^2D_n=C=\frac12\sup_{u>0}\big(V(u)-u\big).}
 \tag{1}
$$
The [certification argument](certification.md) gives terminating upper and lower searches for any prescribed positive rational tolerance. These searches are intended to establish computability. They need not be fast. We also give a direct upper bound
$$
 781/2000<C\le 9/8.
$$
The proposers, Xinglang Zhang and Zhiqing Cui, obtained the lower bound $0.38$ and upper bound $\pi^2/8$ in their [fixed manuscript](https://github.com/DelicateNorman/transmission-moments-critical-current/blob/acdfced418c56d84a3ec32cf8c4f6d3ac065bb60/proof.md). We retain their model and the weighted variable $y=1-T$. Our proof optimizes the competing phase before passing to the scaling limit. Section 5 improves the numerical lower bound by retaining more terms in their construction.

## 1. A two-phase polynomial problem

With $x=\cot^2(\phi/2)>0$, write
$$
 f_x(y)=\frac{1}{\sqrt{1+x}}\sqrt{\frac{x}{x+y}},
 \qquad J(\mu)=\sup_{x>0}\int f_x\,d\mu .
$$
A list has probability measure $\mu=\sum_i T_i\delta_{1-T_i}/S_1$. Equality of the first $n$ power sums implies equality of all polynomial moments through degree $n-1$.

**Exact relaxation.** The same $D_n$ results from taking all probability pairs on $[0,1]$ matching these polynomial moments. To see the converse direction, fix $n$ and one such pair. Approximate each measure by rational finite probabilities on rational points in $[0,1)$, keeping any atom at zero located there. We can obtain convergence of the moments and of the currents uniformly in phase before maximization. Indeed, first isolate the atom at zero, and make the mass in $(0,\eta)$ arbitrarily small. Its current contribution is bounded by that mass. On $[\eta,1]$ the functions are jointly continuous in $y$ and $t=(1+x)^{-1}\in[0,1]$ after assigning the endpoint values. Ordinary discretization and rational approximation there suffice. The weight at zero can also be approximated, since its response is bounded.

The residual moment difference, including the zeroth moment, is rational and tends to zero. Represent it by a signed measure $\lambda$ on $n$ fixed distinct rational points in $(0,1)$ using the invertible Vandermonde matrix. Its total variation tends to zero and its mass is zero. If the difference was first minus second, add $\lambda^-$ to the first and $\lambda^+$ to the second, then divide by the common new mass. This restores exact equality and changes the phase responses uniformly by a quantity tending to zero. For each resulting pair clear all denominators of both sets of weights $w_y/(1-y)$ by a common integer $M$. The multiplicities $Mw_y/(1-y)$ give finite lists with $S_j=M\sum_y w_y(1-y)^{j-1}$, as in the [fixed manuscript, Section 4](https://github.com/DelicateNorman/transmission-moments-critical-current/blob/acdfced418c56d84a3ec32cf8c4f6d3ac065bb60/proof.md). In particular the extra point $y=1$ in the relaxation causes no zero-transmission channel in these lists.

Let $\Pi_{n-1}$ be the real polynomials of degree at most $n-1$. We claim that
$$
 D_n=\sup_{x>0}\ \inf\big\{d \mid \exists z>0,\ p\in\Pi_{n-1},\
                            f_x-d\le p\le f_z \text{ on }[0,1]\big\}.
 \tag{2}
$$
The inner infimum is taken over real $d$. Only the outer supremum is needed.

Here are the details. We can maximize $J(\mu)-J(\nu)$ by symmetry. For fixed $x$ we must maximize over the compact convex set $K$ of matching pairs (weak topology) the infimum over $0<t<1$, $z=(1-t)/t$, of
$$
 L((\mu,\nu),t)=\int f_x\,d\mu-\int f_z\,d\nu .
$$
For fixed $t$ this is continuous affine on $K$. It is convex in $t$, since $f_z(y)$ is the square root of $t(1-t)/(1-(1-y)t)$, a nonnegative concave function with second derivative before taking the square root equal to $-2y/(1-(1-y)t)^3$.

For any $a>\sup_K\inf_t L$, the open sets $\{L(\cdot,t)<a\}$ cover $K$. Choose a finite subcover at $t_1,\ldots,t_k$. The compact convex image $(L(\cdot,t_i))_{i=1}^k$ misses $[a,\infty)^k$. Strict separation gives nonnegative weights summing to one whose weighted average of the coordinates is uniformly below $a$. Convexity in $t$ gives the same bound at the weighted average phase parameter. Thus $\sup_K\inf_t L=\inf_t\sup_K L$, with no assumption about an optimizer at either endpoint.

For fixed $x,z$, $\sup_K L$ is the infimum of $d$ permitting the polynomial in (2). One inequality follows by integrating the sandwich. For the other, take any $d>\sup_K L$ and form the compact convex image of **all** probability pairs by the map sending them to their moment difference vector and the value of $L$. Strictly separate this set from $(0,d)$. In a functional larger at that point the coefficient of the last coordinate is positive, by comparison with any matching pair. After normalization the separation gives a polynomial $p_0\in\Pi_{n-1}$ with
$$
 \max_y(f_x(y)-p_0(y))+\max_y(p_0(y)-f_z(y))<d.
$$
Subtract the second maximum from $p_0$ to get $p$. This proves (2).

## 2. Scaling and approximation facts

On setting $s=n\sqrt y$ and $u=n^2x$ we have $f_x(y)=g_u(s)/\sqrt{1+x}$. Two elementary facts explain the type bound in (1).

1. Suppose $P_n$ are real even polynomials of degree at most $2n-2$, bounded by one on $[-n,n]$. They have a subsequence converging locally uniformly in $\mathbb C$ to a member of $\mathcal E$. Indeed, for $z/n=(w+w^{-1})/2$ and $|w|\ge1$, the maximum principle on the exterior disk applied to $w^{-(2n-2)}P_n(n(w+w^{-1})/2)$ gives $|P_n(z)|\le |w|^{2n-2}$. On compact $z$-sets, $\log|w|=|\operatorname{Im}\arcsin(z/n)|=|\operatorname{Im} z|/n+O(n^{-3})$. This gives local boundedness and the required limiting bound by normal family compactness.
2. Conversely, suppose $F$ is even, entire, real on $\mathbb R$, and $|F(z)|\le e^{\tau|\operatorname{Im} z|}$ for some $\tau<2$. On $[-n,n]$ it has even polynomial approximations of degree at most $2n-2$ with error $O(e^{-cn})$ uniformly over this class, for some $c>0$ depending only on $\tau$. Indeed the Laurent coefficients of $F(n(w+w^{-1})/2)$ at indices $\pm k$ coincide and are bounded by $\exp(\tau n\sinh h-kh)$ for $k\ge0$, from $|w|=e^h$. Odd indices vanish. Truncation at $2n-2$ gives a polynomial through $w^k+w^{-k}=2T_k((w+w^{-1})/2)$. Choose $h>0$ small enough that $\tau\sinh h<2h$ and sum the geometric tail on the unit circle. The same proof works for any degree $\lfloor\gamma n\rfloor$ with $\gamma>\tau$.

We will also use the following growth observation. If $|F(s)|\le1$ on the real line and $|F(z)|\le M(1+|z|)^k e^{\tau|\operatorname{Im}z|}$ on the plane, the factor $M(1+|z|)^k$ can be removed. Apply the maximum principle to $F(z)e^{i\tau z}/(1-i\epsilon z)^{k+1}$ on large upper half disks, first letting the radius and then $1/\epsilon$ tend to infinity. Treat the lower half-plane by reflection.

## 3. An explicit entire sandwich and a uniform tail estimate

For $a>0$ set
$$
 K(z)=\left(\frac{\sin z}{z}\right)^2,\qquad
 H_a(z)=\frac{a^2+z^2 K(z)/K(ia)}{a^2+z^2}.
$$
Fill all removable singularities, including $K(0)=1$. Cancellation at $\pm ia$ makes $H_a$ entire. Average $H_a$ over $a=\sqrt u/\sin\theta$, $0<\theta<\pi/2$, with normalized Lebesgue measure. Write $F_u$ for the resulting function and $\mathbb E$ for this average. For real $s$,
$$
 g_u(s)=\mathbb E\frac{a^2}{a^2+s^2},\qquad
 F_u(s)=g_u(s)+K(s)\,\mathbb E\frac{s^2}{(a^2+s^2)K(ia)} .
 \tag{3}
$$
The first identity follows by the tangent substitution. In particular $g_u\le F_u\le1$. The integral defines an even entire function with growth bounded by $e^{2|\operatorname{Im}z|}$. To see this, outside disks of radius $\min(1,\sqrt u/2)$ about $\pm ia$, use $|z^2+a^2|$ bounded away from zero, $a^2/(z^2+a^2)=1-z^2/(z^2+a^2)$ and $|\sin z|\le e^{|\operatorname{Im}z|}$. This gives a bound $M_u(1+|z|)^2e^{2|\operatorname{Im}z|}$ independent of $a$. The maximum principle on the disks preserves the bound up to a fixed factor. Local uniform domination allows integration and the growth observation in Section 2 applies.

**Uniform tail.** For $\delta>0$,
$$
 u\ge U(\delta):=\max(1,\delta,108/\delta)
 \quad\Longrightarrow\quad V(u)\le u+\delta .
 \tag{4}
$$
Indeed set $b^2=a^2(1+\delta/u)$. The inequality $H_a(s)\le b^2/(b^2+s^2)$ follows if $(b^2+s^2)K(s)\le (b^2-a^2)K(ia)$. The left side is at most $b^2+1\le3a^2$. The right side is at least $\delta a^6/(36u)$ since $\sinh a\ge a^3/6$. Now $a^2\ge u$ suffices under (4). Average to conclude. This also implies existence of some finite feasible $v$ for every $u>0$, by increasing $u$ to the tail if necessary. Compactness of $\mathcal E$ for locally uniform convergence proves attainment of the minimum defining $V$. Clearly $V$ is nondecreasing.

**Explicit global bound.** In fact
$$
 g_u\le F_u\le g_{u+9/4}\quad(u>0).
 \tag{5}
$$
The elementary estimates used below are $K(ia)\ge1+a^2/3$ and $K(s)\le1/(1+s^2/3)$. For the latter, if $s^2\ge3/2$ use $\sin^2s\le1$. Otherwise use $\sin^2s\le s^2-s^4/3+2s^6/45$ from the alternating cosine series and multiply by $1+s^2/3$.

Write $g=g_u(s)$, $h=g_u(\sqrt3)$ and $t=s^2/3$. Equation (3) gives
$$
 F_u(s)\le g+\frac{1}{1+t}\,\mathbb E
             \frac{3s^2}{(a^2+s^2)(a^2+3)}
 =g+\frac{(1-g)(1-h)(g+h+gh)}{(1+t)(g+h)}.
$$
In fact the average is $((1-g)-t(1-h))/(1-t)$ by partial fractions, with continuity at $t=1$. Substitute $p=1/h-1$, $q=1/g-1$, $A=p(p+2)=3/u$, $B=q(q+2)=s^2/u$. The final right side is $N/D$ where
$$
 N=(p+1)(p+q+2)(A+B)+pqA(p+q+3),\qquad
 D=(q+1)(p+1)(p+q+2)(A+B).
$$
The polynomial
$$
 (4+3A)D^2-(4+3A+4B)N^2
$$
has nonnegative coefficients in $p,q$ by expansion, reproducible with [check.py](check.py). Since $g_{u+9/4}^2=(4+3A)/(4+3A+4B)$, this proves (5).

## 4. Proof of the sharp limit

**Lower bound.** Pass to any subsequence with $n^2D_n\to L<\infty$. Fix $u>0$ and take $x=u/n^2$ in (2). Choose $p_n,z_n$ with
$$
 f_x-D_n-n^{-3}\le p_n\le f_{z_n}.
$$
At $y=0$ this forces $z_n=O(n^{-2})$ and $\limsup n^2z_n\le u+2L$. Take a further subsequence with $n^2 z_n\to v$. The polynomials $p_n((s/n)^2)$ are bounded in modulus by one on $[-n,n]$ for large $n$. By Section 2 a subsequential limit $F\in\mathcal E$ exists. Testing the sandwich at $s=1$ forces $v\ge u$ since $w\mapsto\sqrt{w/(1+w)}$ is strictly increasing including at zero. Taking the limit at every fixed real $s$ gives $g_u\le F\le g_v$. Thus $V(u)\le u+2L$. Taking the supremum proves $L\ge C$.

**Upper bound.** For any $\epsilon>0$ we construct, uniformly for all $u>0$, sandwiches $g_u\le F\le g_v$ with
$$
 0\le v-u\le2C+\epsilon,\qquad |F(z)|\le e^{\tau|\operatorname{Im}z|}
 \quad\text{for one fixed }\tau<2.
$$
For $u\ge 4U(\epsilon/4)$ use $F_{u/4}(s/2)$ from (3)–(4). It has exponent at most 1 and permits $v=u+\epsilon$. On the remaining bounded interval use a minimizing function for $V(u)$ evaluated at $rs$, where $0<r<1$ is fixed sufficiently close to one. The bounds become $g_{u/r^2}\le F\le g_{V(u)/r^2}$. The former dominates $g_u$, and $V(u)\le u+2C$ is uniformly bounded on this interval, so $v=V(u)/r^2$ works. Take $\tau=\max(1,2r)$.

Apply Section 2, fact 2, with uniform approximation error $\eta_n=O(e^{-cn})$. The approximating even polynomial on substituting $s=n\sqrt y$ is a polynomial of degree at most $n-1$ in $y$. Subtract $\eta_n$ and divide by $\sqrt{1+z}$ with $z=v/n^2$ to obtain $p\le f_z$. For $x=u/n^2$ we have
$$
 f_x-p\le (1+x)^{-1/2}-(1+z)^{-1/2}+2\eta_n
 \le \frac{2C+\epsilon}{2n^2}+2\eta_n.
$$
The estimate holds for every $x>0$, including arbitrarily small $x$, so (2) proves $\limsup n^2D_n\le C$. This finishes (1). The certificate procedure for the real constant is in [certification.md](certification.md).

## 5. A rational starting lower bound

Use the extrapolation construction of [Zhang and Cui, Sections 4 and 6](https://github.com/DelicateNorman/transmission-moments-critical-current/blob/acdfced418c56d84a3ec32cf8c4f6d3ac065bb60/proof.md) with $A=6/7$, $a=A/n^4$, $b=1-1/n$ and $m=n-1$. The interpolation nodes are
$$
 y_i=a+(b-a)\sin^2(i\pi/(2m)),\qquad 0\le i\le m.
$$
The Lagrange weights $\ell_i$ for evaluation at zero have signs $(-1)^i$. With $W=\sum_{i\ {\rm even}}\ell_i$, use
$$
 \mu=W^{-1}\left(\delta_0+\sum_{i\ {\rm odd}}|\ell_i|\delta_{y_i}\right),
 \qquad \nu=W^{-1}\sum_{i\ {\rm even}}\ell_i\delta_{y_i}.
$$
Interpolation gives the required moments and Section 1 ensures realizability in the supremum.

For clarity the end-node asymptotics used here hold for any fixed $A>0$. With $z_*=(a+b)/(b-a)$ and $z_i=\cos(i\pi/m)$ we have $2W-1=T_m(z_*)$ by interpolating the Chebyshev polynomial. Since $z_*-1\sim2A/n^4$, $T_m(\cosh t)=\cosh(mt)$ gives $n^2(W-1)\to A$. For each fixed $i\ge1$, $n^2 y_i\to\pi^2 i^2/4$ and $n^2|\ell_i|\to8A/(\pi^2i^2)$. Indeed, with $H(z)=(z^2-1)T_m'(z)$ one has $\ell_i=H(z_*)/((z_*-z_i)H'(z_i))$, $H'(z_i)=(-1)^i m^2$ at interior nodes, and $T_m'(z_*)\sim m^2$ by differentiating the hyperbolic identity.

For $\mu$, test $x=t/n^2$ with $t=7/40$ and retain the ballistic atom and the first eight odd nodes. For $\nu$, write its response loss as the loss for $a$ plus the weighted differences between the response at $a$ and those at its other nodes. These differences are nonnegative. At the maximizing $x_n$, bounded scaled loss implies $n^2x_n$ stays in a compact subset of $(0,\infty)$ since the response is at most $[(1+x_n)(1+a/x_n)]^{-1/2}$. Thus along a finite liminf subsequence take $n^2x_n\to r>0$, retaining first finitely many differences and then increasing their number. We obtain
$$
 \limsup n^2(1-J(\mu))\le A+\frac t2-
 \sum_{i=1,3,\ldots,15}\frac{8A}{\pi^2i^2}
              \sqrt{\frac{t}{t+\pi^2i^2/4}}<0.75648,
$$
$$
 \liminf n^2(1-J(\nu))\ge
 \frac{r+A/r}{2}+
 \sum_{j\ge1}\frac{2A}{\pi^2j^2}
 \left(1-\sqrt{\frac{r}{r+\pi^2j^2}}\right)
 \ge \sqrt{A(1-B)}+\frac A3-\frac B2>1.14700,
$$
where $B=2A(1.2021)/(3.14159)^3$. A divergent scaled loss needs no lower estimate. The second inequality uses $\sum j^{-2}=\pi^2/6$, $\sum j^{-3}<1.2021$, $\sqrt r\le(1+r)/2$ and the arithmetic-geometric mean inequality. The [rational checker](check.py) verifies both decimals. Subtraction yields $C>781/2000$.
