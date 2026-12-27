# Universal contacts for dimension-optimal thermometers

**Yohtaro Soga** (Independent researcher)

## 1. Partial result

For [PC-91061, proposed by Xinglang Zhang and Zhiqing Cui in #9406](https://github.com/OpenRSI-Foundation/physics-commons/issues/9406), the open question is uniqueness of the limiting empirical distribution of energies scaled by the largest temperature. The heat capacity must stay at least one on the entire temperature window. I use [Zhang and Cui's fixed research note](https://github.com/DelicateNorman/thermometer-energy-distribution/blob/5ab2a5989113762aad63663f0f9c2c2162de8292/proof.tex), denoted ZC. Their §§2–6 identify the possible limits as $\mu/b$ for minimizers in the following problem. Minimize mass $b$ among finite nonnegative measures on $[0,\infty)$ with
$$
 Z(s)=\int e^{-sx}\,d\mu(x),\qquad g(s)=sZ(s),\qquad
 \ell=\log g,\qquad \ell''\ge0\quad(s\ge1),\qquad g(\infty)=1 .
$$
A contact is a point of zero log curvature, equivalently saturation of the heat capacity bound. ZC §6 already proves by dilation that $1$ is a contact. ZC §§7–8 prove discreteness of each minimizing measure away from zero and unboundedness of its contacts. They note that two minimizers have infinitely many common contacts at which their log slopes agree.

**Theorem.** There is a common sequence $1=s_1<s_2<\cdots\to\infty$ of contacts shared by **all** minimizers, with common log slopes and $s_{j+1}/s_j\to1$. At $1$ the contact is simple, and the number
$$
 g(1)\ell'''(1)>0
$$
is the same for every minimizer. The proof uses a common system of positive weights $\lambda_j$ on the stated sequence. Its exact asymptotic density is
$$
 S^{-3}\sum_j\lambda_j\,\delta_{s_j/S}
 \ \longrightarrow\ b u^2\,du
 \qquad\text{vaguely on }(0,\infty).
 \tag{1}
$$
The normalization of the weights is given in §2. This controls the possible limiting distributions but leaves their uniqueness unresolved.

## 2. A common dual certificate

Choose a countable weakly dense family of minimizers and take its mixture with strictly positive weights summing to one. Such a family exists by separability and metrizability for probability measures on a half-line after dividing by $b$. The mixture is a minimizer by the linear tests in ZC §2 and dominated convergence, since each $g$ is nonincreasing with $1\le g(s)\le b$ for $s\ge1$. Temporarily let $\mu,Z,g,\ell$ refer to the mixture. Its support contains the support of every minimizer by weak density. In particular their union is bounded and locally finite away from zero by ZC §§7–8.

Let $T$ be the contact set of this mixture. It is discrete, including at 1, since an identically vanishing curvature would give $g\equiv1$ by its limit, impossible as $g(0+)=0$. Define
$$
 m_s=-Z'(s)/Z(s),\qquad
 K_s(x)=e^{-sx}\big[(x-m_s)^2-s^{-2}\big].
$$
Each contact $s$ gives $\int K_s\,d\mu=0$. For every other minimizer the same integral is nonnegative, since after division by its partition sum it is the log curvature plus the squared difference of tilted means. Hence it vanishes for each member of the mixture and by weak continuity for every minimizer. Thus all have the same $m_s$ on $T$.

Every minimizer obeys $\mu([0,r])\le eb r$ for $0<r\le1$, by evaluating $g(1/r)$. By ZC §3 its rescaled measures $s\mu(dy/s)$ converge vaguely to Lebesgue measure as $s\to\infty$, including at zero. The linear mass bound ensures uniform integrability against polynomials times $e^{-y}$. In particular $s m_s\to1$.

We claim that there is a nonnegative, locally finite measure $\lambda$ on $T$ with
$$
 P(x)=\int K_s(x)\,d\lambda(s)\le 1\quad (x>0),\qquad
 P(x)=1\quad (x>0\text{ in the support of }\mu).
 \tag{2}
$$
Here and below the integral is a sum. Use growing finite sets of positive test points exhausting the positive atoms and a countable dense set. Include a fixed $D$ so large that $K_s(D)>0$ for every $s\ge1$. At each stage adjoin a point $d$ smaller than all selected points, tending to zero with the stages. Consider signed atomic perturbations $\xi$ on this finite set, with negative coefficients allowed only at existing atoms other than $d$. On the one-point compactification of $T$ take responses
$$
 s\longmapsto e^{sd}\int K_s\,d\xi,\qquad
 \infty\longmapsto d^2\xi(\{d\}).
$$
These are continuous. If strictly positive everywhere, then $\mu+\epsilon\xi$ is feasible for all sufficiently small $\epsilon>0$. Indeed, on a fixed compact argument interval the derivative in $\epsilon$ of the log curvature at each original contact is $\int K_s\,d\xi/Z(s)>0$. Continuity gives the result near these contacts, with strict slack elsewhere. For large $s$ the tilted mean of the perturbed measure tends to zero uniformly for bounded small $\epsilon$, by the positive lower bound $Z(s)\ge1/s$ and exponentially small perturbation. With this new mean in place of $m_s$, the perturbation integral is positive uniformly in sign for large $s$ because the coefficient at $d$ is positive and all other exponents are larger. The original measure gives a nonnegative response for any test mean. The limit at infinity is unchanged.

Separate the cone of pairs (negative total perturbation mass, response function) from the open positive cone in $\mathbb R\times C(T\cup\{\infty\})$, as in ZC §§7–8. The separating functional is nonnegative, nonzero, and nonpositive on the perturbation cone. Its scalar coefficient is strictly positive because a unit mass at $d$ plus a sufficiently large mass at $D$ has strictly positive responses. Normalize the scalar to one. By the Riesz representation theorem the other component is a finite positive measure. Restrict it to finite arguments and multiply by $e^{sd}$. The resulting weights give (2) at the selected points other than $d$, with equality at selected positive atoms, by testing both signs there.

These weights admit a diagonally convergent subsequence on $T$, by the bound at $D$. For each selected $x$ use a fixed selected $x'<x$ at all sufficiently late stages. The kernel at $x'$ is eventually positive and bounds a positive constant times $e^{-sx'}$. Its finite initial part has uniformly bounded integrals by the bound at $D$. Thus the tail at $x$ is uniformly negligible. This argument at arbitrarily small selected points also gives absolute locally uniform convergence of the limiting series, including its derivatives, on $\Re x>0$. Density gives (2). In particular $P'=0$ on the positive support.

## 3. A bound on the dual mass at each scale

For $s\in T$ put
$$
 H_s(r)=\int_{[r,\infty)} K_s\,d\mu
       =-\int_{[0,r)} K_s\,d\mu .
$$
Throughout §§3–5, $\mu$ may now denote **any** minimizing measure, with its own $Z,g,\ell$. The shared $m_s$ at contacts is used. For each $r>0$ we have
$$
 \int H_s(r)\,d\lambda(s)=\mu([r,\infty))
 \tag{3}
$$
by (2), using absolute convergence away from zero.

Write $a_s=sm_s$ and $f_s(y)=e^{-y}[(y-a_s)^2-1]$. Then $s^3 H_s(r)$ is the integral of $f_s$ over $[sr,\infty)$ against $s\mu(dy/s)$. Uniformly on compact ranges of $v=sr$, as $s\to\infty$ through contacts,
$$
 s^3 H_s(v/s)\to\int_v^\infty (y^2-2y)e^{-y}\,dy
 = v^2 e^{-v}.
 \tag{4}
$$
Indeed the weak limit on bounded intervals is nonatomic so the distribution functions converge uniformly there, and the polynomial-exponential tails are uniformly small by the linear mass bound. For $sr\ge3$ and $s$ large the kernel on the tail is nonnegative. For $sr\le1$ the negative part of $s^3 H_s(r)$ is bounded by
$$
 C\,sr\,|a_s^2-1|
$$
for all large $s$, since $f_s(y)\le |a_s^2-1|$ on $[0,1]$ for such $s$. We use $C$ for finite constants independent of $r,s$.

Define $B_k=\int_{[2^k,2^{k+1})} s^{-3}\,d\lambda(s)$ for $k\ge0$. For $r=2^{-k}$ and large $k$, (4) gives $s^3 H_s(r)\ge c>0$ on this block, and nonnegativity on all subsequent blocks. Hence by (3)
$$
 c B_k\le b+C_0+C\sum_{j=j_0}^{k-1}2^{j+1-k}
 \sup_{s\in T,\ 2^j\le s<2^{j+1}}|a_s^2-1|\, B_j ,
$$
with empty terms zero. The finitely many blocks below $j_0$ cost a bounded $C_0$. Choose $j_0$ large enough that the sum of the coefficients of the $B_j$ on the right is below $c/2$, uniformly in $k$. Induction gives
$$
 \sup_{k\ge0} B_k<\infty .
 \tag{5}
$$

## 4. Identifying the limit and its normalization

Write $\Lambda_S(du)=S^{-3}\lambda(S\,du)$. By (5) the mass of $[u,2u]$ is $O(u^3)$ uniformly in $S,u>0$, taking the measure to be zero below $1/S$. From any sequence $S\to\infty$ extract a vaguely converging subsequence with limit $\Lambda$. For each $y>0$ choose $y_S\to y$ with $y_S/S$ in the positive support of $\mu$, possible by the local counting limit in §2. Equation (2) gives
$$
 \frac1S=\frac{P(y_S/S)}S
 =\int e^{-u y_S}\left[(y_S-a_{Su}/u)^2-u^{-2}\right]d\Lambda_S(u).
$$
On compact positive intervals the integrands converge uniformly on the sampled arguments. Near zero the bracket is $O(u^{-2})$, and at infinity the exponential controls the tail, so the dyadic bounds suffice. Thus
$$
 0=\int e^{-uy}(y^2-2y/u)\,d\Lambda(u).
$$
For $J(y)=\int e^{-uy}u^{-1}\,d\Lambda(u)$ this says $yJ'+2J=0$. Hence $J=c_*/y^2$ and $\Lambda(du)=c_*u^2\,du$ by uniqueness of Laplace transforms, for instance by weighting by $e^{-u}$ and using polynomial density in $e^{-u}$.

To determine $c_*$, apply (3) with $r=1/S$. The integrand against $\Lambda_S$ is $u^{-3}s^3H_s(1/S)$ at $s=Su$. For $u\le1$ the integral over $[0,r)$ gives $|s^3H_s(r)|\le Cu$, and for $u\ge1$ the integral over $[r,\infty)$ gives $|s^3H_s(r)|\le Ce^{-u/2}$. These bounds follow from the same linear mass estimate, and apply also to $xK_s'(x)$ in place of $K_s(x)$ whenever its full integral vanishes, since in scaled variables this replaces $f_s(y)$ by $yf_s'(y)$. Consequently the tails are uniformly negligible by (5). Using (4) on the remaining compact interval gives
$$
 b=c_*\int_0^\infty u e^{-u}\,du=c_* .
$$
This proves (1). In particular the positive-weight contacts meet every interval $[S,(1+\eta)S]$ for each fixed $\eta>0$ and all sufficiently large $S$.

## 5. A boundary identity

Since $P'(x)=0$ on the positive support,
$$
 0=\int\!\left(\int_{[1/S,\infty)}xK_s'(x)\,d\mu(x)\right)d\lambda(s).
$$
At each contact the full inner integral is
$$
 Z(s)(2/s^2-s\kappa_3)=sZ(s)\ell'''(s),
$$
where $\kappa_3$ is the third central moment under the exponential tilt. This follows by differentiating the kernel and using the variance $1/s^2$. For $s>1$ this expression vanishes since $\ell''$ has a minimum there. The scaling calculation of §§3–4 therefore applies on $s>1$, with (4) replaced by
$$
 \int_v^\infty y\frac{d}{dy}\big[(y^2-2y)e^{-y}\big]\,dy
 =(v^2-v^3)e^{-v}.
$$
Removing a possible atom at $s=1$ does not affect (1). The contribution from $s>1$ tends to $b\int_0^\infty(u-u^2)e^{-u}\,du=-b$. Hence $1$ must belong to $T$ with positive weight and
$$
 \lambda(\{1\})\,g(1)\ell'''(1)=b.
$$
This proves the theorem by enumerating the positive-weight contacts.

## 6. Limit of this approach

Even the full contact set for any one minimizer satisfies $\sum_{s\in T}1/s<\infty$. Indeed $(g g''-(g')^2)/(1+s)^2$ is a bounded nonzero analytic function on $\Re s>0$ by bounded support. Choose $a>0$ where it is nonzero and transfer to the unit disk by $z=(s-a)/(s+a)$. Removing any finite set of zeros by division by the corresponding factors $(z-z_j)/(1-\overline{z_j}z)$ preserves the supremum bound, by the maximum principle on circles with radii tending to one. Evaluation at zero gives a fixed positive lower bound on the products of $|z_j|$, implying the asserted summability. Thus a divergent reciprocal sum cannot be used to identify the transforms by their common contacts. Whether the other constraints enforce a unique minimizing measure remains open.

OpenAI Codex assisted with searches, derivation, drafting, checks and independent technical review. The argument is analytic. The accompanying arithmetic checks concern the identities, not the limiting assertions.
