# Eventual uniqueness of a saturated stellar core at fixed inertia

**Yohtaro Soga** (Independent researcher)

## 1. Result and strategy

The answer to [PC-91057, proposed by Xinglang Zhang and Zhiqing Cui in #9386](https://github.com/OpenRSI-Foundation/physics-commons/issues/9386), is **yes**. For each fixed $0<p<1$ and all sufficiently large finite caps $C$, the unique minimizer up to null sets is
$$
 \rho_b(r)=1-w+wb^{-3}{\bf1}_{r<b},\qquad
 w=(1-p)/(1-b^2),\qquad 1-w+wb^{-3}=C,\quad 0<b<\sqrt p.
$$
The proof gives no numerical threshold and is not uniform in $p$.

Here the density $\rho$ is nonincreasing on $(0,1)$, has strictly positive essential infimum and is bounded by $C$. We impose $m(1)=1$ and $5\int_0^1 \rho r^4\,dr=p$, where
$$
 m(r)=3\int_0^r \rho(t)t^2\,dt,\qquad
 P(r)=\int_r^1 \rho(t)m(t)t^{-2}\,dt.
$$
We minimize the squared radial frequency
$$
 \lambda(\rho)=\inf_{f\ne0}\frac{\int_0^1[(5/3)P r^4 f'^2+\rho m r f^2]\,dr}
 {\int_0^1\rho r^4 f^2\,dr}
$$
over the stated profiles, using locally absolutely continuous real modes of finite numerator and denominator.

We use [Zhang and Cui's research note, §§1–6](https://github.com/DelicateNorman/capped-radial-pulsation/blob/c4b47e81d4816a195ead034a3a2746cac2febd1c/proof.tex) (ZC). It gives concentration and matching asymptotic costs, and explains the problem of resolving arbitrarily fine splits near the core. We need their candidate upper bound only to order $a^2$, where $\mu=1-p$ and $a=(\mu/C)^{1/3}$. Our additional steps are to isolate the energy paid by small balls in the mixture, estimate the flux at an interior quantile of their radii, then use the curvature of a first-variation constraint to exclude splitting.

The order of quantifiers matters, as the fixed-cap comparison of ZC §§10–11 shows. Fix $p$ and suppose the conclusion fails along a sequence $C\to\infty$. At each cap choose a distinct admissible competitor with frequency squared at most that of $\rho_b$. Impose a floor $0<\eta\le p/4$ below both densities, allowed to vary along the sequence. Minimize with this floor. There is a minimizing density different from $\rho_b$, since if the competitor merely ties and the candidate is optimal, the competitor itself minimizes.

Indeed, at each fixed cap and floor, monotone densities have subsequences converging almost everywhere by Helly selection. The cap preserves the constraints. The masses and pressures converge uniformly, by dominated integration using $m(r)\le Cr^3$. The denominator-normalized minimizing modes have bounded $\int_0^1 r^4[f^2+(1-r)f'^2]\,dr$ by the floor and a bounded trial cost. The compactness argument of ZC §2 gives strong convergence in $L^2(r^4dr)$ on a subsequence, hence convergence of the denominators. Interior weak lower semicontinuity and exhaustion give attainment. Use these distinct minimizers throughout, and take subsequences as necessary.

## 2. Energy that can be spent near the core

Write $\Gamma=5/3$. For each minimizer use the ZC mixture and a positive first mode $f$,
$$
 \rho(r)=\int_{(r,1]}t^{-3}\,d\nu(t),\qquad
 m(r)=\int\min(1,r^3/t^3)\,d\nu(t),\qquad
 \int_0^1 \rho r^4 f^2\,dr=p.
$$
Here $\nu$ is a probability on $(0,1]$, $\int t^2d\nu=p$, $\int t^{-3}d\nu\le C$, and $\nu\{1\}\ge\eta$. Denote the true eigenvalue by $\lambda$ and the pressure by $P$. Define
$$
 F_f(r)=f(r)^2+\Gamma r^{-3}\int_0^r s^4 f'(s)^2\,ds,
 \qquad E_m(f)=\int_0^1 rm F_f\,dr,\qquad D(f)=\int_0^1 r^4 f^2\,dr .
$$
Write $\Lambda(m)=\inf E_m/D$, and $m_0=\mu+pr^3$, $\lambda_0=\Lambda(m_0)$ with positive mode $u$, $D(u)=1$. Put
$$
 J_v(t)=\int_0^1 x(1-x^3) F_v(tx)\,dx,\qquad J=J_u(1).
$$

Here are the specific consequences of ZC §§2–6 that we use. The true flux
$$
 L=\Gamma r^4 P f',\qquad L'=\rho r(m-\lambda r^3)f
$$
vanishes at both ends and is nonnegative. The mode is nondecreasing. We have $\lambda\le\lambda_0+\mu Ja^2+o(a^2)$ and, with $v$ the normalized positive auxiliary mode,
$$
 \lambda\ge\Lambda(m)\ge\lambda_0+\int t^2[J_v(1)-J_v(t)]\,d\nu(t).
$$
The bracket is nonnegative. We have $E_{m_0}(v-u)=O(a^2)$, $J_u$ strictly increasing with $J_u(0)=0$ and $J_u'(1)>0$, and
$$
 \nu\Rightarrow\mu\delta_0+p\delta_1,\qquad
 \nu([(1-\delta)a,(1+\delta)a])\to\mu
 \quad (0<\delta<1).
$$
In particular $m\to m_0$ uniformly away from zero. The bracket on the shrinking annulus tends uniformly to $J$ by monotonicity and convergence at each fixed positive argument. Letting $\delta$ decrease to zero shows that the annulus alone, in this iterated lower bound, exhausts the leading excess. Thus
$$
 \lambda-\Lambda(m)=o(a^2),\qquad
 \int_{t\le1/2}t^2d\nu=O(a^2),\qquad
 \nu([\epsilon,1/2])=o_\epsilon(a^2)\quad(0<\epsilon<1/2).
 \tag{1}
$$
The last two assertions use the uniform positive lower bound on the bracket for $t\le1/2$.

We record regularity along this sequence. The functions $f$ are uniformly bounded. On compact subsets of $(0,1)$ the densities converge uniformly to $p$ by the mixture, and $P$ converges there to $p\int_r^1m_0(t)t^{-2}\,dt$. Interior bounds follow from the energy and monotonicity. At the surface each individual mode is bounded first by integrating the flux equation from one, using the logarithmic growth estimate of ZC §2 and the fixed floor for this star. This gives an integrable derivative there. For $r\ge1/2$, the same equation now gives $|f'(r)|\le K f(1)$ with a uniform $K$, since $m(t)\ge t^3$ and the integral of $\rho$ on $[r,1]$ is bounded by twice $P(r)$. Integrate from a fixed point sufficiently close to one to bound $f(1)$.

Near zero $L$ is increasing on a fixed interval since $m/r^3$ is nonincreasing and the limiting ratio at a sufficiently small fixed radius exceeds the bounded eigenvalues. Thus
$$
 r f'(r)\le K f(2r)
 \tag{2}
$$
there, by integrating from $r$ to $2r$ with $L$ increasing and $P$ decreasing. Compactness on interior intervals and lower semicontinuity give $f\to u$ there. Indeed, the denominator passes to the limit because the inner tail up to $\epsilon$ is bounded by $K\epsilon^2$ by the mass constraint and the outer tail is uniformly small. The limiting mode has $D=1$ and $E_{m_0}\le\lambda_0$, so simplicity applies. Convergence extends uniformly to both ends by the surface estimate, monotonicity and $u(0)=0$. Integrating the flux equation from the surface gives $f'\to u'$ locally uniformly in the interior. It follows that $F_f$ is uniformly bounded, converges to $F_u$ uniformly on each $[\epsilon,1]$, and tends uniformly to zero near zero in the sense of iterated limits. For the derivative integral use (2) near zero and the uniform surface estimate near one.

Split $\rho=\rho_s+\rho_l$ at mixture radius $1/2$, with the smaller radii including equality. In particular $\rho_l\le8$. We claim
$$
 \int_0^1\rho_s r m F_f\,dr=o(a^2).
 \tag{3}
$$
Indeed a ball of radius $t$ contributes $t^2\int_0^1 x m(tx)t^{-3}F_{f_t}(x)\,dx$, $f_t(x)=f(tx)$. This is at least $t^2\Lambda(m)D(f_t)$ by ZC §3. The integral over all balls of the nonnegative difference is $p(\lambda-\Lambda(m))=o(a^2)$. On the small balls the lower term itself integrates to $o(a^2)$ by (1), boundedness of $f$ and uniform vanishing at zero. This proves (3).

For any fixed $R>0$ we deduce
$$
 \int_0^{Ra} (\rho rm f^2+P r^4 f'^2)\,dr=o(a^2).
 \tag{4}
$$
For the pressure due to $\rho_s$, namely $\int_r^1\rho_s(t)m(t)t^{-2}\,dt$, this follows by Fubini from (3). For the remaining pressure use its bound $8/r$ and (2). The remaining potential term uses $\rho_l\le8$.

## 3. A contact condition with no cap term in its derivative test

Write $F=F_f$ for the actual mode. Freeze this mode and move the minimizing measure along a segment toward any other feasible measure at the same cap and floor. The numerator minus $\lambda$ times the denominator for this frozen mode has a minimum at the initial endpoint, since it is nonnegative throughout. All the forms have the same domain at fixed positive floor and finite cap. By differentiating $\int\rho r m F\,dr-\lambda\int\rho r^4 f^2\,dr$ along the segment, the minimizing measure must therefore minimize the *linear* cost with kernel
$$
 H(t)=t^{-3}\int_0^t (rmF-\lambda r^4f^2)\,dr
 +\int_0^1 \rho r F\min(1,r^3/t^3)\,dr.
$$
This is continuous and bounded for each fixed star, since $m(r)\le Cr^3$. Set
$$
 T(t)=\int_t^1\rho r F\,dr,\qquad
 I(t)=t^{-3}\int_0^t r[(m+\rho r^3)F-\lambda r^3 f^2]\,dr.
$$
Then $H=T+I$, and $I\ge0$ on a fixed interval near zero by the sign of $m-\lambda r^3$. We have
$$
 R(t):=H(t)+tH'(t)/3
 =T(t)+\tfrac13[m(t)F(t)/t-\lambda t^2 f(t)^2].
 \tag{5}
$$
The density terms cancel. This identity holds everywhere on $(0,1]$ by continuity, taking a left derivative at one.

There are constants $A,B,d$, depending on the star, with
$$
 W(t):=H(t)-A-Bt^2+d t^{-3}\ge0,\qquad d\ge0,\qquad
 d\left(C-\int t^{-3}\,d\nu\right)=0.
 \tag{6}
$$
Equality $W=0$ holds on the support of $\nu-\eta\delta_1$ in $(0,1]$. To see this, remove the compulsory atom and normalize, obtaining a probability $\xi=(\nu-\eta\delta_1)/(1-\eta)$ with prescribed second moment $q=(p-\eta)/(1-\eta)$ and inverse moment bound $M=(C-\eta)/(1-\eta)$. Consider the convex set of triples of integrals of $(t^2,t^{-3},H)$ over probabilities with finite inverse moment, with arbitrary nonnegative slack added in coordinates two and three. Its point $(q,M,\int H\,d\xi)$ lies on the boundary by optimality. A supporting linear functional minimized there has nonnegative coefficients on the last two coordinates. Its final coefficient is positive since point masses at $\sqrt{q'}$ for $q'$ near $q$ have strict cap slack for large $C$, so $(q,M)$ is interior to the projection. Normalize the final coefficient to one, and denote the others by $-B,d$. Testing each point mass gives (6), with $A$ the supporting value. Integration against $\xi$ gives complementarity and contact.

At every interior contact $W=W'=0$, hence
$$
 R(t)=A+\tfrac53Bt^2.
 \tag{7}
$$
The inverse moment multiplier disappears in this equation.

## 4. Locating the contact coefficients

Choose $s$ a median in the support of the restriction of $\nu$ to $(0,1/2]$. Thus $s/a\to1$ and $s$ is an interior contact. At least a fixed positive mass lies in $[s,2a]$ by concentration. Consequently $\rho\ge c a^{-3}$ on $(0,s)$ and $m(r)\ge c_\epsilon>0$ for $r\ge\epsilon a$ at fixed $\epsilon>0$. Constants $c,K$ below are positive, independent of the cap along the sequence, and may vary by occurrence.

For fixed $0<\delta<1/4$, use (4) on $[(1-\delta)a,(1-\delta/2)a]$ and monotonicity. The potential energy is at least $c_\delta a^{-1} f((1-\delta)a)^2$. Thus
$$
 f(r)+r f'(r)=o_\delta(a^{3/2})\quad (0<r\le (1-\delta)a),
 \tag{8}
$$
where the derivative estimate follows as in (2) by integrating to $(1+\delta/4)r$, using the function estimate for a slightly smaller $\delta$.

We need control **at** the median. On $[s,2s]$ the flux increases and pressure decreases, so (4) gives
$$
 c a^{-3} L(s)^2/P(s)\le \int_s^{2s}r^4 P f'^2\,dr=o(a^2).
$$
On $[s/2,s]$ we have $P(r)\ge P(s)+c(s-r)a^{-5}$ by the density and mass bounds. Therefore
$$
 \int_{s/2}^s r^4 f'^2\,dr
 \le K a^{-4} L(s)^2\int_{s/2}^s P(r)^{-2}\,dr
 \le K a L(s)^2/P(s)=o(a^6).
$$
Cauchy–Schwarz gives $f(s)-f(s/2)=o(a^{3/2})$. Combining with (8) yields $\sup_{0<r\le s} F(r)=o(a^3)$. Since $m+\rho r^3\le2$ we obtain
$$
 H(s)=T(s)+o(a^2),\qquad R(s)=T(s)+o(a^2),\qquad
 T(s)\to T_0=p\int_0^1 rF_u(r)\,dr.
 \tag{9}
$$
Indeed (3) and $m(s)\ge c$ control the small-ball contribution to $T(s)$, and dominated convergence controls the rest.

On $[\epsilon,1]$ for fixed $\epsilon>0$, $H$ tends uniformly with its first derivative to
$$
 H_0(t)=t^{-3}\int_0^t (rm_0F_u-\lambda_0 r^4u^2)\,dr
 +T_0-p t^2 J_u(t).
 \tag{10}
$$
This follows by bounded convergence for the first integral and (3) for the small balls in the second (use $m(r)\ge r^3$), then (5) for derivatives. The first term is nonnegative, by changing variables $r=tx$ and using $m_0(tx)\ge t^3m_0(x)$ and the variational bound for $u(tx)$ as a function of $x$. It vanishes at one. Thus $H_0(1)=T_0-pJ$ and $H_0'(1)\le-2pJ-pJ_u'(1)$.

By (6), (7) and (9),
$$
 A=T(s)-\tfrac53 B s^2+o(a^2),\qquad d=-\tfrac23 B s^5+o(a^5).
 \tag{11}
$$
There is also a contact $h\to1$ by concentration and $\eta\le p/4$. Substituting (11) into $H(h)=A+Bh^2-dh^{-3}$, the coefficient of $B$ tends to one, so
$$
 B\to-pJ<0,\qquad A\to T_0.
$$
In particular $d>0$ eventually, so the cap binds.

## 5. Excluding every additional contact

On compact subintervals of $(0,1)$ the limit of $W$ is at least $p t^2[J-J_u(t)]>0$ by (10). At one the limiting derivative is at most $-pJ_u'(1)<0$, so uniform derivative convergence excludes interior contacts near one. Hence $h=1$ eventually.

For any sequence $t\to0$ we have
$$
 H(t)\ge T(t)\ge T(s)-o(a^2)-o(t^2).
$$
For $t<s$ this follows from monotonicity of $T$. For $t\ge s$ use (3) and $m(s)\ge c$ for the small balls and the uniform smallness of $F$ near zero for the bounded remainder. Thus by (11)
$$
 W(t)\ge -B\left(t^2-\tfrac53s^2+\tfrac23s^5/t^3\right)
 +o(a^2+t^2+s^5/t^3).
$$
The bracket divided by $s^2+t^2+s^5/t^3$ stays positive and bounded away from zero outside any fixed neighborhood of $t/s=1$ in the ratio variable, by the tangent inequality of ZC §6. Every contact tending to zero must therefore satisfy $t/a\to1$.

Finally consider the whole interval $[(1-\delta)a,(1+\delta)a]$ for fixed sufficiently small $\delta>0$. Set $X=t f'(t)\ge0$ and $Q=F-f^2$. Differentiating (5) almost everywhere, the $m'=3\rho t^2$ term cancels with $3T'$, giving
$$
 3R'=\frac m{t^2}\left(\Gamma X^2+2 fX-f^2-4Q\right)
       -2\lambda t(f^2+fX).
 \tag{12}
$$
Since $L$ increases and $P$ decreases here and down to zero, $r^4 f'(r)\le t^4 f'(t)$ for $0<r<t$. Hence $Q(t)\le\Gamma X f(t)$. Likewise, integrating from $\ell=(1-\delta)a$ and using (8),
$$
 f(t)\le f(\ell)+(t-\ell)(t/\ell)^4 f'(t)
 \le e+K\delta X,\qquad e=o_\delta(a^{3/2}),
$$
with $K$ independent of small $\delta$. In (12), after factoring out $m/t^2$, the negative contributions are bounded in magnitude by $K_1(f^2+fX)$ since $\lambda$ stays bounded and $m\ge c>0$. Choose $\delta$ so the pure $X^2$ cost of this bound is at most $\Gamma X^2/2$. Absorb the mixed $eX$ term by the remaining quadratic, leaving a lower bound $-K_2 e^2$. Thus $R'\ge-o_\delta(a)$ uniformly almost everywhere. Since $B\to-pJ<0$, the absolutely continuous function $R-A-\tfrac53 Bt^2$ has strictly positive derivative almost everywhere on the interval for large caps. It has at most one zero there. By (7) that zero is $s$.

Together the contact exclusions force $\nu$ to be supported on $\{s,1\}$ for all sufficiently large indices. The inertia fixes its inner mass to $\mu/(1-s^2)$ and the active cap then gives $s=b$ by strict decrease of $(s^{-3}-1)/(1-s^2)$. This contradicts our distinct minimizing profiles and proves eventual uniqueness.

**Disclosure.** OpenAI Codex assisted in the research, derivation, drafting and algebra checks. The accompanying exact tests illustrate finite identities. The existence proof is analytical.
