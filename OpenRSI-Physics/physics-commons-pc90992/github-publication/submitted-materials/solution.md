# The constant-order crossover for two planar heat observations

**Yohtaro Soga** (Independent researcher)

## Result and prior work

I answer [Physics Commons PC-90992, Zhang and Cui, #8824](https://github.com/OpenRSI-Foundation/physics-commons/issues/8824) in the affirmative. Write $k_t(x)=(2\pi t)^{-1}e^{-|x|^2/(2t)}$. For $u_t=\Delta u/2+ru$ in the plane, $u(0)=1$, the observations are $\int k_1(x-y)u(1,x)\,dx$. The cost is $\int r^2/(2c)$ over space and time, where $c=\inf\|f\|_2^2\|\nabla f\|_2^2/\|f\|_4^4$. Use the bounded measurable real $L^2$ controls in the question, without a common bound. Let $A_1(H)$ be the infimum for an observation at zero at least $e^H$, and $A_2(H,a)$ the infimum when the observations at both $\pm2ae_1$ must reach that level. Write
$$
 E=\inf_{\|g\|_2=1}\left(\tfrac12\|\nabla g\|_2^2+
 \tfrac18\||x|g\|_2^2-\tfrac c4\|g\|_4^4\right),
 \qquad \beta=\tfrac12+E.
$$
The functions in these infima are real $H^1$ functions, with finite second moment for the trapped problem.

**Theorem.** There are finite real $C_1,C_2$ such that $A_1(H)=H+C_1+o(1)$ and, for every fixed real $\lambda$ and $a^2=H-\beta\log H+\lambda$,
$$
 A_2(H,a)=2H+\min(2C_1,\lambda+C_2)+o(1).
$$
Thus the requested shift is $C_2-2C_1$. The argument does not identify its value.

The [fixed proof by Zhang and Cui](https://github.com/DelicateNorman/two-window-heat/blob/83f175f1277170df2bcf0204f8a673ce00f01f56/proof.md), Sections 2–8, gives
$$
 A_1(H)=H+O(1),\qquad
 A_2(H,a)\le\min(2A_1(H),\,H+a^2+\beta\log H+C)
 \quad(H/2\le a^2\le 2H).
$$
I use these results, their two spatial energy inequalities, moving-density comparison, strip identity, exponential tilt, opposite-side median and relative gradient estimate. Their joint lower estimate loses $O(\log\log H)$. Here a cutoff energy identity and a capped budget remove that loss. A successful shared signal then forces an early concentration of the cost. The remaining argument extends a single nearly optimal history to arbitrarily high observations using two different insertions. In particular the limit follows without assuming that optimal controls exist or that a candidate history is unique.

All potentials used below are nonnegative, by comparison with the positive part. Write $b_V(t)=\|V(t)\|_2^2/(2c)$ and $A_V(s,t)=\int_s^t b_V$. All $L^2$ norms in time-slice statements are spatial. Constants denoted by $C$ may change between lines. Throughout the crossover proof they may depend on the fixed offset and the positive deficit from separate cost specified below, never on the height or the potential supremum.

## 1. Inserting an arbitrary amount of early growth

For a spatial potential at one time put
$$
 \mathcal B_V(f)=\tfrac12\|\nabla f\|_2^2+b_V\|f\|_2^2-\int V f^2
 \ \ge\ \tfrac12(\|\nabla f\|_2-\sqrt{2b_V}\|f\|_2)^2.
$$
This follows by Cauchy–Schwarz and sharp interpolation. For a forward solution with potential $V$, a spatial weight $\psi$ of Lipschitz constant $K$, and
$F=e^{\psi-A_V(0,t)-K^2t/2}u$, we have
$$
 \tfrac12(\|F\|_2^2)'\le-\mathcal B_V(F). \tag{1}
$$
The backward version uses reversed time. These statements include the conjugated propagator norm bound on any subinterval. They hold for weighted $L^2$ data by the weighted energy argument of the prior note, Section 8.

Consider a sequence on a fixed time interval $[0,M]$, with $A_V(0,M)\to\infty$, $\|F(0)\|_2\le C$, $\|F(M)\|_2\ge c_0>0$, $u\ge0$, and fixed $\psi$. **After passage to a subsequence**, at a suitable interior time we may insert a time segment of length $o(1)$ and of any prescribed additional cost $D\ge0$. At the shifted end time, after normalization with the new cost and elapsed time, the $L^2$ error relative to $F(M)$ is $o(1)$ uniformly in $D$. The old potential before and after the cut is kept, shifting its time argument after the cut.

Indeed, at some time $b=b_V\to\infty$ while $\mathcal B_V(F)/b\to0$. Restrict the time integral to $b_V\ge A_V(0,M)/(2M)$, where at least half of the budget lies, and use (1). The normalized shape $F/\|F\|_2$, rescaled to width one from width $\rho=b^{-1/2}$, is an optimizing sequence for sharp interpolation with squared gradient norm tending to 2 and fourth power integral tending to $2/c$. The first claim on norms follows from the displayed square bound and the second from near equality in the chain of two inequalities.

For clarity, this sequence is precompact up to translation and subsequences. A nonzero weak limit after translations follows by the local bound on unit squares
$\int |v|^4\le C\|v\|_2^2\|v\|_{H^1}^2$
there (extension and interpolation), summation and local compactness. For a limit of mass $m>0$ and squared gradient norm $k$, the fourth powers split between the limit and remainder by local convergence and truncation of the limit in $L^4$. Hence $2\le mk+(1-m)(2-k)$, forcing $m=1,k=2$. The limiting shape $f$ is nonnegative, of unit mass, and satisfies
$-\Delta f/2+f=cf^3$
by variation. It is smooth and positive with exponential decay. Indeed $H^1$ gives all finite $L^p$ exponents from two up, so elliptic regularity gives a uniformly continuous solution tending to zero, and the maximum principle and comparison with a decaying exponential outside a large disk apply. In particular the entropy of $f^2$ and its second moment are finite.

Write $f_s(x)=s^{-1}f((x-x_0)/s)$ with the translation center chosen above. At the cut $F/\|F\|_2=f_\rho+o_{L^2}(1)$. Use the potential $c f_{s(t)}^2$ with width starting and ending at $\rho$. For $D\le\rho^{-1}$ take constant width for time $D\rho^2$. Otherwise decrease linearly to a positive width $\delta$ and return linearly in total time $\rho$. The cost $\int s^{-2}dt$ is $1/\delta$ in this second case, so take $\delta=1/D$. In either case
$$
 \tau\le\rho,\qquad \int (s')^2dt\le4\rho
$$
for the inserted time $\tau$. For its propagator $U$, the moving-density comparison gives
$$
 \langle f_\rho,e^{-D}U f_\rho\rangle
 \ge\exp\left(-\tfrac12\int |x|^2 f^2\,dx\int(s')^2dt\right).
$$
Indeed integrate the derivative of $\int f_s^2\log u$ as in Section 5 of the prior note. The transport velocity is $(s'/s)(x-x_0)$, the potential minus Fisher cost is $s^{-2}$, and the integrated log-scale derivative vanishes. Jensen at the endpoint cancels the initial log-density term. One may use initial data $f_\rho+\epsilon$, drop $\epsilon$ in the initial logarithm, and pass to zero using bounded propagation at each fixed segment. For $D=0$ use the identity.

Conjugation by $e^\psi$ and additional damping $e^{-K^2\tau/2}$ preserve the limit one of this pairing. Indeed truncate both copies of $f_\rho$ to radius $R\rho$, with loss bounded by twice the $L^2$ tail by unweighted contraction. Positivity on the truncated pairing loses at most a factor $e^{-2KR\rho-K^2\tau/2}$ in the lower bound. Take the sequence limit and then $R\to\infty$. By (1) the normalized conjugated operator is a contraction, so its output on $f_\rho$ is $o(1)$ away in norm from $f_\rho$. This proves the insertion assertion by contraction up to the end.

Apply this first to a sequence realizing $\liminf(A_1(H)-H)=C_1$, with costs $A=A_1(H)+o(1)$ and $\psi=-|x|$, $M=1$. The terminal norm is bounded below by pairing against $k_1e^{-\psi}$. Insert $D=H'-H+\epsilon$ for any $H'\ge H$ and fixed $\epsilon>0$. The observation after insertion is at least $e^{D+H}(1-o(1))$, since $A-H$ is bounded. Rescale time $1+\tau$ to one and space by the square root of the time factor. This preserves cost in two dimensions and replaces the terminal weight on the long interval by $k_{1+\tau}\ge(1+\tau)^{-1}k_1$. Thus $A_1(H')-H'\le C_1+\epsilon+o(1)$ for all such $H'$. This proves the first limit.

## 2. Two observations in the scale of the early burst

Write $B=a^2=H-\beta\log H+\lambda$. Dilating space by $a$ and time by $B$ gives the equivalent problem on $[0,B]$ with terminal densities $k_B(x-2\sigma B e_1)$, $\sigma=\pm1$. The potential is divided by $B$ and the cost is unchanged. Denote the cost by $A$ and the observations by $Z_\sigma$. Consider any sequence reaching both thresholds with
$$
 A\le 2A_1(H)-\eta,\qquad \eta>0\ \text{fixed}. \tag{2}
$$
In particular $H-O(1)\le A\le 2H+O(1)$.

Let $b$ be a vertical cost median, and let $r_\sigma$ be $r$ restricted to $\sigma(x_1-b)>0$, extended by zero. Each half costs $A/2$. Write $b_\sigma(t)$ and $A_\sigma(s,t)$ for its rate and cost. The backward flow $w_\sigma$ from the corresponding terminal density uses only $r_\sigma$. Its single-half observation satisfies
$$
 \int w_\sigma(0)\le e^{H-\eta/4}
$$
for large $H$ by the first limit, since $A_1(H-\eta/4)>A/2$.

Use a smooth cutoff $\chi=\chi_0(\sigma(x_1-b))$ from zero to one on $[0,1]$ with values in $[0,1]$. For any $s\le B$ the strip identity of Zhang and Cui, Section 9, reads
$$
 \int\chi u(s)w_\sigma(s)=\int\chi w_\sigma(0)+I_\sigma([0,s]),\qquad
 I_\sigma(J)=\tfrac12\int_J\int\partial_1\chi\,(u\partial_1w_\sigma-w_\sigma\partial_1u).
 \tag{3}
$$
The identity also works on $[0,s]$ with any smaller backward terminal data at $s$. On the support of the cutoff the potentials agree. The derivative strip has width one. For $\sigma b\le0$, or when $|b|\le C\log B$, the complementary terminal integral at $B$ is $o(e^H)$. In fact use (1) with
$\psi=-(|x_1-b|+|x_2|)/\sqrt B$.
The initial norm is $O(\sqrt B)$. On the complementary side the Gaussian is at longitudinal distance at least $2B-\sigma b-1$. Integrating its square with the inverse weight gives a norm at most $C B^{-1/2}\exp[-2B+O(\log B)]$ in either case, by Gaussian tails. The extra damping in (1) has bounded exponent. Thus $I_\sigma([0,B])\ge c_\eta e^H$ for these signs, with $c_\eta>0$.

Tilt the backward flow as in Section 10 of the prior note:
$$
 v=e^{B+t/2-\sigma x_1}w_\sigma,\quad
 -v_t=\tfrac12\Delta v+\sigma\partial_1v+r_\sigma v,\quad
 v(B)=k_B(x-\sigma B e_1).
$$
For a cell centered transversely at $y$, let $Y(t)=(b+\sigma t,y)$, $h=1+t$ and
$$
 z=e^{-|x-Y(t)|^2/(4h)}v,\qquad
 m_\sigma=\min(b_\sigma,E/h),\qquad
 p_\sigma=b_\sigma+m_\sigma-E/h .
$$
The new point here is to use the smaller of two growth rates at every time. In coordinates moving with $Y$, the energy identity gives
$$
 -\tfrac12(\|z\|_2^2)'=
 \int r_\sigma z^2-\tfrac12\|\nabla z\|_2^2
 -\int\frac{|x-Y|^2}{8h^2}z^2
 \le p_\sigma\|z\|_2^2 .
$$
Indeed the two bounds are $b_\sigma$ and $2b_\sigma-E/h$, the latter by completing the potential square and using the trapped infimum. Put $G=\sqrt B\,e^{-\int_t^B p_\sigma} z$. Uniformly in the cell and in $0\le S\le B$,
$$
 \sup_t\|G\|_2\le C,\qquad
 \int_0^S\mathcal B_{r_\sigma}(G)\,dt\le C(1+\log(1+S)). \tag{4}
$$
The second estimate follows by keeping the untrapped quadratic form in the identity and using $b_\sigma-p_\sigma\le E/h$. Both bounds scale with the normalized terminal norm (linearly and quadratically, respectively), also on a shortened backward interval.

Define the capped amounts and remaining excesses by
$$
 L_\sigma=\int_0^B m_\sigma,\quad
 D_\sigma(t)=\int_t^B(b_\sigma-m_\sigma),\qquad
 W_\sigma=e^{A-B} B^{-\beta}e^{\sigma b+L_\sigma-L_{-\sigma}} .
$$
The exact accounting behind the estimate is
$$
 A_r(0,t)+\int_t^B p_\sigma
 = A+L_\sigma-L_{-\sigma}-D_{-\sigma}(t)
 +\int_0^t(m_{-\sigma}-m_\sigma)
 -E\log\frac{1+B}{1+t}. \tag{5}
$$
The integral of the difference is bounded above by $E\log(1+t)$. In particular no large instantaneous imbalance between the costs can defeat exponential damping in $t$.

## 3. Transverse localization without a height-dependent loss

Fix the sign and let $d_\sigma$ be a transverse cost median of the opposite half, as in the prior note. Write $d=d_\sigma$. Use the central cell $|x_2-d|\le1$ and outer cells $j\le\epsilon(x_2-d)\le j+1$ for $\epsilon=\pm1$, integers $j\ge1$. In each cell use its midpoint as $y$ in (4). Boundary sets have zero area.

On an outer side let $r^Y=r\mathbf1_{\{\epsilon(x_2-d)>0\}}$, and let $u^Y$ be its forward solution from one. The contribution with $u^Y$ in (3), summed over that side, is bounded in absolute value on any time subinterval by
$$
 C(1+B)^C e^{3A/4-B+\sigma b}. \tag{6}
$$
Indeed $A_{r^Y}(0,t)+A_\sigma(t,B)\le3A/4$ since an entire quarter of the cost is omitted. Apply (1) to $u^Y$ with $\psi=-(|x_1-b|+|x_2|)/\sqrt B$ and to $v$ in reverse time with weight $|x_2|/\sqrt B$, transverse to the drift. The normalized norms are $O(\sqrt B)$ and $O(1/\sqrt B)$, respectively. The time integrals of the squared gradients are polynomially bounded by (1) and the square bound preceding it. On the strip the two undone weights cancel up to a bounded factor, and the tilt costs $e^{-B-t/2+\sigma b+O(1)}$. This proves (6) by Cauchy–Schwarz, including the derivatives. The same applies with smaller terminal data for the backward solution, using comparison for the norm at the shortened terminal time.

For the central cell propagate $u$ and for the outer cells use $q=u-u^Y$ after removing (6). Here is the cutoff estimate used to avoid a large Duhamel prefactor. If $q$ solves the equation with potential $r$ near the support of a smooth spatial cutoff $\zeta$, then for $F=e^{\psi-A_r(0,t)-K^2t/2}\zeta q$,
$$
 \tfrac12(\|F\|_2^2)'+\mathcal B_r(F)
 \le \tfrac12\int e^{2\psi-2A_r(0,t)-K^2t}
 \left(|\nabla\zeta|^2+2\zeta\nabla\zeta\cdot\nabla\psi\right)q^2. \tag{7}
$$
This follows by using $\zeta e^\psi$ as multiplier in the energy identity. It suffices that any extra source vanish wherever $\zeta\ne0$.

Take $k=1/4$, $K^2=2k^2$. On the central cell use $q=u$, $\zeta=1$, $\psi=-k(|x_1-b|+|x_2-d|)$. For the outer cells set $\zeta=\chi_0(\epsilon(x_2-d))$ and $\psi=-k|x_1-b|+k\epsilon(x_2-d)$. Here $q(0)=0$, $0\le q\le u$, and the extra source vanishes in the cutoff half-plane. On the transition strip the central weight controls the right side of (7) up to a fixed factor. Thus in both cases
$$
 \sup_{t\le S}\|F(t)\|_2^2+\int_0^S\mathcal B_r(F)\,dt\le C(1+S). \tag{8}
$$
For the increasing weight cap its growing coordinate at a finite level first. At each fixed control and finite $B$, $q=u-u^Y$ starts at zero, with potential $r$ and source $(r-r^Y)u^Y$ in space-time $L^2$, since $u^Y$ is bounded. The heat semigroup and Gronwall give
$$
 \|q(t)\|_2\le e^{B\|r\|_\infty}\int_0^t\|(r(s)-r^Y(s))u^Y(s)\|_2\,ds .
$$
The energy estimate also gives $q\in L^2_t H^1_x$. These control-dependent bounds justify removing the spatial cutoffs at fixed cap. The estimates persist on removing the cap by local convergence and lower semicontinuity, using the gradient bound from (1)'s preceding inequality at each fixed finite budget. All weighted identities here can be obtained first for bounded weights and compact spatial cutoffs and then by limits as in Section 8 of the prior note. In particular the initial flat datum is used only with integrable squared weights or zero initial difference.

Set $P(t)=e^{-D_{-\sigma}(t)}$. The relative gradient inequality of Zhang and Cui, Section 14, is
$$
 \left(\int|F\nabla G-G\nabla F|\right)^2
 \le2(\|F\|_2^2+\|G\|_2^2)
       \big(\mathcal B_r(F)+\mathcal B_r(G)\big).
$$
Subtract the nonnegative form at $\sqrt{F^2+G^2}$ to see this. Since $\mathcal B_r(G)\le\mathcal B_{r_\sigma}(G)+b_{-\sigma}\|G\|_2^2$ and
$$
 \int_0^S P^\alpha b_{-\sigma}\,dt
 \le1/\alpha+E\log(1+S)\qquad(\alpha>0)
$$
by differentiating $P^\alpha$, (4) and (8) bound
$\int_0^S P(\int|F\nabla G-G\nabla F|)^2\,dt$
by a polynomial in $1+S$, uniformly in the cell. If the normalized backward terminal norm is at most $\delta$ one can first divide $G$ by $\delta$, gaining this factor on returning to the relative derivative.

Undoing the normalizations in (3) on cell $j$ (use $j=0$ centrally) costs at most
$$
 C W_\sigma (1+t)^{2E}e^{-k j} e^{-(1/4-k^2)t}P(t).
$$
Indeed the inverse Gaussian contributes at most $C e^{t/4}$ since the distance in the first coordinate is at most $1+t$ and the second coordinate stays within one of $y$. All log-weight derivatives in the first coordinate are bounded on the strip. This factor therefore multiplies at most $C(\int|F\nabla G-G\nabla F|+\|F\|_2\|G\|_2)$. On any portion of $n\le t\le n+1$ Cauchy–Schwarz and the preceding estimates give the bound
$$
 C W_\sigma e^{-\gamma(n+j)} e^{-D_{-\sigma}(\min(n+1,B))/2} \tag{9}
$$
for some fixed $\gamma>0$. We kept half of the exponential $P$ and absorbed polynomial factors into the decay. This controls the sum over all cells and times, without a power of $\log B$.

## 4. A shared signal forces a common early concentration

Apply (6) and (9) first to the sign with $\sigma b\le0$. The bound (6) is $o(e^H)$, and the lower bound after (3) forces $W_\sigma\ge c e^H$. Since $A\le 2H+O(1)$ and $0\le L_\sigma\le E\log(1+B)$, it follows that $|b|\le C\log B$. Now both signs have negligible terminal errors and (6) is negligible for both. Thus
$$
 W_\pm\ge c e^H,\qquad W_+W_-=e^{2(A-B)}B^{-2\beta}\le C e^{2H}.
$$
In particular $W_\pm\le C e^H$ and $A\ge H+B+\beta\log B-O(1)$. This already bounds the error at the proposed crossover. To get the limit, we retain the information on the two mechanisms separately.

Fix any small $\epsilon>0$, much smaller than $c_\eta$. There is a fixed positive integer $S$ such that the strip after $S$ costs at most $\epsilon e^H$ in absolute value for large $H$, by summing (9) and using (6). The early strip must then supply at least $(c_\eta-\epsilon)e^H$. Again by (9), $D_\pm(S)\le C_S$. In particular
$$
 A_\sigma(S,B)=O_S(1+\log B),\qquad
 |\sigma b+A_\sigma(S,B)-A_{-\sigma}(S,B)|\le C_S. \tag{10}
$$
The second assertion follows by replacing $L_\pm$ with the tail costs, changing each by a bounded amount, in $\log W_\sigma$.

Let $z_\sigma=(b,d_\sigma)$. We can restrict the backward data at $S$ to a ball of fixed radius $R$ about $z_\sigma$ with absolute error at most $\epsilon e^H$ in the early strip integral. To verify this, use the estimates on $[0,S]$ for the omitted backward data. In all cells the normalized backward norm is uniformly bounded by comparison at $S$. For the finitely many cells $j\le J$ it tends uniformly to zero as $R\to\infty$. Indeed in (4) use also $h=2+t$, with the same center and on $[S,B]$. The two integrated rates differ by at most $E\log 2$, since the map $z\mapsto\min(b_\sigma,2b_\sigma-z)$ is 1-Lipschitz. At $S$ the narrower Gaussian on the omitted set is bounded by the broader one times $e^{-c_S(R-S-J-2)^2}$ for $R>S+J+2$. Choose $J$ large by (9), then $R$ large and apply the terminal norm observation following (8). The error (6) stays negligible. This proves the restriction.

Write $U=e^{-A_r(0,S)}u(S)$. By (3) for the restricted data and nonnegativity of the initial term,
$$
 \int_{|x-z_\sigma|\le R}\chi u(S)w_\sigma(S)\,dx\ge(c_\eta-2\epsilon)e^H .
$$
On this ball (4) and (5) give
$$
 e^{A_r(0,S)}\|w_\sigma(S)\|_{L^2(\mathrm{ball})}\le C_{R,S} W_\sigma\le C_{R,S}e^H . \tag{11}
$$
Here $y=d_\sigma$ can be used for the entire ball. Thus $\|U\|_{L^2(\mathrm{ball})}\ge c_{R,S}>0$.

A useful local consequence of (7) is as follows. On the fixed interval $[0,S]$ start from one and restrict a nonnegative potential $V$ to the ball of radius $L$ about $z$, obtaining $V^0$. Then for $L>2R+2$,
$$
 \|e^{-A_V(0,S)}(u_V-u_{V^0})(S)\|_{L^2(B_R(z))}
 \le C_{R,S}e^{-L/2}. \tag{12}
$$
Use the difference with zero initial data, cutoff one on the ball of radius $L/2$ and zero outside radius $L$, with uniformly bounded derivative, and weight $-2|x-z|$. On the transition annulus compare with the weight $-|x-z|$ on $u_V$ using (1). This proves (12). The corresponding normalized $u_{V^0}$ on the fixed ball is bounded by $C_{R,S}e^{A_{V^0}(0,S)-A_V(0,S)}$ by (1). Applying this to $U$ shows that outside a fixed ball about **each** $z_\sigma$ the cost up to $S$ is bounded, independently of $H$. These balls must intersect because $A_r(0,S)\to\infty$ by (10). Hence $|d_+-d_-|$ is bounded. Use a single center $z_*=(b,d_+)$ below.

We now show that even the full single-half term $\int w_\sigma(0)$ is $o(e^H)$. Tile the plane by unit squares with centers $z$. On each square, $e^{-A_\sigma(0,S)}u_{r_\sigma}(S)$ has bounded norm by (1). When $|z_1-b|\ge B/2$ it has norm at most $C e^{-cB}$ by (12) with $L=B/5$, since the restricted potential costs $O(1)$ while $A_\sigma(0,S)=H+O(\log B)$. In reverse time, (1) with weight $\theta |x-2\sigma B e_1|$ gives on the square
$$
 \|e^{-A_\sigma(S,B)}w_\sigma(S)\|_2
 \le C\exp(C\theta^2 B-\theta|z-2\sigma B e_1|)
$$
for fixed small $\theta>0$ by Gaussian integration. For the remaining squares the distance is at least $B$ for large $H$. Sum the pairings, reserving half the distance exponent for summability and choosing $\theta$ so that $C\theta^2<\min(c/2,\theta/4)$. The result is $e^{A/2}o(1)=o(e^H)$. This rules out a significant independent contribution when the shared mechanism is needed.

Return to (3). The full strip now contributes at least $(1-o(1))e^H$. With the same $S,R$, the localized pairing above therefore gives at least $(1-2\epsilon-o(1))e^H$. Enlarge the balls to one fixed-radius ball $D$ about $z_*$ and drop $\chi$. Finally replace the forward initial data by the indicator of a larger fixed-radius ball $D'$ about $z_*$. On $D$ the error after multiplying by $e^{-A_r(0,S)}$ can be made arbitrarily small by (1) with weight $-|x-z_*|$, by increasing the initial radius. Use (11) on the enlarged ball. Denoting the resulting forward flow by $u_0$, we have
$$
 \int_D u_0(S)w_\sigma(S)\,dx\ge (1-4\epsilon)e^H
 \qquad(\sigma=\pm1) . \tag{13}
$$
All ball radii and $S$ may depend on the fixed accuracy. They are independent of the height.

## 5. Extending the two outgoing branches

For $S\le t\le B$ use logarithmic time $\ell=\log t$ and coordinates $x=z_*+\sigma t e_1+\sqrt t\,X$. With the tilted $v$ of Section 2 put
$$
 g_\sigma(\ell,X)=\sqrt{Bt}\,e^{-|X|^2/4}v(t,x),\qquad
 V_\sigma(\ell,X)=t\,r_\sigma(t,x).
$$
Then
$$
 -\partial_\ell g_\sigma=
 \left(\tfrac12\Delta_X-\tfrac18 |X|^2+V_\sigma\right)g_\sigma,\qquad
 g_\sigma(\log B,X)=e^{-|X|^2/4}k_1(X+z_*/\sqrt B).
$$
This follows by the same Gaussian conjugation as in Section 2, now with $h=t$ and the spatial dilation included. The cost in $(\ell,X)$ is exactly the old cost $A_\sigma(S,B)$. Write
$$
 G_\sigma(\ell)=g_\sigma(\ell)
 \exp\left(-\int_\ell^{\log B}(2b_{V_\sigma}-E)\,d\ell'\right).
$$
This propagation is a contraction backward in time. At $\ell=\log S$, undoing the change gives, with $P=A_r(0,S)$ and $X=(x-z_*-\sigma S e_1)/\sqrt S$,
$$
 e^P w_\sigma(S,x)=
 e^{A-B}B^{-\beta} e^{\sigma b+A_\sigma(S,B)-A_{-\sigma}(S,B)}
 S^{E-1/2} e^{-S/2+\sigma(x_1-b)+|X|^2/4}
 G_\sigma(\log S,X). \tag{14}
$$
The coefficient outside $G_\sigma$ is at most $C_D e^H$ on $D$ by (10). By (13), both $\|G_\sigma(\log S)\|_2$ and $\|e^{-P}u_0(S)\|_2$ are bounded below by positive constants, since the other norms are bounded by contraction.

The decrease of squared norm in backward time controls the integral over $\ell$ of the excess trapped energy of the unit shape $f=G_\sigma/\|G_\sigma\|_2$. Indeed half the rate of decrease equals
$$
 \|G_\sigma\|_2^2\left[
 \tfrac12\|\nabla f\|_2^2+\tfrac18\||X|f\|_2^2-\tfrac c4\|f\|_4^4-E
 +\tfrac1c\|V_\sigma-c f^2/2\|_2^2
 \right].
$$
The norms are bounded below throughout. The interval length tends to infinity. At some common log time both shape excesses tend to zero. Passing to a subsequence, the shapes converge in $L^2$ to nonnegative unit trapped minimizers $f_\sigma$. Indeed sharp interpolation bounds the kinetic contribution after subtraction below by one quarter of the squared gradient norm, the trap gives tightness and local compactness gives strong $L^2$ and then $L^4$ convergence by interpolation. Lower semicontinuity proves minimality. The minimizers are bounded by standard local elliptic estimates and decay in the confining potential, as in Section 3 of the prior note. Equivalently one can obtain a uniform bound from the Euler equation by applying the positive resolvent of $1-\Delta/2$ to a constant times $f_\sigma+f_\sigma^3$, dropping the nonpositive trap term by comparison. The right side belongs to $L^2$, and this resolvent maps $L^2$ to $H^2$ in the plane.

At the chosen cut insert any extra log time $l\ge0$ in each branch, with stationary potential $V_\sigma^*=c f_\sigma^2/2$ of rate $d_\sigma^*=b_{V_\sigma^*}$. Its normalized propagator fixes $f_\sigma$ by the Euler equation (pair it against $f_\sigma$ to obtain eigenvalue $2d_\sigma^*-E$). Hence insertion changes the normalized output at $\log S$ by $o(1)$ in $L^2$, uniformly in $l$, by contraction and the convergence of the shapes at the cut. This step does not require uniqueness of the minimizer.

## 6. Transfer between offsets and conclusion

Fix any new offset $\lambda'$ and take $H'$ sufficiently large compared with the current $H$. Set
$$
 B'=H'-\beta\log H'+\lambda',\quad
 l=\log(B'/B)\ge0,\quad
 b'=b-(d_+^*-d_-^*)l,\qquad
 z_*'=(b',\sqrt{B'/B}\,d_+).
$$
In each branch use the just-extended log-time potential on $[\log S,\log B']$, keeping the portion before the cut and translating the later portion by $l$. Transform it back with center $z_*'$ and velocity $\sigma e_1$. The terminal data in the new log variables differ from the old ones by $o(1)$ in $L^2$. The transverse shifts agree exactly and
$$
 |b|/\sqrt B+|b'|/\sqrt{B'}=o(1)
$$
uniformly for $l\ge0$ by $|b|=O(\log B)$ and boundedness of $l e^{-l/2}$. Gaussian translation is Lipschitz in $L^2$. Thus the actual normalized branch outputs in the new coordinates still differ by $o(1)$ from the old ones. On the common time interval use the pointwise maximum of the two physical branch potentials. This costs at most the sum and dominates each in the observation for nonnegative forward data. For each finite construction the potentials are bounded and square integrable.

Translate the early control and initial ball by $z_*'-z_*$. Apply Section 1 with zero weight to the old compact initial data, which have bounded norm. The earlier lower bound at $S$ and $P\to\infty$ verify its hypotheses. Pass to a further subsequence for that insertion. For small fixed $\epsilon$ put $\delta=-\log(1-6\epsilon)>0$. Use additional early cost
$$
 D_0= H'-H+(B'-B)+\beta l
        -(d_+^*+d_-^*)l+\delta .
$$
For each old height this is positive for all sufficiently large $H'$. The early interval now ends at $S+\tau$, $\tau=o(1)$ uniformly in $D_0$. Shift the entire physical tail later by $\tau$, so its length is exactly $B'-S$. For now evaluate at $B'+\tau$ with weights $k_{B'}(x-2\sigma B'e_1)$.

In the analogue of (14) the early normalization uses $P+D_0$, and the two branch costs are $A_\sigma(S,B)+d_\sigma^*l$. Formula (14) is applied to each separate branch before taking the maximum. Its total budget parameter is the sum
$$
 A'= A+D_0+(d_+^*+d_-^*)l ,
$$
regardless of possible savings in taking that maximum. The two imbalances in (14) are unchanged by the choice of $b'$. Under the translation of the ball $D$ from (13), the factor containing $S$ and $X$ also stays the same.

The common coefficient in (14) therefore changes by the factor
$$
 e^{A'-B'-(A-B)}(B'/B)^{-\beta}=e^{H'-H+\delta}.
$$
The two normalized functions in each pairing differ from their old versions by $o(1)$ in $L^2$, after identifying the coordinates. Their norms stay bounded, and the old coefficient is at most $C_D e^H$ on the old ball. Cauchy–Schwarz in (13) gives both observations at least
$e^{H'+\delta}(1-4\epsilon-o(1))$,
also for flat initial data and the maximum potential.

Finally rescale time $B'+\tau$ to one and space accordingly. In the long coordinates the required weight is
$k_{B'+\tau}(x-2\sigma\sqrt{B'(B'+\tau)}e_1)$.
It dominates the weight used above times
$$
 \frac{B'}{B'+\tau}\exp(-\tau/2).
$$
Indeed the distance between the centers is at most $\tau$, and minimizing the ratio of two Gaussian densities gives this bound. Thus both thresholds are reached for all sufficiently large members of the old sequence, uniformly for all sufficiently large targets. The cost is at most
$$
 A'=H'+B'+\beta\log B'
        +A-H-B-\beta\log B+\delta .
$$
Taking first the limsup in the target height, then a subsequence attaining the old liminf under (2) (chosen at the outset), and finally letting $\epsilon\downarrow0$ proves the transfer inequality
$$
 \limsup_{H'\to\infty}\big(A_2(H',\sqrt{B'})-2H'\big)
 \le \lambda'-\lambda +\liminf (A-2H). \tag{15}
$$
Here $B/H\to1$ and $B'/H'\to1$. The old sequence may depend on the offset and the deficit. All fixed-accuracy choices, including the lengths and radii in Section 4, precede the subsequence limits.

For each offset write $F_-(\lambda)$ and $F_+(\lambda)$ for the liminf and limsup of the centered joint cost. Both are finite by the independent upper bound and Section 4 applied whenever the cost is at least a fixed amount below the independent value. Always $F_+\le2C_1$. For sufficiently negative offsets the shared upper construction in the prior note gives $F_-<2C_1$. At any offset with this strict inequality, apply (15) to a sequence of almost minimizers attaining $F_-$. It satisfies (2) for some fixed $\eta$. In particular at the same offset $F_+=F_-$. By using (15) in both directions between any two such offsets, $F_-(\lambda)-\lambda$ has a common value $C_2$ there. At every remaining offset the two limits equal $2C_1$, and transfer from a strict offset gives $2C_1\le\lambda+C_2$. This proves the theorem.

The argument concerns the deterministic functional in the question. It makes no assertion about existence of a stochastic large-deviation principle.
