# A sharp conditional profile theorem and a necessary bound for general mixtures

This companion to [the recovery argument](recovery.md) concerns [PC-91125](https://github.com/OpenRSI-Foundation/physics-commons/issues/9764). It gives a necessary rate for arbitrary positive measures. It also identifies exactly the critical profiles for a restricted class that allows discontinuities. The extra hypothesis in that class is substantive.

## 1. Results

Use $p=5/2$, $L=\log(1/\epsilon)$ and let $\nu_L$ be the image of $L\mu_L$ under $x=L\beta$. For a nonnegative measure $\nu$ on $[0,\infty)$ set
$$
 Q(s)=\int e^{-sx}\,d\nu,\qquad
 A(s)=\int x^{3/2}e^{-sx}\,d\nu,\qquad
 D(s)=A(s)-\Gamma(p)Q(s)^p .
$$
Use the same symbols with subscript $L$ for $\nu_L$. Define
$$
 k(a,b)=\left(\int_b^\infty\frac{dx}{\sqrt{(x^2-a^2)(x^2-b^2)}}\right)^{-1},
 \quad 0\le a<b,\qquad k(0,1)=2/\pi,\quad k(1,2)=\kappa_* .
$$

**General necessary condition.** From any feasible sequence with $L\to\infty$ one can extract a vaguely convergent subsequence $\nu_L\to\nu$, with
$$
 (1+\lambda L)P_L(\lambda L)\to\lambda Q(\lambda)
 \quad(\lambda>0),\qquad
 sQ(s)\to1\quad(s\downarrow0),\qquad
 \limsup_{s\downarrow0} s\log|D(s)|\le-2/\pi . \tag{1}
$$
In this formula $P_L$ denotes the original pressure at tolerance $e^{-L}$. If, in addition,
$$
 d\mu_L(\beta)\le C e^{-a_L\beta}\,d\beta,\qquad a_L\to a>0,
$$
then the last bound improves to $-k(a,a+1)$.

**Sharp conditional result.** There is an absolute $\delta_0>0$ such that for every $0<\delta<\delta_0$ the following equivalence holds. Consider feasible families along any sequences $L\to\infty$ with
$$
 d\mu_L(\beta)=e^{-a_L\beta}m_L(L\beta)\,d\beta,\qquad
 a_L\to1,\qquad \limsup_{L\to\infty}\operatorname{Var}(m_L)\le\delta . \tag{2}
$$
Here $\operatorname{Var}$ is the total variation of a function on the open positive half-line, using its distributional derivative. The set of all subsequential limit functions $\lambda\mapsto(1+\lambda L)P_L(\lambda L)$ is precisely
$$
 \left\{\lambda\mapsto\lambda\int_0^\infty e^{-\lambda x}m(x)\,dx:
 \quad m(\infty)=1,\quad \operatorname{Var}(m)\le\delta,\quad
 \limsup_{s\downarrow0}s\log|D_m(s)|\le-\kappa_* \right\}. \tag{3}
$$
Here $D_m$ uses $d\nu=m(x)dx$. Every function in (3) can be obtained along **all** sufficiently large real $L$, with locally uniform convergence on $\lambda>0$. In particular the suprema of limiting pressure discrepancies in this class agree with the suprema attainable by full families. This characterizes the asymptotically constrained class (2), without asserting a bound for the exact finite-$L$ optimizer under a hard variation cutoff.

## 2. Limiting moments

Use the uniform comparability on $[0,b_0 L]$ and the $o(L)$ recovery proved in [Sections 4–9 of Zhang and Cui's note](https://github.com/DelicateNorman/filtration-horizon/blob/b47449ee5957edd682681c918ec4ab062e681310/proof.md). These give $Q_L(\sigma)\le C/\sigma$ for $0<\sigma\le1$, by monotonicity above $b_0$ in the scaled variable. For each fixed real $\sigma>0$ the moments at $\sigma$ are uniformly bounded and have uniformly negligible tails by taking out an exponential at $\sigma/2$. This proves subsequential vague compactness on $[0,\infty)$, including the possibility of an atom at zero. It gives locally uniform convergence of all needed Laplace moments on the open right half-plane. Since $Q_L(\lambda)=L P_L(\lambda L)$, the first limit follows.

For any real $s_n\downarrow0$ choose from the convergent subsequence successively large indices $L_n$ so that $L_n s_n\to\infty$ and $s_n|Q_{L_n}(s_n)-Q(s_n)|\to0$. The $o(L)$ recovery gives $s_n Q(s_n)\to1$. It follows also that $s^p A(s)\to\Gamma(p)$. Indeed the images of $s\nu$ under $x\mapsto sx$ have transforms $sQ(st)\to1/t$ for all $t>0$. Vague compactness and the same tail estimate as before identify their limit as Lebesgue measure by uniqueness of Laplace transforms and allow integration against $x^{3/2}e^{-x}$. In particular $A/Q^p\to\Gamma(p)$.

## 3. Keeping the exponential rate in analytic continuation

Consider the residual
$$
 \mathcal F_L(s)=Q_L(s)(-A_L'(s))-p(-Q_L'(s)) A_L(s).
$$
On $0\le s\le 1/L$ its modulus is at most $C L^{9/2}e^{-L}$, by the measured ratio and the moment bounds at the base in Section 4 of the pinned note. We first use $a_L=0$ for the general case, or the given $a_L>0$ in the improved case. Put
$$
 w=(s+a_L/L)^{-1},\qquad
 G_L(w)=\mathcal F_L(1/w-a_L/L)/(1+w)^9 .
$$
In $\Re w>1$ these are analytic and uniformly bounded. Indeed $\Re(1/w)\ge |w|^{-2}$ and $\Re(1/w)\le1$. For $a_L=0$, splitting the exponential at its half real part gives moment bounds $C_j(\Re(1/w))^{-1-j}$ by Section 2. In the shifted case the same bounds follow directly from $d\nu_L(x)\le C e^{-a_L x/L}dx$. Thus both products in the residual grow at most as $C |w|^9$. On the real slit $[L/(a_L+1),L/a_L]$, interpreted as going to infinity if $a_L=0$, the modulus of $G_L$ is at most $C e^{-L}$.

For completeness, transform by $\zeta=L/(w-1)$. This maps the domain to a right half-plane with slit $[\alpha_L,\beta_L]$ where
$$
 \alpha_L=\frac{a_L}{1-a_L/L},\qquad
 \beta_L=\frac{a_L+1}{1-(a_L+1)/L}.
$$
For $0<\alpha<\beta$, the harmonic measure of that slit has the potential representation given in Section 3 of the recovery argument with endpoints $\alpha,\beta$ and density $k(\alpha,\beta)/(\pi\sqrt{(v^2-\alpha^2)(\beta^2-v^2)})$. The same arcsine derivative calculation gives boundary values zero on the imaginary axis, one on the slit and vanishing at infinity. In particular its value for $x>\beta$ is
$$
 \omega_{\alpha,\beta}(x)=k(\alpha,\beta)
 \int_x^\infty\frac{du}{\sqrt{(u^2-\alpha^2)(u^2-\beta^2)}}.
$$
For $\alpha=0$ the harmonic function is $(2/\pi)\Re\arcsin(\beta/\zeta)$ with the branch real and positive for $\zeta>\beta$. It has the same displayed integral on that ray. The boundary point at zero can be ignored for bounded harmonic comparison, for example by mapping the half-plane into a disk and adding an arbitrarily small positive harmonic logarithmic barrier singular at the exceptional point. The two-constants estimate for the bounded $G_L$ thus gives $|G_L(w)|\le C\exp(-L\omega_{\alpha_L,\beta_L}(\zeta))$.

For fixed real $0<s<1$ we have $w\to1/s$, $\zeta\sim L/(1/s-1)$, and $L\omega_{\alpha_L,\beta_L}(\zeta)\to k(a,a+1)(1/s-1)$, with $a=0$ in the general case. The constant $k$ is continuous here by the substitution $u=\beta/\sin\theta$. Passing to the limit gives
$$
 |\mathcal F(s)|\le C(1+1/s)^9 e^{-k(a,a+1)(1/s-1)}.
$$
Finally $(A/Q^p)'=-\mathcal F/Q^{p+1}$. Integrate from zero using Section 2 and $Q(s)\sim1/s$. Integrals of a fixed power times $e^{-k/s}$ are bounded by another fixed power times the same exponential. This proves (1) and its improvement.

In (2), mass one implies that the average of $m_L(L\beta)$ against the probability density $a_L e^{-a_L\beta}$ equals $a_L$. Thus $|m_L-a_L|\le\operatorname{Var}(m_L)$ almost everywhere, giving the required envelope with $a=1$. Helly compactness on compact subintervals now gives $d\nu=m(x)dx$ with $\operatorname{Var}(m)\le\delta$. The limit $m(\infty)$ exists by bounded variation and is 1 by $sQ(s)\to1$. This proves the necessary half of (3).

## 4. Variation-preserving approximation of the forcing

It remains to recover a profile in (3) when $b=dm$ is a finite signed measure, possibly singular. Take right-continuous representatives. With $m_0=m(0+)$, the formulas of Section 2 of the recovery argument hold for measures, replacing $\int_0^x$ by integration over $(0,x]$. The operator $J$ now acts by averaging dilations. Specifically, $J\delta_t$ for $t>0$ is the probability measure on $x>t$ with density
$$
 \tfrac32\, t\, x^{-2}\sqrt{1-t/x}.
$$
Hence $J$ maps finite signed measures into $L^1$ with norm at most one. The isometry to the log variable sends it to convolution with the same $K$ as before. The Wiener inverse on $L^1$ acts on finite measures as well, by convolution with $\delta_0$ plus an $L^1$ kernel. In particular $\Phi(b)=b-JN_{m_0}(b)$ is invertible locally in the variation norm near zero. Put $f=dH=\Phi(b)$.

First assume a strict margin in (3). We claim there exist finite sums $H_j$ of the forcings in Section 4 of the recovery argument, all with $a>\kappa_*$, preserving both boundary values, such that $f_j=H_j'\,dx$ converge to $f$ against bounded continuous tests and
$$
 \limsup_j\|f_j-f_{\rm ac}\|_{\rm TV}\le\|f_{\rm sing}\|_{\rm TV}. \tag{4}
$$
The subscripts denote the absolutely continuous and singular parts. We give the details because an approximation in the norm of measures is impossible for a nonzero singular part.

As in Section 5 of the recovery argument, subtract the smooth exponent-$p$ component to arrange zero values at both ends. The same radial Fourier gap proof works for bounded $H_0$ with a measure derivative, since it uses only Gaussian integrals. Write $F(r)=H_0(r^2)$ and $g(re)=F(r)/r$ on $\mathbb R^6$. The change of variable between the two positive half-lines preserves the variation norm and both parts of the Lebesgue decomposition. Multiplying by the physical cutoff $\chi(r/M)$ used there costs $o(1)$ in the variation norm of $dF$ as $M\to\infty$. Indeed the term $(\chi-1)dF$ tends to zero in variation by dominated convergence and the cutoff derivative is estimated exactly as for an integrable derivative.

For the subsequent smoothing, choose the Schwartz approximate identity $\psi_\epsilon$ to be nonnegative as well as radial and band limited, for example the normalized square of a real radial band-limited Schwartz function. For **any** finite signed measure $\sigma$ on the radial half-line define $F_\sigma(r)=\sigma((0,r])$. Let $S_\epsilon\sigma$ be the derivative measure in $r$ of
$$
 r\int_{\mathbb R^6}\psi_\epsilon(y)
          \frac{F_\sigma(|re-y|)}{|re-y|}\,dy .
$$
It satisfies
$$
 S_\epsilon\sigma\ \to\ \sigma\ \text{against bounded continuous tests},
 \qquad
 \limsup_{\epsilon\downarrow0}\|S_\epsilon\sigma\|_{\rm TV}
       \le\|\sigma\|_{\rm TV}. \tag{5}
$$
If $\sigma$ has an $L^1$ density then convergence holds in variation norm.

Here is a proof of (5). For a fixed translation $y$ at angle $\theta$ the variation of $rF_\sigma(d)/d$, $d=|re-y|$, is at most $4\|\sigma\|_{\rm TV}/\sin\theta$ by the two monotone branches of $d$ and the variation of $r/d$. This bound is integrable in angle. Suppose first that $\sigma$ is supported in $[c,C]$ with $0<c<C<\infty$. For $|y|<c/4$ only the increasing branch contributes where $d\ge c$, with $r\ge3c/4$. There $r/d=1+O(|y|/c)$ and its variation on that ray is $O(|y|/c)$, as seen also by differentiating the ratio. The transported measure comes from the map
$$
 d\ \mapsto\ e\cdot y+\sqrt{d^2-|y|^2+(e\cdot y)^2},
$$
which converges uniformly to the identity on $[c,C]$, with derivative tending uniformly to one. Thus the weighted transport of $\sigma$ converges weakly with norm at most $(1+o(1))\|\sigma\|_{\rm TV}$. The product-rule term from differentiating $r/d$ is $o(1)$ in variation. For a smooth density the transported measures converge also in variation. Average with the nonnegative $\psi_\epsilon$, using the angular bound for the tails. Truncation of a general finite measure to compact subintervals and $L^1$ approximation of densities give all assertions. The argument also bounds $\|S_\epsilon\|$ uniformly, which permits the cutoff error above to vanish in a diagonal sequence.

Apply $S_\epsilon$ separately to the absolutely continuous and singular parts. Its action on the latter has norm at most the singular mass plus $o(1)$ by (5). Its action on the former converges in norm. At the same time the cutoff followed by this smoothing produces a compact smooth spectrum outside the required gap. The Bessel integral can therefore be approximated in the derivative norm by finite sums exactly as in Section 5 of the recovery argument. Restoring the subtracted smooth component proves (4) and the claimed weak convergence. All the measures in the approximation are uniformly tight in total variation on $(0,\infty)$. This follows directly from the compact-support step of (5) and approximation, or by weak convergence and the corresponding total variation norm bounds applied to each part.

## 5. Continuity of the inverse on these approximations

The following argument avoids requiring an inverse function theorem in a weak topology. Let $S=(I-pJ)^{-1}$ on measures and put
$$
 N_{m_0}(b)=p m_0^{p-1}b+N_{\ge2}(b).
$$
The equation to solve for a given $f$ is the fixed point equation
$$
 b=S\left[f+p(m_0^{p-1}-1)Jb+J N_{\ge2}(b)\right]. \tag{6}
$$
Choose a sufficiently small fixed ball about zero in variation norm. On that ball the convolution series for $N_{\ge2}$ is uniformly Lipschitz with constant $O(\text{radius})$ for $m_0$ close to one. Since $S$ is bounded, the right side is a contraction with constant at most $1/2$ once the radius and $|m_0-1|$ are sufficiently small. For $\delta_0$ small enough it maps the ball to itself for both $f$ and all sufficiently late $f_j$, since $|m_0-1|\le\delta$, $\|f\|=O(\delta)$ and (4) implies $\limsup\|f_j\|\le\|f\|$. Denote the solutions by $b$ and $b_j$. The first is the original $dm$ by uniqueness. For the approximations $b_j$ has a density by the equation $b_j=f_j+JN_{m_0}(b_j)$.

For clarity, the fixed points converge against bounded continuous tests with uniformly tight total variations. Indeed for each fixed number of iterations starting from zero this is true by induction. Additive convolutions of bounded tight weakly converging signed measures preserve these properties by product approximation on compact sets. The log-coordinate convolution operators $S$ and $J$ preserve them by ordinary convolution against fixed finite kernels. Uniform convergence of the power series and the geometric error bound on the iterations pass the assertion to the solutions. Moreover $J$ takes such converging sequences into norm-converging sequences in $L^1$. To see this use norm continuity of $t\mapsto J\delta_t$ for $t>0$ by dilation continuity on $L^1$. Approximate the map uniformly on a compact interval by finite sums of continuous scalar functions times fixed vectors, controlling the remaining measure tails by tightness. Thus $JN_{m_0}(b_j)\to JN_{m_0}(b)$ in norm.

It now follows from (4) that
$$
 \limsup_j\|b_j\|_{\rm TV}\le
 \|f_{\rm sing}\|_{\rm TV}+\|f_{\rm ac}+JN_{m_0}(b)\|_{\rm TV}
 =\|b\|_{\rm TV}.
$$
The reverse lower limit holds by weak convergence. The resulting densities $m^{(j)}$ have Laplace transforms converging locally uniformly to $Q$, since $s Q_j(s)=m_0+\widehat b_j(s)$. They also have limit one at infinity by the boundary value of $H_j$.

For each finite sum, use the products and inverse from Sections 3–6 of the recovery argument. The finite-$L$ forcing converges to that sum in derivative norm, so the corresponding derivative norms converge to $\|b_j\|_{\rm TV}$. The physical normalization has density
$$
 \frac{d_L}{Z_L}\,e^{-d_L\beta}m^{(j,L)}(L d_L\beta),
 \qquad Z_L=\int_0^\infty e^{-v}m^{(j,L)}(Lv)\,dv,\quad d_L,Z_L\to1 .
$$
Dilation preserves variation and the prefactor tends to one. Choose thresholds in the diagonal construction also ensuring that the variation exceeds $\|b_j\|_{\rm TV}$ by at most $1/j$ and $|d_L-1|\le1/j$ on the $j$th stage. This proves (2). The endpoint rate is reached by first dilating $m(cx)$ for $c>1$ and then letting $c\downarrow1$, preserving variation throughout. This completes the proof of (3).

The general part of (1) allows measures with no common exponential envelope or small-variation representation. Extending the equivalence from (2) to that class remains necessary for an unrestricted answer.
