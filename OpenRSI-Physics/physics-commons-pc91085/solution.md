# Geometric accumulation with a fixed amplitude at the cosmological growth bound

**Answer to [PC-91085](https://github.com/OpenRSI-Foundation/physics-commons/issues/9503).** Yes. For every sufficiently small positive perturbation and every minimizer, there is a finite $A>0$ such that, for the indexing and the actual bias $d$ of that minimizer,

$$
 \ell_{2n}=A\rho^n(1+O(\rho^n)),\qquad
 \ell_{2n+1}=Ar\rho^n(1+O(\rho^n)),\qquad \rho=rs.
$$

The constants are for a fixed perturbation. The error bounds do not require a limit in the perturbation parameter.

[Zhang and Cui, proposal #9503](https://github.com/OpenRSI-Foundation/physics-commons/issues/9503) and their [pinned note](https://github.com/DelicateNorman/growth-switching-law/blob/6e0154acc3878c11f740a7204fa68c6fb7a006c7/proof.tex) gave the transition law, a frozen candidate and the equations for any interior limiting pair. There are two further steps. First, all complete oscillatory limits must be rescalings of the same solution. Second, even after the ratio limits have been identified, their product could drift. An inverse estimate for a linear operator on sequences excludes this drift.

## The variational input and a correction

Use the notation of the question. We rely on the coercivity, feasible perturbation and compactness arguments in Sections 3–4 of the pinned note. In particular minimizers exist and approach the reference in $C^2$, with $\|a-a_*\|_2=O(\varepsilon^{7/4})$. The acceleration is free at both ends. The terminal position and velocity are prescribed.

A correction is needed in the formula for the switching function in [Section 5 of that version](https://github.com/DelicateNorman/growth-switching-law/blob/6e0154acc3878c11f740a7204fa68c6fb7a006c7/proof.tex#L171-L192). Use multipliers $\lambda\ge0,\gamma,\alpha,b,c$ for $p'(T)$, $p(T)$, the integral of $a$, $a(T)$ and $a'(T)$, respectively. Here minimizing $p'(T)$ is equivalent to minimizing $D(T)$. With $\chi''=C\chi/a$, $\chi(T)=\lambda$, $\chi'(T)=-\gamma$, put $G=\alpha-Cp\chi/a^2$. Linearizing $p''=Cp/a$ and integrating against $\chi$ gives the differential

$$
 \int_0^T G(t)h(t)\,dt+b h(T)+c h'(T)
$$

for a variation $h$ of $a$. Since $j=a'''$, one has

$$
 h(t)=\tfrac12 t^2h''(0)+\int_0^t\tfrac12(t-s)^2\Delta j(s)\,ds .
$$

Consequently the coefficient of $\Delta j(s)$ is

$$
 \phi(s)=\tfrac12 b(T-s)^2+c(T-s)+\int_s^T\tfrac12(t-s)^2G(t)\,dt .
$$

In particular the endpoint terms in the pinned formula need one additional integration. The coefficient of the free $h''(0)$ is $\phi(0)$, so $\phi(0)=0$. The finite-list multiplier argument in Section 5 applies to this corrected differential: the remaining inequalities have slack by $C^2$ convergence, and the convex variations of the third derivative have the same pointwise range. Hence $j=-\operatorname{sgn}\phi$ wherever $\phi\ne0$, almost everywhere.

For clarity, the change leaves $\phi'''=-G$ intact. The corrected terminal data give $\phi''(T)=b$ and $\phi'(T)=-c$. For normalized multipliers pass to any convergent subsequence as the perturbation tends to zero. The switching functions converge in $C^5$, since $G$ converges in $C^2$. A nonzero limit on an interval would force $j$ to be a constant saturated control there, contradicting the strict interior reference by integration and $C^2$ convergence. Thus the limit is zero, $b,c\to0$, and in the limit $Cp_*\chi=\alpha a_*^2$. If $\lambda$ vanished in the limit, evaluating at $T$ would give $\alpha=0$, then $\chi=0$ and $\gamma=0$, contradicting normalization. We may rescale to $\lambda=1$. In particular the limiting $\chi$ is strictly positive.

This supplies the input to Sections 6–8 of the pinned note. We use their interior interval, terminal mismatch argument and infinitely many switches. To see why the local equation is unchanged, differentiate $-G$ three times. The coefficient of $j$ is $-2Cp\chi/a^3$. All remaining terms are Lipschitz at $\tau$, since $a''$ is Lipschitz and the third derivatives of $p,\chi$ involve only $a'$ and lower derivatives of $a$. On the interior the switching function vanishes, so the remaining term at $\tau$ equals $2Cp(\tau)\chi(\tau)d/a(\tau)^3$. This gives (G2) below. The bias is in $[0.022,0.023]$ for all sufficiently small perturbations by the limit in Section 2 of the pinned note.

The following global comparison uses the certified pair from the proposal. The appendix gives another integer check of its existence and signs. In the comparison and the rate estimate the symbols used locally for endpoints and matrices are independent of the multipliers above.

## Rigidity of the rescaled switching law

**Global step for [PC-91085](https://github.com/OpenRSI-Foundation/physics-commons/issues/9503).** Fix one sufficiently small positive perturbation and one minimizer. For its actual bias $d$, let $(r,s)$ be the certified pair in the question. Then

$$
\frac{\ell_{2n+1}}{\ell_{2n}}\longrightarrow r,\qquad
\frac{\ell_{2n+2}}{\ell_{2n+1}}\longrightarrow s .
\tag{G1}
$$

The proof gives convergence into the specified local box. The summability of the ratio errors, needed for a positive finite asymptotic amplitude, is a separate step.

## 1. Input and nondegenerate limits

We use the switching function and transition established in [Zhang and Cui, §§5–8](https://github.com/DelicateNorman/growth-switching-law/blob/6e0154acc3878c11f740a7204fa68c6fb7a006c7/proof.tex), with the endpoint correction above. Divide $\phi(\tau+x)$ by their positive constant $k$ and call the result $u(x)$. For small $x>0$,

$$
u^{(6)}=\operatorname{sgn}u+d+O(x)\quad\text{a.e.},\qquad
u^{(j)}(0)=0\quad(0\le j\le5).
\tag{G2}
$$

Here $u\in W^{6,\infty}$ locally up to zero, $|d|<1$, zeros are isolated on the positive side and switches accumulate at zero. On nonzero intervals $j=-\operatorname{sgn}u$. Thus $u$ is positive between $\ell_{2n+1}$ and $\ell_{2n}$, up to possible isolated zeros. We also use the self-similar solution from §§8–9 of that note. Its role will be to provide a comparison family, with no assumption that the actual ratios converge.

Restrict to a neighborhood where $|u^{(6)}|\le N$ and $u\,u^{(6)}\ge m_0|u|$ for fixed $N<\infty$, $m_0>0$. Write
$$
\mathcal E(u)=u u^{(5)}-u'u^{(4)}+u''u'''.
$$
Since $\mathcal E'=u u^{(6)}+(u''')^2$, this quantity is positive and strictly increasing for $x>0$. The dyadic estimate of Zhang and Cui, §6, gives
$$
\mathcal E(u)(x)\ge c x^7,\qquad c>0. \tag{G3}
$$
Indeed a segment with $e\le\mathcal E\le2e$ has length at most $C e^{1/7}$. After scaling length by $e^{1/7}$ and height by $e^{6/7}$ the integral of the absolute value of the scaled function is at most $1/m_0$. On any unit subinterval it is bounded below by a positive constant. Otherwise the bounded sixth derivative and bounded integral give compactness in $C^5$ there by bounding the degree-five Taylor polynomial in $L^1$, and the limit would vanish despite scaled energy at least one. Counting unit intervals proves the segment estimate. Summing it for $e=2^{-n-1}\mathcal E(u)(x)$ gives (G3).

There is also a constant $K>1$ such that consecutive switches $a<b$ sufficiently close to zero satisfy $b\le Ka$. In fact, multiply by the sign on that interval. In the sixfold integral from zero to $b$, the contribution on $(a,b)$ is at least $m_0(b-a)^6/720$, while the preceding contribution has magnitude at most $N[b^6-(b-a)^6]/720$. Their sum is zero. Hence $a/b\ge1-(N/(N+m_0))^{1/6}>0$.

For any sequence $\lambda_i\downarrow0$ the rescalings $u_i(x)=\lambda_i^{-6}u(\lambda_i x)$ have a subsequence converging in $C^5$ on every compact subset of $[0,\infty)$ to a function $W$. This follows from the zero initial data and uniform sixth-derivative bound. Inequality (G3) passes to the limit. Zeros of $W$ at positive $x$ are isolated by Rolle's theorem, since an accumulation would make the entire jet through order five vanish. On every compact interval avoiding these zeros the signs stabilize, so (G2) gives
$$
W^{(6)}=\operatorname{sgn}W+d\quad\text{a.e. on }(0,\infty).
\tag{G4}
$$
For every $y>0$ the interval $[y,Ky]$ contains a zero of $W$, by taking limits of rescaled switches in that compact interval. In particular $W$ has zeros arbitrarily far to the right, and it cannot vanish identically on any initial interval.

## 2. A comparison lemma at a contact

It is convenient to extend solutions by zero to the left of their departure times. Write $\mathrm{Sign}(0)=[-1,1]$ and use the singleton sign elsewhere. These extensions solve the differential inclusion
$$
Y^{(6)}\in \mathrm{Sign}(Y)+d \quad\text{a.e.} \tag{G5}
$$
The zero function is a solution because $|d|<1$. All derivatives through order five match at each departure. In the following lemma use solutions of (G5) in $W^{6,\infty}$ on a finite interval $[a,b]$ which are at rest at $a$.

**Contact lemma.** Let $Z=Y_1-Y_2$ and suppose $Z(b)=Z'(b)=0$. If $Z''(b)=0$, the solutions coincide on $[a,b]$. If $Z''(b)>0$, then $Z^{(j)}(b)\ge0$ for $j=3,4,5$. If $Z''(b)<0$ all three inequalities reverse.

To prove this, prescribe for each solution its own values of $Y,Y',Y''$ at both endpoints. Among $H^3$ functions with those traces it is the unique minimizer of
$$
\int_a^b \left(\tfrac12(Y''')^2+|Y|+dY\right)\,dx.
$$
Indeed the subgradient $Y^{(6)}-d\in\mathrm{Sign}(Y)$ cancels the linear variation of the first term by three integrations by parts. The remaining lower bound on the cost increase is half the squared $L^2$ norm of the change in the third derivative, strictly positive for any nonzero change with the prescribed traces. This proves the first assertion.

For $\eta>0$ replace $|Y|$ by $\sqrt{Y^2+\eta^2}$, retaining the same endpoint data for each solution. The unique minimizers exist by coercivity with fixed traces and weak lower semicontinuity. They solve
$$
Y_\eta^{(6)}=f_\eta(Y_\eta)+d,\qquad
f_\eta(y)=y/\sqrt{y^2+\eta^2}.
$$
In particular their sixth derivatives are uniformly bounded. Since the two integrands differ by at most $\eta$, the preceding strict cost estimate gives convergence in $H^3$ to the respective original solutions. The sixth-derivative bound and the bounded $H^3$ norms give compactness in $C^5$ by the same Taylor-polynomial argument as before. Thus the convergence holds in $C^5$.

The difference $Z_\eta$ satisfies $Z_\eta^{(6)}=A(x)Z_\eta$ for a continuous $A\ge0$, by averaging $f_\eta'$ on the line segment between the two values. Let $R_i(x)$, $0\le i\le5$, be the rows of the six-by-three matrix propagating the unconstrained initial derivatives of orders $3,4,5$ to the full jet, with initial derivatives of orders $0,1,2$ set to zero. Its first three rows start at zero and the last three at the identity. The row equations are
$$
R_i'=R_{i+1}\ (0\le i<5),\qquad R_5'=A R_0.
$$
All ordered three-row determinants $D_{ijk}=\det(R_i,R_j,R_k)$, $i<j<k$, are nonnegative. Indeed, differentiating a determinant increments one index at a time, with repeated rows giving zero. The replacement of row $5$ by row $0$ has a positive permutation sign because it passes two rows. Thus the determinants satisfy a linear system with nonnegative coefficients and initial data, with $D_{345}(a)=1$. Positivity of its integral iteration gives nonnegativity. Moreover $D_{012}(b)>0$ because the increments from $(0,1,2)$ can reach $(3,4,5)$ without a repeated index, by increasing the largest index first and then the others. Iterating along such a path gives a strictly positive term.

At $b$, by the common contact values and the preserved second derivatives,
$$
Z_\eta^{(j)}(b)=\frac{D_{01j}(b)}{D_{012}(b)}Z''(b),\qquad j=3,4,5.
$$
This follows by expanding $R_j$ in the first three rows. Taking the $C^5$ limit proves the contact lemma. The minor calculation is an instance of the cyclic positivity mechanism studied by [Ben-Avraham, Sharon, Zarai and Margaliot](https://arxiv.org/abs/1807.02779). The regularization here avoids requiring an integrable secant coefficient for the discontinuous sign law.

### Consequences to the right of contact

If $Z''(b)>0$ and the two solutions continue, $Z$ is positive immediately to the right. While positive it has $Z^{(6)}\ge0$ by monotonicity of the graph in (G5). Integrating from the ordered jet gives $Z(x)\ge Z''(b)(x-b)^2/2$, so the order persists forever, with all derivatives through order five nonnegative. The reversed conclusion holds for $Z''(b)<0$.

In particular every positive zero of $W$ is simple. Compare to the zero solution at a hypothetical multiple zero. Equality of the second derivatives would force a zero past, violating (G3). Otherwise the strict future order excludes further zeros. The same simplicity argument applies to any solution departing from rest with nonzero past before the zero and arbitrarily distant future zeros.

## 3. Strict order against a self-similar solution is impossible

Let $P$ be the genuine self-similar solution for the certified pair $(r,s)$ and bias $d$. In the convention of the problem $P>0$ on $(r,1)$, $P<0$ on $(rs,r)$ and $P(\rho x)=\rho^6P(x)$, $\rho=rs$. Extend by this scaling to all $x>0$ and by zero to $x\le0$. The construction in [Zhang and Cui, §§8–9](https://github.com/DelicateNorman/growth-switching-law/blob/6e0154acc3878c11f740a7204fa68c6fb7a006c7/proof.tex) gives (G5) and shows that there are no additional zeros. All its positive zeros are simple, also by Section 2. Fix any translation $c_0$ and put
$$
P_\theta(x)=e^{6\theta}P(e^{-\theta}(x-c_0)),\qquad
\theta\in\mathbb R/H\mathbb Z,\qquad H=-\log\rho.
$$
In the variable $\log(x-c_0)$ these signs are translates of the same periodic sign function, positive on one proper interval of the circle. For each $0\le j\le5$ the functions
$$
(x-c_0)^{j-6}P_\theta^{(j)}(x)
$$
are continuous periodic functions of $\log(x-c_0)-\theta$. In particular they depend uniformly continuously on phase, uniformly in $x>c_0$.

Let $\mathcal A$ consist of phases such that at some $b>\max(0,c_0)$, all six jet inequalities $W^{(j)}(b)>P_\theta^{(j)}(b)$ hold. This set is open and all those inequalities persist to the right by monotonicity of (G5). We show it must be empty.

If nonempty, choose two distinct phases $\theta_1,\theta_2\in\mathcal A$. Their positive sign intervals on the log circle have a union longer by some fixed $\Delta>0$ than either single positive interval. For any $\theta\in\mathcal A$, beyond a time depending on the three phases,
$$
\operatorname{sgn}W\ge
\max(\operatorname{sgn}P_{\theta_1},\operatorname{sgn}P_{\theta_2},
     \operatorname{sgn}P_\theta)
$$
almost everywhere. Write $y=x-c_0$. For all sufficiently large $y$, the interval
$$
c_0+e^{-2H}y\le t\le c_0+e^{-H}y
$$
is beyond that time and spans one whole log period. On this interval the difference $\operatorname{sgn}W-\operatorname{sgn}P_\theta$ equals $2$ on a set of log length at least $\Delta$, and hence on a set of ordinary length at least $e^{-2H}y\Delta$. It is nonnegative throughout the ordered future. Integrate (G4) minus the equation for $P_\theta$ from the ordering time, dropping nonnegative initial terms and using $x-t\ge(1-e^{-H})y$ on the displayed interval. This gives, for $j=0,\ldots,5$,
$$
W^{(j)}(x)-P_\theta^{(j)}(x)
\ \ge\ \frac{2e^{-2H}\Delta(1-e^{-H})^{5-j}}{(5-j)!}\,y^{6-j}. \tag{G6}
$$
The threshold for $y$ may depend on $\theta$, but the six strictly positive coefficients do not. By uniform continuity in phase, every phase sufficiently close to any $\theta\in\mathcal A$ belongs to $\mathcal A$, with a common positive neighborhood radius. In particular $\mathcal A$ is closed as well as open. It would therefore be the whole phase circle.

Finitely many translates of the open positive sign interval cover that circle. Taking the largest of their ordering times gives $W>0$ forever after, contradicting the arbitrarily distant zeros of $W$. This proves emptiness. The same argument applied to $-W,-P$ with bias $-d$ rules out strict order in the opposite direction.

## 4. Rigidity by matching a single zero and slope

Choose any positive zero $b$ of $W$ and a positive zero $z$ of $P$ with the same sign of derivative. Both derivatives are nonzero. Let
$$
\alpha=\left(\frac{W'(b)}{P'(z)}\right)^{1/5}>0,\qquad c_0=b-\alpha z,\qquad
Q(x)=\alpha^6P((x-c_0)/\alpha).
$$
Thus $Q=P_\theta$ for $\theta=\log\alpha$ and the two solutions have equal value and derivative at $b$. Use the contact lemma starting before both departure times.

If $W''(b)>Q''(b)$, we have strict value order for every $x>b$ and weak order of the other derivatives. At any later switch of $Q$ the value $W$ is strictly positive. On a nonempty neighboring interval $Q$ is negative while $W$ is positive. The difference of sixth derivatives is two there, making the order strict in all six jet components after the interval. This contradicts Section 3. The reverse inequality is excluded by the same argument. Thus $W''(b)=Q''(b)$ and the contact lemma gives equality on the entire preceding interval.

The departure times must now agree, since $W$ has no initial zero interval by (G3) and $P$ has none by construction. Hence $c_0=0$. Equality propagates to all future times. At the common simple zero the derivative fixes the next sign, so both functions solve the same constant sixth-derivative equation with the same jet until the next zero. Iterate over the simple zeros, which cannot accumulate at finite positive time. Thus every limit $W$ is exactly a dilation of $P$.

## 5. Returning to actual switches

Take $\lambda_i=\ell_{2n_i}$ for any sequence $n_i\to\infty$ and pass to a convergent subsequence of the rescalings. The limit has a zero at one. It is simple by Section 2. The rescaled functions converge in $C^1$, so their derivatives near this zero eventually have the strict sign of the limiting derivative. Since the switch at one passes from positive to negative, the limiting derivative is negative. Among the dilations of $P$ the zero at one with that orientation fixes the phase modulo $H$. Thus the next two smaller zeros are $r$ and $rs$.

Choose a compact interval containing these three zeros in its interior and no other limiting zeros, with positive left endpoint. Take disjoint small neighborhoods of them where the limiting derivative stays nonzero. Uniform convergence away from those neighborhoods excludes any other zeros there. Within each neighborhood $C^1$ convergence and opposite endpoint signs give precisely one zero, a switch, converging to the corresponding limiting zero. It follows that
$$
\ell_{2n_i+1}/\ell_{2n_i}\to r,\qquad
\ell_{2n_i+2}/\ell_{2n_i}\to rs
$$
along this subsequence. Every subsequence admits this same conclusion, proving (G1). Since the certified fixed point is strictly interior to the box by the strict contraction-into-the-interior estimates of Zhang and Cui, the actual ratios eventually enter and stay in that box.

## Context

[Borisov's limit-cycle result](https://geodesic.mathdoc.fr/item/SM_1996_187_12_a0/) counts families of self-similar solutions in the unbiased Fuller problem. The argument above uses existence of the specified biased comparison solution, and compares it with every complete oscillatory limit. A count of periodic families alone would not justify that comparison. This global step uses the fixed-minimizer law (G2) only through its vanishing rescaled error and the uniform sign and magnitude bounds near the junction.

## From the ratios to the actual distances

We prove a rate for the switches, which rules out a cumulative drift of scale. We use the last conclusion only to enter a small neighborhood. In fact the argument below applies if the two ratios eventually stay within $0.000260$ of the centers in the question. It allows any error bounded by a constant times $x$ in the sixth derivative after normalization.

Set $u_i=\ell_{i+1}/\ell_i$, $v_{2n}=r$, $v_{2n+1}=s$, and $z_i=\log(u_i/v_i)$. Drop an even number of initial switches so the neighborhood condition holds. Use the sign convention of [Zhang and Cui, Section 8](https://github.com/DelicateNorman/growth-switching-law/blob/6e0154acc3878c11f740a7204fa68c6fb7a006c7/proof.tex). If $Y_{i,j}=\prod_{k=0}^{j-1}u_{i+k}$, integration from rest to a switch gives

$$
 0=1+(-1)^i d+
  2\sum_{j\ge1}(-1)^j[1-(1-Y_{i,j})^6]+O(\ell_i).
$$

Indeed, multiply the normalized sixfold integral by $720(-1)^i/\ell_i^6$. Each sign reversal adds twice the signed integral over a prefix, whose relative weight is $1-(1-Y)^6$. The accumulated error is $O(\ell_i)$ by the kernel bound. The same equation for the alternating reference ratios $v$ is exact, by the two equations for $F$ (expand the sixth power and sum each geometric series).

Interpolate each ratio by $u_i(t)=v_i\exp(tz_i)$ for $0\le t\le1$. The geometric interpolation stays inside the box. Let $Y_{i,j}(t)$ denote the corresponding product and put $g(y)=y(1-y)^5$. Subtract the two equations, divide by $-12$ and apply the fundamental theorem of calculus. This yields a fixed linear equation for the particular error sequence,

$$
 (\mathcal A z)_i
  =\sum_{j\ge1}(-1)^{j+1}\left(\int_0^1g(Y_{i,j}(t))\,dt\right)
              \sum_{k=0}^{j-1}z_{i+k}=O(\ell_i).
$$

The integrated coefficients are held fixed when applying the operator. The absolute convergence estimate is a constant times $\sum j(3/5)^j$. We will invert locally in the following sense.

### A rational bound for the operator

Group consecutive entries into blocks $X_n=(z_{2n},z_{2n+1})$. On two-sided sequences use
$\|X\|_q=\sup_{n,a}q^n |X_{n,a}|$ with $a=0,1$.
A matrix entry $(a,b,t)$ acts from component $b$ at block $n+t$ into component $a$ at block $n$. Thus its absolute row-sum weight is $q^{-t}$. For coefficients varying with $n$ take the supremum over rows and $n$.

Let $A$ be the constant convolution obtained by replacing each ratio with its parity center $c_0=0.583030,c_1=0.568513$ and stopping at $j=40$. Specifically, for row $a$, add the number

$$
 (-1)^{j+1}g\left(\prod_{h=0}^{j-1}c_{(a+h)\bmod 2}\right)
$$

to entry $(a,(a+k)\bmod2,\lfloor(a+k)/2\rfloor)$ for each $0\le k<j$. Extend $\mathcal A$ to negative block rows by $A$.

A finite left multiplier $B$ is specified in the first table of check.py. Each of the 17 rows there gives a two-by-two matrix in row order divided by $10^7$, for shifts $-5$ through $11$. The following are strict upper bounds, verified using only rational arithmetic,

$$
\begin{array}{c|ccc|c}
q&\|B\|_q&\|\mathcal A-A\|_q&\|I-BA\|_q&\|I-B\mathcal A\|_q\\\hline
1 &321&0.00259&0.00006&0.84\\
2 &278&0.00140&0.00003&0.40\\
[3,3.1]&312&0.00117&0.00015&0.38
\end{array}
$$

Here are reproducible details. Bound every product by the products using $c_a\pm0.000260$. For $g$ take the endpoint values and the value at $1/6$ when included, since $g'(y)=(1-y)^4(1-6y)$. For each $j,k$ use the maximum absolute difference from the central value. The omitted row sum is bounded by $\sum_{j>40} j(3/5)^j$ because all shifts in $\mathcal A$ are nonnegative. Compute $I-BA$ by finite convolution before taking absolute values. For the last weight range maximize each shift weight over the two endpoints. The last column follows by the triangle inequality and submultiplicativity. The numerical design of the multiplier is immaterial to the certificate.

### Excluding drift

Set $X_n=0$ for $n<0$ and let $Y=\mathcal A X$ on the full line. In nonnegative rows $Y_n=O(\ell_{2n})$. In negative rows it has finite support, since there the stencil is $A$. In particular $Y$ belongs to both weight classes $1$ and $2$, as $\ell_{2n}=O((3/5)^{2n})$. By the unweighted contraction estimate,

$$
 X=\sum_{j\ge0}(I-B\mathcal A)^j B Y
$$

in the unweighted space. The identical partial sums converge in the weight-$2$ space too, so their coordinatewise limits agree. This gives $z_{2n},z_{2n+1}=O(2^{-n})$. In particular

$$
 A_{\rm dist}=\ell_0\exp\left(\sum_{i\ge0}z_i\right)>0,
 \qquad \ell_{2n}=A_{\rm dist}\rho^n(1+O(2^{-n})).
$$

Now $Y$ also has finite norm for $q=1/\rho\in[3,3.1]$. Applying the same argument again gives $z_{2n},z_{2n+1}=O(\rho^n)$. Summing from the indicated indices to infinity proves

$$
 \ell_{2n}=A_{\rm dist}\rho^n(1+O(\rho^n)),\qquad
 \ell_{2n+1}=A_{\rm dist}r\rho^n(1+O(\rho^n)).
$$

Restoring the discarded initial pairs rescales the positive constant. The rate is for each fixed minimizer and fixed sufficiently small positive $\varepsilon$.

## Appendix. Uniqueness of the admissible stationary pair and exclusion of degenerate switches

Section numbering restarts here. This independent certificate also checks the comparison solution used in (G1). Fix a sufficiently small positive perturbation and a minimizing history in [the problem](https://github.com/OpenRSI-Foundation/physics-commons/issues/9503). Write $a_i=\ell_{i+1}/\ell_i$. The following statements hold.

1. The $a_i$ eventually stay in a compact subinterval of $(0,1)$. The normalized derivatives of the switching function at the switches are bounded away from zero.
2. Suppose that for some $n_j\to\infty$ and every fixed $h\ge0$,

$$
a_{2n_j+2h}\to r,\qquad a_{2n_j+2h+1}\to s .
$$

Then $(r,s)$ is the pair in the question. In particular this identifies the two limits if both parity subsequences converge.
3. For every $d\in[0.022,0.023]$ the specified pair is the only solution of the two matching equations in the entire open square that satisfies even the single necessary midpoint sign condition on the proposed positive interval. It has the required strict signs on both open intervals.

The third statement has an exact integer certificate in check.py. The second statement requires the same limits along fixed forward shifts. A limit of isolated pairs without that property would require a further argument. The proof below is independent of the separate argument for global convergence and does not itself establish a limiting amplitude.

## 1. Nondegeneracy without assuming ratio convergence

Use the fixed-history switching law in [Zhang and Cui, §§5–8](https://github.com/DelicateNorman/growth-switching-law/blob/6e0154acc3878c11f740a7204fa68c6fb7a006c7/proof.tex#L171-L288), with the endpoint correction above. Divide $\phi(\tau+x)$ by their positive constant $k$ and denote the result by $u$. The first six initial values $u^{(j)}(0)$ for $0\le j\le5$ vanish, $u\in W^{6,\infty}$ locally up to zero and

$$
u^{(6)}=\operatorname{sgn}u+d+O(x)
$$

almost everywhere on the positive side near zero. Positive-side zeros there are isolated, and the sign on $(\ell_{i+1},\ell_i)$ is $\sigma_i=(-1)^i$ up to such zeros. The parameter $d$ is fixed throughout and lies in $[0.022,0.023]$.

At $b=\ell_i$ integrate the equation six times from zero and multiply by $720\sigma_i/b^6$. Using $\sigma_i\operatorname{sgn}u\ge-1$ before $\ell_{i+1}$ gives

$$
0\ge 2(1-a_i)^6-1+\sigma_i d+O(b).
$$

In particular $\liminf_i a_i\ge 1-[(1+|d|)/2]^{1/6}>1/10$.

Define two expressions

$$
\begin{aligned}
E&=uu^{(5)}-u'u^{(4)}+u''u''',\\
H&=u'u^{(5)}-u''u^{(4)}+\tfrac12(u''')^2-|u|-du .
\end{aligned}
$$

On a sufficiently short right interval $E'=u u^{(6)}+(u''')^2\ge c_0|u|$ with $c_0>0$. In particular $E$ increases strictly from zero. The dyadic estimate in Zhang and Cui, §6, yields $E(x)\ge c_1x^7$. Indeed a segment with $h\le E\le2h$ has length at most $C h^{1/7}$. Under the scaling of length by $h^{1/7}$ and height by $h^{6/7}$, the sixth derivative stays bounded and the integral of the absolute value is at most $1/c_0$. On a unit interval the integral has a uniform positive lower bound, since otherwise the sixth derivative bound and the bounded $L^1$ norm of the degree-five Taylor polynomial give a subsequence converging to zero in $C^5$ despite the scaled $E$ being at least one. Counting full unit intervals proves the length estimate. Summing it with $h=2^{-n-1}E(x)$ for $n\ge0$ gives the assertion. On the other hand,

$$
H'=u'(u^{(6)}-\operatorname{sgn}u-d)=O(x^6),\qquad H(x)=O(x^7).
$$

For arbitrary $\lambda_j\downarrow0$ extract a subsequence of $\lambda_j^{-6}u(\lambda_j x)$ converging in $C^5$ on bounded intervals of $[0,\infty)$, using the zero initial values and bounded sixth derivatives. The limit $U$ has $E_U(x)\ge c_1x^7$ and $H_U(x)=0$, since $E,H$ rescale by $\lambda_j^{-7},\lambda_j^{-6}$ respectively. Its positive zeros are isolated by Rolle's theorem and the lower bound on $E_U$. On every compact interval avoiding zeros the signs stabilize, so $U^{(6)}=\operatorname{sgn}U+d$ almost everywhere. Every interval $[y,10y]$ with $y>0$ contains a zero of $U$, by the lower bound on consecutive ratios and compactness applied to the rescaled switch positions.

In fact **every positive zero of $U$ is simple**. If $U=U'=0$ there, then $U''U'''>0$ and $U''U^{(4)}=(U''')^2/2$. Negate the function and the bias if necessary so that $A=U''>0$ and $B=U'''>0$ at this zero. The function is positive on both sides near the zero. If $U^{(5)}\ge0$, every nonzero Taylor term to the right up to the next zero is positive, including the sixth-order term, a contradiction. If $U^{(5)}\le0$, the value a distance $h>0$ to the left divided by $h^2$, up to the preceding zero, is bounded below by

$$
A/2-Bh/6+B^2h^2/(48A)>0 .
$$

The quadratic has negative discriminant and both omitted terms are nonnegative. This also contradicts the existence of a zero in that direction.

Taking $\lambda_j$ to be switch positions proves $\liminf_i |u'(\ell_i)|/\ell_i^5>0$, since otherwise a limit would have a multiple zero at one. Likewise $a_i\to1$ along a subsequence would give a multiple zero there by Rolle's theorem. This proves the first statement.

## 2. From a stationary pattern to algebraic constraints

Under the hypothesis of the second statement, scale by $\ell_{2n_j}$. The switch positions on $(0,1]$ converge at every fixed index to $1,r,rs,r^2s,\ldots$. Thus the limiting signs are positive on $(r\rho^n,\rho^n)$ and negative on $(\rho^{n+1},r\rho^n)$, for $\rho=rs$ and $n\ge0$. More precisely, the prescribed signs of the forcing converge almost everywhere away from the proposed switches, since every such fixed spatial point is eventually inside the corresponding interval. The countable sets of nonswitch zeros can be ignored. Sixfold integration and dominated convergence give the polynomial of Zhang and Cui, §8, on $[r,1]$,

$$
P_{r,s,d}(x)=720U(x)=(1+d)x^6-
2\sum_{k=1}^6(-1)^k\binom6k x^{6-k}\frac{\rho^k-r^k}{1-\rho^k}.
$$

The next normalized interval has the same expression with $(r,s,d)$ replaced by $(s,r,-d)$ after negating the function. Vanishing at the switches and the nonnegative sign on the closed first interval imply

$$
F(r,s)+F(s,r)=1,\qquad F(r,s)-F(s,r)=d,\qquad
P_{r,s,d}((1+r)/2)\ge0. \tag{1}
$$

The [original §9](https://github.com/DelicateNorman/growth-switching-law/blob/6e0154acc3878c11f740a7204fa68c6fb7a006c7/proof.tex#L289-L323) verifies the prescribed box locally and notes a numerical root with the wrong sign. We next exclude every other possibility in the open square, uniformly in the full stated bias interval.

## 3. Global integer certificate

Put

$$
\begin{aligned}
Q&=(1-\rho^6)(1+\rho^2)(1+\rho+\rho^2+\rho^3+\rho^4),\\
T_k&=(-1)^k\binom6k(\rho^k-r^k)Q/(1-\rho^k),\\
J&=\sum_{k=1}^6 T_k,\qquad J^\top=J(s,r).
\end{aligned}
$$

All divisions here are exact polynomial divisions and $Q>0$ on the open square. Define

$$
\begin{aligned}
A&=J+J^\top-Q,\\
B&=1000(J-J^\top)-22Q,\qquad C=23Q-1000(J-J^\top),\\
M&=\sum_{k=1}^6T_k\big[(1+r)^6-2^k(1+r)^{6-k}\big].
\end{aligned}
$$

Eliminating $1+d$ by $2J/Q$ gives $M=32 QP_{r,s,d}((1+r)/2)$ on the matching equations. Thus every admissible pair satisfies

$$
A=0,\quad B\ge0,\quad C\ge0,\quad M\ge0 . \tag{2}
$$

The checker partitions the unit square into closed dyadic squares. It discards cells with $A<0$, $A>0$, $B<0$, $C<0$ or $M<0$ on their intersection with the open unit square. It accepts a surviving cell only when entirely inside the prescribed local box. All other cells are split into four.

Here are the details needed to verify the sign decisions. If a polynomial has power coefficients $p_{ij}$ and bidegree at most $(m,n)$, its Bernstein coefficient at $(a,b)$ on the unit square is

$$
\frac{\displaystyle\sum_{i\le a,j\le b}p_{ij}
   \binom{m-i}{a-i}\binom{n-j}{b-j}}
 {\binom ma\binom nb}.
$$

This follows by multiplying each monomial by the two missing powers of $x+(1-x)$ in its respective variable. The checker scales all coefficients by $m!n!$ and uses midpoint de Casteljau subdivision, multiplying the child coefficients by a common positive power of two to retain integers. Every evaluation on a cell is a convex combination of its Bernstein coefficients. To certify strict negativity the checker requires all coefficients nonpositive and each corner lying inside the open unit square strictly negative. At depth at least one every point of the cell inside the open square gives positive weight to at least one such corner. This includes points on the internal grid lines, which must not be dropped. The root cell is always subdivided.

The run visits 129 cells through depth 14. It splits 32 cells, discards 24, 17, 19, 28 and 1 by the five respective tests above, and places the remaining 8 cells inside the specified box. These 97 leaves give a complete covering. In particular the midpoint test is needed in this certificate.

## 4. Independent local and sign checks

For completeness the same script verifies the local properties by an alternative implementation of the contraction and Bernstein tests in the original note. Substitute

$$
r=(583030+250x)/10^6,\quad s=(568513+250y)/10^6,\quad
d=(45+u)/2000,\qquad |x|,|y|,|u|\le1.
$$

Let $H=(A,B-C-u(B+C))^\top$. Since $B+C=Q$, the equation $H=0$ is the required pair of matching equations. The central Jacobian $D=\partial_{x,y}H(0,0,0)$ is invertible. For each component of $(x,y)^\top-D^{-1}H$, the sum of the absolute values of all monomial coefficients is less than $2/3$. The corresponding sum for the two partial derivatives in $x,y$ combined is below $1/100$. These integer comparisons, after clearing the common denominator and determinant, give a contraction into the interior for each fixed bias.

For a matched pair the polynomial

$$
S(X)=JX^6-\sum_{k=1}^6 T_k X^{6-k}=\tfrac12 QP_{r,s,d}(X)
$$

vanishes at $1$ and $r$. Indeed the proposed signed forcing scaled one switch inward and negated gives $P_{r,s,d}(r)=-r^6P_{s,r,-d}(1)$. The unnormalized Bernstein coefficients on $[r,1]$ are the coefficients of $z^j$ in

$$
J(r+z)^6-\sum_{k=1}^6 T_k(r+z)^{6-k}(1+z)^k .
$$

This follows from $X=(r+z)/(1+z)$, $z\in(0,\infty)$. The two endpoint coefficients vanish at the matched pair. For each of the five interior coefficients and for both orders of the box coordinates, the sum of the absolute nonconstant centered coefficients is below one hundredth of its positive constant term. Hence the sign is strictly positive on the entire open interval, and the exchanged calculation yields the required opposite sign. This proves the third statement and completes the identification in the second.

Run the companion script with Python 3.8 or newer,

    python -B check.py

Only standard-library integer operations enter the certificate. No numerical root search, rounding tolerance or assumption of convergence of the actual switch ratios enters the global exclusion.
