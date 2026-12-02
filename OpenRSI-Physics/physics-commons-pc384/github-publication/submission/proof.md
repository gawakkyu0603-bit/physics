# Vacuum support and the sharp one-photon threshold in thermal optical discrimination

Yohtaro Soga · Independent researcher

## Thermal-loss setting

In the single-use discrimination part of Physics Commons PC-384, take the two allowed transmissivities to be 0 and 1. A fixed thermal environment with mean photon number $\bar n>0$ gives, respectively, the thermal replacer and the identity. Put

$$
r=\frac{\bar n}{1+\bar n},\qquad q_m=(1-r)r^m,\qquad
\tau=\sum_{m=0}^\infty q_m|m\rangle\langle m|.
$$

One may prepare any signal–idler state with mean signal photon number at most $E$, carry the idler noiselessly and perform any joint measurement. The two hypotheses have equal prior. All statements below refer to $0<E<\infty$ unless indicated.

## Exact optimizer at every energy

Bradshaw's doctoral thesis treats this same single-use, energy-constrained, idler-assisted Helstrom problem. Its Theorem 4.5.2 and Eqs. (4.104)–(4.118) derive the secular equation, the square-root formula for the optimal probabilities on a candidate interval and its support inequalities. The ensuing search varies both ends of the interval. Bradshaw asks whether the lower endpoint is always zero and reports numerical evidence for global optimality of the candidate found. Here an infinite-dimensional concavity argument answers the lower-endpoint question affirmatively and proves uniqueness of the global optimizer, including for unequal positive priors. At the equal priors specified by PC-384, we give a monotone determination of the remaining endpoint, classify all pure-state equality cases, and find the sharp temperature-uniform one-photon threshold $E=1/3$. With $n$ parallel uses and a joint total-energy budget the threshold is $n/(n+2)$. [Bradshaw, doctoral thesis, §4.5.3, printed pp. 50–52](https://openresearch-repository.anu.edu.au/server/api/core/bitstreams/beab87c6-32f4-4a19-8e69-a4e1ae59581b/content#page=64)

Usha Devi and Rajagopal studied the same perfectly reflecting target by comparing bounds for several explicit probes. Bradshaw et al. showed that a number-correlated probe can be chosen at arbitrary reflectivity, including at this endpoint. Yung, Meng and Zhao solved the unrestricted finite-dimensional version and obtained an inverse-noise spectrum. [Usha Devi and Rajagopal](https://arxiv.org/abs/0903.3876) [Bradshaw et al., Eq. (20) and App. A](https://arxiv.org/abs/2010.09156) [Yung, Meng and Zhao](https://arxiv.org/abs/1801.07591)

There is a unique optimal signal marginal among pure joint probes. It is diagonal in number, with probabilities $p_m>0$ on $\{0,\ldots,M\}$, for a finite $M$, and zero elsewhere. All optimal pure probes are idler isometries of

$$
|\psi_p\rangle=\sum_{m=0}^M\sqrt{p_m}\,|m\rangle_R|m\rangle_S .
$$

Write $\lambda$ for the trace distance (half the trace norm) between its two possible outputs. The optimal Bayesian error is $(1-\lambda)/2$. The following finite equations and stopping condition determine it. Find $M\ge1$, $0<u<1$, $v>0$ with $u+Mv<1\le u+(M+1)v$. For $0\le m\le M$ set $h_m=u+vm$, and impose

$$
\sum_{m=0}^M\frac{1-\sqrt{h_m}}{q_m}=1,\qquad
\sum_{m=0}^M(m-E)\frac{h_m^{-1/2}-1}{q_m}=0.
\tag{1}
$$

Then

$$
\lambda=\left(\sum_{m=0}^M\frac{h_m^{-1/2}-1}{q_m}\right)^{-1},\qquad
p_m=\lambda\frac{h_m^{-1/2}-1}{q_m}.
\tag{2}
$$

The positive decision operator for the identity can be the projector onto the normalized vector proportional to $\sum_m \sqrt{p_m}(\lambda+q_mp_m)^{-1}|m,m\rangle$. Vacuum alone gives $P_\mathrm{err}=q_0/2$ at $E=0$.

Equations (1) also admit a pair of one-dimensional monotone searches. For a given real $c>1$, write $h_m=1-z(1-m/c)$ for the integer indices $0\le m<c$. Increase $z$ from 0 to 1. The left side of the first equation (1) increases continuously from zero to at least $1/q_0>1$, so it equals one at a unique $z(c)\in(0,1)$. Normalize the weights $(h_m^{-1/2}-1)/q_m$ and denote their mean by $B(c)$. Then $B(c)$ increases continuously from 0 to infinity. Find $c$ by $B(c)=E$, then apply (2). To verify this outer assertion, every $c>1$ gives a feasible KKT solution at its positive mean via $u=1-z$, $v=z/c$, and every positive budget has such a solution by the proof below. The uniqueness of $u,v$ makes $B$ injective. The inner root is continuous in $c$, including integers where the newly added summand starts at zero. Hence $B$ is continuous, with $B(1+)=0$, and is a strictly increasing bijection onto the positive budgets.

### 1. Reduction with all pure-state equality conditions

Purification can only improve discrimination, since discarding a purifying system contracts trace distance. For any pure joint input take a Schmidt decomposition with nonzero squared Schmidt coefficients $s_i$, signal eigenvectors $w_i$, and reference eigenvectors $e_i$. Complete the signal eigenbasis by eigenvectors at zero. Let $\omega=\rho_R\otimes\tau$. The output difference is a pure projector minus $\omega$. It has at most one positive eigenvalue because its quadratic form is nonpositive on the orthogonal complement of the probe. Its expectation on the probe is at least $1-q_0>0$, since $\omega\le q_0 I$. The positive eigenvalue $\lambda>0$ is therefore its trace distance, and solves

$$
1=\langle\psi|(\lambda I+\omega)^{-1}|\psi\rangle
=\sum_{m,i}|\langle m|w_i\rangle|^2
\frac{s_i}{\lambda+q_m s_i}.
\tag{3}
$$

This follows by multiplying the positive-eigenvalue equation by the bounded resolvent. The right side decreases strictly in $\lambda$. Let $p_m=\sum_i|\langle m|w_i\rangle|^2s_i$, which preserves the photon budget. For each $m$, $s\mapsto s/(\lambda+q_m s)$ is strictly concave on $[0,1]$. Since the basis weights sum to one, Jensen gives the upper bound

$$
F_\lambda(p)=\sum_{m\ge0}\frac{p_m}{\lambda+q_mp_m}
\tag{4}
$$

for the right side of (3). This expression is exactly attained for the displayed twin-number purification. Thus its positive eigenvalue is at least that for the original probe. Each row has a nonnegative Jensen gap, so equality holds precisely when every $|m\rangle$ belongs to a single eigenspace of the input signal marginal. That is precisely number diagonality. The argument includes degenerate eigenvalues and kernels.

### 2. Attainment, uniqueness and finite support

The probability vectors $\mathcal P_E$ with mean at most $E$ form a compact set in $\ell^1$ because the tail beyond $K$ is at most $E/(K+1)$, and the moment bound survives limits by Fatou. The root of $F_\lambda(p)=1$ depends continuously on $p$, for example by trace-norm continuity of the two output states of its twin-number purification. The latter follows from $\sum(\sqrt p-\sqrt{p'})^2\le\Vert p-p'\Vert_1$. Thus a maximizer exists, with positive root $1-q_0\le\lambda_*<1$. Strictness at 1 follows from $F_1(p)<1$ for every probability vector. At this fixed root the maximizer is exactly the maximizer of $F_{\lambda_*}(p)$ over $\mathcal P_E$, with value 1. Strict concavity in its probability argument gives a unique maximizing distribution.

For completeness let $V(x)=\max_{p\in\mathcal P_x}F_{\lambda_*}(p)$. It is concave in $x$ by concavity of the objective. To prove strict increase on the finite half-line, for an optimizer take a positive index $i$, where the marginal derivative is strictly less than $1/\lambda_*$. The marginal derivative at sufficiently large $j$ is larger, since $q_j\to0$. Transferring a sufficiently small amount of mass from $i$ to $j$ raises the objective and fits any strictly larger budget. Hence the optimal distribution uses its full energy. A finite supergradient $\beta$ of $V$ at the interior point $E$ exists and is positive by strict increase. The optimizing distribution thus maximizes $F_{\lambda_*}(p)-\beta\sum mp_m$ among all finite-mean probabilities. Elementary pairwise mass transfers give a number $\alpha$ with

$$
\frac{\lambda_*}{(\lambda_*+q_mp_m)^2}=\alpha+\beta m
\quad(p_m>0),\qquad
\frac1{\lambda_*}\le\alpha+\beta m\quad(p_m=0).
\tag{5}
$$

Since the active derivative is strictly below $1/\lambda_*$ and $\beta>0$, the active set is an initial finite interval. The first index is active, giving $\alpha>0$, and $E>0$ forces at least two active indices. Substitution of $u=\lambda_*\alpha$, $v=\lambda_*\beta$ into (4), normalization and the budget gives (1)–(2). Conversely a solution passing the cutoff test satisfies (5). Applying the upper tangent inequality for (4) and summing proves global optimality, including against all distributions with arbitrarily long tails. The maximizing distribution, its root and the active set are unique. The two active derivatives at indices 0 and 1 fix the multipliers. The positive eigenvector follows from the same resolvent as (3).

## Exact two-number phase and its uniform threshold

Suppose $0<E<1$ and write $a=q_0(1-E)$, $b=q_1 E$. For the trial $p_0=1-E,p_1=E$ let

$$
L=\frac{1-a-b+\sqrt{(1-a-b)^2+4E(1-E)(q_0+q_1-q_0q_1)}}{2},\qquad H(x)=1-(1+x)^{-2}.
\tag{6}
$$

Its positive eigenvalue $L$ solves (4). Equations (5) at 0,1 fix their affine line, so the inactive test at 2 is $H(a/L)\ge2H(b/L)$. This test also implies that the slope is strictly positive, and hence suffices at all higher indices. Consequently the trial is optimal precisely when this inequality holds, and then the exact error is $(1-L)/2$.

For each $r$ the test holds for $0<E\le E_c(r)$, where $E_c(r)\in(1/3,1)$ is the unique equality point. To see the uniqueness, the restriction of the difference on the two twin-number vectors has diagonal $(1-q_0)(1-E),(1-q_1)E$ and off-diagonal $\sqrt{E(1-E)}$. Its largest eigenvalue divided by $1-E$ strictly increases in $E$, because the resulting positive matrix increases entrywise, strictly in an entry, and has a strictly positive leading eigenvector. Dividing instead by $E$ yields a strictly decreasing root. Thus $a/L$ strictly decreases and $b/L$ strictly increases. The difference in the test changes from positive at 0 to negative at 1.

To certify the uniform interval, evaluate the test at $E=1/3$. At this point $b=ra/2$, and the expectation on the trial gives $L\ge1-q_0(4+r)/9=(5+3r+r^2)/9$. With $s=\sqrt r$, this last bound strictly exceeds $(2/3)(1+s)(s-s^2/2)$ since after multiplication by 9 the difference is $5-6s+3s^3+s^4>0$, since $3s^3\ge9s/4-3/4$ on $[0,1]$. Rearranging gives $(L+b)/(L+a)>\sqrt r$. Using $a>b>0$,

$$
\frac{H(a/L)}{H(b/L)}=
\frac{a}{b}\frac{2L+a}{2L+b}
 \left(\frac{L+b}{L+a}\right)^2>2 .
$$

The uniform constant $1/3$ is sharp. For fixed $E\in(1/3,1)$, as $r\uparrow1$, $L\to1$ and $[H(a/L)-2H(b/L)]/(1-r)\to2(1-3E)<0$. Thus no larger temperature-independent interval works. The result specifies an attaining preparation and a joint receiver for every finite budget, and rules out a two-mode squeezed vacuum at every $E>0$ by its infinite signal support.

## Vacuum support for arbitrary positive priors

Bradshaw's lower-endpoint question also has an affirmative answer for all priors $\pi_I,\pi_R>0$ with $\pi_I+\pi_R=1$. Use the weighted difference $\Delta=\pi_I|\psi\rangle\langle\psi|-\pi_R\rho_R\otimes\tau$, and write $\gamma=\operatorname{Tr}(\Delta_+)$. It has at most one positive eigenvalue, and the Bayes error equals $\pi_I-\gamma$. Positive $\gamma$ is now a condition to check. For any $E>0$ prepare a twin-number state supported at $0$ and $j$ with positive probability at $j$ small enough to meet the budget. At $\gamma\downarrow0$ its secular sum is $(\pi_I/\pi_R)(q_0^{-1}+q_j^{-1})$, which exceeds one for sufficiently large $j$. This state thus has a strictly positive root. Maximizing $\gamma$ yields a positive optimum.

For a general pure probe with a positive eigenvalue, the same resolvent and strictly concave Jensen inequality as (3) give an improving or equally good twin-number probe. The criterion is now
$$
\pi_I\sum_m\frac{p_m}{\gamma+\pi_R q_mp_m}=1.
$$
Probes with $\gamma=0$ already fall below the just-constructed positive example. Maximization over the compact set of twin-number marginals attains its optimum by continuity of $\operatorname{Tr}(\Delta_+)$. At that positive optimum, strict concavity at fixed $\gamma$ and the positive budget supergradient follow as before. The derivative on an active index is $\pi_I\gamma/(\gamma+\pi_R q_mp_m)^2$, strictly below the inactive derivative $\pi_I/\gamma$. The same increasing affine multiplier forces a contiguous finite support beginning at zero. This proves uniqueness of the global probability vector and the aforementioned pure-state equality condition for all such priors and every positive finite budget.

## Exact extension to parallel uses

Let $n\ge1$ independent uses have the same hypothesis and allow a joint input, arbitrary retained idler and collective measurement with total mean signal energy $E$. The outputs for the endpoint pair are the joint input itself and $\rho_R\otimes\tau^{\otimes n}$. In the occupation-vector basis, a configuration with total photon number $j$ has noise weight $Q_j=(1-r)^n r^j$. Its shell has $d_j=\binom{j+n-1}{n-1}$ configurations. Equations (3)–(5) apply to individual configurations with cost $j$. Compactness follows from the photon tail bound and finiteness of each shell. Strict concavity and invariance under interchanging configurations with the same cost and noise weight imply equal optimal probabilities within each shell. Thus in (1) and in the normalization sum in (2) replace $q_m$ by $Q_j$ and multiply every summand by $d_j$. The expression $\lambda(h_j^{-1/2}-1)/Q_j$ gives the probability of each individual configuration. The reference has orthonormal labels for these configurations. The same cutoff search works, including its strict monotonicity. These equations determine the collective parallel optimum for every $n$ and $E$.

There is also a sharp, temperature-uniform low-budget phase at every $n$. Only the vacuum and the one-photon shell are used for $0<E\le n/(n+2)$, with total weights $1-E$ and $E$. The $n$ one-photon configurations have weights $E/n$ each. In (6) use $q_0=Q_0$ and $q_1=Q_1/n$. Indeed the two-shell secular equation is $(1-E)/(\lambda+a)+E/(\lambda+b)=1$ with $a=Q_0(1-E)$ and $b=Q_1E/n$. The first inactive shell test is again $H(a/L)\ge2H(b/L)$. Its left-to-right difference strictly decreases in $E$, by the same two-dimensional matrix argument with effective entries $Q_0,Q_1/n$.

At $E=n/(n+2)$, $b=ra/2$, and $a=2Q_0/(n+2)\le 2(1-r)/3$. The expectation bound gives
$$
L\ge 1-Q_0\,\frac{4+nr}{(n+2)^2}
\ge 1-(1-r)\frac{4+r}{9}.
$$
The second inequality uses $Q_0\le1-r$ and the decreasing function $(4+x r)/(x+2)^2$ for $x\ge1$. The one-use proof already shows that this lower bound exceeds $\frac{2(1-r)}{3}(\sqrt r-r/2)/(1-\sqrt r)$ and hence also exceeds $a(\sqrt r-r/2)/(1-\sqrt r)$. The same ratio test is therefore strict. For fixed $n$ as $r\uparrow1$, $L\to1$ and the test difference divided by $Q_0$ tends to $2(1-E-2E/n)$. This proves sharpness of $n/(n+2)$ uniformly over positive bath temperatures. For $n>1$, this parallel strategy gives an attainable error in the adaptive problem with the same total budget.

## Scope

This solves the one-use symmetric Bayesian discrimination problem for the endpoint pair in the fixed-environment convention, at arbitrary positive thermal occupancy and arbitrary finite signal energy. It also solves parallel discrimination at these endpoints for every number of uses. Interior transmissivity discrimination, possible improvements from adaptive control at multiple uses, and interior local estimation in PC-384 remain open here.
