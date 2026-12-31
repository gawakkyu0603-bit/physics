# Balanced Dyck adsorption with a fixed number of attractive sites

## The two results

For [Physics Commons PC-91553, proposal 15693](https://github.com/OpenRSI-Foundation/physics-commons/issues/15693), let $T$ be the period in pairs of steps. An attractive residue gives weight $1+w$ to a visit to zero at positive even time, all other visits have unit weight. For $k$ attractive sites set $B_{T,k}=\{\lfloor iT/k\rfloor:0\le i<k\}$. Write $w_c$ for the first positive-free-energy threshold in the question.

**Theorem 1.** For every fixed $k\ge1$ there exists $T_k$ such that for every integer $T\ge T_k$, every $k$-site set $A$ satisfies $w_c(A)\le w_c(B_{T,k})$, strictly unless $A$ is a translate of $B_{T,k}$.

**Theorem 2.** The same conclusion holds for each fixed number $h=T-k$ of neutral sites and all sufficiently large $T$ depending on $h$. The [second proof](holes.md) uses a different interaction derived from the full circulant resolvent.

The cutoffs are existential. The case in which both counts grow without bound and the general finite-period question remain unresolved here. The fixed-count assertions cover all sufficiently large periods in every residue class.

We use Zhang and Cui's [pinned note, §§1–2](https://github.com/DelicateNorman/periodic-dyck-adsorption/blob/671e94659a0cc499d4d8e39bc13a0258c06354e3/proof.md), abbreviated ZC. In particular $w_c(A)=1/r(A)$, where $r(A)$ is the Perron root of the directed matrix

$$
 M(A)_{ab}=\sum_{\substack{l\ge1\\l\equiv b-a\bmod T}}K(l),\qquad
 K(x)=\frac{\Gamma(x+1/2)}{\sqrt\pi\,\Gamma(x+2)}.
$$

The omission of $l=0$ matters. The identity follows by expanding each eligible weight and allowing arbitrary unmarked visits between marks. ZC prove exact optimality for $k\mid T$, for $k\le3$, and up to $T=14$. Their relative bound for large mean spacing alone does not compare the integer roundings.

## 1. Why a positional Hessian suffices

Use $q$ sites on a circle of length $q$, written $s_i=i+x_i$, $x_{i+q}=x_i$, with $g_i=s_{i+1}-s_i>0$. Functions below are invariant under translating all sites and cyclically relabeling them. For mesh parameter $m=T/q$, admissible integer configurations have $m s_i$ integral and $s_0=0$ after translation.

We record an elementary rounding argument. Suppose the objectives to minimize, denoted by $f_m(x)$, are twice continuously differentiable in a fixed neighborhood of zero, with Hessians converging uniformly there to the Hessian of a $C^2$ function $f$. Suppose also

1. Every sequence of minimizers under consideration has $x\to0$ in the normalization $x_0=0$.
2. For all $i\ne j$, $\partial_i\partial_j f(0)<0$.

Then for sufficiently large $T$ the rounded configuration $B_{T,q}$ is optimal and unique up to translation. The same reasoning allows another varying parameter when convergence is uniform in it and the chosen minimizers beat or tie the rounded configuration for that parameter.

Indeed the gradient at zero vanishes by symmetry, and translation invariance gives zero Hessian row sums. Therefore

$$
 x^\top f''(0)x=\sum_{0\le i<j<q} c_{j-i}(x_j-x_i)^2,
 \qquad c_l=c_{q-l}>0 .
 \tag{1}
$$

On $x_0=0$ the form is positive definite for $q\ge2$. The rounded configuration has $\|x\|=O_q(1/m)$, so uniform quadratic lower and upper bounds imply the same for the minimizers. Write $d_i=m x_i$. Taylor expansion gives

$$
 2m^2(f_m(x)-f_m(0))=d^\top f''(0)d+o(1)
$$

uniformly for these bounded $d$. For each $1\le l<q$, the sum $\sum_i(d_{i+l}-d_i)^2$ is minimized when all $m(s_{i+l}-s_i)$ are the two nearest roundings $\lfloor lm\rfloor,\lceil lm\rceil$. These are integers of prescribed sum $lT$ and a unit transfer between two differing by at least two reduces the sum of squares by at least two. The floor configuration attains every such minimum simultaneously. Since (1) is a positive combination of these sums, failure at even one distance has a fixed positive penalty. If all distances are rounded, $|d_i-d_j|<1$ for all pairs. With $\theta=\max d_i\in[0,1)$ this gives $m s_i=\lfloor im+\theta\rfloor$. These configurations are translates of the floor configuration. Indeed the fractional parts of $im$ form the grid of step $\gcd(T,q)/q$ on the unit interval, and $\theta$ can be rounded down to that grid without changing any floor. A grid shift is obtained by cyclically relabeling the sites and subtracting an integer. This proves the assertion. A single site is trivial.

## 2. Sparse scaling

Take $q=k\ge2$ fixed, $m=T/k$. For positive real gaps use the objective

$$
 f_m(x)=\log\rho(M_m(x)),\qquad
 (M_m(x)v)_i=\sum_{l\ge1} K_m(s_{i+l}-s_i)v_{i+l},
 \qquad K_m(z)=\sqrt{\pi}\,m^{3/2}K(mz).
$$

The scaling adds a constant to the original log root. The limit kernel is $K_\infty(z)=z^{-3/2}$. Indeed the beta integral in ZC gives

$$
 K_m(z)=\frac2{\sqrt\pi}\int_0^\infty
 e^{-tz} e^{-t/(2m)}\sqrt{m(1-e^{-t/m})}\,dt.
$$

The density is bounded above by $2\sqrt{t/\pi}$ and converges to it. On every region with gaps bounded below by a positive constant, the series and the first two derivatives in $x$ converge uniformly by dominated convergence, using the geometric sum of $e^{-ct l}$ for a common lower gap $c>0$. Positivity and simplicity of the Perron root give the same $C^2$ convergence for $f_m$ on compact such regions, by the implicit function theorem.

Minimizers stay off the boundary. The cycle through consecutive sites gives

$$
 \rho(M_m)\ge\left(\prod_i K_m(g_i)\right)^{1/k},
 \qquad K_m(g)\ge(g+1/m)^{-3/2}
$$

by ZC. If any gap tends to zero the bound diverges, since every other gap is at most $k$, whereas the floor competitor remains bounded. The limiting log root has its unique minimum at equal gaps by the strict log convexity and cyclic averaging argument of ZC, which applies unchanged to $z^{-3/2}$. Thus all minimizing sequences approach equal spacing. It remains to prove the strict signs in (1). This is precisely where convexity of the real-gap objective alone would be insufficient.

## 3. A transfer representation for the Hessian

First use a finite positive mixture of exponentials $K_*(z)=\sum_a \mu_a e^{-t_a z}$ with distinct $t_a>0$ and positive weights. Denote the gap matrix obtained with this kernel by $M_*$. Write

$$
 E=\operatorname{diag}(e^{-t_a}),\quad
 L=\operatorname{diag}(t_a),\quad b_a=\sqrt{\mu_a}\,e^{-t_a/2},
 \quad D(w)=E+wbb^\top .
$$

For $u_i=g_i-1$ consider the ordered product of the $k$ matrices $D(w)e^{-u_i L}$ and let $\Psi(u,w)$ be the logarithm of its Perron root. Then

$$
 \Psi(u,w)=0\quad\text{when}\quad w=1/\rho(M_*).
 \tag{2}
$$

For a direct verification take a positive vector $c=wM_*c$ and set

$$
 z_i=w\sum_{l\ge0}e^{-(s_{i+l}-s_i)L}b\, c_{i+l}.
$$

This series converges geometrically. We have $c_i=b^\top e^{-u_i L}z_{i+1}$ and $z_i=D(w)e^{-u_i L}z_{i+1}$. The cyclic relation supplies a positive fixed vector of the product, proving (2).

At equal gaps put $v=(I-E)^{-1}b$, $w=(b^\top v)^{-1}$. Then $Dv=v$, and $D$ is positive definite with positive entries. Its top eigenvalue is one, with unit vector $\phi=v/\|v\|$. Write $\lambda_a\in(0,1)$ and $\phi_a$ for the remaining eigenvalues and orthonormal eigenvectors, counted with multiplicity. At this point

$$
 \Psi_w=k(b^\top\phi)^2=k/(w^2\|v\|^2).
$$

The Hessian in the gap variables of $\Psi$ at fixed $w$ is circulant with entries at forward separation $d\in\{0,\dots,k-1\}$ equal to

$$
 C_d=\sum_a |\phi_a^\top L\phi|^2
      \frac{\lambda_a^d+\lambda_a^{k-d}}{1-\lambda_a^k}.
 \tag{3}
$$

Here and below the sum over $a$ in spectral formulas excludes the top eigenvector. To verify (3), write $P$ for the product and $P_i,P_{ij}$ for its derivatives. At zero $P=D^k$ and the first derivative of the eigenvalue is $-\phi^\top L\phi$ for every $i$. The mixed second derivative of its logarithm is

$$
 \phi^\top P_{ij}\phi-(\phi^\top L\phi)^2+
 \sum_a\frac{(\phi^\top P_i\phi_a)(\phi_a^\top P_j\phi)
                  +(\phi^\top P_j\phi_a)(\phi_a^\top P_i\phi)}
                {1-\lambda_a^k}.
$$

This follows by differentiating the normalized eigenvector equation on the orthogonal complement of $\phi$ at the base point. For $i\le j$ the first two terms together give $\sum_a|\phi_a^\top L\phi|^2\lambda_a^{j-i}$, also valid on the diagonal by the second derivative $L^2$. Since $P_i=-D^{i+1}LD^{k-1-i}$, the two numerators carry powers $k-(j-i)$ and $k+(j-i)$. Combining the three contributions proves (3).

The first derivatives in the position variables vanish. Differentiating (2) twice, the positional Hessian of $\log\rho(M_*)$ therefore equals the positional Hessian of $\Psi$ divided by $w\Psi_w$. The latter positional differentiation takes $C_d$ to $2C_d-C_{d-1}-C_{d+1}$ with cyclic indices. For $1\le d<k$ its negative after division is

$$
 c_d=\frac{w}{k}\sum_a|\phi_a^\top Lv|^2(1-\lambda_a)^2
 \frac{\lambda_a^{d-1}+\lambda_a^{k-d-1}}{1-\lambda_a^k}.
 \tag{4}
$$

Thus the mixed positional entries have the required sign. To preserve strictness in the limit we still need a uniform lower bound for (4).

## 4. Passing to the power kernel

Take finite atomic approximations of the measure $2\sqrt{t/\pi}\,dt$. For instance first restrict to $[1/N,N]$, then approximate by positive Riemann sums sufficiently fine that the finitely many matrix entries and their first two positional derivatives at zero differ from their truncated integrals by less than $1/N$ in absolute value. The integrals here can be taken after summing over jumps, which gives smooth geometric series on each truncated interval. Also approximate the eight scalar integrals

$$
 \int \frac{t^i e^{-t}}{1-e^{-t}}\,d\mu(t)\quad (i=0,1),
 \qquad
 \int t^i e^{-jt}\,d\mu(t)\quad (0\le i\le2,\ j=1,2)
$$

to the same absolute accuracy. All are finite for the full measure. The first two ensure convergence of $w$ and of $\gamma=w b^\top L v$ to finite limits with $w$ strictly positive.

Define $z=(I-D)Lv$. Its entries are $b_a(t_a-\gamma)$ and $z\perp\phi$. Dropping nonnegative terms in (4) gives

$$
 c_d\ge\frac{w}{k}z^\top D^{d-1}z .
$$

Now $\|z\|^2$ and $z^\top E z$ converge to strictly positive limits by the other scalar integrals, since the limiting measure is not supported at one point. For $d=1$ the assertion follows directly. For $d\ge2$, Jensen's inequality for the spectral measure of $D$ and $D\ge E$ as quadratic forms give

$$
 z^\top D^{d-1}z\ge\|z\|^2
 \left(\frac{z^\top E z}{\|z\|^2}\right)^{d-1}.
$$

Thus every positional interaction remains strictly positive in (1) for the continuum limit. The convergence of the matrix derivatives and Perron simplicity identify this limit with the Hessian of the log root for $K_\infty$. Section 1 completes the proof of Theorem 1.
