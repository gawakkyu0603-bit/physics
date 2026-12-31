# A two-end variational limit for a contact-limited thermal window

## 1. Statement

We use exactly the chain, thermal weight $w$, loss and contact half-widths of [PC-91610](https://github.com/OpenRSI-Foundation/physics-commons/issues/15813). Write $I=(-1,1)$ and
$$
 c=4\exp\left(\frac12\int_I\log w\right),\qquad a_\pm=|w'(\pm1)|/(2c).
$$
The following variational problems have **no length parameter**. The length in the original question is the number of sites, including the two coupled sites.

For $a>0$ take an odd real entire function
$$
 f(z)=\sqrt a\,zP(z^2),\qquad |f(z)|\le C e^{|\Im z|},
$$
not identically zero, with every zero on the real or imaginary axis. Multiplicities are allowed. Thus $P$ is real entire of order at most $1/2$ with only real zeros. Choose a finite or countable multiset of its zeros $t_j$, respecting multiplicities, and numbers $b_j>0$ such that $\sum b_j^2/(1+t_j^2)<\infty$. Empty choices are allowed. For real $Y$ write
$$
 \rho=1+aY,\quad U=(1+P^2)^{-1},\quad
 Q=P^2\prod_j\left(1+\frac{b_j^2}{(Y-t_j)^2}\right),\qquad T=(1+Q)^{-1}.
$$
Removable singularities are filled. Use expectation in $0<\sigma<1$ with density $2\sqrt{(1-\sigma)/\sigma}/\pi$. Define
$$
 D_\sigma(Y)=(1+aY-\sigma)P(Y)^2-\sigma,\qquad
 \Psi(u)=\int_2^{\max(2,u)}\sqrt{v^2-4}\,dv .
$$
Put
$$
\begin{split}
 {\cal E}_a(f,Q)={}&
 2\pi\,\mathbb E\sum_{D_\sigma(Y)=0,\ \Im Y>0}\Im Y\\
 &+\int_{\rho>0}\left[\Psi(2\sqrt{\rho(1-U)})
                  +\log(U/T)+2\rho(U-T)\right]\,dY\\
 &+\int_{\rho<0}\left[\mathbb E\log
 \frac{1+P^2}{P^2+\sigma/(\sigma-\rho)}
                  +\log(U/T)+2|\rho|T\right]\,dY .
\end{split}                                                    \tag{1}
$$
All terms are nonnegative. Zeros are counted with multiplicity. Infinite sums are defined by exhaustion. Measurability follows from continuity of zeros on compact contours avoiding zeros, or from integration of the distributional Laplacian of the logarithm against increasing compact cutoffs.

**Theorem.** With $e(a)=\inf_{f,Q}{\cal E}_a(f,Q)$,
$$
 \boxed{\displaystyle
 \lim_{n\to\infty} n^4 [L_n(2\log n/\pi)-L_\infty(2\log n/\pi)]
       =\frac c4 [ e(a_+)+e(a_-) ].}                              \tag{2}
$$
The number is strictly positive and finite. Formula (1) retains the zeros of a family of shifted functions. Replacing those functions just by the reflection polynomial would miss a positive cost in general.

The proof is split across this file and three companion notes. [Edge functions](edge.md) treats profiles and their tails. [Finite synthesis](finite.md) realizes finite lists of heights in a common chain, and [truncation](truncation.md) passes from finite lists to arbitrary edge functions. We include the analytic tools needed for these steps. The specific finite-chain comparison used as input is the proposers' [fixed proof, §§1–7](https://github.com/DelicateNorman/contact-limited-thermal-window/blob/3d2630e561a103d4f9a6f4e3916d9a26654cb29d/proof.md), denoted by ZC.

## 2. Chain identities

Use $b=\pi(\gamma_L+\gamma_R)$, $b_\lambda=\int_I t_\lambda$, $B_\lambda=\int_I w(1-\tanh t_\lambda)$ and $F(\lambda)=B_\lambda+\lambda b_\lambda$ as in ZC. At the small solution $\lambda_0$ of $b_{\lambda_0}=\beta=2\log n$, ZC gives $n^2\lambda_0\to c$ and $L_\infty(\beta/\pi)=B_{\lambda_0}$. Also $F'=b_\lambda$ and $F$ is concave.

For a chain let $p$ be its real projected polynomial as in ZC §2, with positive leading coefficient. Its actual transmission and projected transmission have the form
$$
 T=1/(1+q),\quad U=1/(1+p^2),\qquad
 q=p^2\prod_j(1+d_j^2/(x-r_j)^2),
$$
where any submultiset of roots of the real-rooted $p$ may be moved vertically by distances $d_j$. We give the converse also for these moves. Take a degree $n$ numerator $A$ with $q=AA^\#$ and the leading coefficient of $p$, where $\#$ conjugates coefficients. Factor $1+q=DD^\#$ with all roots of $D$ below the axis and the same leading coefficient. Then
$$
 S=\frac1D\begin{pmatrix}A&-i\\-i&A^\#\end{pmatrix},
 \qquad K=-i(I-S)(I+S)^{-1}.
$$
$S$ is unitary on the line, tends to $I$ at infinity and is contractive above the line by the maximum principle applied to scalar matrix elements. No interior eigenvalue can equal $-1$ by the same argument and the limit at infinity. Hence $K$ is symmetric, real on the line, analytic above it, with nonpositive imaginary part there. Its poles are simple real poles with nonzero positive semidefinite residues, by the scalar Laurent expansion on every real vector. It tends to zero at infinity. Put $M=D+D^\#+A+A^\#$. Direct inversion gives $\det(I+S)=M/D$ and $K_{12}=2/M$. Thus $M$ has $n$ distinct real zeros. At each, the residue has rank one since $K(I+S)$ is finite and $I+S$ has a nonzero off-diagonal entry. Write the residues as $(u_j,v_j)^t(u_j,v_j)$, with both entries nonzero. Since $K_{12}=O(x^{-n})$, $v_j/u_j$ is orthogonal to degrees $0,\ldots,n-2$ in the measure of masses $u_j^2$. In the orthonormal polynomial basis with positive leading coefficients, multiplication by the coordinate gives a Jacobi matrix with strictly positive hoppings. The two vectors of port functions $1,v_j/u_j$ occupy opposite ends up to sign after normalization. Inverting the Cayley transform gives the required scattering rule, up to a port sign which leaves $T$ unchanged. The trace or determinant argument of ZC §2 now gives
$$
 2b=\int_{\mathbb R}[J+R]\,dx,\quad
 J=\log(1+p^{-2}),\quad R=\log(U/T).                            \tag{3}
$$
In particular moves of either sign cost exactly the same.

For any $\lambda$ near $\lambda_0$ define $s=w/\lambda$, $A_\sigma=\sigma/(s-\sigma)$ and $I_\sigma=\log[(1+p^2)/|p^2-A_\sigma|]$. The identity of ZC §3 uses precisely our $\sigma$ distribution. On $I$ it reads
$$
 \mathbb E I_\sigma+2s(1-U)=2[s(1-\tanh t_\lambda)+t_\lambda]
                                  +\Psi(2\sqrt{s(1-U)}).
$$
Off $I$, $0\le I_\sigma\le J$. Write $H_\lambda$ for the two integral densities in (1) using $s,p,q$ in place of $\rho,P,Q$. For a rectangle of ZC §4 whose base $[l,r]$ contains $I$, their identity (4) gives
$$
\begin{split}
 \frac2\lambda[L+\lambda b-F(\lambda)]={}&
 \int_{\mathbb R}H_\lambda\,dx+
  2\pi\mathbb E\sum_{\rm rect}\Im x_j\\
 &+\int_{\mathbb R\setminus[l,r]}(J-\mathbb E I_\sigma)\,dx
 -\mathbb E\Re\int_C\log(1-A_\sigma/p^2)\,dx.                 \tag{4}
\end{split}
$$
The sum runs over upper open rectangle zeros of $1-A_\sigma/p^2$. Near either edge these are the nonreal zeros of $(s-\sigma)p^2-\sigma$. Formula (4) keeps all terms before the final inequalities of ZC.

## 3. Compactness and lower bound

Consider any sequence with $b\le\beta$ and $L-B_{\lambda_0}=O(n^{-4})$, which suffices by ZC. Here take $\lambda=\lambda_0$. On $E=[-3,-2]\cup[2,3]$ the estimate (5) of ZC gives $\int_E U=O(n^{-2})$. For their minimizing endpoints the last term in (4) is $O(\lambda\int_E U)=O(n^{-4})$. All remaining terms on its right are nonnegative. Each has size $O(n^{-2})$.

Write $\{w>\lambda\}=(m-h,m+h)$, $x=m+hy$. At either sign use
$$
 y=\pm(1-Y/(2n^2)),\qquad s\longrightarrow 1+a_\pm Y,\qquad
 |dx|=\frac{h}{2n^2}|dY|,\quad h\to1.                           \tag{5}
$$
The convergence of $s$ holds locally uniformly on complex sets in this coordinate. The projected $p$ is uniformly bounded on $I$ by the Markov and Chebyshev bounds in ZC §7. We also have
$$
 \sup_{0\le\theta\le\pi} n|\sin\theta\,p(m+h\cos\theta)|=O(1).
$$
Indeed $s-1$ is uniformly comparable to $n^2\sin^2\theta$ there by the simple edge zeros. If the supremum diverged, Bernstein's inequality would keep at least half of it on an interval of length $\gtrsim1/n$. This has $x$-measure $\gtrsim n^{-2}$, giving a contradiction to the integral bound for $\Psi$. The same two supremum bounds hold for a complex numerator $A$ of $q$. For the first bound apply Markov on the active interval to a real projection at a point of maximal modulus. A diverging maximum would force $R=\log((1+|A|^2)/(1+p^2))$ to diverge uniformly on a set of length $\gtrsim n^{-2}$. For the second use the same Bernstein argument and
$$
 s(1-T)=s(1-U)+s(U-T).
$$
The first term is controlled at large values by $\Psi$, the second directly by (4).

Bounded trigonometric polynomials of degree $N$ grow off the line by at most $e^{N|\Im\theta|}$ times their real supremum, by the disk maximum principle. Taking $\theta=z/n$ or $\pi-z/n$ gives local compactness. The affine coordinate (5) gives the same analytic limits by $2n\arcsin(z/(2n))\to z$. Thus along a subsequence $p\to P$ and $q\to Q$ in (5) at both ends, with the stated exponential bound on $f$. The limiting $P$ cannot vanish identically by the exterior $I_\sigma$ integral, since then its integral over $\rho<-1$ would be infinite. Real-rootedness persists. On each finite edge interval Fatou's lemma applies, as it does to the upper zero sums by local convergence and conjugacy on the endpoint with reversed orientation. Using $F(\lambda)=B_\lambda+\lambda\beta$ yields
$$
 \liminf n^4(L-B_\lambda)\ \ge\ \frac c4
 \sum_\pm {\cal E}_{a_\pm}(f_\pm,Q_\pm).                         \tag{6}
$$

For now $Q$ in (6) can have infinitely many moves. We justify the reduction. On a real compact interval away from the zeros of $P$ the logarithm of $q/p^2$ is a bounded sum of nonnegative logarithms. A single real test point away from the zeros thus bounds each move belonging to a bounded root location in scaled coordinates. Pass to subsequences of all local roots and moves on an exhaustion, including zero moves. For roots outside $[-M,M]$ the logarithms in the sum vary on any fixed compact set by at most $O(1/M)$ times their sum at the test point, by differentiation. Consequently
$$
 Q/P^2=C_0\prod_j(1+b_j^2/(Y-t_j)^2),\quad C_0\ge1.
$$
Here and below the identity on the real line away from the zeros suffices. Convergence at the test point gives the required summability. [Edge functions, §2](edge.md) shows that the translates of $f$ far to the right approach sinusoids of a common positive frequency, using only (6). If $C_0>1$, the integral of $\rho(U-T)$ diverges, by considering the portions where $|f|$ is bounded below. Hence $C_0=1$. This proves the lower bound in (2).

## 4. Upper bound and the contact equality

The two companion constructions give the following order of limits. For any two finite-energy choices in (1), [truncation](truncation.md) gives pairs of lists of prescribed magnitudes at extrema, with only finitely many exceptional magnitudes on the active side and finitely many roots on the inactive side. For each fixed pair of lists [finite synthesis](finite.md) gives a continuous family at all large $n$ on
$$
 \lambda\in \lambda_0[1-n^{-1/2},1+n^{-1/2}].
$$
Its two limiting profiles have the prescribed data. The construction works independently of the positions of the selected finite moves, which are transported along the corresponding ordered roots. In this order of limits,
$$
 \limsup_{\text{lists}}\ \limsup_n\ \sup_\lambda\
 n^4(L+\lambda b-F(\lambda))
 \le \frac c4\sum_\pm {\cal E}_{a_\pm}(f_\pm,Q_\pm).            \tag{7}
$$
We use a limsup over the particular sequence of lists from the construction.

For each sufficiently late fixed pair the family has $b>\beta$ at the left endpoint and $b<\beta$ at the right for sufficiently large $n$. Indeed apply ZC (3) at $\lambda_0$ and (7) at either endpoint. The tangent excess $F(\lambda_0)+\beta(\lambda-\lambda_0)-F(\lambda)$ is $\gtrsim\lambda_0/n$ there, by integrating the derivative of $\mathrm{arcosh}\sqrt{w/\lambda}$ on any closed interior subinterval of positive length. This exceeds the $O(n^{-4})$ error. By (3) or continuity of the roots of $1+q$, $b$ is continuous. At a crossing $b=\beta$, concavity gives $L-B_{\lambda_0}\le L+\lambda b-F(\lambda)$. This proves the upper bound in (2) by (7) and the definition of the infimum. Existence of finite-energy choices already follows from (6) and the ZC upper bound. Strict positivity follows from the ZC lower bound.
