# Sharp limits of two transfer estimates for PC-273

Fix the pair, frame, reference factors and notation of [Soga, Sections 2–5](https://github.com/gawakkyu0603-bit/physics/blob/1cbf94dd919166d0887d281200d320338982a316/OpenRSI-Physics/physics-commons-pc273/deep-radius/expanded/radii.pdf). We keep the uniform floor $p_\rho>6\cdot10^{-6}$ and the loss $300\eta$ unchanged. [Xinglang Zhang and Zhiqing Cui](https://github.com/OpenRSI-Foundation/physics-commons/issues/943#issuecomment-7866963552) proved radius $0.07944$ by absorbing the two diagonal products into a linear estimate. We locate the precise limit of their resulting scalar estimate, then improve its cross term.

In each row the **supremum for the stated estimate** lies strictly between the displayed endpoints. The interval width is $10^{-40}$. A negative estimate at a larger radius says nothing about the sign of the true field or the existence of a code.

| Estimate | Lower endpoint | Upper endpoint |
|---|---:|---:|
| Zhang–Cui, $q=0.207$ | 0.0794485631385877279734731498726634886079 | 0.0794485631385877279734731498726634886080 |
| Zhang–Cui, optimal $q>0$ | 0.0794485648102406578660248242798839817275 | 0.0794485648102406578660248242798839817276 |
| Centered cross term below | 0.0794579523125316016217256681399586913469 | 0.0794579523125316016217256681399586913470 |

In particular the third row certifies the closed radius $0.0794579523125316$. The outward test in Section 2 supplies a three-dimensional code for each allowed pair. Section 6 excludes dimension four throughout this ball, so the maximum dimension is exactly three.

## The estimates

For real unit $u\in\mathbb R^{32}$, write $b=\|V(u)\|_F^2=u^TG_Vu$, $y=\sum_{j=3}^4\|Y_j(u)\|_F^2=u^TG_{34}u$. Set
$$
d=0.07868,\quad k=\frac{1.37}{2d},\quad\eta=10^{-8},\quad
K=6\cdot10^{-6}-300\eta+2.13d^2(1.281)(0.465),
\quad H_r(b)=K-k(r^2-d^2)(3+b).
$$
We test nonnegativity for every $u$. Zhang and Cui used $q=0.207$. We study their estimate as a family in $q>0$,
$$
H_r(b)-f_r\{qg(b)+y/q\},\qquad
g(b)=3+5\eta+2.28b,\qquad f_r=1.009r^2/2. \tag{1}
$$
The new estimate is
$$
H_r(b)-r^2\sqrt{y}\,
\frac{3+b+2\eta}{\sqrt{3-((b+5\eta)/(1-\eta))^2}}. \tag{2}
$$
Both decrease strictly with $r>0$. For $0\le r\le 0.08$ each is strictly below the radial field $u\cdot f_{\rm paper}(u)$ by the strict reference floor.

To see the common part, put $Q=W^*W$, $S=EW=rS_0Q^{1/2}$, $T=FW=rT_0Q^{1/2}$ as in Section 3, with $S_0,T_0$ contractions for $r>0$. The weighted linear estimate saves at least
$$
kr^2(1-\eta)[t\,\operatorname{tr}(I-S_0^*S_0)
+(1-t)\operatorname{tr}(I-T_0^*T_0)],\qquad t=0.414.
$$
Indeed $Q\succeq(1-\eta)I$. Because $Y'_j\perp Q$, the two diagonal products may use $S_0^*S_0-I,T_0^*T_0-I$. Their absolute costs sum to at most $r^2(1.281)(0.465)$ times the sum of the two traces. This is covered by the saving. The discarded coefficient is at most $200+750d/(2\cdot1.37)+2kr^2<300$. Comparing the remaining linear cost and the reference polynomial gives $H_r(b)$ before charging the cross term.

For (1), $M=S_0^*T_0$ is a contraction. In a $Q$-eigenbasis, $\lambda_i\lambda_j\le(\lambda_i^2+\lambda_j^2)/2$ and every row and column of $M$ has norm at most one. Thus $\|Q^{1/2}MQ^{1/2}\|_F^2\le\operatorname{tr}Q^2$. Since $\|Q-I-V^*V\|_F\le\eta$ and $b\le0.28$,
$$
\operatorname{tr}Q^2\le 3+2b+b^2+2(\sqrt3+b)\eta+\eta^2\le g(b).
$$
Section 2 gives $\sum_{j=3}^4\|Y'_j\|_F^2\le y[1+3((\sqrt{2/3}\,b+\eta)/(3-2\eta))^2]\le1.009^2y$. Cauchy–Schwarz and Young's inequality give (1).

## Why adaptive Young parameters give the same threshold

More generally, let $A,G\succ0$, $B\succeq0$, $Y\succeq0$ with $Y\ne0$ be real symmetric matrices. The largest $r$ such that
$$
A-r^2(B+qG+Y/q)\succeq0
$$
for some $q>0$ is unchanged if $q$ may depend on the direction being tested. In fact, on $x^TAx=1$ maximize $\phi_x(q)=x^T(B+qG+Y/q)x$ over $x$ to obtain $F(q)$. This convex function diverges at both ends, so it has an interior minimizer $q_*$. The threshold is $F(q_*)^{-1/2}$ when $F(q_*)>0$.

At the minimum the derivatives $\phi_x'(q_*)$ of the maximizing vectors straddle zero. Indeed, taking maximizers at $q_*+h$ and a convergent subsequence as $h\downarrow0$ yields an active vector with nonnegative derivative by comparison with its value at $q_*$. Approaching from the left gives a nonpositive derivative. The active vectors form the unit sphere in the top generalized eigenspace in the $A$-metric. In dimension one the two signs of a vector give the same derivative. In higher dimension connectedness yields an active vector with zero derivative. For that vector $x_*$, $x_*^TYx_*=q_*^2 x_*^TGx_*>0$, so $\phi_{x_*}$ has its unique minimum at $q_*$. This proves uniqueness of the optimal constant and gives one direction defeating every choice of $q$ above threshold.

For (1) take $A=KI+kd^2(3I+G_V)$, $B=k(3I+G_V)$, $G=(1.009/2)[(3+5\eta)I+2.28G_V]$, and $Y=(1.009/2)G_{34}$. The optimal constant satisfies
$$
0.207375056954830799 < q_* < 0.207375056954830800.
$$

## A sharp estimate for a centered product

Define $\tau=\operatorname{tr}(QM)/\operatorname{tr}Q$ and $Z(Q)=Q^{1/2}MQ^{1/2}-\tau Q$. To evaluate the cross terms, use $Y'_j=Y_j-I\operatorname{tr}(Y_jQ)/\operatorname{tr}Q$. This gives
$$
\langle Y'_3,\operatorname{Re}(S^*T)\rangle+\langle Y'_4,\operatorname{Im}(S^*T)\rangle
=r^2\left[\langle Y_3,\operatorname{Re}Z(Q)\rangle+\langle Y_4,\operatorname{Im}Z(Q)\rangle\right].
$$
The squared Frobenius norms of the two Hermitian parts sum to $\|Z(Q)\|_F^2$, so the cost is at most $r^2\sqrt y\|Z(Q)\|_F$.

First take $Q=I+N$, $N\succeq0$, $s=\operatorname{tr}N\le0.281$, $w=\operatorname{tr}N^2\le s^2$. Using the row and column bound above and $\operatorname{tr}(Q^2M)=\tau(3+s)+\operatorname{tr}((N+N^2)M)$ gives
$$
\begin{aligned}
\|Z(Q)\|_F^2
&\le 3+2s+w-(3-w)|\tau|^2+2(s+w)|\tau|\\
&\le 3+2s+s^2+\frac{(s+s^2)^2}{3-s^2}
=\frac{(3+s)^2}{3-s^2}.
\end{aligned}
$$
Here $|\operatorname{tr}((N+N^2)M)|\le s+w$ by diagonalizing $N$. Equality is possible for every such $s$. Take
$$
N=\operatorname{diag}(s,0,0),\quad
M=\operatorname{diag}(1,e^{i\theta},e^{-i\theta}),\quad
\cos\theta=-\frac{3(1+s)^2}{2(3-s^2)}.
$$
The phase exists since $5s^2+6s\le3$, and then $\tau=-(s+s^2)/(3-s^2)$. This sharpness concerns only the isolated norm estimate with free $N,M$.

In the frame apply the bound to $Q/(1-\eta)\succeq I$. Now $s\le(b+5\eta)/(1-\eta)<0.281$, and $Z$ scales linearly with positive rescaling of $Q$. This proves (2).

## Exact verification

Use the pinned `frame.json` and run the reference `certificate.py`, `interpolate.py` and `rank.py` in their own directory. The additional check needs only the Python 3.10+ standard library.

```sh
python -B transfer_limits.py reference/frame.json
```

All decimal constants in the script are rational. For (1) at each lower endpoint it proves the matrix positive definite by integer leading minors. At the upper endpoint a single integer direction makes (1) negative, using $qg+y/q\ge2\sqrt{gy}$ in the optimized case. The same direction at the lower endpoint excludes the two quoted endpoints for $q_*$, while the tested interior $q$ succeeds. Convexity excludes the entire exterior.

For (2) at the lower endpoint the script proves $y+\kappa b<L$ by a positive definite matrix, with rational $\kappa,L$ specified there. Also $H_r(b)>0$ on $[0,0.28]$. It suffices to show
$$
P(b)=\left(\frac{H_r(b)}{r^2}\right)^2
\left(3-\left(\frac{b+5\eta}{1-\eta}\right)^2\right)
-(3+b+2\eta)^2(L-\kappa b)>0.
$$
The negative leading coefficient makes $P''$ concave. Both endpoint values of $P''$ exceed $0.8$. At the rational point $b_0\in[0,0.28]$ in the script, $P(b_0)>P'(b_0)^2/(2\cdot0.8)$. Integrating the lower curvature bound proves positivity on the whole interval. An integer direction violates (2) at the upper endpoint by exact squaring.

Each candidate direction is generated by rounded back substitution and checked by direct rational substitution. Its quality as an approximate eigenvector is never assumed. The check uses no search, external service or floating-point arithmetic.
