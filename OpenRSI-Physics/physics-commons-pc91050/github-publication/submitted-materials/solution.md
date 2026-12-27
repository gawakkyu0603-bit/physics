# The logarithmic correction to the maximum number of four-particle impacts

**Yohtaro Soga** (Independent researcher)

## 1. Result and inputs

The answer to [PC-91050, proposed by Xinglang Zhang and Zhiqing Cui in #9203](https://github.com/OpenRSI-Foundation/physics-commons/issues/9203) is **yes**. Use the four equal particles, energy cap, isolated impacts, and $r(g)=r_*+(12+\log(1/g))^{-2}$ of that question. Specifically $\sum_i v_i^2\le1/2$ initially, all initial gaps are positive, and each counted impact has incoming speed at least $\delta$ and both other gaps positive. The count stops at the first sub-resolution impact. The number $r_*$ is the unique root in $(0,1)$ of
$$
 17r^6-138r^5+831r^4-3148r^3+831r^2-138r+17=0
$$
as verified in §§1 and 5 of the proposer note cited below. With the constants specified below and $L=\log(1/\delta)$, the maximum initial count above resolution satisfies
$$
 N(\delta)=\frac{2}{\beta}(1-e^{-\pi/\nu})(L-\log L)+O(1).
$$

Zhang and Cui [ZC, *Counting near-critical impacts*](https://github.com/DelicateNorman/four-particle-impact-count/blob/0624323d73edf2aae67b91ceb21f1c1767844287/proof.tex) obtained the order $L$ and proposed both terms heuristically in §13. We use their word reduction, spectral and flight identities, and backward plane method. The new estimates control the slow amplitude to absolute error $O(1/L)$ even at the ends of the positive arc. This precision is essential for the logarithmic correction. We also construct nonlinear velocity strings on nearly the entire arc and realize them by genuine flights.

For context, the $0121$ sequence and sextic threshold candidate are attributed to [Cipra et al.](https://doi.org/10.1016/S0167-2789(98)00248-6) by ZC. [Dolmaire and Hübner-Rosenau, §1](https://arxiv.org/pdf/2411.10324) discuss the constant-restitution threshold, and [Castorrini and Dolmaire](https://arxiv.org/abs/2512.24812) study collision order via a reduced dynamical system for fixed restitution. [Goldman et al.](https://crablab.gatech.edu/pages/publications/pdf/PRE04831.pdf) consider three balls with restitution tending to one at low speed. Here the limit is the four-particle critical value.

## 2. Uniform reduction for finite strings

Write $q_i=v_{i+1}-v_{i+2}$, $i=0,1,2$. Impact $i$ of speed $g=q_i>0$ acts by $D_i(r)$, replacing $q_i$ by $-rg$ and adding $(1+r)g/2$ to each existing neighbor. Let $J$ exchange coordinates 0 and 2. Use the pair $01$ followed by reflecting the labels, with matrix
$$
 F(r_1,r_2)=J D_1(r_2)D_0(r_1).
$$
The pair speeds are $x=q_0$ and $y=q_1+(1+r_1)x/2$, with $r_1=r(x)$ and $r_2=r(y)$. We recall three inputs from ZC.

1. Every five successive events contain all three labels. A repeat needs an intervening neighboring collision. In an alternation the speeds satisfy $g_{i+2}\le 0.6 g_{i+1}-r_* g_i$, giving $g_5\le 0.6(0.36-2r_*)g_2<0$ if it lasts five steps. Each group of five contracts the Euclidean norm of the mean-zero velocities by a uniform factor below one. Indeed each impact loses squared norm $(1-r^2)g^2/2$. Preservation by a fivefold product would require every impact to fix the same vector, impossible on the mean-zero unit sphere. Use compactness with all coefficients in $[r_*,0.2]$. Thus counts are $O(1+L)$ (ZC §8).
2. For constant $r_*$ every doubly infinite word with strictly positive incoming speeds is a shift of repeated $0121$ by ZC §§2–4. The appendix gives a separate strict-minor verification for this input alone.
3. The characteristic polynomial for common $r$ is $f(X,r)=X^3-(1-r)^2(X^2+X)/4+r^2$. Write $F_*=F(r_*,r_*)$. Its positive double root $\lambda$ has one Jordan block, and the third eigenvalue is $-\eta$ with $\eta>\lambda$. Write $\alpha=(1+r_*)/2$. The first coordinate at three consecutive pair starts determines the vector by ZC §5. Indeed, $x'=q_2+\alpha y$ and $x''=-r_*x+\alpha^2 x'+\alpha(1-r_*)y$ at criticality. The positive-mode eigenvector with first coordinate one is
$$
 v=(1,y_*-\alpha,\lambda-\alpha y_*)^\top,\qquad
 y_*=\alpha\lambda/(\lambda+r_*)>0.
$$
The first impact sends it to $(-r_*,y_*,\lambda-\alpha y_*)^\top$. Neither vector has any zero entry, since $\lambda+r_*>\alpha^2$. These strict inequalities also follow from $0.191659<r_*<0.191660$, $\lambda=(d+\sqrt{d^2+3d})/3$ with $d=(1-r_*)^2/4$ and $\eta=2\lambda-d$.

**Finite core.** In strings with both distances from a center to the ends tending to infinity, every fixed window about that center approaches the periodic language and the corresponding normalized velocity directions. This is the finite-string version of ZC §11. Indeed center and divide all closing vectors by the norm at the center. The coefficients on each fixed window tend to $r_*$ by the contraction and the initial cap. Compactness, bounded inverse matrices and diagonal subsequence extraction give a doubly infinite limiting word with nonzero vectors and nonnegative incoming speeds. Delete the zero-speed events, which fix the vector. Five consecutive deletions are impossible by the first input. The remaining word has the periodic form by the second input. At reflected pair starts the first coordinates on it have form $(a+bj)\lambda^j+c(-\eta)^j$ for all integer $j$. Positivity forces $c=b=0$ and $a>0$, so observability fixes the direction to $v$. Neither phase admits even one insertion of a zero-speed event by the third input. This proves the assertion by contradiction.

Consequently one may discard a fixed number of events at each end to obtain consecutive full reflected pairs, with directions as close to the ray of $v$ as any fixed small tolerance requires. Indeed the allowed length-four windows overlap deterministically. A reflection at the start is harmless. The convergence of directions as the distances to both ends grow is uniform over all strings.

## 3. A comparison on the slow plane

Set $T=F_*/\lambda$. Use fixed coordinates $(a,b,c)$ in the basis starting with $v$ in which $T$ acts by $(a+b,b,-\gamma c)$, $\gamma=\eta/\lambda>1$. Put
$$
 H=\lambda^{-1}\frac{d}{dr}F(r,r)\bigg|_{r=r_*}.
$$
In these coordinates $H_{21}=-\kappa$, using one-based matrix indices. As in ZC §12, compare the coefficient of the increment $s$ in the determinant of $I-T-sH$ with $\lambda^{-3} f(\lambda,r_*+s)$, using $f_{XX}(\lambda,r_*)=2(\lambda+\eta)$.

Here $\kappa=2f_r(\lambda,r_*)/(\lambda^2 f_{XX}(\lambda,r_*))$.

From here on, $q_j$ with a time index denotes the entire closing vector at pair start $j$. Write
$$
 q_j=\exp(-L t_j)\,u_j,\qquad
 t_j=t_0+\beta j/L,\qquad \beta=-\log\lambda .
$$
Here and below $u_j$ denotes the vector with coordinates $(a_j,b_j,c_j)$ in the fixed basis. Its update is $u_{j+1}=(T+E_j)u_j$, with $E_j=(F(r_{1j},r_{2j})-F_*)/\lambda$. Consider $0\le j\le m$ with $m$ comparable to $L$, $t_j$ in a fixed compact subinterval of $(0,\infty)$, and $u_j$ uniformly bounded. Suppose for $j<m$ that
$$
 \|E_j\|\le C_0 L^{-2},\qquad
 \|(E_j-H/(L t_j)^2)u_j\|\le C_0 L^{-3}. \tag{1}
$$
Constants here and below are independent of $L$. The first two coordinates obey
$$
 a_{j+1}=a_j+b_j+O(L^{-2}),\qquad
 b_{j+1}=b_j+O(L^{-2}).
$$
Thus $b_j=O(1/L)$, by summing the first equation and using the bounded variation estimate from the second. Backward summation gives $|c_j|\le C(L^{-2}+\gamma^{j-m})$.

Let $Y(t_0)=a_0$, $\beta Y'(t_0)=Lb_0$ and solve
$$
 Y''+\frac{\kappa}{\beta^2 t^2}Y=0 .
$$
Then uniformly through both endpoints
$$
 |a_j-Y(t_j)|+|Lb_j-\beta Y'(t_j)|=O(1/L). \tag{2}
$$
Indeed the numerical update for $(a_j,L b_j)$ is the forward Euler step of length $\beta/L$ for $(Y,\beta Y')$, with errors $O(L^{-2}+|c_j|/L)$ by (1) and $H_{21}=-\kappa$. The exact solution has bounded derivatives and local truncation error $O(L^{-2})$. Iteration multiplies accumulated errors by at most $(1+C/L)^m=O(1)$, proving (2).

When $a_j>0$, $\|u_j\|\le C a_j$ and both incoming speeds are comparable to $a_j\exp(-L t_j)$, (1) follows automatically. In fact the perturbation of either restitution from $r_*$ differs from $(Lt_j)^{-2}$ by at most $C L^{-3}(1+|\log a_j|)$, by the mean value theorem since $a_j$ is bounded above. The factor $a_j$ absorbs this logarithm. Expanding the two-parameter matrix to first order, the common main term is exactly $H/(Lt_j)^2$. This estimate does not require the two normalized speeds to stay bounded away from zero.

## 4. Upper bound from the last amplitude

Set $\nu=\sqrt{\kappa/\beta^2-1/4}>0$, $R=e^{\pi/\nu}$ and $d_0=1-1/R$. Every nonzero comparison solution has the form
$$
 Y(t)=A\sqrt t\sin\!\left(\nu\log(t/t_0)+\phi\right),\qquad A>0 .
$$
In particular a positive half-cycle has endpoint ratio $R$.

It suffices to consider strings of length at least $d_0 L/\beta$. After the fixed trimming of §2, take $m+1$ full reflected pairs, indexed from 0 to $m$. The original count is $2m+O(1)$ and $m$ is comparable to $L$. Let $A_j$ be the first basis coordinate of the physical closing vector $q_j$. Throughout this core $A_j>0$, and $\|q_j\|$ and the two physical incoming speeds are comparable to $A_j$. Moreover
$$
 \max_{0\le j\le m}\left|\log(A_j\lambda^{-j})-\log A_0\right|=o(L).
$$
Indeed $A_{j+1}/A_j$ is bounded above and bounded away from zero by choosing the fixed tolerance sufficiently small. The ratio tends uniformly to $\lambda$ as the distances to both ends grow, by the direction and coefficient limits of §2. The sum of the absolute logarithmic errors is bounded by an arbitrarily small constant times $m$ plus a fixed cost from the ends.

Choose $M=\max_j A_j\lambda^{-j}$, $S=-\log M$ and $t_0=S/L$. This gives $a_j=A_j\lambda^{-j}/M\in(0,1]$ with maximum one and $\|u_j\|\le C a_j$. The initial cap implies $t_0\ge-o(1)$ by the preceding estimate. The final speed test gives $e^{-L}=\delta\le C e^{-L t_m}$, so $t_m\le1+O(1/L)$.

**Separation from zero.** In fact $t_0$ is bounded away from zero. Otherwise take a subsequence with $t_0\to0$ and $m/L\to\mu>0$. Fix $0<\theta<\mu/R$ and repeat the normalization using the maximum $M'$ only over the suffix $\lfloor\theta L\rfloor\le j\le m$, keeping the original indices. Since $\log(M'/M)=o(L)$, the new times converge at the two ends to $\beta\theta$ and $\beta\mu$. Thus the suffix satisfies (1), with bounded normalized vectors and maximum first coordinate one. By (2) applied from the suffix start, its first coordinates approach a comparison solution with uniformly bounded initial data. Passing to a convergent subsequence of these data, the limiting solution is nonnegative and has maximum one on the limit interval, since the mesh tends to zero. This is impossible on an interval with endpoint ratio greater than $R$.

We may now apply (1) and (2) on the whole core. The amplitude $A$ is bounded above by the initial data bounds and below by the normalization $\max_j a_j=1$. The comparison solution is bounded below by $-C/L$ throughout $[t_0,t_m]$ by (2) and its bounded derivative. Thus the whole phase interval lies in a single positive half-cycle enlarged by $O(1/L)$ at each end. After a multiple of $2\pi$ is removed,
$$
 \phi\ge-C/L,\qquad \phi+\nu\log(t_m/t_0)\le\pi+C/L .
$$
Consequently $R t_0-t_m\ge-C'/L$. Also
$$
 a_m\le C''\bigl((R t_0-t_m)_+ +1/L\bigr).
$$
Indeed the distance in phase from the right zero is bounded in absolute value by $C/L+(\nu\log(Rt_0/t_m))_+$, and $t_m$ is bounded away from zero.

Choose a fixed $K$ large enough that $X=L(Rt_0-t_m)+K\ge1$. Then $a_m\le C X/L$ and
$$
 \delta\le C(X/L)e^{-Lt_m},\qquad Lt_m\le L-\log L+\log X+O(1).
$$
It follows that
$$
 \beta m=d_0 Lt_m-\frac{X-K}{R}
 \le d_0(L-\log L)+O(1)
$$
because $d_0\log X-X/R$ is bounded above. This accounts also for strings that stop well before the right zero.

## 5. Attaining the bound with the speed-dependent law

Choose
$$
 t_0=\frac{L-\log L}{R L},\qquad t_*=R t_0,\qquad
 m=\left\lfloor d_0(L-\log L)/\beta\right\rfloor,\qquad
 Y(t)=\sqrt t\sin(\nu\log(t/t_0)).
$$
We construct a trial orbit between the two zeros, allowing artificial coefficients near the ends. We will remove only boundedly many pairs there. Prescribe $a_0=0$, $L b_0=\beta Y'(t_0)$ and $c_m=0$.

**A continuous boundary construction.** First freeze any two coefficient increments over $r_*$ per pair in the cube $[0,16R^2/L^2]^{2m}$. For these matrices pull the plane $P_m=\{c=0\}$ back under $T+E_j$ to obtain $P_j$, as in ZC §10. Each is the graph $c=Z_j(a,b)$ with $\|Z_j\|=O(L^{-2})$ uniformly. Indeed, choose a norm on the first two coordinates in which the Jordan block has norm strictly below $\gamma$ by weighting the second coordinate sufficiently heavily. For blocks $U,V,W,D$ of $T+E_j$ in row order, the pullback is
$$
 Z_j=(D-Z_{j+1}V)^{-1}(Z_{j+1}U-W).
$$
Here $V,W=O(L^{-2})$ and $D=-\gamma+O(L^{-2})$. On the unit ball the graph norm after one step is at most $\rho\|Z_{j+1}\|+O(L^{-2})$ for some fixed $\rho<1$, proving the assertion by induction.

Start on $P_0$ with the prescribed first two coordinates and iterate. The orbit depends continuously on the cube point and ends with $c_m=0$. The update restricted to the graphs in coordinates $(a,Lb)$ is $I+O(1/L)$, so $a_j,Lb_j$ are uniformly bounded and $c_j=O(L^{-2})$.

Let $s$ stand for either normalized incoming speed at pair $j<m$, computed from $u_j$ by the two functionals in §2 with the frozen first restitution. They are bounded in absolute value by a uniform constant $B_0>1$. Put $h(s)=\min(B_0+1,\max(L^{-2},|s|))$. Send each cube coordinate to
$$
 (12+Lt_j-\log h(s))^{-2}.
$$
This continuous map takes the cube into itself for all large $L$, since $t_j\ge 1/(2R)$. Take a Brouwer fixed point. For either speed $s$ its functional on $v$ is uniformly positive, tending to $1$ or $y_*$. Hence $\|u_j\|\le C(|s|+1/L)$ by the bounds on $b_j,c_j$. In particular $\|u_j\|\,|\log h(s)|$ stays bounded even at sign changes. The same mean value and matrix estimates as in §3 give (1) throughout, and (2) holds with the prescribed $Y$.

**Removing the artificial ends.** The two zeros of $Y$ are simple and
$$
 Y(t_j)\ge c\,\min(j,m-j)/L,\qquad 0\le j\le m
$$
for a fixed $c>0$, by rescaling $t$ by $t_0$ on the fixed interval $[1,R]$. Retain indices $J\le j\le m-J$ for a sufficiently large fixed integer $J$. Then $a_j\ge c J/(2L)$ and $\|u_j/a_j-v\|=O(1/J)$ in physical coordinates. Both normalized speeds are positive, comparable to $a_j$ and unclipped. Each physical speed is at least
$$
 c' (J/L)e^{-Lt_*}=c'J\delta>\delta
$$
by increasing $J$ once. Thus all transitions for $J\le j<m-J$ use exactly the required law. The first retained closing vector has exponentially small norm, so the corresponding mean-zero velocities satisfy the energy cap strictly.

**Physical realization.** We detail why all retained transitions are compatible with a single initial choice of gaps. At a pair start use gaps $p$ on $P_j$ with components $p_0=0$, $p_1=h>0$. At the limiting plane the gap vector is $(0,h,(B-\alpha)h)$ with
$$
 D=\lambda^2/r_*,\qquad B=(2\lambda+r_*+D)/\alpha>\alpha .
$$
Indeed the limiting plane has coordinates $x,y$ of §2 by observability and the plane recurrence of ZC §6. The update satisfies $x'=-Dx+B y$, $y'=\alpha x'-r_* y$ from trace $2\lambda$ and determinant $\lambda^2$. Setting $x=0$ gives the gap formula. Hence the gap choice is well-defined by transversality on all nearby planes.

At $q=v$ and on this limiting gap ray, after impact 0 the flight to 1 takes $h/y_*$, leaving gaps $r_*h/y_*$ and $D h/y_*$ on the two sides. The flight to 2 takes $D h/(y_*\lambda)$ and leaves middle gap $\lambda h$ by $r_*D=\lambda^2$. At each impact the matrix fixes the gap vector since the colliding gap is zero. Thus the new reflected gap vector is $F_*(p-\Delta t\,v)$ for total flight time $\Delta t$. It belongs to the limiting plane with first component zero, so its last component is positive as well. All flight and noncolliding gap tests are strict, with intermediate positivity by linear interpolation.

These same strict tests persist on $P_j$ for the retained velocities and frozen coefficients, by continuity after dividing gaps by $h$ and velocities by their positive amplitude. These divisions only change units in the flight test with coefficients already fixed. Choose $J$ large enough, then $L$ sufficiently large. The new reflected gap vector is exactly $F(r_{1j},r_{2j})(p-\Delta t\, q_j)$ and belongs to $P_{j+1}$, again with first component zero and positive middle gap. This proves induction without any accumulation of directional error. Backing up a short time from the first outer impact gives strict initial separation.

Even if regularity of all subsequent events is required, the finite strict prefix persists on an open set of initial states. On a fixed regular finite itinerary to a fixed time strictly between impacts the flow is locally invertible with smooth inverse, since $g\mapsto g r(g)$ has strictly positive derivative and each flight can be reversed. At any such rational time the tie of two future free-flight contact times is a null condition in the separated state space. Pulling these sets back over countably many rational times and finite itineraries avoids any first simultaneous event by a generic choice in the open set. A first grazing event is impossible from positive gaps under free flight. An infinite regular sequence is itself impossible, since arbitrarily long finite strings would have doubly deep centers, and the suffix comparison of §4 would apply to long segments of a fixed orbit after replacing $L$ by the segment length. We justify this last observation below.

Indeed, in a hypothetical infinite regular sequence take the first $n$ impacts and apply the fixed trimming and normalization of §4 with $L=n$ as a scaling parameter only. No speed cutoff is used in the suffix argument. Here $m/n\to1/2$ and $S/n\to0$ since the first core vector can be kept fixed and the logarithmic errors sum to $o(n)$. The same suffix contradiction excludes the sequence.

We obtain at least $2(m-2J)$ admissible impacts. Together with §4 this proves the claimed estimate.

## Appendix. Checking the periodic-word input

The included Python program gives a short alternative certificate computation for ZC's critical word reduction. It needs only the standard library. Run `python check.py` with assertions enabled. Its decimal values of $\lambda,\kappa,C$ are diagnostic only.

For a word $w$ form one row per incoming speed, the row of its label in the product of the preceding collision matrices, starting at the identity. If four such rows have alternating signed three-row minors all strictly positive or all strictly negative, their cofactor relation makes a strictly positive speed vector impossible. We try the two endpoints with each possible pair of internal rows. A floating calculation only proposes certificates. Every rejection by this test requires strict integer comparisons.

Specifically, bisect the sextic on the grid of denominator $D_0=10^{90}$ and check opposite signs at consecutive points. At the lower endpoint, row $i$ (numbered from 0) is computed exactly after multiplication by $(2D_0)^i$. For a minor on rows $i,j,k$ the integer magnitude must exceed $(2D_0)^{i+j+k}10^{-55}$. The infinity operator norm of each collision matrix on $[0,1]$ is at most 2 and that of its derivative is at most 1. For lengths up to 20 each product entry and its derivative are bounded by $2^{20}$ and $20\cdot2^{20}$ respectively. Thus the derivative of each determinant is bounded by $360\cdot2^{60}<10^{22}$, giving error below $10^{-68}$ at the root. Every accepted sign transfers strictly.

Build survivors through length 20 requiring the prefix and suffix of one less letter to survive. Reject adjacent repeats, $020$, $202$ and any five-letter word missing a label by §2. The minor test leaves 200, 1122 and 2456 words at lengths 10, 15 and 20. Repeatedly discard length-20 words lacking a predecessor or a successor with 19-letter overlap. No window of a doubly infinite feasible word can disappear. After 37 rounds the only survivors are the four length-20 shifts of repeated $0121$. This proves the input used in §2.

## Assistance and reproducibility

OpenAI Codex assisted with the mathematical derivation, literature and issue searches, drafting, independent agent checks and the verification program. The accompanying work record describes the division between results taken from prior work and the present argument. The analytic proof relies on no fit of collision counts or numerical estimate of an asymptotic error.
