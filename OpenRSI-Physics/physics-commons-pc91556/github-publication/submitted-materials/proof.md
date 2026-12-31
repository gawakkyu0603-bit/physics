# Sharp wave-packet participation at the square of the hopping range

**Theorem.** In the revised [PC-91556, proposal 13960](https://github.com/OpenRSI-Foundation/physics-commons/issues/13960), with the infimum over all admissible velocities at each integer $R$,
$$
 P(R,R^2)=\frac12+\left(\frac1\pi+o(1)\right)\frac{\log R}{R}.
$$
There is no time average.

**Prior work.** The [fixed proof by Zhang and Cui](https://github.com/DelicateNorman/wave-packet-spreading-at-fixed-time/blob/7fc310bcefe423cb7a33bed59d685df0cd658329/proof.md) gives this first correction for $R^{20}\le t\le R^C$ and establishes the baseline at $R^2$. We use their completion of squares, their sharp Remez argument once a large slope is available, and a modification of their Chebyshev construction. At $t=R^2$ we separate the two branches in momentum on local speed windows. The squared error from uniformity detects each branch even if a stationary phase expansion on the scale $1/R$ would have large errors. The matching construction uses comparison with a quadratic phase and cancellation of a discrete quadratic sum.

## 1. Notation and elementary estimates

Throughout put
$$
 t=R^2,\qquad H=\log R,\qquad \lambda=H/R,\qquad \rho=H^2/R,\qquad y_j=j/t.
$$
All estimates concern large $R$. The real coefficients give $E(k)=-\sum_{m=1}^R b_m\cos(mk)/m$ and $v=E'$. The hypotheses imply $v$ increases from zero to one on $[0,a]$, decreases to zero on $[a,\pi]$, and is odd. On an arc or union of arcs $K$ define
$$
 U_K(j)=\frac R{2\pi}\int_K e^{i(jk-tE(k))}\,dk,\qquad
 \|u\|_*^2=\frac1t\sum_{j\in\mathbb Z}|u(j)|^2 .
$$
Let $U=R\psi$ denote the result on the full circle. Parseval gives $\|U_K\|_*^2=|K|/(2\pi)$, and disjoint arcs give orthogonal vectors. In particular $\|U\|_*^2=1$, and $U(-j)=U(j)$.

We use two elementary oscillatory estimates. On a monotone arc with speeds at distance at least $h>0$ from $y_j$,
$$
 |U_K(j)|\lesssim 1/(Rh).
 \tag{1}
$$
This is integration by parts with monotone phase derivative. If the speeds lie in an interval $I$, the squared norm on indices at speed distance at least $h\ge1/t$ from $I$ is $O(1/(th))$, by summing the reciprocal squares. Such estimates also hold for a bounded number of arcs. On a single interval where $|v'|\ge T>0$, we have $|U_K(j)|\lesssim T^{-1/2}$. Indeed the part with $|y_j-v|\le\sqrt{T/t}$ has length at most $2/\sqrt{tT}$, and (1) treats the rest.

Let $I(v,t)=t\sum_j|\psi_j|^4$ and $B=\{j: |j|\le t+R\}$. Then
$$
 I(v,t)=\frac12+\frac1t\sum_{j\in B}(|U(j)|^2-1/2)^2+O(1/R).
 \tag{2}
$$
The mass and scaled fourth moment outside $B$ are $O(1/R)$ by (1). Expanding the square and using $|B|/t=2+O(1/R)$ proves (2).

## 2. Mass on speed intervals

For the lower bound consider any sequence satisfying
$$
 I(v,t)\le \frac12+O(\lambda).
 \tag{3}
$$
All implicit constants below may depend on the fixed bound in (3). Write $\|u\|_{*,I}$ for the restriction to $y_j\in I$. For an interval $I$ of length $h$ inside $[-1,1]$, (2) and Cauchy–Schwarz give
$$
 \|U\|_{*,I}^2=h/2+O(1/t+\sqrt{(h+1/t)\lambda}).
 \tag{4}
$$
For arbitrary intervals of length $h$ the same argument on the portion in $B$ and the exterior tail bound give $\|U\|_{*,I}^2\lesssim h+\lambda$.

For any interval $I\subset[0,1]$ the preimage $K=v^{-1}(I)$ on the positive half-period satisfies
$$
 |K|\lesssim h+\lambda,\qquad |K|\gtrsim h\quad\text{if }h/\lambda\to\infty .
 \tag{5}
$$
The lower bound is uniform once $h/\lambda$ exceeds a sufficiently large constant. For the upper bound, put $w=|K|/(2\pi)=\langle U_K,U\rangle_*$ and enlarge $I$ by $\lambda$ on both sides. The inner product on the enlargement is at most $C\sqrt{w(h+\lambda)}$. On each of the two intervals at distance between $s$ and $2s$ from $I$, $\lambda\le s\le1$, the inner product in modulus is at most
$$
 C(ts)^{-1/2}\sqrt{s+\lambda}\lesssim1/R
$$
by (1) and (4) with its arbitrary-interval bound. The dyadic sum costs $O(\lambda)$ and the part at distance at least 1 costs $O(1/R)$. This proves the upper bound by solving the quadratic inequality. For the lower bound take the middle half of $I$. On it the complementary arcs have squared norm $O(1/(th))$ by (1), while the total squared norm is $\gtrsim h$ by (4). This implies (5).

Let $k_1(y)<a<k_2(y)$ be the two inverse branches, extended by continuity at the endpoints. By (5), for $\rho/4\le y\le1-\rho/4$ the gap $q=k_2(y)-k_1(y)$ satisfies
$$
 q\gtrsim1-y,\qquad \pi-q\gtrsim y.
 \tag{6}
$$
Indeed these are the lengths of the preimages of $[y,1]$ and $[0,y]$ respectively. Each inverse branch varies by at most $C(h+\lambda)$ on an interval of length $h$.

## 3. Local separation of interference

Define the full positive branches $A=U_{[0,a]}$, $B_+=U_{[a,\pi]}$ and
$$
 X(z,w)=(|z|^2+|w|^2-1/2)^2+2|zw|^2 .
$$
We claim
$$
 \frac1t\sum_{\rho\le y_j\le1-\rho}X(A(j),B_+(j))
 \ \le\ \frac1t\sum_{j\in B,\ j>0}(|U(j)|^2-1/2)^2+o(\lambda).
 \tag{7}
$$

We detail the localization. Use a smooth nonnegative partition on speed, summing to 1 on $[\rho,1-\rho]$, to at most 1 everywhere and supported in $[\rho/2,1-\rho/2]$. For a window centered at $y$ write $h=\min(y,1-y)$. Its weight $\chi$ is supported in $[y-ch,y+ch]$ and satisfies $\|\chi^{(n)}\|_\infty\le C_n h^{-n}$, for a sufficiently small fixed $c>0$. There are $O_c(1)$ windows per dyadic range of $h$. For example, start at $1/2$ and take centers $2^{-1}(1-c/4)^j$ down to the first center at most $\rho$, together with their reflections. Use smooth bumps equal to one on radius $ch/2$ and vanishing outside radius $ch$. If their sum is $S$, multiply by a smooth function of $S$ equal to $1/S$ for $S\ge1$ and nonnegative with $S$ times the function at most one everywhere. Bounded overlap and comparable scales on overlaps give the asserted derivative bounds.

In each window let $z,w$ be $U_K$ on the two inverse images of $[y-2ch,y+2ch]$, one on each branch. Their momentum supports have lengths at most $C(4ch+\lambda)$ by (5). The centers $k_1(y),k_2(y)$ are in the respective supports. By (6), the distances of $q$ and $2q$ to $2\pi\mathbb Z$ are at least $c_0 h$ for a constant $c_0>0$. Thus $c$ can be fixed so small that any signed sum of at most four momenta in these supports whose center sum is $\pm q$ or $\pm2q$ stays at distance at least $c_0 h/2$ from $2\pi\mathbb Z$. Here $\lambda/h=o(1)$ uniformly.

For each integer $N\ge1$, summation by parts $N$ times gives
$$
 \left|\frac1t\sum_j\chi(y_j)e^{ij\theta}\right|
 \lesssim_N h\,(1+th\,\operatorname{dist}(\theta,2\pi\mathbb Z))^{-N}.
 \tag{8}
$$
The normalized sum of absolute $N$th differences is $O_N(h(th)^{-N})$, and the trivial bound is $O(h)$. Now expand
$$
 (|z+w|^2-1/2)^2-X(z,w)
 =4(|z|^2+|w|^2-1/2)\operatorname{Re}(z\overline w)
      +2\operatorname{Re}(z^2\overline w^2).
$$
Each product on the right has the separated momentum sums just described. Inserting the integrals and applying (8) costs at most
$$
 C_N h\big((Rh)^2+(Rh)^4\big)(1+t h^2)^{-N}
$$
in the weighted average over $j$, since each arc contributes absolute integral $O(Rh)$. With $N=5$ the sum over windows is $o(\lambda)$ by geometric summation and $R\rho=H^2$.

It remains to check the replacement errors at the scale of squared deviations. In this window
$$
 |U-z-w|+|A-z|+|B_+-w|\lesssim1/(Rh)
$$
by (1) on the complementary monotone pieces. The weighted squared norms of $U,z,w$ are $O(h)$ by (4), (5) and Parseval. Thus replacing $|U|^2-1/2$ by $|z+w|^2-1/2$ costs $O(1/(R^2h))$ in squared norm of the difference. Likewise for replacing the vector
$$
 (|z|^2+|w|^2-1/2,\sqrt2\,z\overline w)
$$
by its full-branch version. These estimates follow by factoring differences of products and using $1/(Rh)=o(1)$. In the direct sum of the weighted spaces over the windows the squared errors are $O(1/(R^2\rho))=o(\lambda)$. The original deviation has squared norm $O(\lambda)$ by (2)–(3), so the first replacement changes the squared norm by $o(\lambda)$. The cancellation just proved shows that the localized vector also has squared norm $O(\lambda)$, permitting the second replacement at the same accuracy. The partition properties now give (7).

## 4. Forcing a large slope without a uniform stationary phase formula

By (7) the sum of $X/t$ on the central speeds $[1/3,2/3]$ is $O(\lambda)$. For $p=|z|^2\le1/4$ minimization over $|w|^2\ge0$ gives
$$
 X(z,w)\ge p-3p^2.
 \tag{9}
$$
For $p\ge1/4$ the minimum is $(p-1/2)^2$. In particular $X$ is bounded below by a positive constant if $1/4\le |z|\le1/2$.

Call an index in the central interval low if $|A(j)|\le1/4$, high if $|A(j)|\ge1/2$, and intermediate otherwise. There are $O(t\lambda)=O(RH)$ intermediate indices. At low indices $|A|^2\lesssim X$ by (9), and at high indices $|B_+|^2\lesssim X$ by the product term.

A transition between low and high takes at least $c_1 R/H^2$ lattice steps for some $c_1>0$. To see this, fix a central $j$ and keep on the first branch only the arc with speeds in $[y_j-\lambda,y_j+\lambda]$. The arc has length $O(\lambda)$ by (5). Removing it from the full branch leaves a contribution $O(1/H)$ at both $j$ and $j+l$ if $|l|\le t\lambda/2$, by (1). On the retained arc, after factoring out $e^{il k_1(y_j)}$, the change is $O(R|l|\lambda^2)$ by $|e^{iu}-1|\le|u|$. Hence
$$
 \big||A(j+l)|-|A(j)|\big|\lesssim H^{-1}+|l|H^2/R.
$$
This proves the transition bound. In the list with intermediate indices deleted, each switch between successive retained indices therefore consumes $\gtrsim R/H^2$ distinct intermediate indices in the original list. There are only $O(H^3)$ switches.

It follows that some contiguous interval of central indices of speed width $h\gtrsim H^{-3}$ contains only one of the two retained types, together with possible intermediate indices. For example take the span of the longest run in the shortened list. On this interval one fixed branch has squared norm $O(\lambda)$. This uses the low or high estimates above and, at intermediate indices, $|A|^2+|B_+|^2\le1/2+\sqrt X$ and Cauchy–Schwarz.

Write $M=\|v'\|_\infty$. Take the preimage $K$ on that branch of the middle half of this speed interval. Its length is at least $h/(2M)$. By Parseval the inner product of the full branch with $U_K$ equals $\|U_K\|_*^2$. Thus, writing $w=|K|/(2\pi)$ and using (1) outside the interval,
$$
 w\le C\sqrt{w\lambda}+C(th)^{-1/2}.
$$
One can sharpen the last term by dyadic summation, but this estimate already gives $w\lesssim H^{3/2}/R$, so
$$
 M\gtrsim R/H^{9/2}.
 \tag{10}
$$

## 5. Recovering a full logarithmic length on the fast branches

Set $T=H^{30}$. With $m=|\{k\in(0,\pi):|v'(k)|>2T\}|$, evenness and the [sharp trigonometric Remez theorem of Tikhonov and Yuditskii](https://arxiv.org/pdf/1809.09726#page=2) give
$$
 M/(2T)\le \cosh(2R\operatorname{arcosh}(\sec(m/2))).
$$
This is the degree-$R$ inequality on a set whose complement has length $2m$. A strict length hypothesis can be handled by a limit. If $m\ge\lambda$ we already have enough length. Otherwise $\operatorname{arcosh}(\sec(m/2))=(m/2)(1+O(m^2))$ and (10) gives $m\ge(1-o(1))\lambda$.

We need a controlled number of pieces. Divide $[0,\pi]$ into $\lceil\pi R\rceil$ equal cells of length between $1/(2R)$ and $1/R$. In each use the Taylor polynomial of $v'$ of degree $n=\lceil H\rceil$ from its left endpoint. The error is at most $R/(n+1)!<1$ by the iterated trigonometric Bernstein inequality and $\|v\|_\infty=1$. In every cell containing a point with $|v'|>2T$, retain the set where the absolute Taylor polynomial exceeds $3T/2$. This set contains that cell's whole $2T$-superlevel set and has $|v'|>T$. It has $O(H)$ components and length at least $c_2/(RH^2)$. Indeed the polynomial attains absolute maximum $L>2T-1$, and Markov's polynomial derivative bound on a cell of length $\ell$ is $2n^2L/\ell$. A one-sided interval of length at least $\ell/(16n^2)$ next to the maximum stays above $3T/2$ for large $R$. This also covers a constant polynomial.

Add such retained cells until their retained length reaches $\lambda$ or all are exhausted. The total selected length is between $(1-o(1))\lambda$ and $\lambda+1/R$. At most $O(H^3)$ cells are used, giving $O(H^4)$ disjoint intervals $K$ up to endpoints. Each lies in one branch. We next show that their length is visible in (7).

Put $b=H^8/R$. Restrict each $K$ to the speeds $[2b,1-2b]$. For each resulting speed interval $I=v(K)$ discard the whole piece if $|I|\le4b$. These operations lose at most $O(H^4 b/T)=o(\lambda)$ in momentum length since $|v'|>T$. Let $I^-$ be obtained from $I$ by removing $b$ at each end. On $I^-$ the full containing branch $U_{\rm br}$ satisfies
$$
 |U_{\rm br}(j)|\lesssim T^{-1/2}+1/(Rb)=o(1).
 \tag{11}
$$
Use the second estimate of §1 on $K$, and the first on the remaining parts of the branch, which are separated by the margin $b$ in speed.

Furthermore
$$
 \left|\|U_{\rm br}\|_{*,I^-}-\sqrt{|K|/(2\pi)}\right|
 \lesssim (tb)^{-1/2}+\sqrt{b/T}.
 \tag{12}
$$
On $I^-$ the complementary branch pieces within this same monotone branch have norm $O((tb)^{-1/2})$ by (1), summing from each endpoint. To bound $U_K$ outside $I^-$, first remove speed margins of $2b$ from $I$. The discarded arcs have total length at most $4b/T$, and the remaining part has the same leakage estimate. Parseval and the triangle inequality give (12). The sum of squares of these norm errors over all pieces is $O(H^4/(tb)+H^4b/T)=o(\lambda)$.

On a fixed branch the intervals $I^-$ are disjoint, and all lie inside $[\rho,1-\rho]$. Where a single branch is selected, (9) and (11) give $X\ge(1-o(1))|U_{\rm br}|^2$. If both branches are selected at the same speed, their squared amplitudes are both $o(1)$ and the first square in $X$ alone exceeds their sum. Thus summing (12), or taking the Euclidean norm of its vector of errors, gives
$$
 \frac1t\sum_{\rho\le y_j\le1-\rho} X(A(j),B_+(j))
 \ \ge\ (1-o(1))\frac{\lambda}{2\pi}.
$$
Equations (2) and (7) and the symmetry of $|U|$ give $I(v,t)\ge1/2+(1/\pi-o(1))\lambda$. This was proved on every sequence obeying (3), which includes any possible violating sequence for the lower bound on the infimum.

## 6. A construction with a quadratic slow part

We modify [Zhang and Cui, §4](https://github.com/DelicateNorman/wave-packet-spreading-at-fixed-time/blob/7fc310bcefe423cb7a33bed59d685df0cd658329/proof.md) by taking a higher power of the window and increasing the logarithmic term in the Chebyshev argument. Put
$$
 m=\lfloor R/(30H)\rfloor,\qquad n=R-3(m-1),\qquad
 \alpha=(H+12\log H)/n\sim\lambda.
$$
For large $R$ these are positive. Define
$$
 W(k)=\left(\frac{\sin(mk/2)}{m\sin(k/2)}\right)^6,\quad
 P(k)=\eta W(k)\, T_n^2\left(\frac{\cos(k/2)}{\cos(\alpha/2)}\right),
 \qquad \int_0^\pi P=\pi ,
 \tag{13}
$$
with $T_n$ the Chebyshev polynomial and $\eta>0$. Both factors are even trigonometric polynomials of degrees at most $3(m-1), n$, respectively, by the geometric sum and the evenness of $T_n^2$. The value at zero uses the continuous extension.

On $[0,\alpha]$, $W$ is bounded below by a positive constant and decreases, since $m\alpha\to1/30$ and $x\cot x$ decreases on $(0,\pi)$. The Chebyshev factor decreases strictly there, with strictly negative derivative in the interior. Uniformly on this interval,
$$
 2\operatorname{arcosh}\left(\frac{\cos(k/2)}{\cos(\alpha/2)}\right)
 = \sqrt{\alpha^2-k^2}(1+O(\alpha^2)).
$$
This follows by factoring the cosine difference into two sines and expanding $\operatorname{arcosh}(1+u)$. As $n\alpha^3=o(1)$, $P/\eta$ is comparable to $\exp(n\sqrt{\alpha^2-k^2})$. Its integral is comparable to $e^{n\alpha}\sqrt{\alpha/n}$, by bounding $\alpha-\sqrt{\alpha^2-k^2}$ between $k^2/(2\alpha)$ and $k^2/\alpha$. On $[\alpha,\pi]$ the Chebyshev factor is at most one and
$$
 P(k)\lesssim\eta(1+mk)^{-6}.
$$
Consequently $\eta\asymp H^{-25/2}$. In particular $P(0)>1$ and $P=1$ has a unique solution $a\in(0,\alpha)$ with $P'(a)<0$. Define
$$
 D=\int_0^a(P(k)-1)\,dk,\qquad
 v(k)=D^{-1}\int_0^k(P(u)-1)\,du .
$$
Then $v$ is a sine polynomial of degree at most $R$ because $P-1$ has zero average. Its signs of $v'$ at 0 and $\pi$, unique critical point on $(0,\pi)$, value one there and negative $v''(a)$ give all the required conditions.

Where $0\le k\le\alpha$ and $P(k)\le H^2$ the exponential bound gives $n\sqrt{\alpha^2-k^2}=O(\log H)$, hence
$$
 \alpha-k=O((\log H)^2/(RH))=o(1/R).
$$
In particular
$$
 D=\pi-\alpha+\int_a^\alpha(1-P)-\int_\alpha^\pi P
   =\pi-\alpha+o(1/R),
 \tag{14}
$$
using $\eta/m=o(1/R)$. Split the wave into $U=F+S$, with $F=U_{[-\alpha,\alpha]}$ and $S$ on the complementary arc represented by $[\alpha,2\pi-\alpha]$. Then
$$
 \|F\|_*^2=\alpha/\pi,\qquad \|F\|_\infty=o(1),\qquad
 \|S\|_\infty=O(1).
 \tag{15}
$$
For $F$ the short part with $P\le H^2$ costs $o(1)$ by its length and the rest costs $O(1/H)$ by the second estimate of §1. For $S$ we have $|v'|\ge c>0$ throughout.

The quadratic model on the slow arc is $E_0(k)=E(\pi)-(k-\pi)^2/(2D)$. By integrating twice from $\pi$, for $\alpha\le k\le\pi$,
$$
 |E(k)-E_0(k)|
  =D^{-1}\int_k^\pi (u-k)P(u)\,du
  \lesssim \eta m^{-2}(1+mk)^{-4}.
$$
Reflection gives the analogous bound on the other half. Replacing $E$ by $E_0$ in $S$ changes it by squared norm $O(t^2\eta^2 m^{-5})=o(\lambda)$ by Parseval and $|e^{iu}-1|\le|u|$.

The whole-line Fresnel integral for $E_0$ gives
$$
 G(j)=\sqrt{\frac D{2\pi}}\exp\left(i\pi/4+ij\pi-itE(\pi)
                                      -iD j^2/(2t)\right).
$$
For $|j|\le t$ we claim
$$
 \frac1t\sum_{|j|\le t}|S(j)-G(j)|^2=o(\lambda).
 \tag{16}
$$
In fact the critical point of the quadratic phase is $\pi-Dy_j$. Outside the two speed strips $1-|y_j|\le2/R$ it is inside the slow arc by (14). The omitted Fresnel tails are bounded after normalization by $C/(R(1-|y_j|))$ by (1), or the identical integration by parts on unbounded rays. In the strips use the uniform second derivative bound and boundedness of $G$. The squared error from this truncation is $O(1/R)$ by summation. Together with the phase replacement this yields (16).

## 7. Cancellation of the remaining quadratic sum

We need
$$
 \frac1t\sum_{|j|\le t}G(j)^2\overline{F(j)}^{\,2}=o(\lambda).
 \tag{17}
$$
First, on the exceptional speeds $|y_j|\le\rho$ or $1-|y_j|\le\rho$ in this sum, the squared norm of $F$ is $o(\lambda)$. Fix $0<\epsilon<1/3$. The parts of the fast arc with $|k|\le\epsilon\alpha$ or $|k|\ge(1-\epsilon)\alpha$ cost $O(\epsilon\alpha)$ in squared norm by Parseval. On the remaining parts
$$
 3\rho\le |v(k)|\le1-3\rho
$$
for sufficiently large $R$ depending on $\epsilon$. Indeed $P-1\ge R^{c(\epsilon)}$ on $[0,(1-\epsilon/2)\alpha]$ for some $c(\epsilon)>0$ by (13). Integrate over $[0,\epsilon\alpha]$ and $[(1-\epsilon)\alpha,(1-\epsilon/2)\alpha]$ to obtain the two margins, since $\alpha R^{c(\epsilon)}\gg\rho$. These arcs are monotone and have squared leakage $O(1/(t\rho))$ by (1). Letting $\epsilon\downarrow0$ proves the claim.

On the remaining two ranges expand $\overline F^{\,2}$ as a double integral over $|k|,|k'|\le\alpha$. Up to a constant phase the $j$-sum has phase
$$
 \phi(j)=-D j^2/t-j(k+k'),
$$
because $e^{2\pi i j}=1$. The consecutive increments are monotone and stay in one interval between successive multiples of $2\pi$, at distance $\gtrsim\rho$ from those multiples, on each range. This follows from $D=\pi+O(\alpha)$ and $\alpha=o(\rho)$. The exponential sum is therefore $O(1/\rho)$ uniformly. Indeed write $e^{i\phi(j)}$ as its forward difference divided by $e^{i(\phi(j+1)-\phi(j))}-1$ and sum by parts. The reciprocal has constant real part and imaginary part a monotone cotangent of size $O(1/\rho)$. Since $R^2/t=1$, the whole integral costs $O(\alpha^2/\rho)=o(\lambda)$. This proves (17).

Finally on $|j|\le t$, the deviation $|U|^2-1/2$ differs from $2\operatorname{Re}(G\overline F)$ by a vector of squared norm $o(\lambda)$. The replacements use (15)–(16), the bound $|G|^2-1/2=O(\lambda)$ and $\||F|^2\|_*^2\le\|F\|_\infty^2\|F\|_*^2=o(\lambda)$. The main vector has squared norm $O(\lambda)$, so the squared norms themselves differ by $o(\lambda)$. Expanding and using (17) gives
$$
 \frac1t\sum_{|j|\le t}(|U(j)|^2-1/2)^2
 \le 2\frac D{2\pi}\|F\|_*^2+o(\lambda)
 =\frac{\lambda}{\pi}+o(\lambda).
$$
The remaining indices in (2) cost $O(1/R)$ by (15). This proves the upper bound for the constructed walks and completes the theorem. $\square$
