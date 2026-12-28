# PC-91126 · A width 0.00268 enclosure and smooth recovery

Yohtaro Soga · Supplement to [#10523](https://github.com/OpenRSI-Foundation/physics-commons/issues/10523)

For the [peak-speed mixing problem](https://github.com/OpenRSI-Foundation/physics-commons/issues/9773), write $D_B=B^3(T(B)-\pi/(8\sqrt6))$. We prove
$$
 \boxed{0.12695<\liminf_{B\to\infty}D_B
 \le\limsup_{B\to\infty}D_B<0.12963.}
$$
The existence proof in [the accepted solution, Sections 5–8](https://github.com/gawakkyu0603-bit/physics/blob/main/OpenRSI-Physics/physics-commons-pc91126/solution.md) then gives $0.12695<C<0.12963$. The bounds themselves are proved below independently of that continuation argument. This addresses [the request in #10523](https://github.com/OpenRSI-Foundation/physics-commons/issues/10523#issuecomment-8128502346).

The improvement is a lower bound using a test function of both time and position. It retains information about how the spatial slope and time derivative must fit together. The upper trial path is from Section 10 of the accepted solution. Here we join it directly to the energy-optimal profile on the finite interval and give the entire recovery argument. The recovery construction is due to [Zhang and Cui, Sections 3–9](https://github.com/DelicateNorman/capped-stirring/blob/be4d5615ddd8a6cf4a91809c2d0ed022842a4959/proof.md). The underlying energy-only problem and optimal profile are due to [Gebhard](https://doi.org/10.1088/1361-6544/adffd9).

## 1. From velocities to the scaled interval

The unit torus carries the stripe $+1$ for $|x|<1/4$, with $-1$ elsewhere. For each fixed $B>0$ we require a smooth periodic incompressible velocity before the terminal time, of speed at most $B$ and squared spatial $L^2$ norm at most one at every time. The transported scalar must tend weakly to zero in $L^2$.

In physical time $\sigma$, let $W_0$ be the odd periodic primitive of the stripe, equal to $c-|x-c|$ on $[0,2c]$, $c=1/4$. Consider Lipschitz periodic paths from $W_0$ to zero with
$$
 \rho=W_x,\qquad m=-W_\sigma,\qquad
 |\rho|+|m|/B\le1,\qquad \int_{\mathbb T} f(m,\rho)\,dx\le1,
 \qquad f(u,v)=\frac{u^2}{1-v^2}.
 \tag{1}
$$
Use $0/0=0$. These constraints hold almost everywhere and are convex since $f$ is the average of the two quadratic perspectives $u^2/(1\pm v)$.

Every mixing flow gives such a path. At $x$ average the law of color and horizontal velocity over the vertical circle, then equally mix with the law at $-x$ reversing horizontal velocity. The resulting velocity mean vanishes since the original vertical average is independent of $x$ by incompressibility. Write $\rho$ for the color mean and $m$ for the mean product. Then $\rho$ is even, $m$ odd, and $\rho_\sigma+m_x=0$ distributionally. The probabilities $(1\pm\rho)/2$ carry horizontal fluxes $\pm m/2$, so the cap gives (1) and conditional Jensen gives its integral bound. An absent color forces $m=0$. The zero-mean periodic primitive of $\rho$ exists by conservation, is odd, and has time derivative $-m$ since the mean flux vanishes. Its bounded derivatives give a Lipschitz extension with the required traces by initial transport and terminal weak mixing.

Averaging $W$ also with $W(\sigma,2c-x)$ preserves oddness, the traces and (1). Write
$$
 A=B^2 c,\qquad t=B^3\sigma,\qquad s=B^2|x-c|,\qquad Z=B^2 W
$$
on the positive half-period. Thus $0\le s\le A$ and
$$
 Z(0,s)=A-s,\quad Z(t,A)=0,\quad Z(t_{\rm end},s)=0,\quad
 |Z_t|+|Z_s|\le1,\quad 4\int_0^A f(Z_t,Z_s)\,ds\le1 .
 \tag{2}
$$
Indeed $Z_t=-m/B$, $|Z_s|=|\rho|$, and the four quarters contribute equally. Conversely reflect evenly about $c$, oddly about zero and undo the scaling. The seams agree by the boundary value at $A$. Section 5 proves recovery from (1) with arbitrarily small added time at each fixed $B$. Hence the infimum of scaled durations in (2) equals $B^3T(B)$.

## 2. An energy clock

For $0<\lambda<A$ and $U=A-\lambda$ put
$$
 z_*=\begin{cases}
 A/2-s^2/(2\lambda), & s\le\lambda,\\
 (A-s)^2/(2U), & s\ge\lambda ,
 \end{cases}
 \quad Z_*=\sqrt{2U z_*},\quad
 E_*=\sqrt{2A\lambda/(3U)} .
$$
Direct integration gives $\int_0^A(z_*)_s^2=A/3$ and $\int_0^A Z_*^2=A(A^2-\lambda^2)/3$. Choose $\lambda$ for a given slice by $\int_0^A Z^2=A(A^2-\lambda^2)/3$, possible since $|Z|\le A-s$. At an interior value put $z=Z^2/(2U)$. Then $\int_0^A(z-z_*)=0$ and $z-z_*\le0$ on $[\lambda,A]$. The continuous slope of $z_*$ gives
$$
 2\int_0^A(z_*)_s(z-z_*)_s
 =-2(1/\lambda+1/U)\int_\lambda^A(z-z_*)\ge0.
$$
Hence $\int_0^A z_s^2\ge A/3$. Cauchy–Schwarz and (2) imply
$$
 \left|\frac{d}{dt}\int_0^A Z^2\right|^2
 \le\int_0^A Z^2(1-Z_s^2)\le U^2 E_*^2.
$$
Since $2A\lambda/3=U E_*^2$, this proves $E_*|\dot\lambda|\le1$. Truncate the clock integral to compact interior parameter intervals, apply the Lipschitz chain rule to the squared norm, and take limits. The remaining time is at least $\int_\lambda^A E_*\,d\lambda$. In particular
$$
 \int_0^A E_*\,d\lambda=B^3\frac{\pi}{8\sqrt6},\qquad
 \lim_{A\to\infty}\int_0^R E_*\,d\lambda=(2R/3)^{3/2}
 \quad\text{for fixed }R.
 \tag{3}
$$

## 3. A weighted estimate on startup

For large $A$, time 3 is available by (3). Write $q=A-Z$ and $(u,v)=(q_t,q_s)$. We have $q\ge s$ and $q\le\max(t,s)$ for $t\le3$. For the latter use that $q$ is 1-Lipschitz in the maximum norm by (2), comparing to $(0,\max(s-t,0))$. The Lipschitz estimate follows by convolving in the interior and passing to the boundary by continuity. In particular $q=s$ for $s\ge t$. Let $L(t)=\int_0^t(q-s)\,ds$. At time 3 the clock parameter satisfies
$$
 A\lambda^2/3=2AL(3)-\int_0^3(q^2-s^2)\,ds\le2AL(3).
$$
Thus any uniform upper bound $L(3)\le L_*$ implies
$$
 \liminf D_B\ge 3-(2/3)^{3/2}(6L_*)^{3/4}
 \tag{4}
$$
by (3), subtracting the reference duration and taking infima.

On $1/4\le t\le3$, $0\le s\le t$, choose a positive Lipschitz weight $w$ ending at $w(3,s)=1$, and a positive piecewise constant $\mu(t)$. Put
$$
 F(t)=\int_0^t w(t,s)(q(t,s)-t)\,ds,\qquad
 G(t,s)=\int_0^s w_t(t,y)\,dy .
$$
The moving boundary term vanishes. Integrating by parts, then completing squares twice, gives
$$
 \begin{aligned}
 F'&=\int_0^t [w(u-1)-Gv]\,ds\\
 &\le \frac{\mu}{4}+
 \int_0^t\left[\frac{w^2}{4\mu}(1-v^2)-w-Gv\right]ds\\
 &\le \frac{\mu}{4}+
 \int_0^t\left[\frac{w^2}{4\mu}-w+\frac{\mu G^2}{w^2}\right]ds .
 \end{aligned} \tag{5}
$$
Here $wu\le\mu f(u,v)+w^2(1-v^2)/(4\mu)$ holds also at unit slope. Since $F(1/4)\le0$ and $F(3)=L(3)-9/2$, we need only integrate the last line. The term $G$ is what makes this estimate sensitive to the evolution of the slope.

### Rational certificate

The 45 rows of TABLE in [check.py](check.py) specify this weight. Set $P=100000$. On interval $i=0,\ldots,43$ write $j=4+i$, $r=16t-j\in[0,1]$, $z=s/t$. Read row $i$ as $(a,b,l)$ and the first two entries of the next row as $(a+\Delta a,b+\Delta b)$. Set
$$
 H=j+r,\qquad W_1=Pw=a+r\Delta a+(b+r\Delta b)z^2,\qquad P\mu=l .
$$
The endpoint coefficients $(P,0)$ give the terminal weight. Differentiating at fixed $s$ yields
$$
 V=3PG=3H\Delta a\,z+
 \big[j\Delta b-2b-r\Delta b\big]z^3 .
$$
Thus the increment bound in (5) over this interval, multiplied by $256P$, is
$$
 4l+\int_0^1\!\int_0^1 H
 \left[\frac{W_1^2}{4l}-W_1+\frac{l V^2}{9W_1^2}\right]dz\,dr .
$$
On the entire square $W_1\ge m=\min(a,a+\Delta a)>0$ because both endpoint quadratic coefficients are nonnegative. Replace $W_1^{-2}$ by
$$
 \sum_{k=0}^{14}\frac{(-1)^k(k+1)(W_1-m)^k}{m^{k+2}} .
$$
This is an upper bound by the negative fifteenth derivative of $x^{-2}$ on $x>0$. Every monomial $r^d z^e$ integrates to $1/((d+1)(e+1))$. Exact rational summation and upward rounding to a multiple of $10^{-10}$ give
$$
 L(3)\le L_*=\frac{7658160801}{5000000000},\qquad
 (3-0.12695)^4>(2/3)^6(6L_*)^3 .
$$
This proves the lower bound via (4). Optimality of the table is unnecessary.

## 4. An upper bound with a direct join

Take $Z=A-q$, where $q=\max(s,t)$ up to $t=1/4$. This costs $4t$ in (2). Thereafter use $q=s$ for $s\ge t$ and
$$
 q=t\left(1-\tfrac12\beta(t)(1-z^2)\right),\qquad z=s/t,\quad s\le t .
$$
Increase $\beta$ continuously from zero to one by affine segments. With intercept $b=\beta-t\beta'$,
$$
 u=1-\beta+b(1-z^2)/2,\qquad v=\beta z.
$$
The conditions $0\le\beta\le1$, $-1\le b\le\beta$, $2(1-\beta)+b\ge0$ ensure $u\ge0$ and $1-v-u=(1-z)(\beta-b(1+z)/2)\ge0$. At fixed $z,b$, $f(u,v)$ is nonincreasing in $\beta$ since $\beta z^2u\le v(1-v)\le1-v^2$. Thus we can use the largest time and the starting $\beta$ of each step when checking $4t\int_0^1 f(u,v)\,dz\le1$.

For reproducibility, the upper function in [check.py](check.py) repeats the accepted integer test. Take $N=2^{15}$, $n=256$, $P=N2^{30}$ here, $S=2^{40}$. At $t=j/N$ start at $\beta=X/P$, initially $X=0$. Try a positive increment $r/P$ over time $1/N$ and stop early at $\beta=1$ if necessary. Thus $b=Y/P$, $Y=X-jr$. The endpoint conditions are checked directly. The trapezoid sum for $f$ on $n$ equal intervals plus $1/(4n^2)$ is an upper bound. Indeed $v$ is affine, $u$ differs from its chord by at most $1/(8n^2)$, $|\partial_u f|\le2$ on the diamond, and convexity bounds the chord integral by the trapezoid. At node $i/n$ round $S/(1-v^2)$ upwards to $w_i$. With endpoint multiplicities one and interior multiplicities two, denoted by $m_i$, test
$$
 \begin{aligned}
 g(Y)&=\sum_{i=0}^n m_i w_i[2n^2(P-X)+(n^2-i^2)Y]^2,\qquad
 d=2nS(2n^2P)^2,\\
 4(j+1)\left[g(Y)+d/(4n^2)\right]&\le Nd .
 \end{aligned}
$$
An integer square root gives a candidate from the quadratic in $Y$. Each candidate must pass the actual inequality. The last index is $101532$. At the join
$$
 R=\frac{jr+P-X}{Nr}=\frac{10704694412968}{3454775558144}>\frac32,\qquad
 (R-0.12963)^2<(2R/3)^3 .
$$

At $t=R$, $q=p=(R^2+s^2)/(2R)$ on $[0,R]$. Join $A-p$ to $Z_*(R,s)$ by linear interpolation, leaving $s\ge R$ fixed at $A-s$. For $A>R$,
$$
 (A-p)^2-Z_*^2=p^2-s^2=\frac{R^2}{4}(1-s^2/R^2)^2 .
$$
Both profiles are at least $A-R$, and their absolute slopes are at most $s/R$ since $|(Z_*)_s|=(A-R)s/(R Z_*)$. Thus their difference in value is at most $R^2(1-s/R)/(2(A-R))$. Use duration
$$
 \delta_A=\frac{R^2}{2(A-R)}\max(1,2\sqrt R).
$$
Then $|Z_t|\le (1-|Z_s|)/\max(1,2\sqrt R)$ throughout this join. Both constraints follow from (2) since the active length is $R$ and $(1-|Z_s|)^2\le1-Z_s^2$.

Now follow $Z_*(\lambda,s)$ on $R\le\lambda<A$ with $dt=E_*\,d\lambda$. Differentiation yields
$$
 (Z_*)_\lambda=-\frac{Z_*}{2U}(1-(Z_*)_s^2),\qquad
 4\int_0^A f((Z_*)_\lambda,(Z_*)_s)\,ds
 =\int_0^A [Z_*^2/U^2-(z_*)_s^2]\,ds=E_*^2 .
$$
The slope is at most one in absolute value. The required speed clock is at most $Z_*/U\le\sqrt{A/U}\le E_*$ because $\lambda\ge3/2$. The profile tends uniformly to zero as $\lambda\uparrow A$, with the diamond bound giving a Lipschitz extension in scaled time. By recovery and (3),
$$
 D_B\le R+\delta_A-\int_0^R E_*\,d\lambda,\qquad
 \limsup D_B\le R-(2R/3)^{3/2}<0.12963 .
$$

## 5. Recovery with both instantaneous bounds

We prove that any path (1) of physical duration $D$ gives a smooth mixing flow starting from the actual stripe and taking at most $D+\epsilon$ for every $\epsilon>0$. The argument below supplies all steps of the construction credited to Zhang and Cui above. Fix $B>0$. For a grid of side $\ell=1/M$ let
$$
 b_M=\sum_Q\left||Q\cap E|-\ell^2/2\right|,
$$
where $E$ is the positive set and $Q$ runs over grid squares. We first give a time bound for correcting small $b_M$, uniform in the shapes of the sets. Then we show how to reach the required accuracy.

### 5.1. Rearrangement in one square or two adjacent squares

For any two measurable subsets of equal area in such a rectangle, there is a smooth divergence-free motion supported in its interior, at speed at most one, taking the first set to within arbitrary symmetric-difference area of the second in time at most $C_0\ell$ for an absolute $C_0$. It rests near both ends.

First consider just two neighboring tiles of side $a$. Center their rectangle and divide physical coordinates by the respective half-widths to obtain $\xi,\eta$. For an integer $k\ge1$ let $H=(\xi^{2k}+\eta^{2k})^{1/k}$. For $0<h<1$ the sublevel area is $Sh$ by homogeneity, with $S\le2a^2$ the area at level one. Each level is a smooth closed curve with nonzero gradient. Increasing the level by $dh$ sweeps a strip of normal width $dh/|\nabla H|$ to first order. Thus its Hamiltonian period $\oint ds/|\nabla H|$ equals $S$. Central symmetry makes the two arcs between opposite points take equal times. In time $S/2$ the motion exchanges the tiles on this level by central inversion.

Use a smooth function of $H$ whose derivative is one on $[\delta,1-\delta]$, between zero and one everywhere, and zero near zero and above $1-\delta/2$. The Hamiltonian field is now smooth with interior support, since it vanishes near the center and the boundary. For $H\le1$ each normalized partial derivative of $H$ has magnitude at most $2\sqrt H$, so physical speed is at most $6/a$ independently of $k$. Multiply the field by a nonnegative smooth time bump of integral $S/2$ and maximum at most $a/6$, supported inside a time interval of length $12a$ (rescale a unit-integral bump of maximum at most two). This realizes the half period at speed at most one. The missed area $2a^2-S(1-2\delta)$ tends to zero by taking $k$ large and $\delta$ small.

Tile the original rectangle with mesh $a=\ell/n$. Approximate each set by its majority tiles. The error tends to zero by Lebesgue differentiation, since a tile containing a density point lies in a comparable-area shrinking ball about it. Change counts to the nearest integer to the common area divided by $a^2$. The additional area changed is at most the previous error plus $a^2$. A permutation of tiles carries one rounded pattern to the other.

To route this permutation, use a bipartite multigraph of initial and final rows with one edge per tile. Every vertex has degree equal to the number of columns. A positive regular bipartite graph has a perfect matching: counting incident edges gives at least as many neighbors as vertices in every subset on the left. If a maximum matching missed a left vertex, the alternating paths from it could reach no unmatched right vertex, else the matching could be enlarged. All neighbors of the reachable left vertices would then be matched to reachable left vertices other than the start, contradicting the count. Removing matchings successively assigns each edge an intermediate column. Permute along rows into these columns, along columns into the target rows, then along rows to the targets.

Each line of length $b\le2n$ can be sorted by $2b$ rounds of parallel comparisons on alternating odd and even bonds. Thresholding commutes with each comparison, so it suffices to sort bits. Label ones from the right and zeros from the left, starting at one. An inverted pair with labels $i,j$ crosses by round $2(i+j)$. Indeed any intervening one must cross this zero and has smaller label, and any intervening zero must cross this one and has smaller label. Same-bit order is preserved and no new inversions form. Induction leaves the pair adjacent with two rounds to cross, and $i+j\le b$. This proves the sorting bound.

Use the tile motion in parallel on each disjoint round. With at most $12n$ rounds the time is at most $144\ell$. The total exceptional area is bounded by the sum over the finite list of swaps by area preservation, and can be made arbitrarily small. Exact orientation within a tile is immaterial for either rounded pattern. This proves the claim.

### 5.2. A finite-time tail with weak convergence at all times

Suppose $|E|=1/2$ and $b_M<\ell^2/100$. On the nonperiodic grid graph choose a rooted spanning tree. Each child sends its subtree sum of signed excesses $|Q\cap E|-\ell^2/2$ to its parent, reversing direction for a negative sum. The net outgoing amount at each vertex equals its excess by cancellation, including the root by total balance. Each transfer has size at most $b_M$.

Schedule four matchings by direction and parity of the smaller coordinate along each edge. On every pair of squares choose a target pattern transferring the scheduled amount from their **actual** current areas, preserving the pair total. This is always feasible with the following error budget. Approximate each target by Section 5.1 with total symmetric-difference error over the four matchings below $\ell^2/1000$. A cell sees at most four edges, so its deviation from half throughout the schedule at round endpoints is at most $5b_M+\ell^2/1000<0.06\ell^2$. Both signs have ample available area. In the cell mass vector each approximation adds an error of sum of absolute values at most its symmetric difference. The prescribed transfers cancel the initial deviations, leaving $b_M<\ell^2/1000$.

Next, in parallel inside each cell, target one quarter of its actual positive area in each of its four children. The ideal finer imbalance sum equals the current one. Make this next total error below $\ell^2/1000$, giving $b_{2M}<(\ell/2)^2/100$. Repeat with halved side lengths. Use speed $v_0=\min(1,B)$, rescaling time, and fixed slots of length $5C_0\ell/v_0$ at each current scale. The series takes at most $10C_0/(Mv_0)$, and both budgets hold at every time on the unit torus. Rest intervals at all joins give smoothness before the sum, since every compact subinterval meets only finitely many stages.

At a stage start the absolute pairing of color with any smooth test $\phi$ is at most $2b_M\|\phi\|_\infty+\sqrt2\ell\|\nabla\phi\|_\infty$, by subtracting a constant in each cell. At any intervening time the extra change is at most $5C_0\ell\|\nabla\phi\|_\infty$ by the displacement bound. Both estimates vanish as the stages progress. Density and the constant scalar $L^2$ norm prove weak convergence along the entire time interval up to its endpoint.

### 5.3. Reaching the tail from the stripe

Choose $M$ so the tail duration is less than $\epsilon/2$. Stretch the path in physical time by a factor $\gamma>1$ near one and extend it constantly at both ends. Convolve in space and time with a nonnegative smooth compactly supported unit kernel, even in space, and multiply the resulting primitive by $1-\eta$ with $0<\eta<1$. Include short rest intervals beyond the time support radius at both ends. The resulting duration can be made less than $D+\epsilon/2$. For the new derivatives (1) holds with energy at most $\gamma^{-2}$ and speed parameter $B/\gamma$, by stretching, convexity and averaging with the zero pair. Smoothness extends the inequalities to every time. Put $p=(1+\rho)/2$, $j=m/2$. Then
$$
 p_\sigma+j_x=0,\qquad \eta/2\le p\le1-\eta/2 .
$$
The final fraction is exactly $1/2$. The initial fraction differs from the stripe indicator in $L^1(dx)$ by less than $\ell^2/300$ for sufficiently small kernel radius and $\eta$, by spatial approximation of the initial derivative.

Take $K$ a large multiple of $M$, divide the vertical circle into strips of height $h=1/K$, and let $Y$ denote local height. The ideal positive set in each strip is $Y<hp(\sigma,x)$. Use the continuous streamfunction
$$
 \psi=\begin{cases}
 Yj/p,&0\le Y\le hp,\\
 (h-Y)j/(1-p),&hp\le Y\le h .
 \end{cases}
$$
Both formulas give $hj$ at the interface, with zero at strip boundaries. Thus $(\psi_y,-\psi_x)$ is bounded and distributionally divergence free. Its horizontal speeds $j/p$ and $-j/(1-p)$ have magnitude at most $B/\gamma$, with squared vertical average
$$
 j^2/p+j^2/(1-p)=m^2/(1-\rho^2).
$$
The vertical component has magnitude at most $C_1h$, for a finite constant depending only on the regularized data. Take $(C_1h)^2\le(1-\gamma^{-2})\min(1,B^2)$ to satisfy both budgets.

For an interior lower particle put $v=j/p$. Along $\dot x=v$ we have $\dot p=-pv_x$ and $\dot Y=-Yv_x$. Therefore $Y/(hp)$ is constant. In the upper layer the same calculation applies with $(1-p,-j,h-Y)$ in place of $(p,j,Y)$. Each interior trajectory stays a positive distance from all moving and fixed edges over this finite interval by the positive thickness bound and its strictly interior initial ratio. The smooth horizontal equations and the ratio formulas define these trajectories in both time directions.

Finally convolve this velocity in space with a smooth nonnegative unit kernel of shrinking support on the torus. It remains incompressible, satisfies both budgets by Jensen, and stays at rest at the ends. It is smooth also in time by splitting the convolution integrals at the smooth moving graphs and fixed edges and differentiating with the moving limits. For each interior trajectory the velocities converge uniformly in a closed tube avoiding those graphs and edges. The original field is Lipschitz there, so the trajectory error up to first exit is bounded by the uniform field error times a fixed Gronwall factor. This excludes exit for small radii and proves endpoint convergence. Almost every initial particle is interior and its ideal endpoint misses all final boundaries. Dominated convergence of the indicator mismatch on initial particles and area preservation of the smoothed flow give final symmetric-difference error less than $\ell^2/300$ starting with the ideal initial layers, for small enough radius.

Starting the same flow from the actual stripe adds less than $\ell^2/300$ by area preservation and the initial fraction estimate. Each final ideal grid cell is exactly balanced since $K$ is divisible by $M$. Consequently $b_M<\ell^2/100$. The tail of Section 5.2 now gives a single classical flow with the required weak limit and total time below $D+\epsilon$. All choices were made at fixed $B$. Taking infima first therefore also permits paths depending on $B$.

## Reproduction

Run Python 3.10 or later with assertions enabled using [check.py](check.py). The [recorded output](check-output.txt) covers the rational bound in Section 3 and the integer path checks in Section 4. The analytic inequalities, recovery and existence argument are mathematical proofs, outside the scope of the script.
