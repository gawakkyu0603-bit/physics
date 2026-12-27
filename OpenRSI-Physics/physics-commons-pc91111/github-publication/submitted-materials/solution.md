# The diagonal-pair coefficient is an unrestricted lower bound

**Partial result for [PC-91111, Issue 9576](https://github.com/OpenRSI-Foundation/physics-commons/issues/9576).** For every $L\ge6$ and $0\le p\le1$,

$$
\boxed{\displaystyle D_L(p)\ge
 \frac{288}{209}\frac{p^2(1-p)^{14}}{1+52p^2}.} \tag{1}
$$

The estimate holds in **every** stationary law conditional on the types, with the final average taken over the independent types. In particular
$$
\liminf_{p\downarrow0}\ \inf_{L\ge6}\frac{D_L(p)}{p^2}\ \ge\ \frac{288}{209}.
$$
Thus a failure of the proposed limit would require excess gain. Section 4 gives two nonnegative local probabilities whose decay is necessary and sufficient for the remaining upper bound. Their decay for the specified initial condition remains open.

The [pinned note by Zhang and Cui](https://github.com/DelicateNorman/contrarian-heat/blob/57d027aa85b6d32ffb8a067435569fbf1ee8a08d/proof.md) already computes the gain $144/209$ of a diagonal pair in a fixed uniform exterior, proves the proposed coefficient for restricted sizes or times, and gives a cubic unrestricted lower bound. Here a finite generator inequality allows arbitrary moving surroundings. The only computer-assisted step is an exact check on $2^{16}$ spin states. The integer construction and exhaustive replay are provided in `check.py`.

## 1. A weighted gain with the same stationary mean

Use the type $\tau_i=+1$ for an aligner and $-1$ for a contrarian. Write $g_i=-\tau_i s_i\sum_{j\sim i}s_j$, $r_i=(g_i)_+$, and
$$
 w_i=\frac{1+\operatorname{sgn}g_i}{2},\qquad
 \mathcal L F(s)=\sum_i w_i(s)[F(s^i)-F(s)],
$$
where $s^i$ flips site $i$ and $\operatorname{sgn}0=0$. Condition on the entire type field and let $\pi$ be any stationary law. For the energy $H=-\frac12\sum_{\{i,j\}}s_i s_j$ over unordered edges one has
$$
\mathcal L H=-\sum_i\tau_i r_i .
$$
This is the balance identity from Section 13 of the pinned note. It gives
$$
\pi\sum_i r_i=\pi\sum_i c_i r_i
 =2\pi\sum_{i:\tau_i=-1}r_i,\qquad
 c_i=1-\frac{\tau_i}{2}. \tag{2}
$$
The intermediate weights $3/2$ for contrarians and $1/2$ for aligners will give a sharp lower estimate on a small block. The balance used here is global. There need be no energy balance separately inside a block.

## 2. A sharp block estimate

Let $Q=\{0,1\}^2$, $S=\{-1,0,1,2\}^2$, and call $S\setminus Q$ the ring. A candidate is a translate of $Q$ and one of its two diagonals. It is **present** when precisely the two endpoints of that diagonal are contrarians in the associated translate of $S$. Let $I$ denote the indicator that the twelve ring spins are not all equal. Write $h=144/209$.

**Block lemma.** For any present candidate there is a function $F$ of its 16 spins satisfying $|F|\le11$ and
$$
 \sum_{i\in S}c_i r_i +\mathcal L F\ \ge\ h+\frac1{80} I \tag{3}
$$
at every full spin configuration. In particular the stationary expected weighted gain in the block is at least $h+\pi(I)/80$.

By translation and reflection take the contrarians to be $(0,0),(1,1)$. Order the sites by listing $Q$ first in lexicographic order of $(x,y)$, then the ring in that order. In particular the fifth site is $(-1,-1)$. Use bit $i$ of the integer $z$ for site $i$, numbered from zero, with bit one for spin $-1$. Write $z^i=z\mathbin{\mathrm{xor}}2^i$.

Here is a finite specification of $F$ and the certificate. Put $K=10000$, $B=209K$. Given a state $z$, let $a,b$ count respectively the contrarians and aligners in $Q$ whose spin differs from that of the fifth site. Set
$$
 V(z)=K\begin{pmatrix}
 0&-370&-396\\
 -1182&-1319&-1140\\
 -2292&-2148&-1716
 \end{pmatrix}_{a,b}
$$
with row and column numbers starting at zero. For an integer vector $U$ indexed by the $65536$ states, define
$$
\begin{aligned}
 d_i(U,z,g)&=(1+\operatorname{sgn}g)(U(z^i)-U(z))+B(2-\tau_i)g_+,\\
 G_U(z)&=-288K+\sum_{i\in S}\min_{g\in\mathcal G_i(z)} d_i(U,z,g).
\end{aligned} \tag{4}
$$
In (4), if $i$ has $m$ neighbors outside $S$ and $d$ bad edges to neighbors inside $S$, then
$$
 \mathcal G_i(z)=\{2(d+j)-4:0\le j\le m,\ j\in\mathbb Z\}.
$$
An edge is bad at $i$ if it disagrees for an aligner or agrees for a contrarian. This accounts for every exterior assignment. Taking separate minima can only decrease the expression relative to the actual exterior. The generator of a block function has no terms from sites outside the block.

Starting at $U_0=V-BI$, perform exactly 256 simultaneous updates,
$$
 U_{n+1}(z)=
 \begin{cases}
 V(z)& I=0,\\
 U_n(z)+\left\lfloor(G_{U_n}(z)-4K)/32\right\rfloor & I=1 .
 \end{cases} \tag{5}
$$
For $U=U_{256}$ the exact results are

| Ring | States | Minimum $G_U$ | Maximum $G_U$ |
|---|---:|---:|---:|
| Uniform | 32 | 0 | 0 |
| Mixed | 65504 | 55914 | 474966 |

The smallest and largest entries of $U$ are $-22920000$ and $7324474$. These checks imply (3) with $F=U/B$, since $|U|\le11B$, $288K/(2B)=h$ and $55914/(2B)>1/80$.

For reproducibility, run `python -B check.py` with Python 3 and NumPy. Generation evaluates the gains via neighbor spin sums with each possible exterior sum. It checks the table size in magnitude before each signed 64-bit update. The replay uses unbounded Python integers and counts bad edges to recompute (4) from the final table. The table in increasing mask order, each entry a signed little-endian 64-bit integer, has SHA-256

```
049f1230366a5d0b2da2b6e606a26e6340d3366043beb75ffd3801ce12d080f1
```

The motivation for (5) is a finite-horizon dynamic programming update with 16 rate-one clocks, giving the divisor $2\cdot16$ in doubled rate units. The $4K$ term encourages strict slack on the mixed states. Only the final inequalities (4) are used for the lower bound. No convergence property of the updates is required.

When the ring is uniform, keeping the ring fixed gives the identity
$$
 \sum_{i\in Q}c_i r_i +\mathcal L_Q (V/B)=h \tag{6}
$$
where $\mathcal L_Q$ uses only the center clocks. This can be checked in nine rows. At $(a,b)$ the rates for increasing and decreasing $a$ are $(2-a)\alpha,a(1-\alpha)$ with $\alpha=1-\frac12\mathbf 1_{b=2}$. Those for $b$ are $(2-b)\eta,b(1-\eta)$ with $\eta=\frac12\mathbf 1_{a=2}$. The center reward is $\frac32(2-a)(4-2b)+\frac12 b(4-2a)$. These are the count dynamics of Section 9 of the pinned note with the weights in (2). They explain the choice of the nine boundary values in (5). Equality in the stationary block bound is attained for a single pair starting from all plus with all remaining types aligners. All spins outside $Q$ then stay plus.

## 3. Overlaps and the finite-size bound

There are $2L^2$ candidates and each is present with probability $p^2(1-p)^{14}$. Write
$$
 A=2p^2(1-p)^{14}.
$$
Two different present candidates have disjoint sets of contrarians. Indeed, if they share one, both endpoints of the second lie within coordinate distance one of that corner of the first square, hence inside its block. Presence of the first then forces the same diagonal. The unordered diagonal endpoints determine the candidate for $L\ge6$.

The blocks can still overlap. For each type field assign independent uniform $[0,1]$ priorities to the present candidates, independent of the spins. Retain a candidate if its priority is highest among itself and all present candidates whose blocks meet its block. The retained blocks are disjoint. Conditional on the type field a present candidate with $N$ such competitors is retained with probability $1/(1+N)$. For $p=0$ or $p=1$ there are almost surely no present candidates, so the expected number retained is zero and no conditioning on presence is needed.

We have $N\le52$ and $\mathbb E[N\mid\text{candidate present}]\le52p^2$. To see this, a competing anchor has a displacement represented in $\{-3,\ldots,3\}^2$. Both of its contrarians must lie outside the given block. For each orientation there are at most
$$
 7^2-2\cdot4^2+3^2=26
$$
such displacements. Each endpoint separately rules out a $4$ by $4$ square of displacements and their intersection is $3$ by $3$. Identifications modulo $L$ can only remove possibilities or count the same displacement more than once in this upper bound. The two required new sites are distinct and independent of the original block types. This proves both estimates. By convexity of $1/(1+x)$ the mean number retained per site is at least $A/(1+52p^2)$. Summing (3), discarding other nonnegative weighted gains and using (2) now proves (1).

## 4. Two local obstructions to the upper bound

Let the probability include the independent type field followed by the chosen stationary law. Define

* $M$ as the sum over candidates of the probabilities of presence with a mixed ring, divided by $L^2$.
* $R$ as the sum over sites of the probabilities that the site is a contrarian with $g_i>0$ belonging to no present diagonal, divided by $L^2$.

These are local tests even though the law on which they are evaluated may depend on the entire field. Then
$$
\boxed{\displaystyle
 \frac{hA}{1+52p^2}+\frac{M}{4240}+3R
 \ \le\ D_L(p)\ \le\ hA+135M+8R .} \tag{7}
$$
For a different stationary selection, replace $D_L(p)$ throughout by the corresponding mean gain per site.

For the lower bound, each present candidate with a mixed ring is retained with probability at least $1/53$. Its extra contribution in (3) is at least $1/80$. Any contrarian outside all present diagonals lies outside every retained block and hence contributes its entire weighted gain, at least three if positive.

For the upper bound it is important to count **all** present candidates, since their contrarian sets are disjoint even before thinning. Use the last equality of (2). Each contrarian not in any present diagonal contributes at most eight if active. On one present block set $T=2\sum_{i\in Q:\tau_i=-1}r_i$. We claim
$$
 |\pi T-h|\le 135\pi(I). \tag{8}
$$
Choose three distinct ring sites. Form a surrogate block state by keeping the center spins unchanged and filling the whole ring with the majority sign of these three spins. Let $H_Q$ include precisely the 12 energy terms on edges meeting $Q$. Evaluate
$$
 W=V/B-H_Q/2
$$
on the surrogate state. Then $-14\le W\le3$, since $-11\le V/B\le0$ and $|H_Q|\le6$. At an actual uniform ring, flipping one ring spin leaves the majority sign unchanged. Hence $\mathcal L W=\mathcal L_Q W$ there, and (6) with $\mathcal L_Q H_Q=-\sum_{i\in Q}\tau_i r_i$ gives
$$
 T+\mathcal L W=h.
$$
At a mixed ring we have $T\le16$ and $\mathcal L W\le 7\cdot17$ because $W$ depends on only seven spins and every rate is at most one. Thus $T+\mathcal L W\le h+135 I$ everywhere. For the reverse bound, $T+\mathcal L W\ge-7\cdot17>h-135$ at a mixed ring. Taking stationary expectations proves (8) and the upper bound of (7).

Since $hA=(288/209)p^2+O(p^3)$, the limit in the question is now equivalent to
$$
 \lim_{p\downarrow0}\limsup_{L\to\infty}\frac{M+R}{p^2}=0.
$$
For the specified all-plus start, translation and reflection invariance mean the condition on $M$ asks that the ring of a given present pair be uniform with conditional probability tending to one. The condition on $R$ asks that a given contrarian have strictly positive gain outside present pairs with conditional probability $o(p)$. Both statements use the same order of limits as the question.

## 5. Why a one-contrarian estimate needs more information

A deterministic example explains an obstacle to a matching upper bound. Put just one contrarian at $(0,0)$. Starting from all plus gives zero stationary gain in this field. For a different start take rows $1,2$ entirely plus and rows $3,\ldots,L-1$ entirely minus, with row zero arbitrary. All spins outside row zero are frozen, since each has at least three like neighbors there. Thus the vertical neighbors in row zero cancel, and only the two horizontal neighbors affect each gain in that row.

Every stationary law of this closed set has expected **total** gain at least $11/17$, independently of $L$. Average the law with its horizontal reflection about the contrarian, preserving stationarity and total gain. Use subscripts for horizontal coordinates along row zero and write $C_{ij}=\pi(s_i s_j)$ for this symmetrized law. Put
$$
 x=C_{0,1},\quad z=C_{-1,1},\quad u=C_{0,2},\quad v=C_{-1,2},\quad w=C_{0,3},\quad k=C_{1,2}.
$$
The vertical cancellation gives $\mathcal Ls_i=-s_i+\tau_i(s_{i-1}+s_{i+1})/2$, including ties. Apply stationarity to the first three products, using single-site updates and reflection symmetry. The resulting identities are
$$
 4x=u-z,\qquad 2z=v+x,\qquad 4u=w-v+x-k.
$$
In the last identity the update at zero contributes $-(v+k)/2-u$ and that at site two contributes $(x+w)/2-u$. Thus $17x=w-3v-k$. The contrarian gains two precisely when both horizontal neighbors agree with its spin. By (2) the total expected gain is therefore
$$
 2\pi r_0=\pi[(1+s_{-1}s_0)(1+s_0s_1)]
 =1+2x+z=1+\frac{5w+2v-5k}{34}\ge\frac{11}{17}.
$$

This example rules out bounding an isolated contrarian's activity by a quantity tending to zero with isolation distance alone, uniformly over deterministic type fields and stationary laws. It uses a different initial state and does not disprove the proposed limit. The issue is how often an active environment occurs around a typical contrarian under the specified selection.

## 6. Relation to earlier work

[Misiak and Miękisz, Sections II and IV](https://arxiv.org/html/2612.34395v1) describe the quenched game and discuss layer motion and the competing responses of unlike neighbors. [Zhang and Cui, Sections 3, 9 and 12–14](https://github.com/DelicateNorman/contrarian-heat/blob/57d027aa85b6d32ffb8a067435569fbf1ee8a08d/proof.md) give the pair value, the restricted expansion, the stationary balance and the six-site obstruction. Their expansion uses [Holroyd's bootstrap estimates](https://arxiv.org/abs/math/0206132). The block certificate and the overlap argument here require no restriction on bootstrap growth. They prove the lower side of the stated asymptotic, together with the reduction (7). No assertion about phase coexistence or convergence of the full infinite-volume stationary process is needed.
