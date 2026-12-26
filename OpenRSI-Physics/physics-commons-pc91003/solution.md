# The exact Heawood–Pappus pressure crossing in cubic networks

Yohtaro Soga (Independent researcher)

## 1. Result and strategy

Consider a finite nonempty simple cubic bipartite graph without four-cycles, with biadjacency matrix $B$ of order $n$. For the hopping Hamiltonian with off-diagonal blocks $-B,-B^{\mathsf T}$, the eigenvalues occur in pairs $\pm\sigma_i$, including paired zeros. At nonnegative chemical potential the zero-temperature pressure per site therefore satisfies
$$
2\mathcal P_G(\mu)-\mu=S_G(\mu)=n^{-1}\sum_i\max(\mu,\sigma_i).
$$
Set $H=(3+6\sqrt2)/7$ and $m=(9H-3-6\sqrt3)/2$.

**Theorem.** For $0\le\mu\le m$ the maximum score is $H$. Below $m$ equality requires a disjoint union of Heawood graphs. At $m$ any mixture of Heawood and Pappus components attains equality, and these exhaust the maximizers. For $m<\mu\le m+1/1500000$ the only optimizers are unions of Pappus graphs.

The reference spectra of $X=BB^{\mathsf T}$ are $9,2^{(6)}$ and $9,3^{(6)},0^{(2)}$, with multiplicities in parentheses. They give the asserted tie, as in Zhang and Cui [1]. Their proof through $0.6666693$ uses one global trace estimate. We retain their local incidence data and change the spectral comparison. We subtract the chord through the two extremes of the clipped function and weight each **local** spectral measure by $x(9-x)$. Its first moment decides which of two scalar upper bounds to use. Only roots with unusually dense neighborhoods require enumeration. This also yields a size-independent gap on all other connected graphs.

## 2. Root identities

Regard rows as points and columns as lines of size three. No point pair repeats. Then $X=3I+C$ where $C$ is the adjacency matrix of the simple six-regular graph on points joined by a line. Its row sums and positive semidefiniteness of $X$ give $0\le X\le9I$. Write $E_p h=(h(X))_{pp}$ for integration at a point $p$, so $E_p1=1$, $E_px=3$ and $E_px^2=15$.

Use the matrix of [1, Section 4]
$$
R=(X-2I)(9I-X)=6I+5C-C^2.
$$
Its row at $p$ has zero diagonal. On the six neighbors $N$ it has entries $e_i=5-|N_i\cap N|$, where $N_i$ is the neighbor set of $i$. On the other outside points it has entries $-d_j=-|N_j\cap N|$. Thus
$$
r=\sum_{i\in N}e_i=\sum_j d_j,\qquad
V=\sum_i e_i^2+\sum_j d_j^2,\qquad
T=\sum_{\ell}\left(\sum_{i\in\ell}R_{pi}\right)^2.
$$
Here $r$ is twice the number of missing edges within $N$. Define $y=x-2$, $D=x(9-x)$ and $K=9r-V$. The following hold **at the root**:
$$
E_p D=12,\quad E_p Dy=r,\quad E_p Dy^2=K,\quad E_p Dy^3=7K-T.
$$
Indeed $E_p Dy=(XR)_{pp}=r$. Also $E_p(9-x)y^2=((X-2I)R)_{pp}=r$, and $(R^2)_{pp}=V$. Finally $(XR^2)_{pp}=T$ by symmetry and commutation, giving the last identity from $9-x=7-y$.

## 3. Two scalar upper bounds

Let $L(x)=m+(3-m)x/9$. For $0<x<9$ we have
$$
g(x)=\frac{\sqrt x-L(x)}{D}=\frac1{3\sqrt x(3+\sqrt x)}-\frac{m}{9x}.
$$
Put $G=g(3)$ and $d=g'(3)$. The Pappus spectrum gives $E_p L+12G=H$ since the expectation of $L$ is universal and $D$ vanishes at both endpoints. Both of the following polynomials $A$ give $\max(m,\sqrt x)\le L(x)+D A(x)$ on $[0,9]$:
$$
A_1=G+d(x-3),\qquad
A_2=G+10^{-6}(170+470y-558y^2+62y^3).
$$

Here are details of exact certificates. Write $s=\sqrt x$, $b=\sqrt3$. We have
$$
687242<10^6m<687244,\quad 15216<10^6G<15217,\quad
-775<10^6d<-774.
$$
These follow by bracketing $\sqrt2,\sqrt3$ from below by $1.41421356,1.73205080$ respectively and adding $10^{-8}$ for upper bounds. Use $d=m/81-(3+2b)/(6b^3(3+b)^2)$.

For $A_1$, the polynomial $9s^2(3+s)A_1(s^2)-3s+m(3+s)$ has a double root at $b$ by tangency. Its quotient by $(s-b)^2$ is
$$
i s^3+j s^2+k s+m,\quad
i=9d,\quad j=27d+2bi,\quad k=9(G-3d)+2bj-3i.
$$
The same bounds give $i>-0.007$, $j>-0.046$ and $k>0$. The quotient exceeds $0.084$ on $[0,3]$. Hence, for $0<x\le9$ (extending the formula for $g$ to 9),
$$
A_1-g\ \ge\ (x-3)^2/150000
$$
by $9s^2(3+s)(s+b)^2\le486(4.733)^2$. For the constant branch $L\ge m$ and $A_1>0.010$, also enough for this remainder after multiplication by $D$. Thus the majorization with $A_1$ allows subtraction of $D(x-3)^2/150000$ at every $x$.

For $A_2$ the cubic correction in parentheses is at least $-3498$ for $-2\le y\le0$, and at least $170-62\cdot108$ for $0\le y\le7$ since $y^2(9-y)\le108$. Thus $A_2>0$. For the square root it suffices to prove positivity on $[0,3]$ of
$$
P(s)=9s^2(3+s)(15216+170+470y-558y^2+62y^3)-3000000s+687242(3+s),
\qquad y=s^2-2 .
$$
For $h=0,\ldots,29$, all coefficients of
$$
10^9(1+z)^9P\left(\frac{h+(h+1)z}{10(1+z)}\right)
$$
are positive integers. Their minimum is $2255730468750$. The binomial expansion is checked in the companion program. Taking $0\le z<\infty$ and the limit at infinity covers all subintervals, the leading coefficient certifying the right endpoint.

## 4. Applying the bounds

If $r\ge12$, the first polynomial gives
$$
E_p\max(m,\sqrt{x})\le H+d(r-12)-E_p D(x-3)^2/150000.
$$
The last expectation is a nonnegative integer because $X$ is integral. If $0<r<12$, use the second polynomial. Its excess over $H$, multiplied by $10^6$, is at most
$$
2040+470r-62(T+2K).
$$
The following local bounds make this strictly negative. A record means a labeled choice of the lines meeting $N$ at least twice, excluding the three through $p$.

| $r$ | Number of records | Lower bound on $T+2K$ |
|---:|---:|---:|
| 2 | 0 | impossible |
| 4 | 24 | 66 |
| 6 | 40 | 84 |
| 8 | 168 | 104 |
| 10 | 264 | 112 |

We give the complete finite procedure establishing this table next. In particular the estimates do not require averaging over adjacent roots.

## 5. Proof of the finite bounds

Label the pairs through the root $01,23,45$. In the record choose $t$ triples (one vertex per pair) and $u$ pairs (across different pairs), with $3t+u=(24-r)/2$ by counting edges. Require $3t+2u\le12$ by counting available incidences, use each vertex at most twice and never repeat an edge. These tests cover every actual record. Fill unused incidences by singleton labels. Each recorded pair gives one outside slot labeled by the pair, each singleton gives two slots with its label. As in [1, Sections 5–7], an outside point corresponds to a group of at most three slots whose labels are mutually disjoint. The sum $d$ of their sizes is the number of its neighbors in $N$. We allow any partition into such groups. Further realizability constraints could only raise a minimum.

For a label $A$ put $w(A)=\sum_{i\in A} e_i$ and $\phi(v)=v(v+1)$. Line sums $z_\ell=\sum_{i\in\ell}R_{pi}$ total zero, with the lines through $p$ contributing $r$. Consequently
$$
T=r+\sum_{\ell\ni p} z_\ell^2+\sum_{\ell\not\ni p}\phi(z_\ell).
$$
We discard the nonnegative integer costs on singleton lines. For lines wholly outside, $\phi(-\sum d_j)\ge\sum d_j(d_j-1)$ by expansion, and a point occupying a group $J$ lies on $3-|J|$ such lines. Points without slots have $d_j=0$. Thus $T+2K=T+18r-2V$ is bounded below by the sum of
$$
19r-2\sum_i e_i^2+\sum_{A=01,23,45}w(A)^2+
\sum_{\text{recorded triples }A}\phi(w(A))
$$
and one cost per group
$$
(3-|J|)d(d-1)-2d^2+\sum_{\text{pair slots }A\in J}\phi(w(A)-d).
$$
For any nonempty set of remaining slots, fix its first slot, try every allowed group containing it, and take the least group cost plus the recursively computed cost on the remainder. The empty cost is zero. Induction gives the exact minimum of this relaxed cost. The supplied program uses subset masks on at most ten slots. It checks the table by combinations of the 12 possible pairs and 8 possible triples, without quotienting by relabelings. This is an exhaustive proof for the local inequalities, independent of any bound on graph size.

## 6. Equality and a uniform gap

Work in a connected component, writing $n$ for its number of points. If $r=0$ anywhere, the root and its neighbors form a saturated clique on seven points. Every pair occurs in exactly one triple. This is the Fano system: after labeling the three pairs through the root, the other four lines choose one member per pair, and every choice in two pairs occurs exactly once. This is a Latin square of order two, unique up to relabeling. The incidence graph is Heawood.

Otherwise every root has a bound at most $H$. A root with $r\ne12$ has a deficit of at least $1/150000$ by Section 4 and the table. For $r=12$ the same holds unless $E_pD(x-3)^2=0$. In that exceptional case the local spectral measure has support in $\{0,3,9\}$. Hence $(X^2-3X)$ applied to the coordinate vector at $p$ is $54{\bf1}/n$, since the 9-eigenspace consists of constants by connectedness. Its entry at $p$ is $15-9=6$, forcing $n=9$.

If all points are exceptional, $C^2+3C=X^2-3X$ has every entry six. Nonadjacent points have all six neighbors in common. Equality of neighborhoods therefore partitions the points into independent triples with all edges between different triples. Every line chooses one point per triple and covers each cross pair exactly once. This is a Latin square of order three, unique since fixing its first row and column forces all remaining entries. Its incidence graph is Pappus. Conversely both reference networks attain equality by their spectra.

Every other connected graph has deficit at least $1/1350000$ at $m$: either all points have the stated deficit, or $n=9$ and at least one does. Disconnected scores are size-weighted averages. Below $m$ use monotonicity and the strictly smaller Pappus score. Above $m$ each score is 1-Lipschitz, so up to $m+1/1500000$ all other connected graphs stay below $H$ except Heawood, which remains at $H$. Pappus has score $H+2(\mu-m)/9$. This proves the theorem. For the optimized pressure the one-sided slopes are consequently $1/2$ and $11/18$.

## Sources

1. X. Zhang and Z. Cui, [proposal #8979](https://github.com/OpenRSI-Foundation/physics-commons/issues/8979) and [pinned note](https://github.com/DelicateNorman/cubic-fermion-pressure/blob/cb7af95a1487210488ca6ddcfadc8d6bc72e3918/proof.pdf), especially Sections 2–7. The reference spectra, local incidence description, line costs and partition method are theirs. The weighted local measures, two scalar bounds, new local cost comparison, endpoint theorem and uniform gap are the contributions here.
2. E. R. van Dam, W. H. Haemers and J. H. Koolen, [Regular graphs with maximal energy per vertex](https://arxiv.org/abs/1210.8273), for the case of ordinary energy.
3. O. Arizmendi and J. Fernandez Hidalgo, [Graphs of Maximal Energy with Fixed Maximal Degree](https://arxiv.org/abs/2102.13237), for the background on polynomial bounds.
