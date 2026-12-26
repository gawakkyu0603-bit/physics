# A surface replacement in a spherical FCC packing

**Yohtaro Soga**  
Independent researcher

## Result

The answer to [Physics Commons PC-90968](https://github.com/OpenRSI-Foundation/physics-commons/issues/8659), posed by Xinglang Zhang and Zhiqing Cui, is **yes**. Write $\Delta=\pi/\sqrt{18}$ and $R_N=(N/\Delta)^{1/3}$. For every integer $N$ with $R_N\ge300$, one can place $N$ centers of unit balls inside the ball of radius
$$
T=R_N-10^{-9}
$$
with mutual distances at least two and a connected graph of contacts at distance exactly two. Thus **every** orthogonal projection of the union lies in a disk of radius $T+1$. Its mean projected area $M$ satisfies $\sqrt{M/\pi}\le R_N+1-10^{-9}$. The constant is deliberately conservative.

The mechanism is a gap between two heights. Above a triangular FCC layer the next layer starts at height $\sqrt{8/3}$. Removing one site allows two touching grains to straddle the vacancy at height $\sqrt{2\sqrt3-1}$, which is strictly smaller. A thin spherical region exploits this gap. Averaging the final count over translations handles both the original FCC count and the extra grains at once.

## Local geometry

Use the face-centered cubic lattice
$$
\Lambda=\sqrt2\{k\in\mathbb Z^3:k_1+k_2+k_3\text{ is even}\},
\qquad \det\Lambda=4\sqrt2 .
$$
Its shortest nonzero vectors are the signed permutations of $\sqrt2(1,1,0)$, of length two. Set
$$
n=\frac{(1,1,1)}{\sqrt3},\qquad v=\frac{(1,1,-2)}{\sqrt6},\qquad
a=\sqrt{8/3},\qquad h=\sqrt{2\sqrt3-1}.
$$
The vectors $n,v$ are orthonormal. For any lattice difference $w$, the height $n\cdot w$ is an integer multiple of $a$. Use the two offsets
$$
d_\pm=hn\pm v,\qquad |d_\pm|^2=2\sqrt3<4,\qquad |d_+-d_-|=2 .
$$
We will use $h<1.57$ and $a>1.63$, both verified by squaring.

Given a translate $t$, start with $P=(t+\Lambda)\cap B_T$, where $B_T$ is the closed ball centered at zero. Define
$$
A=\left\{p:T-1.61\le |p|\le T-1.59,\quad
\left|p/|p|-n\right|\le 1/200\right\}.
$$
For each $p\in S=(t+3\Lambda)\cap A$ delete $p$ and insert $p+d_+$ and $p+d_-$. Distinct selected sites are at least six apart. Thus all new centers from different replacements are strictly more than two apart.

Fix $p\in S$, write $s=|p|> 296$ and $e=p/s$. For any offset $d$,
$$
|p+d|\le s+e\cdot d+\frac{|d|^2}{2s}
$$
by concavity of the square root. With $d=d_\pm$ the increase is at most $h+2/200+2/s<1.59$, so the new centers lie in $B_T$.

For $q=p+w\in P$ with $|w|\le4$, a positive layer height would imply
$$
|q|\ge e\cdot q\ge s+a-4/200>s+1.61\ge T,
$$
which is impossible. All sites with $|w|>4$ are automatically more than two away from either new center. In a lower layer the vertical separation is at least $a+h>2$.

In the same layer the six nearest neighbors have $w$ a permutation of $\sqrt2(1,-1,0)$. The six values of $v\cdot w$ are $\sqrt3,0,-\sqrt3$, each twice. Hence
$$
|w-d_\pm|^2=4+2\sqrt3\mp2v\cdot w\ge4
$$
with equality for two neighbors per new center. Any further nonzero same-layer difference has length at least $\sqrt{12}$. Indeed its integer coordinates before scaling sum to zero, their squared norm is even, and squared norm four would require a single nonzero coordinate. The in-plane distance to either displaced center is then at least $\sqrt{12}-1>2$. This proves separation.

## Exact contact paths

First, any nonempty starting set $P$ is connected by contact edges at these radii. Here is a direct proof, allowing ties. From a point of norm greater than three choose its largest absolute coordinate and one other. Subtract a contact vector with signs agreeing there, choosing either sign at a zero coordinate. Its dot product with the point is greater than two, so the norm decreases. Iteration in the finite set leads to norm at most three. Two such inner points can be joined by repeatedly shortening the distance to the target. For a nonzero difference $\sqrt2 k$ the two largest absolute integer coordinates sum to at least two by parity. Subtracting a corresponding signed contact vector decreases the squared distance by at least four. Every intermediate point stays within six of the target and hence within nine of the origin.

The neighbors of $p\in S$ in $P$ are exactly the six same-layer neighbors and three lower ones. The upper three were excluded above. For every same-layer or lower contact vector $w$, the norm increase is at most $2/200+2/s<1.59$, proving inclusion. None of these neighbors is deleted. The six permutations of $\sqrt2(1,-1,0)$ form a contact hexagon. Each lower neighbor, a permutation of $\sqrt2(-1,-1,0)$ relative to $p$, touches the hexagon, as seen by comparing $(-1,-1,0)$ to $(-1,0,1)$ before scaling. Thus any path through a deleted site can be rerouted within its surviving neighbors. This works simultaneously since the deleted sites are pairwise nonadjacent. Each new center touches two surviving hexagon sites, proving connectivity of the modified packing.

## Counting and choosing the size

Abbreviate $R=R_N$. Choose $t$ uniformly in a fundamental cell of $3\Lambda$. For an integrable indicator, averaging the sum over translates of a lattice gives the volume divided by the covolume, by tiling. The same average for $\Lambda$ applies here since it is the union of 27 cosets of $3\Lambda$. Every replacement adds one center, so the expected final count is
$$
\mathbb E(|P|+|S|)=\Delta T^3+\frac{|A|}{27\cdot4\sqrt2}.
$$
The unit-sphere cap with chordal radius $1/200$ has area $\pi/40000$, since its height is $1/(2\cdot200^2)$. The radial interval has length $1/50$ and lies above $R/2$. Therefore
$$
|A|\ge\frac{\pi R^2}{8\,000\,000},\qquad
\mathbb E(|P|+|S|)\ge\Delta\left(T^3+\frac{R^2}{288\,000\,000}\right)>N.
$$
The last step uses $R^3-T^3\le3\cdot10^{-9}R^2$. Some translate thus gives at least $N$ centers. Remove leaves of a spanning tree successively until exactly $N$ remain. Every surviving tree edge is still an exact contact and the containing ball is unchanged. This proves the result.

## Relation to earlier work

Zhang and Cui's [problem note, Sections 7–11](https://github.com/DelicateNorman/dust-shadow/blob/86766e513609289c52b9fffb988348e38ad8add4/proof.md) gives the spherical FCC comparator and uses translation averaging for the unmodified lattice. A. Schürmann's [Theorem 1 on packing spheres into containers](https://arxiv.org/abs/math/0506200) rules out lattice optimizers for sufficiently large cardinalities in smooth convex containers. That qualitative conclusion alone gives no fixed radius gain. Here a one-for-two replacement gives an explicit gain and retains a connected contact graph. The proof uses only elementary geometry and lattice averaging. It gives no optimal value for the gain or for the limiting additive correction.
