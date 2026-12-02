# Extreme points of bounded two-qubit negativity and the REE upper envelope

Yohtaro Soga · Independent researcher · 2 December 2026. Companion to the [main result](proof.md). Put $\nu(\rho)=(\|\rho^\Gamma\|_1-1)/2$, so a Bell pair has $\nu=1/2$. Miranowicz et al. use $N=2\nu$. Their upper conjecture compares an arbitrary two-qubit state against the largest REE among generalized Horodecki (GH) states at the same negativity. The following results prove a rank restriction. The main result resolves the interval next to a Bell pair and the initial slope at zero. The rank-two comparison outside that interval remains open at finite positive negativity.

## Extreme-point classification

Fix $0<t<1/2$. The compact convex set $K_t=\{\rho:\nu(\rho)\le t\}$ has precisely these extreme points:

1. All pure states in $K_t$.
2. All rank-two states with $\nu(\rho)=t$ whose negative partial-transpose eigenvector is not maximally entangled.

For every state with $\nu=t$ and normalized negative eigenvector $v$, there is a convex decomposition with **every component at the same $t$ and the same $v$**. If $v$ is not maximally entangled, the components can all be taken of rank two. If $v$ is maximally entangled, they can all be taken pure. Hence, for a continuous convex function of a state (in particular single-copy REE), the fixed-$t$ maximum is attained either at a pure state or at a rank-two state of the second kind. Higher-rank ties are not excluded.

**Proof.** A two-dimensional complex subspace of two qubits contains a product vector by the zero of the determinant pencil on the complex projective line. A partial transpose is nonnegative on product vectors, hence has at most one negative eigenvalue. Thus $K_t$ is the spectrahedron $\rho\succeq0,\ \operatorname{Tr}\rho=1,\ \rho^\Gamma+tI\succeq0$. At a state with $\nu=t$, equality on $v$ exposes the face

$$F_{t,v}=\{\rho\succeq0:\ \operatorname{Tr}\rho=1,\ \rho^\Gamma v=-tv\}.$$

Every state of this affine slice has negativity exactly $t$. If a boundary point in this face is decomposed into states in $K_t$, the positive matrices $\rho_j^\Gamma+tI$ have zero expectation on $v$ and hence annihilate $v$. This proves inheritance by the components.

On the support of a rank-$r$ slice member the space of Hermitian perturbations has real dimension $r^2$. The equations $\operatorname{Tr}H=0$ and $H^\Gamma v=0$ impose at most eight real conditions, since the $v$-component is real and the three orthogonal components are complex. For $r\ge3$ there is a nonzero supported perturbation. Both signs preserve positivity for sufficiently small size. The trace is zero, so the allowed interval has finite endpoints of both signs, at each of which the rank drops. The original state is a mixture of the endpoints with the same $(t,v)$. Iteration gives rank at most two, with at most four components starting at rank four. This is the usual supported-perturbation argument for spectrahedra applied to an exact negativity face.

Every two-qubit pure entangled state has a maximally entangled negative partial-transpose eigenvector, as follows in its Schmidt basis. If $v$ is not maximally entangled, its slice contains no pure points. Every rank-two point of this slice is extreme: otherwise a two-sided perturbation on its support would reach rank-one endpoints. If $v$ is maximally entangled, the Verstraete–Audenaert–Dehaene–De Moor equality criterion gives $C(\rho)=2t$. Wootters's optimal pure-state ensemble has every normalized component at that same concurrence. Each pure member therefore has negativity $t$, and face inheritance gives the common $v$. Finally if $\nu(\rho)<t$ and $\rho$ is mixed, any nonzero traceless perturbation on its support gives a small feasible segment by continuity. Pure states are extreme among all density matrices. At $t=0$ the set is separable and its extreme points are pure product states. At $t=1/2$ the sublevel is the entire state space.

In particular, on the entire class with maximally entangled $v$ the pure-state value $h_2((1+\sqrt{1-4t^2})/2)$ is the upper bound attained by pure states. This last conclusion also follows directly from the known concurrence criterion and $E_R\le E_F$.

## A barrier to further reduction by convexity

Put $|e\rangle=(3|00\rangle+4|11\rangle)/5$, $|o\rangle=(|01\rangle-|10\rangle)/\sqrt2$, and $\rho=(55|e\rangle\langle e|+84|o\rangle\langle o|)/139$. Direct substitution gives $v=(6|00\rangle+5|11\rangle)/\sqrt{61}$ and $t=76/695$. This state is extreme in $K_t$. Both distinct nonzero eigenvalues have entangled eigenvectors, so it is not locally unitarily equivalent to a mixed GH state, which has a product eigenvector. It is therefore outside the convex hull of pure and GH states of negativity at most $t$. This parity-block family already appears in [Girard and Gour, Eq. (10)](https://arxiv.org/pdf/1701.02724). The exposed-face argument shows why the example obstructs a convex-decomposition reduction to GH states. Its REE need not exceed the conjectured bound.

## Four real parameters for the remaining maximization

Every rank-two state has a two-dimensional kernel and hence a product kernel vector. Send one such vector to $|01\rangle$ by local unitaries. The remaining three-by-three principal matrix in the order $00,10,11$ is

$$R=\begin{pmatrix}a&x&y\\\bar x&b&z\\\bar y&\bar z&c\end{pmatrix},
\qquad a+b+c=1,\quad\det R=0.$$

For $t>0$, the Schur complement for the arrowhead $\rho^\Gamma+tI$, centered at $|10\rangle$, reads

$$ b+t=\frac{|x|^2}{a+t}+\frac{|y|^2}{t}+\frac{|z|^2}{c+t}.$$

Thus $a,c,X=|x|^2,Z=|z|^2$ determine $Y=|y|^2$ and $b$. Positive negativity and positivity imply $Y>0$: if $y=0$, the determinants of the potentially nontrivial three-dimensional blocks of $\rho$ and its partial transpose both reduce to $abc-cX-aZ$, and their lower-order principal minor conditions agree. The nonnegative principal minors require $X\le ab$, $Y\le ac$, $Z\le bc$. For $XYZ>0$, rank two fixes the only local-phase invariant:

$$\cos\arg(xz\bar y)=\frac{aZ+bY+cX-abc}{2\sqrt{XYZ}}.$$

These inequalities with nonnegative diagonals, normalisation, cosine in $[-1,1]$ and a nonzero second minor give precisely rank-two physical states at the specified negativity. If one modulus vanishes use $abc-aZ-bY-cX=0$ instead. Diagonal local unitaries can remove two phases. The two possible signs of the remaining angle give conjugate states, whose REEs agree. A product kernel vector need not be unique, so the chart can repeat an orbit. GH states occur at $X=Z=0,\ Y=ac$. Controlling the minimization over closest separable states in this four-variable chart remains necessary.

The [literature comparison](literature.md) identifies the prior rank-reduction and concurrence results. The explicit fiber classification is supplementary to the two envelope bounds.
