# The sharp threshold for a guaranteed two-dimensional quantum code

Yohtaro Soga · Independent researcher · 2 December 2026

## Statement

Let $\mathcal V$ be a complex operator system in $M_n(\mathbb C)$. Write $D=\dim_{\mathbb C}\mathcal V$, **including the identity**. If $D<n$, there exist orthonormal $x,y\in\mathbb C^n$ such that, for every $H\in\mathcal V$, $x^*Hy=0=y^*Hx$ and $x^*Hx=y^*Hy$. Equivalently $P\mathcal VP=\mathbb CP$ for the rank-two orthogonal projection onto their span. At $D=n$ the full diagonal algebra has no such plane. Thus for $n\ge2$ Weaver's lower quantum Turán number $T^\downarrow(n,1)$ equals $n$.

For an arbitrary $e$-dimensional complex error space $\mathcal E$, the product system $\mathbb CI+\mathrm{span}\{A^*B:A,B\in\mathcal E\}$ has dimension at most $e^2+1$. Consequently **a qubit is guaranteed precisely when $n\ge e^2+2$**, for admissible $1\le e\le n^2$. In particular $c(2,6)=2$. More generally, $c(e,n)=2$ for $e^2+2\le n\le 2(e^2+1)$. The lower bound at arbitrary $n\ge e^2+2$ is the result proved here. The upper examples and larger-rank limitations are discussed below.

## A vanishing lemma including singular sections

Fix coefficients $\mathbb F_2$. Suppose $M$ is a smooth complex projective variety of pure complex dimension $N$ with a specified projective embedding. Let $Y$ be the common zero set of $D\ge1$ hyperplanes on $M$. Then
$$
H^q(M,Y;\mathbb F_2)=0\qquad(0\le q\le N-D).
\tag{1}
$$
Here $Y$ means its underlying topological space, including singular, reducible and nontransverse cases.

Indeed $U=M\setminus Y=\bigcup_{a=0}^{D-1}U_a$ where $U_a$ is the complement of the $a$-th hyperplane. Each nonempty finite intersection is a smooth complex affine variety of dimension $N$. For example, it is the principal open defined by the product of the corresponding forms on $\mathrm{Proj}$ of the homogeneous coordinate ring. Andreotti–Frankel gives it the homotopy type of a CW complex of real dimension at most $N$. The homological Mayer–Vietoris spectral sequence for this finite open cover has
$$
 E^1_{p,s}=\bigoplus_{|J|=p+1}H_s\!\left(\bigcap_{a\in J}U_a;\mathbb F_2\right)
 \ \Longrightarrow\ H_{p+s}(U;\mathbb F_2).
$$
Only $0\le p\le D-1$ and $0\le s\le N$ occur. Thus $H_i(U)=0$ if $i>N+D-1$. The compact projective pair is triangulable compatibly with $Y$, so $H^q(M,Y)=H_c^q(U)$. Poincaré duality on the open real $2N$-manifold $U$ identifies the latter with ordinary $H_{2N-q}(U)$. This proves (1), including the endpoint $q=N-D$. The affine homotopy bound is the analytic input. [Andreotti and Frankel, The Lefschetz theorem on hyperplane sections](https://doi.org/10.2307/1970034)

## An equivariant consequence

Let $G=\mathbb Z/2$ act continuously on the pair $(M,Y)$, preserving $Y$, and suppose that $M$ has a fixed point. Let $t\in H^1(BG;\mathbb F_2)$ be the polynomial generator. Then
$$
 t^j\ne0\ \text{in }H^j_G(Y;\mathbb F_2),\qquad 0\le j\le N-D.
\tag{2}
$$
A fixed point supplies a section of $EG\times_G M\to BG$. Pullback of every power of $t$ is therefore nonzero on $M_G$. To see that restriction to $Y_G$ preserves it, take the cohomology Serre spectral sequence of the pair of associated bundles over $BG$:
$$
 E_2^{p,q}=H^p\bigl(G;H^q(M,Y;\mathbb F_2)\bigr)
 \ \Longrightarrow\ H_G^{p+q}(M,Y;\mathbb F_2).
$$
This is first quadrant. All entries of total degree at most $N-D$ vanish by (1), independently of monodromy. The long exact sequence of the pair therefore gives an injection $H^j_G(M)\to H^j_G(Y)$ through that degree. Equivalently one can use finite-dimensional free spheres over increasingly large real projective spaces and obtain the same assertion in each indicated degree. [Serre, Homologie singulière des espaces fibrés](https://doi.org/10.2307/1969485)

If $1\le m\le N-D$, every continuous odd map $Y\to\mathbb R^m$, for the sign action on the target, has a zero. Otherwise its normalization maps $Y$ equivariantly into $S^{m-1}$, with the antipodal action. Since $(S^{m-1})_G\simeq\mathbb{RP}^{m-1}$, naturality would annihilate $t^m$ in (2).

## Application to a general complex operator system

Take a Hermitian basis $H_0=I,H_1,\ldots,H_{D-1}$. Such a basis exists because the self-adjoint part is a real form of the operator system. The case $D=1$ follows directly. Put
$$
 M=\mathbb{CP}^{n-1}\times\mathbb{CP}^{n-1},\qquad
 Y=\{([u],[v])\,:\,u^{\mathsf T}H_a v=0\ (0\le a<D)\}.
$$
The equations are homogeneous bilinear **without complex conjugation** in $u,v$. Each defines a hyperplane section of the Segre embedding of $M$, whose complex dimension is $N=2n-2$. With
$$
 \tau([u],[v])=([\overline v],[\overline u])
$$
the product has fixed points, for instance $([e_1],[e_1])$. Hermiticity implies $\overline v^{\mathsf T}H_a\overline u=\overline{u^{\mathsf T}H_a v}$, so $Y$ is invariant. The identity equation excludes fixed points from $Y$: if $[u]=[\overline v]$, then $u^{\mathsf T}v$ is a nonzero scalar times $v^*v$.

On $Y$, put $x=\overline u/\|u\|$, $y=v/\|v\|$ using arbitrary representatives, and define
$$
 F_a([u],[v])=x^*H_a x-y^*H_a y,\quad 1\le a<D .
$$
These real-valued quantities are phase independent. The map $F:Y\to\mathbb R^{D-1}$ is continuous and $\tau$-odd because $\tau$ interchanges the two complex rays. Since $n\ge D+1$,
$$
 N-D=2n-2-D\ \ge D\ > D-1 .
$$
Equations (1)–(2) show that $F$ vanishes somewhere. At that point all diagonal entries agree, all off-diagonal matrix elements vanish by the equations defining $Y$, and $H_0=I$ makes $x,y$ orthonormal. Complex linearity gives scalar compression on the entire $\mathcal V$. At $n=D$, the range in (2) stops at $D-2$. A scalar compression of a rank-one coordinate projection on a two-plane must vanish. Summing over all coordinate projections rules out a two-plane for the diagonal system at this exact boundary.

## An independent route through smooth sections

The compression theorem also follows by a smooth deformation and a compactness argument. This alternative route needs (1) only for its smooth intermediate sections. It keeps the physical identity equation fixed. The incidence divisor $u^{\mathsf T}v=0$ is smooth. In a chart its singularity condition would force both linear functionals $u^{\mathsf T}$ and $v^{\mathsf T}$ to vanish on the full factors, contradicting nonzero representatives. The remaining Hermitian matrices form a real form of the full complex vector space of all $(1,1)$-sections. Hermitian tuples are Zariski dense: a complex polynomial vanishing on the entire real form vanishes identically in real coordinates and hence after complexification. Under the Segre embedding, successive generic hyperplanes cut the smooth incidence divisor transversely by Bertini. The good tuples contain a nonempty Zariski open set, and its intersection with the real form is Euclidean dense. Thus each actual Hermitian tuple is a Euclidean limit of Hermitian tuples with smooth intermediate sections, keeping $H_0=I$ throughout. Ordinary weak Lefschetz at each step and the long exact sequences of successive pairs yield (1) for these smooth tuples. The equivariant argument applies to each. A convergent subsequence of their orthonormal pairs exists by compactness of the Stiefel manifold. Compression equations pass to the limit. This also explains why no genericity assumption on the physical errors can enter the final theorem.

## From operator systems to PC-273

Let $A_1,\ldots,A_e$ be any complex basis of $\mathcal E$. The $e^2$ products $A_i^*A_j$ span a self-adjoint space, and adjoining $I$ gives an operator system of complex dimension $D\le e^2+1$. The scalar compression above is exactly the Knill–Laflamme condition including all linear combinations. It requires neither $I\in\mathcal E$ nor a trace-preserving Kraus normalization. For $n\ge e^2+2$ it proves $c(e,n)\ge2$.

For sharpness we use the already documented balanced diagonal family, recalled to specify the upper bound precisely. For $e<n$, choose $t=\min(n,e^2+1)$ nonempty blocks of sizes differing by at most one. Label their coordinates by $v_0=0$, then the first $t-1$ elements of the $e^2$-element list consisting of the $e$ standard unit vectors and both $f_i+f_j,\ f_i+\mathrm i f_j$ for each $i<j$. Define diagonal $A_a$ by the $a$-th coordinate of the label on each block. The outer products $v_jv_j^*\ (j>0)$ are linearly independent over the reals, by examining first their off-diagonal real and imaginary entries and then their diagonals. The $t$ matrices $0,v_1v_1^*,\ldots,v_{t-1}v_{t-1}^*$ are affinely independent. The product system therefore spans each block projection. A scalar compression of rank $r$ must assign positive scalar weight to at least one block because the block projections sum to identity; that block has dimension at least $r$. Conversely the largest block corrects, so the maximum code dimension equals $\lceil n/t\rceil$. For $e\ge n$, include all coordinate projections as errors, extending to $e$ independent matrices. They already exclude any two-plane. This upper construction and its asymptotic interpretation are prior results. [Scalar compressions and asymptotically optimal tough error models, §§3–4](https://yuxuanzhang1995.github.io/assets/pdf/agentic/tough-error-models-v1.pdf)

A second consequence concerns trace-preserving error bases. If $\sum_a A_a^*A_a=I$, then $D\le e^2$, giving the stronger sufficient condition $n\ge e^2+1$. Normalizing the nonzero Gram labels produces sharp examples for this class. The unrestricted threshold above is the one in the official problem. The argument concerns rank two. It leaves the integer rounding questions for arbitrary ranks $k\ge3$ open in general. [Normalized threshold and extremal examples](normalized.md)

## Checks and scope

The [priority record](literature.md) distinguishes published antecedents, established topological inputs, and the proposed rank-two advance. The [independent real-matrix argument](real-case.md) recovers the contested pair $(2,6)$ under the extra hypothesis that an error basis is real. The [Python check](check.py) verifies exact extremal matrices and the anti-linear transformation law on complex test inputs. The universal existence theorem is topological and the script is a check of its algebraic interfaces.
