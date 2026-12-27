# Review record for PC-91108

The first report concerns the lower bound in the original draft. The revised paper specifies the closed ball and adds Section 4. The geometry and order reports address the extended result. The proposed answer to the question is unchanged.

# Independent mathematical review of PC-91108

**Verdict.** I find the argument in `solution.md` valid. It proves alternative **(B)** of [Issue 9368](https://github.com/OpenRSI-Foundation/physics-commons/issues/9368), including the lower bound $2\lfloor\log_2 N\rfloor+1$. The sensitive step is an extension of abelian groups. Its two associated subquotients alone would allow a split extension and would not establish the claimed growth. Below I calculate the extension independently by cellular prisms and the homological Atiyah–Hirzebruch spectral sequence. I also check the comparison through connective $K$-theory used in the manuscript.

## 1. The geometric test and the target exponent

An encoder defines a projective direction on unordered configurations. The fiber map from the sign line is $[\mathbf R,t]\mapsto t\boldsymbol\eta(\mathbf R)$ in that direction. Changing the ordering changes both factors by the same sign. Exact nonvanishing off the diagonals gives a real line isomorphism. Only this implication from an encoder is required.

On $\mathbb{RP}^{c-1}$ the virtual complex line $u=\gamma_\mathbb C-1$ belongs to filtration at least two, since the complex line is trivial on the one-skeleton. The filtration estimate follows from a cellular diagonal into the product with its total-dimensional skeleton and the relative external product. With $r=\lfloor(c-1)/2\rfloor$ this gives $u^{r+1}=0$ since $2r+2>c-1$. As $u^2=-2u$, the necessary annihilator is $2^r$. This argument covers $c=1,2$ as well.

At two particles the cover on the antipodal-pair test is $S^2\to\mathbb{RP}^2$. The real plane underlying the complexified line is $\gamma\oplus\gamma$, whose second Stiefel–Whitney class is the nonzero square of the generator in degree one. The integral first Chern class thus detects the nonzero element of $H^2(\mathbb{RP}^2;\mathbb Z)=\mathbb Z/2$. Its additivity under direct sum extends to virtual classes and it vanishes on the trivial line.

Use the closed unit ball for the initial and subsequent configurations. At each exchange the centers are one unit apart, the two cluster radii are at most $1/4$, and the output lies within radius $3/4$ of the origin. There is a uniform gap of at least $1/2$ between the two clusters. At the endpoints of the half-turn the two inputs are exchanged, so the map descends to the stated mapping torus. Continuity can be checked in local choices of orderings. No injectivity of this map into the unordered configuration space is needed. On a fiber the local ordering changes act within clusters, giving precisely the external tensor product of the two sign lines. A possible choice of gluing around the base circle cannot affect the argument, since the calculation below works for every lift of the fiber class. Additional fixed distinct points outside the ball leave the restricted sign line unchanged. The product cell structure and its cellular interchange keep each mapping torus finite and connected.

## 2. The map to a tensor of coefficient modules

Let $D=F(\Sigma^\infty X_+,KU)$ for a finite test space $X$ and $Q=KU/n$. The assertion that an additive $h:\pi_0D\to\mathbb Z/n$ can be represented by a module map deserves verification. Bott multiplication is invertible on every $KU$-module. Both $\pi_0D$ and $\pi_1D$ are finitely generated. Choose generators of direct cyclic summands in each degree $i=0,1$. For an order-$m$ generator, the map $\Sigma^i KU\to D$ representing it has null composite with $m$, so it extends across $\Sigma^i(KU/m)$. Since the coefficient groups of $KU$ are free in even degrees and zero in odd degrees, that summand contributes exactly $\mathbb Z/m$ in its chosen parity. Free cyclic summands use $\Sigma^iKU$. The resulting finite direct sum maps isomorphically on all homotopy groups and hence equivalently to $D$. Prescribing values on the even generators in $Q$ uses the same null-composite test. Zero on the odd summands works. This proves the needed realization without a functorial splitting.

For finite $X$ the dual of $\Sigma^\infty X_+$ smashed with $KU$ computes $D$. The external product is the symmetric equivalence $D\otimes_{KU}D\simeq D(X\times X)$. This is a statement about derived modules and includes torsion. Tensoring the chosen map $p$ with itself intertwines interchange by naturality. The cochains of the mapping torus are the homotopy equalizer for the two maps, hence the homotopy fiber of their difference, with evaluation equal to restriction to a fiber. A chosen homotopy commuting square for this single difference induces a map of fibers. No strict action or coherence for a relation of order two is required. The base circle records one generator, and the calculation does not use homotopy fixed points for the finite group of order two.

In $\pi_0(Q\otimes_{KU}Q)$ the bottom-cell product of the two residue generators is again a generator. The external pairing is bilinear and therefore gives the product of residues in these coordinates. This calculation does not require a multiplication on $Q$. The restriction of $[L']-1$ gives $h([L])^2-h(1)^2=1$. In particular no assumption about the order of a lift has been introduced in this step.

## 3. Check of the coefficient change

For $P=\operatorname{cofib}(n:\mathbb S\to\mathbb S)$ the free module construction identifies
$$
 (KU\wedge P)\otimes_{KU}(KU\wedge P)\simeq KU\wedge P\wedge P.
$$
The symmetry interchanges the two copies of $P$. It is enough to apply the maps of spectra $KU\leftarrow ku\to H\mathbb Z$ to this last expression. This avoids requiring any map from periodic $KU$ directly to $H\mathbb Z$.

For each coefficient spectrum $R$ in this diagram, the cofiber sequence for $n$ gives $\pi_0(R\wedge P)=\mathbb Z/n$ and $\pi_1(R\wedge P)=\pi_{-1}(R\wedge P)=0$. In negative degree the relevant kernel is multiplication by $n$ on $\pi_{-2}R$, which is torsion-free even for periodic $KU$. A second application gives $\pi_0(R\wedge P\wedge P)=\pi_1(R\wedge P\wedge P)=\mathbb Z/n$, naturally under both coefficient maps. These maps commute with the interchange. The short exact sequence for $\pi_0$ of the fiber is natural in this diagram. Isomorphisms on both ends induce an isomorphism of the middle groups that respects restriction. This comparison preserves the extension, including any secondary information invisible in the action on the two homotopy groups separately.

## 4. Independent computation using a reduced mapping torus

Set $A=S^2\cup_n e^3$ with reduced cells $a,b$ of dimensions two and three, and $Z=A\wedge A$. Let $\sigma$ interchange the two factors of $Z$. The even shifts in $P=\Sigma^{-2}\Sigma^\infty A$ imply that $P\wedge P$ carries the ordinary spatial interchange on $\Sigma^{-4}\Sigma^\infty Z$. Indeed interchanging two shifts of degree $-2$ contributes degree $+1$.

Form the based space
$$
 Y=(Z\times[0,1])/\big((z,1)\sim(\sigma z,0),\quad *\times[0,1]\sim *\big).
$$
The reduced suspension spectrum of $Y$ is the cofiber of $1-\sigma$ on the reduced suspension spectrum of $Z$, by the based homotopy coequalizer. Collapsing the fiber $Z$ gives the map $Y\to\Sigma Z$ in the cofiber sequence. Consequently the restriction in question is
$$
 \pi_0\operatorname{fib}(1-\tau)\longrightarrow\pi_0 M
 \quad\cong\quad
 \widetilde{KU}_5(Y)\longrightarrow\widetilde{KU}_5(\Sigma Z)
 =\widetilde{KU}_4(Z),
$$
where $M=KU\wedge P\wedge P$. The shift by five includes the desuspension taking cofiber to fiber.

For ordinary reduced cellular chains, $Z$ has cells $aa$ in degree four, $ba,ab$ in degree five and $bb$ in degree six. The middle differentials send both $ba,ab$ to $n\,aa$ and $\partial bb=n(ab-ba)$. Hence $\widetilde H_6(Z)=0$. The reduced cells of $Y$ are these cells and one prism over each. For a cell $e$ of degree $j$, with interval placed last,
$$
 \partial(e\times I)=(\partial e)\times I+(-1)^j(\sigma e-e).
$$
The interchange sends $ba$ to $ab$ with positive sign, since $3\cdot2$ is even. The degree-five cycles have basis
$$
 A_0=aa\times I,\qquad B_0=ba-ab .
$$
The two degree-six prisms yield $nA_0+B_0$ and $nA_0-B_0$. The remaining degree-six cell yields $-nB_0$. Therefore
$$
 \widetilde H_5(Y)\cong\mathbb Z/\gcd(2n,n^2)
   =\mathbb Z/(2n)\quad (n\ \text{even}),
$$
with $A_0$ a generator. Equivalently $a'A_0+b'B_0\mapsto a'+nb'\pmod {2n}$ kills all relations, and eliminating $B_0$ proves injectivity. The quotient $Y\to\Sigma Z$ kills $B_0$ and sends $A_0$ to the suspension of the bottom cell, a generator modulo $n$. Orient this suspension accordingly. The calculation also shows why an odd $n$ would give no doubling.

To pass to $KU$ directly, use the reduced homological [Atiyah–Hirzebruch spectral sequence for finite CW complexes](https://sites.math.duke.edu/~kgw/8803_Stable/L13_Atiyah_Hirzebruch_Spectral_sequence.pdf). Its second page is $\widetilde H_p(-;\pi_q KU)$, with differential of bidegree $(-r,r-1)$. The reduced cells of $Y$ are in dimensions four through seven. Its top homology vanishes by the cofiber sequence and $\widetilde H_6(Z)=0$. In total degree five the only surviving candidate is $(5,0)$, since $(7,-2)$ is zero and odd coefficient groups vanish. No differential enters or leaves $(5,0)$ by dimension and parity. Exactly the same reasoning applies to $\Sigma Z$. Thus the map in total degree five identifies naturally with the ordinary homology map just calculated. This obtains the entire cyclic extension and its projection independently of the connective comparison in Section 3.

## 5. Iteration and conclusion

The preimages of $1\pmod n$ in $\mathbb Z/(2n)$ are $1$ and $1+n$, both units for even $n$. The additive map from the mapping torus can thus be rescaled so that $[L']-1$ maps to $1$. Its value on the trivial line could still lie in the kernel of reduction. Subtracting its value there times the rank kills the unit and leaves the rank-zero class unchanged. This is the precise normalization needed to repeat the argument.

At $2^k$ particles the detected class must have additive order divisible by $2^k$. The projective-space annihilator therefore forces $\lfloor(c-1)/2\rfloor\ge k$. The construction with fixed extra particles proves the stated bound for every intermediate $N$. Ordinary mod-two nilpotence poses no contradiction. The factor of two comes from the nonsplit extension in the exchange calculation. The proof determines divergence and leaves optimal growth open.

---

# Independent geometry audit of PC-91108

**27 December 2026, UTC.** I found no counterexample to the lower bound
$$
 c_{\min}(3,N)\ge 2\lfloor\log_2 N\rfloor+1.
$$
It answers the dichotomy in [Physics Commons, Issue 9368](https://github.com/OpenRSI-Foundation/physics-commons/issues/9368) in favor of divergence. The logarithmic growth is a lower bound. The exact order of the related complex $K$-class can be calculated separately, as shown below.

I checked the initial solution and the revision adding the exact order of the class. Their SHA-256 digests in that order are
~~~text
af028e34ee1f087097387829c9da6234c85d7e9604b74e9929f8d2177b52a1b7
48cba8f51191add8cfd1c11b8affa82bb0d8b47b5b4a74b07a7103a0407ee16e
~~~
I used the accepted question and external sources without consulting another review. I derived the matching order upper bound during the review and shared it for incorporation into Section 4. I checked the resulting statement and proof against that derivation. The main attempted counterexamples were a conflation of covering spaces, a sign change on cluster exchange, a split additive extension after switching factors, a conflict with known bounds, and a possible uniform bound inherited from the permutation bundle.

## 1. What an encoder implies

Write $F_N$ for the ordered configuration space, $B_N=F_N/S_N$, $\xi_N$ for the real sign line and $L_N$ for its complexification. For $N>2$ the covering $F_N\to B_N$ has degree $N!$. The double cover classified by $\xi_N$ is $F_N/A_N\to B_N$. Using the associated bundle of the full permutation cover with sign action gives precisely the same line.

The projective direction of a nonzero encoder on $F_N$ is invariant under $S_N$. The real bundle map sending a representative $(R,t)$ to $t\,\eta(R)/\|\eta(R)\|$ in that direction is well defined and an isomorphism on each line. Hence the direction map pulls the tautological real line back to $\xi_N$. Restriction to the complement of the collision set suffices for the obstruction. In the other direction a unit-valued sign-equivariant map can be multiplied by the minimum pairwise distance and extended by zero. The resulting norm tends to zero at the collision set.

On $\mathbb{RP}^{c-1}$ let $u$ be the complexified tautological line minus the trivial line in $K^0$. Its restriction to the one-skeleton vanishes, including the case of an empty positive-dimensional skeleton. Thus its $(r+1)$-st power vanishes for $r=\lfloor(c-1)/2\rfloor$ by cellular filtration. The relation $u^2=-2u$ gives $2^r u=0$. In particular if $c=2k$ the power obtained is $2^{k-1}$, so a quotient detecting order $2^k$ indeed forces $c\ge2k+1$.

## 2. Geometry of the test spaces

At the initial step the unordered pair $\{v,-v\}$ stays in the **closed** unit ball. Exchanging a choice of $v$ and $-v$ reverses the sign. Thus the restricted sign line is the tautological line on $\mathbb{RP}^2$. Its complexification has nonzero first Chern class because the mod-two reduction is the second Stiefel–Whitney class of two copies of the real line. This is the square of the degree-one generator. The first Chern class is additive on virtual bundles and vanishes on the unit.

In the inductive step the two centers are always distance one apart. Radii at most $1/4$ give a cross-cluster separation of at least $1/2$, and each point has norm at most $3/4$. Distinctness within each cluster follows from the injective affine placement. The ordered concatenation in local choices of orderings descends continuously to unordered configurations. At the end of the path the two positions are interchanged without any rotation of internal coordinates. This is precisely the gluing required by the mapping torus. Injectivity of the resulting map of test spaces is irrelevant to a pullback obstruction.

At a fixed time, changing the two internal orderings multiplies the resulting sign by the product of their signs. This proves the external tensor product formula on a fiber. Interchanging entire blocks of $m=2^k$ points has sign $(-1)^{m^2}=+1$ for $k\ge1$ in any event. The detection argument only uses the class restricted to a fiber. The mapping torus is connected and finite CW by the product cell structure and cellular interchange. Its dimension satisfies $d_{k+1}=2d_k+1$ with $d_1=2$, hence $d_k=3\cdot2^{k-1}-1$. This is at most $2(2^k-1)$, consistent with the known homotopy dimension of the unordered configuration space. Fixing each extra particle at a separate point of norm greater than one preserves the pullback line. This covers every $N$, including the intervals strictly between powers of two.

## 3. The factor of two

The delicate issue in the argument is a possible split extension. A calculation of the kernel and cokernel of interchange on homotopy groups alone would not decide it. I checked the following parts of the proposed resolution.

* In the finite $KU$-module decomposition, even and odd generators are treated separately. The cofiber of multiplication by $m$ on $KU$ has $\mathbb Z/m$ in even degrees and zero in odd degrees. Realizing a torsion generator requires its multiple to be null in the mapping group, which is exactly the given relation. The resulting direct sum maps isomorphically on homotopy groups by Bott periodicity. Realizing an additive map in degree zero therefore does not require a map of rings.
* For finite $X$, dualizing the suspension spectrum of $X_+$ and extending scalars gives the cochains used in the draft. Duality preserves the switch under this external product. The mapping torus is the homotopy coequalizer of two maps, so applying cochains takes it to the fiber of their difference. This only involves one homotopy of the square relating the two self-maps. A coherent action of the finite group of order two on an arbitrarily chosen lift of the homomorphism is unnecessary.
* In the comparison via $ku$, the cofiber of multiplication by $n$ has homotopy groups $0,\mathbb Z/n,0$ in degrees $-1,0,1$ for all three coefficient spectra. For periodic $KU$ the negative-degree check uses injectivity on $\pi_{-2}$. Applying the cofiber again gives comparison isomorphisms in degrees zero and one. Naturality for the switch and the exact sequence of the fiber transfer the entire extension.
* In the integral chain model the boundaries impose $nA+B=0$, $nA-B=0$, $nB=0$. Eliminating $B$ leaves a cyclic group of order $\gcd(2n,n^2)=2n$ for even $n$. Reversing the sign convention on the degree-one difference replaces $B$ by $-B$ with no effect on the answer. The projection of $A$ is the product of the two bottom cells. Thus any lift of $1\bmod n$ has order $2n$. Both the evenness of $n$ and the projection are essential.
* Normalizing by an invertible residue and subtracting rank times the value at the unit leaves the image of the reduced line unchanged after normalization. The output is still an additive map. These operations allow the iteration without assuming multiplicativity of any detecting map.

### Low-degree check without spectra

The first nontrivial step admits an independent integral Euler-class calculation. Let $T$ be the mapping torus of interchange on $(\mathbb{RP}^2)^2$. In cellular cochains of the projective plane let $e,f$ be generators of degrees one and two, with $de=2f$. Use juxtaposition for an external product and denote the unit by $1$. The mapping-torus cochains in degree $j$ have two parts of degrees $j$ and $j-1$ on the product, with differential
$$
 (x,y)\longmapsto(dx,(1-\tau)x-dy).
$$
The first Chern class of the pulled-back line is represented by $(f1+1f,0)$ since it restricts to the required class and $H^1((\mathbb{RP}^2)^2;\mathbb Z)=0$. Its square is $(2ff,0)$. To justify the product calculation, choose the same cellular approximation of the diagonal for each projective plane. Their product commutes with the switch, including the homotopy from the actual diagonal. Combine it with the cellular interval diagonal following the two sides of the square from $(0,0)$ to $(1,1)$. This descends to a diagonal approximation on the mapping torus. A product of cochains with zero interval component vanishes on the interval cells.

The degree-four cycles have basis $A=(ff,0)$ and $B=(0,ef-fe)$. The boundaries generate $2A+B,2A-B,2B$. Thus $H^4(T;\mathbb Z)=\mathbb Z/4$ and the square is the nonzero element $2A$. It is the top Chern class of $L\oplus L$, whose underlying real bundle is four copies of the pulled-back sign line. This obstructs four encoder components although the reduction of $2A$ modulo two vanishes. In particular the first doubling agrees with the known vanishing of $w_1^4$.

## 4. Independent upper bound on the order of the virtual sign line

Let $x_N=[L_N]-1$. The geometric construction below proves that $2^{\lfloor\log_2 N\rfloor}x_N=0$ in $K^0(B_N)$. Combined with the lower bound, it determines the precise additive order of this class. It does not construct an encoder of logarithmic dimension.

Every space in the finite-cover argument has finite CW homotopy type by the equivariant retract of [Blagojević and Ziegler, Theorem 3.13](https://arxiv.org/pdf/1202.5504#page=10). Since $x_N^2=-2x_N$ and rank-zero classes are nilpotent by skeletal filtration, $x_N$ is killed by a power of two. A finite odd-degree cover $p$ detects vanishing of any such class. Indeed the direct image in complex $K$-theory sums fibers over the sheets, giving $p_!p^*a=[p_!1]a$. Write $[p_!1]=d+z$ with $d$ odd and $z$ nilpotent. If $(d+z)a=0$, a power of $d$ kills $a$, proving the assertion by coprimality.

Start with $2x_2=0$ by the projective plane model. Let $m\ge2$ be a power of two and suppose $mx_m=0$. Pass from $B_{2m}$ to the cover $Y$ of unordered partitions into two blocks of size $m$, of degree $\binom{2m}{m}/2$, which is odd by the binary digit formula for the valuation of factorials. Let $q:\widehat Y\to Y$ order the blocks, let $\epsilon$ be the complex swap line and write $p_1,p_2:\widehat Y\to B_m$ for the two blocks. Write $x$ for the pullback of $x_{2m}$ to $Y$. The restriction to $\widehat Y$ is the product of the two sign lines minus one. Thus $q^*(mx)=0$ and
$$
 m(1+\epsilon)x=0.
$$

For a bundle $E$ on $B_m$, descend $p_1^*E\otimes p_2^*E$ by the tensor interchange and denote the resulting bundle by $D(E)$. The even block size gives $[D(L_m)]=1+x$. Expansion of a direct sum gives
$$
 D(E\oplus F)\simeq D(E)\oplus D(F)\oplus q_!(p_1^*E\otimes p_2^*F).
$$
The two crossed terms are exchanged and together give the indicated direct image. By the induction hypothesis $mL_m$ and the trivial bundle $\mathbf1^m$ become isomorphic after adding a common trivial summand. Applying the displayed decomposition, the mixed terms agree in $K$-theory by additivity of direct image and $mx_m=0$. Thus $D(mL_m)$ and $D(\mathbf1^m)$ agree in $K$-theory. The former is the latter tensored with $D(L_m)$. Symmetric and alternating tensors split the latter into trivial and swap summands. Consequently
$$
 \left(\frac{m(m+1)}2+\frac{m(m-1)}2\epsilon\right)x=0.
$$
Double this relation and subtract $(m-1)m(1+\epsilon)x=0$ to get $2mx=0$. Odd-degree detection proves the induction on powers of two.

For general $N$, split into blocks of the distinct sizes in its binary expansion. The Young subgroup has odd index, again by the factorial valuation formula. On that cover the sign line is the tensor product of the sign lines of the blocks, with a trivial line for a singleton. Each reduced class is killed by the largest block size, hence so is the reduced product, by writing $ab-1=(a-1)b+(b-1)$. Odd-degree detection finishes the proof. The parity and integer identities were also checked for $2\le N\le511$ as a sanity check.

This is the elementary tensor-square case of the constructions behind [Atiyah's power operations](https://webhomes.maths.ed.ac.uk/~v1ranick/papers/atiyahk.pdf#page=174). The direct sum expansion above accounts for the mixed terms that would be lost by pretending the operation is additive.

## 5. Prior results and attempted contradictions

* The [issue review](https://github.com/OpenRSI-Foundation/physics-commons/issues/9368#issuecomment-8108193768) and [revised proposal](https://github.com/OpenRSI-Foundation/physics-commons/issues/9368#issuecomment-8109182383) contain the $N+1$ upper bound. I checked its hypotheses against [Baris, Theorem B](https://arxiv.org/html/2612.29248v1) and the equivariant model cited above. One can also use [Crabb, Propositions 4.1 and 4.2](https://arxiv.org/pdf/2208.09637#page=12) directly. The pairing polynomial yields a section over the odd-degree pairing cover. The alternating-subgroup cover has degree two and trivializes the sign line. Thus coprime powers annihilate the stable Euler class, and the dimension $2N-2<2N$ lies in the required range for rank $N+1$. The lower bound satisfies $2\lfloor\log_2N\rfloor+1\le N+1$, with equality at $N=2,4$. It also gives three at $N=3$, as required by the explicit construction. In particular $c_{\min}(3,4)=5$.
* [Blagojević, Cohen, Crabb, Lück and Ziegler, equation (67)](https://arxiv.org/html/2004.12350v2) bounds ordinary mod-two height. The integral example in Section 3 shows how an obstruction can disappear under reduction. [Cohen, Cohen, Kuhn and Neisendorfer](https://msp.org/pjm/1983/104-1/pjm-v104-n1-p05-s.pdf#page=2) compute the stable order of the rank-$N$ permutation bundle. Its determinant is the sign line, but taking determinants sends a Whitney sum to a tensor product. A bound on the additive order of the permutation class does not imply the same bound on the additive order of its determinant minus one.
* [Goldstein, Taylor, Tumulka and Zanghì](https://arxiv.org/pdf/1403.3705#page=14) establish nontriviality and nodes of the fermionic complex line in dimension at least three. [Fu's first paper](https://arxiv.org/abs/2510.11431) and [Fermi Sets](https://arxiv.org/abs/2601.02508) give the representation problem. [Brantner, Hahn and Knudsen, Theorem 6.10 and Remark 1.5](https://arxiv.org/pdf/1908.11321#page=4) concern the number of points equal to the chosen prime in that Euclidean calculation. The two-point case does not cover the successive doublings.
* I inspected the five comments then visible on Issue 9368. Searches within Physics Commons for “PC-91108”, “signature encoder” and “UConf” returned only that issue. External searches covered fermionic signature encoders, oriented configuration spaces and their double covers, sign characters, determinant and canonical permutation bundles, stable order, power operations and the $K$-theory of unordered configurations. I found no earlier resolution in the material examined. This is a limited literature search and does not establish a priority claim.

---

# Independent audit of the exact order in PC-91108

**Verdict.** Section 4 of `solution.md`, SHA-256 `48cba8f51191add8cfd1c11b8affa82bb0d8b47b5b4a74b07a7103a0407ee16e`, proves the proposed upper bound for the additive order. I found no mathematical correction necessary. With the detector in Sections 1–3, this gives

$$
 \operatorname{ord}_{K^0(B_N)}([L_N]-1)=2^{\lfloor\log_2 N\rfloor}.
$$

The result concerns ordinary, unreduced complex topological $K^0$ and the class of the complexified sign line minus the unit. The class has rank zero. The result gives the exact strength of this order obstruction to an encoder. It does not assert an upper bound on encoder dimension.

## 1. Finite spaces, stable isomorphism and odd covers

I checked the hypothesis on CW type against [Blagojević and Ziegler, Theorem 3.13](https://arxiv.org/pdf/1202.5504#page=10). The ordered configuration space admits a finite equivariant strong deformation retract. Passing to any subgroup quotient gives finite CW type here, using subdivision if necessary. This applies to $B_N$ and both partition spaces in the induction. In particular, a bundle over one of these spaces has a complement in a finite trivial bundle. This follows by taking a complement on the compact retract and using homotopy invariance. Thus equality of two actual bundle classes implies an isomorphism after adding the same trivial summand to both.

Write $x_N=[L_N]-1$. A rank-zero class vanishes on the zero-skeleton. Multiplicativity of skeletal filtration implies nilpotence. In particular $x_N^j=(-2)^{j-1}x_N$ for $j\ge1$ since $L_N^{\otimes 2}$ is trivial. Thus $x_N$ has finite order dividing a power of two.

For a cover $p$ of degree $d$, a direct sum over the sheets defines $p_!$ on bundles and hence additively on $K^0$. The projection formula gives $p_!p^*v=(d+J)v$, where $J=[p_!1]-d$ has rank zero. The permutation bundle $p_!1$ need not be trivial. If $p^*v=0$ and $J^r=0$, iteration gives $d^rv=(-J)^rv=0$. If $v$ has order dividing $2^s$ and $d$ is odd, Bézout gives $v=0$. This proves the detection claim directly over the integers, including the case of integer multiples of $x_N$. There is no assumption of a trivial transfer bundle.

## 2. Restriction and the exchange sign

The initial case $m=1$ has trivial sign. At $m=2$ the normalized difference vector modulo sign gives $B_2\to\mathbb{RP}^2$ pulling back the tautological real line. Its complexification minus one has filtration at least two on the two-dimensional target, and hence square zero. It is killed by two.

For $m=2^j$, $j\ge1$, let $Y$ be the quotient of ordered configurations of $2m$ points by $(S_m\times S_m)\rtimes C_2$. Quotienting first by $S_m\times S_m$ gives the ordered-block double cover $q:Z\to Y$. On $Z$ write $A_i=f_i^*L_m$ for the two block lines. If $L$ is the sign line pulled back from $B_{2m}$, then $q^*L=A_1\otimes A_2$. More precisely the subgroup character on the block-preserving subgroup is the product of the two sign characters, and the permutation interchanging the two blocks in order is a product of $m$ transpositions. Its sign is $+1$ because $m$ is even. Thus the descent of $A_1\otimes A_2$ by the ordinary tensor flip is exactly $L$. For odd $m$ the descent would differ by the exchange sign. The induction in the audited text explicitly starts the doubling at $m=2$ and avoids that exception.

Let $x=[L]-1$ and let $\epsilon$ denote the class of the exchange sign line. From $m([A_i]-1)=0$ one gets

$$
 m q^*x=m([A_1]-1)[A_2]+m([A_2]-1)=0 .
$$

The exchange of the sheets of $q$ on the two summands of $q_!1$ splits into the trivial and sign eigenlines. Transfer therefore gives $m(1+\epsilon)x=0$, exactly (4).

## 3. The stable tensor-square step

For an actual bundle $V$ on $B_m$, let $P(V)$ be the descent in the manuscript. Splitting the tensor product for $V\oplus W$ on $Z$ gives two diagonal terms and two mixed terms. The mixed terms at opposite choices of the first block are identified by the tensor flip. Their descent is the direct sum over the sheets of the one bundle $f_1^*V\otimes f_2^*W$. In particular its rank is $2\operatorname{rank}(V)\operatorname{rank}(W)$ and no further coefficient of two occurs.

Put $V=mL_m$, $V_0=\underline{\mathbb C}^{\,m}$. For a common trivial stabilizing summand $R$ of rank $r$, the mixed-term difference in applying $P$ to $V\oplus R\simeq V_0\oplus R$ equals

$$
 q_!\left(r f_1^*([V]-[V_0])\right)=0 .
$$

The two $P(R)$ terms also agree. Consequently $[P(V)]=[P(V_0)]$. This argument applies $P$ only to actual bundles and uses its explicit mixed term. It requires no additivity of a tensor-square operation on virtual classes.

**Independent verification using a symmetric square.** For a bundle $E$ on $Z$, define $\mathcal N(E)$ on $Y$ by taking the tensor product of its fibers over the two sheets with the ordinary interchange identification. The actual bundles obey

$$
 \operatorname{Sym}^2(q_!E)
 \ \cong\ q_!(\operatorname{Sym}^2 E)\ \oplus\ \mathcal N(E).
$$

Indeed the two pure terms are interchanged by the change of sheet and the mixed term uses the ordinary flip in the symmetric square. Stable equality of bundles implies equality of the classes of their symmetric squares, by expanding the symmetric square after adding the same stabilizer and cancelling the mixed term in $K^0$. Take $E=m A_1$ and $E_0=\underline{\mathbb C}^{\,m}$. They are stably equal, and their symmetric squares are actually trivial of the same rank because $A_1^{\otimes2}$ is trivial. Since $[q_!E]=[q_!E_0]$, the displayed identity yields $[\mathcal N(E)]=[\mathcal N(E_0)]$. These are precisely $[P(V)]$ and $[P(V_0)]$.

## 4. Cancellation and the binary partition

The complex tensor flip on $\mathbb C^m\otimes\mathbb C^m$ has eigenspace dimensions $a=m(m+1)/2$ and $b=m(m-1)/2$. Thus $[P(V_0)]=a+b\epsilon$ and $[P(V)]=[L](a+b\epsilon)$. The relation is $(a+b\epsilon)x=0$. The integral combination

$$
 2(a+b\epsilon)x-(m-1)m(1+\epsilon)x=2mx
$$

has zero coefficient of $\epsilon x$ and gives $2mx=0$. In particular no division by two on torsion has occurred. The degree of $Y\to B_{2m}$ is $\binom{2m}{m}/2$. The identity $v_2(n!)=n-s_2(n)$ gives $v_2\binom{2m}{m}=1$ for $m$ a power of two, so odd-degree detection proves the doubling.

For general $N=\sum_i m_i$ with distinct binary powers $m_i$, label blocks by their sizes. The cover has degree $N!/\prod_i m_i!$, of valuation $\sum_i s_2(m_i)-s_2(N)=0$. Its block lines have no exchange character because the sizes are distinct. If $t_i$ denotes the class of the corresponding pulled-back block line, then

$$
 \prod_i t_i-1=\sum_i(t_i-1)\prod_{j<i} t_j .
$$

The largest $m_i$ is a multiple of all the others and annihilates this class. Odd-degree detection gives the same upper bound downstairs. On the other hand, the test map from Section 3 for the largest block, with the other points fixed, composes with its additive detector to send $x_N$ to $1$ modulo that block size. Hence the divisibility in the opposite direction is exactly what is needed.

## 5. Checks and scope

On 2026-12-27 at 06:36 UTC I also checked the parity of the bisection index and the two cancellation coefficients by exact integer arithmetic for powers $m=2,4,\ldots,1024$, and the multinomial parity and largest block for all $1\le N\le512$. All passed. The identities above establish the unrestricted statements. The earlier [bundle calculation of Cohen, Cohen, Kuhn and Neisendorfer](https://msp.org/pjm/1983/104-1/pjm-v104-n1-p05-s.pdf#page=2) concerns the permutation vector bundle. Taking the determinant converts a direct sum into a line tensor product, so that stable-order result does not give a conflicting additive bound for the virtual determinant line.
